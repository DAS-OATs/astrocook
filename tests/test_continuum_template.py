"""The continuum of step 1 on a quasar template (phase 7, PR 7e.4-bis,
``design/whole_model.md`` section 15)."""
import numpy as np
import pytest

from astrocook.core.templates import qso_composite
from astrocook.fitting import continuum_template as ct
from astrocook.fitting import first_pass as fp
from astrocook.fitting import strong_absorbers as sa
from astrocook.fitting.lsf import C_KMS
from astrocook.mocks import LYMAN_SERIES, MockComponent, MockTruth, QSO_EMISSION_LINES_FULL, generate

Z_EM = 3.5


def _grid(lo=99.0, hi=165.0, dv=20.0, z_em=Z_EM):
    n = int(C_KMS * np.log(hi / lo) / dv)
    return lo * (1 + z_em) * np.exp(np.arange(n) * dv / C_KMS)


def test_composite_without_the_steps_of_its_bins():
    x, y = qso_composite()
    lam = np.linspace(100.0, 106.0, 4000)
    c = ct.composite(lam)
    raw = y[np.searchsorted(x, lam * 10.0)]
    # The file jumps by per cents between two bins; the composite does not
    assert np.max(np.abs(np.diff(np.log(raw)))) > 0.03
    assert np.max(np.abs(np.diff(np.log(c)))) < 0.002
    np.testing.assert_allclose(c, raw, rtol=0.08)
    # Constant beyond its ends
    np.testing.assert_allclose(ct.composite([10.0, 20.0]), ct.composite([47.0])[0], rtol=0.05)


def test_split_adds_up_to_the_composite():
    profiles = ct.split_composite()
    assert set(profiles) == set(ct.LINE_NM)
    lam = np.linspace(97.0, 290.0, 30000)
    total = ct.smooth_continuum(lam)
    for k, (v, p) in profiles.items():
        assert np.all(p >= 0)
        assert abs(v[np.argmax(p)]) < 700.0
        total = total + np.interp(C_KMS * np.log(lam / ct.LINE_NM[k]), v, p, left=0, right=0)
    np.testing.assert_allclose(total, ct.composite(lam), rtol=0.01)


@pytest.mark.parametrize("mode", ct.MODES)
def test_the_composite_itself_is_recovered(mode):
    x = _grid()
    y = 3.0 * ct.composite(x / (1 + Z_EM))
    sp = ct.TemplateSpline(x, Z_EM, ct.TemplateOptions(mode))
    sp.start(y, np.full(x.size, 0.03), np.ones(x.size, bool))
    np.testing.assert_allclose(sp(), y, rtol=0.005)
    if mode == "hybrid":
        lines = sp.record()["lines"]
        # The amplitudes trade with the spline: held by their prior
        assert all(abs(v["amplitude"] - 1.0) < 0.2 for v in lines.values())


def test_hybrid_line_under_a_mask():
    """An emission line stronger than that of the composite, its blue half
    without pixels: the hybrid takes its amplitude from the red half."""
    x = _grid()
    rest = x / (1 + Z_EM)
    v, p = ct.split_composite()["CIV"]
    line = np.interp(C_KMS * np.log(rest / ct.LINE_NM["CIV"]), v, p, left=0, right=0)
    y = ct.composite(rest) + 0.6 * line
    lo, hi = 150.5, 154.7
    good = (rest < lo) | (rest > hi)
    exclude = [(C_KMS * np.log(lo * (1 + Z_EM) / x[0]), C_KMS * np.log(hi * (1 + Z_EM) / x[0]))]
    err = {}
    for mode in ct.MODES:
        opts = ct.TemplateOptions(mode, line_knots_kms=())
        sp = ct.TemplateSpline(x, Z_EM, opts, exclude=exclude)
        sp.start(np.where(good, y, 0.0), np.full(x.size, 0.01), good)
        err[mode] = np.sqrt(np.mean((sp()[~good] / y[~good] - 1.0) ** 2))
    assert err["hybrid"] < 0.05
    assert err["hybrid"] < err["divide"]


def test_hybrid_finds_a_blueshift():
    x = _grid()
    rest = x / (1 + Z_EM)
    v, p = ct.split_composite()["CIV"]
    y = ct.smooth_continuum(rest)
    for k, (vk, pk) in ct.split_composite().items():
        shift = -2000.0 if k == "CIV" else 0.0
        y = y + np.interp(C_KMS * np.log(rest / ct.LINE_NM[k]) - shift, vk, pk, left=0, right=0)
    sp = ct.TemplateSpline(x, Z_EM, ct.TemplateOptions("hybrid", curvature=0.03))
    sp.start(y, np.full(x.size, 0.02), np.ones(x.size, bool))
    lines = sp.record()["lines"]
    assert lines["CIV"]["shift_kms"] == pytest.approx(-2000.0, abs=300.0)
    assert abs(lines["Ly_a"]["shift_kms"]) < 200.0


def test_knots_on_the_lines_and_excluded():
    x = _grid()
    sp = ct.TemplateSpline(x, Z_EM, ct.TemplateOptions())
    for k in ("OVI", "Ly_a", "SiIV", "CIV"):
        assert np.min(np.abs(sp.inner - sp.line_v[k])) < 1e-6
    assert np.min(np.diff(sp.inner)) >= 999.0
    lo, hi = sp.line_v["Ly_a"] - 8000.0, sp.line_v["Ly_a"] + 1000.0
    cut = ct.TemplateSpline(x, Z_EM, ct.TemplateOptions(), exclude=[(lo, hi)])
    # Unlike the plain spline, none kept on an emission line: the template
    # knows it
    assert not np.any((cut.inner > lo) & (cut.inner < hi))


def test_prior_terms_of_a_window_and_derivatives():
    x = _grid()
    y = ct.composite(x / (1 + Z_EM))
    sp = ct.TemplateSpline(x, Z_EM, ct.TemplateOptions("hybrid"))
    sp.start(y, np.full(x.size, 0.03), np.ones(x.size, bool))
    st = fp._State(x=x, xmin=x, xmax=x, y=y, dy=np.full(x.size, 0.03),
                   resol=np.full(x.size, 9000.0), telluric=None, v=sp.v, spline=sp, z_em=Z_EM)
    edges = np.sqrt(x[1:] * x[:-1])
    st.xmin, st.xmax = np.append(x[0], edges), np.append(edges, x[-1])
    v0 = sp.line_v["Ly_a"]
    rows = np.flatnonzero((sp.v > v0 - 1000) & (sp.v < v0 + 7000))
    inside = (sp.peak >= v0 - 1000) & (sp.peak < v0 + 7000)
    # The amplitudes of Ly-a and NV are of the red side
    assert not np.any(inside & sp.freed_by("forest") & (np.arange(sp.n) >= sp.n_spline))
    cols = np.flatnonzero(inside & sp.freed_by("red"))
    assert np.sum(cols >= sp.n_spline) == 4
    m = fp.WindowModel(st, rows, "red", (v0, v0 + 6000), cols, np.zeros((0, 3)))
    c = sp.c[cols] * 1.03
    r0, jac = m.residuals_and_jac(c, 0)
    assert len(r0) > len(rows)
    for k in range(len(cols)):
        d = np.zeros(len(cols))
        d[k] = 1e-4
        num = (m.residuals_and_jac(c + d, 0)[0] - m.residuals_and_jac(c - d, 0)[0]) / 2e-4
        np.testing.assert_allclose(jac[:, k], num, rtol=1e-4, atol=1e-5)


@pytest.mark.parametrize("mode", ct.MODES)
def test_first_pass_with_a_damped_component(mode):
    """The whole first pass on the template, a DLA on the blue wing of the
    Ly-a emission: the continuum, the column, the record."""
    z_dla = 535.0 / 121.567 - 1.0
    truth = MockTruth(components=[MockComponent(LYMAN_SERIES, z_dla, 20.4, 20.0),
                                  MockComponent("CIV", 2.6, 13.5, 10.0)],
                      lam_min_nm=520.0, lam_max_nm=565.0, dv_kms=15.0, resol=8900.0, snr=30.0,
                      z_em=Z_EM, seed=1, oversample=4, emission_lines=list(QSO_EMISSION_LINES_FULL))
    spec = generate(truth)
    x = spec.x.value
    r = fp.first_pass_arrays(x, spec.xmin.value, spec.xmax.value, spec.y.value, spec.dy.value,
                             truth.resol, truth.z_em, damped=sa.DampedOptions(),
                             template=ct.TemplateOptions(mode, keep_line_knots=mode == "divide"))
    assert len(r.damped) == 1
    assert r.damped[0, 1] == pytest.approx(20.4, abs=0.1)
    assert r.template is not None and r.template["options"]["mode"] == mode
    assert set(r.template["lines"]) == ({"Ly_a", "NV"} if mode == "hybrid" else set())
    ratio = r.cont / spec.get_column("cont").value - 1.0
    red = x > 552.0
    assert np.sqrt(np.mean(ratio[red] ** 2)) < 0.02
    assert np.sqrt(np.mean(ratio ** 2)) < 0.12


def test_options_checked():
    with pytest.raises(ValueError, match="unknown mode"):
        ct.TemplateOptions("other")
    x = _grid(dv=500.0)
    with pytest.raises(ValueError, match="forest_stiffness"):
        fp.first_pass_arrays(x, x, x, x, x, 9000.0, Z_EM, forest_stiffness=0.05,
                             template=ct.TemplateOptions())


def _forest_spectrum():
    """A blue continuum under a dense, saturated forest and a bare red
    side, without noise."""
    x = _grid(105.0, 140.0)
    truth = 2.0 * (x / x[0]) ** -1.0
    rng = np.random.default_rng(3)
    v = C_KMS * np.log(x / x[0])
    v_lya = C_KMS * np.log(121.567 * (1 + Z_EM) / x[0])
    tau = np.zeros(len(x))
    for v0, t0 in zip(rng.uniform(0, v_lya, 350), rng.exponential(3.0, 350), strict=True):
        tau += t0 * np.exp(-0.5 * ((v - v0) / 40.0) ** 2)
    return x, truth, truth * np.exp(-tau), v < v_lya


def test_envelope_starts_the_forest_on_its_continuum():
    x, truth, y, blue = _forest_spectrum()
    dy = 0.01 * truth
    good = np.ones(len(x), bool)
    rms = {}
    for envelope in (False, True):
        sp = fp._make_spline(x, Z_EM, None, envelope=envelope)
        assert sp.pending is envelope
        sp.start(y, dy, good)
        d = sp() / truth - 1.0
        rms[envelope] = np.sqrt(np.mean(d[blue] ** 2))
        assert np.sqrt(np.mean(d[~blue] ** 2)) < 0.05
    assert rms[True] < 0.1
    assert rms[True] < 0.5 * rms[False]


def test_envelope_only_until_the_forest_is_fitted():
    x, truth, y, blue = _forest_spectrum()
    sp = fp._make_spline(x, Z_EM, None, envelope=True)
    sp.start(y, 0.01 * truth, np.ones(len(x), bool))
    w, wy = np.ones(len(x)), y.copy()
    w1, wy1 = sp.with_envelope(w, wy)
    assert np.count_nonzero(w1[blue]) == len(sp.envelope_at) > 5
    np.testing.assert_array_equal(w1[~blue], w[~blue])
    np.testing.assert_allclose(wy1[sp.envelope_at] / w1[sp.envelope_at], sp.envelope_y)
    sp.pending = False
    w2, wy2 = sp.with_envelope(w, wy)
    assert w2 is w and wy2 is wy
