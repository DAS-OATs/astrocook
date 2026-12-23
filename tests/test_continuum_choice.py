"""The choice of the continuum of the forest by the BIC (phase 7, PR
7e.4-quater, ``design/whole_model.md`` section 16)."""
from types import SimpleNamespace

import numpy as np
import pytest

from astrocook.fitting import continuum_choice as cc
from astrocook.fitting import continuum_template as ct
from astrocook.fitting import first_pass as fp
from astrocook.fitting import strong_absorbers as sa
from astrocook.fitting.lsf import C_KMS
from astrocook.mocks import MockComponent, MockTruth, generate

Z_EM = 3.0
V_LYA = fp.LYA_NM * (1 + Z_EM)


def _result(x, level, lines_nm, windows=()):
    """A result with a flat continuum and lines without absorption."""
    z = np.asarray(lines_nm, float) / (fp.LYA["wave"] / 10.0) - 1.0
    lines = np.column_stack([z, np.full(len(z), 13.0), np.full(len(z), 20.0)])
    return fp.FirstPassResult(
        rule="fallback", cont=np.full(x.size, level), model=np.full(x.size, level), lines=lines,
        errors=lines * 0.01, origin=np.zeros(len(z), int), error_scale={}, windows=list(windows),
        seconds=1.0)


def _grid():
    return np.exp(np.arange(np.log(470.0), np.log(500.0), 20.0 / C_KMS))


def test_bic_on_the_pixels_where_every_model_is_valid():
    """A masked region (NaN in the data and in the models), and one where a
    single model is not valid: out of both, the BIC finite."""
    x = _grid()
    y, dy = np.ones(x.size), np.full(x.size, 0.1)
    a, b = _result(x, 1.0, [475.0, 495.0]), _result(x, 1.1, [475.0, 476.0, 477.0])
    y[100:200] = np.nan
    a.model[100:200] = b.model[100:200] = np.nan
    b.model[300:310] = np.nan
    forest = fp.zone_of(x, Z_EM) == "forest"
    out = cc.bic(x, y, dy, Z_EM, dict(plain=a, template=b), cc.ChoiceOptions())
    n = int(forest.sum()) - 110
    assert out["plain"]["n_pix"] == out["template"]["n_pix"] == n
    # The line of the red side does not count
    assert out["plain"]["n_lines"] == 1 and out["template"]["n_lines"] == 3
    assert out["plain"]["bic"] == pytest.approx(3 * np.log(n))
    assert out["template"]["bic"] == pytest.approx(n + 9 * np.log(n))


def test_bic_clips_the_residuals():
    x = _grid()
    y, dy = np.ones(x.size), np.full(x.size, 0.1)
    y[50] = 100.0
    r = _result(x, 1.0, [])
    out = cc.bic(x, y, dy, Z_EM, dict(plain=r), cc.ChoiceOptions(clip_sigma=6.0))
    assert out["plain"]["chi2"] == pytest.approx(36.0)


def test_splice_keeps_the_red_side_of_the_plain_spline():
    x = _grid()
    red, forest = dict(kind="red"), dict(kind="forest")
    plain = _result(x, 1.0, [475.0, 495.0], [red, forest])
    tmpl = _result(x, 2.0, [476.0, 477.0, 496.0], [dict(red, t=1), dict(forest, t=1)])
    out = cc.splice(x, Z_EM, plain, tmpl, 2000.0)
    v = C_KMS * np.log(x / V_LYA)
    np.testing.assert_allclose(out.cont[v < 0], 2.0)
    np.testing.assert_allclose(out.cont[v > 2000.0], 1.0)
    assert np.all(np.diff(out.cont) <= 1e-12)
    np.testing.assert_allclose(out.model, out.cont)
    np.testing.assert_allclose(out.lam_nm, [476.0, 477.0, 495.0])
    assert out.windows == [red, dict(forest, t=1)]


def test_choose_the_lower_bic():
    x = _grid()
    y, dy = np.full(x.size, 1.0), np.full(x.size, 0.1)
    good, bad = _result(x, 1.0, [475.0]), _result(x, 1.2, [475.0])
    out = cc.choose(x, y, dy, Z_EM, dict(plain=good, template=bad), cc.ChoiceOptions())
    assert out.choice["taken"] == "plain" and out.choice["delta"] > 0
    assert out.seconds == 2.0
    np.testing.assert_array_equal(out.cont, good.cont)
    v = C_KMS * np.log(x / V_LYA)
    for red, level in (("plain", 1.2), ("template", 1.0)):
        out = cc.choose(x, y, dy, Z_EM, dict(plain=bad, template=good), cc.ChoiceOptions(red=red))
        assert out.choice["taken"] == "template"
        np.testing.assert_allclose(out.cont[v < 0], 1.0)
        np.testing.assert_allclose(out.cont[v > 2000.0], level)
        assert set(out.choice["candidates"]) == set(cc.CANDIDATES)


def test_options_checked():
    with pytest.raises(ValueError, match="unknown red"):
        cc.ChoiceOptions(red="blue")
    x = _grid()
    args = (x, x, x, np.ones(x.size), np.ones(x.size), 8900.0, Z_EM)
    for kw in (dict(envelope=True), dict(template=ct.TemplateOptions()),
               dict(forest_stiffness=0.1), dict(forest_prior=fp.ForestPrior())):
        with pytest.raises(ValueError, match="choice"):
            fp.first_pass_arrays(*args, choice=cc.ChoiceOptions(), **kw)


def test_first_pass_with_the_choice():
    """The plain candidate is close to the first pass with the envelope (the
    forest starts again after the red side); the red lines of the result are those of the plain spline whatever is
    taken; off, no record."""
    rng = np.random.default_rng(5)
    comps = [MockComponent("Ly_a", float(z), 13.5, 25.0)
             for z in rng.uniform(479.5 / 121.567 - 1, 485.0 / 121.567 - 1, 8)]
    truth = MockTruth(components=comps, lam_min_nm=479.0, lam_max_nm=494.0, dv_kms=10.0,
                      resol=8900.0, snr=30.0, z_em=Z_EM, seed=5, oversample=3)
    s = generate(truth)
    args = (s.x.value, s.xmin.value, s.xmax.value, s.y.value, s.dy.value, truth.resol, Z_EM)
    env = fp.first_pass_arrays(*args, envelope=True)
    out = fp.first_pass_arrays(*args, choice=cc.ChoiceOptions())
    assert env.choice is None and out.choice is not None
    plain, tmpl = (out.choice["candidates"][k] for k in cc.CANDIDATES)
    np.testing.assert_allclose(plain.cont, env.cont, rtol=0.01)
    # The true lines; a weak one more or less may be fitted in the noise
    strong = [r.lines[r.lines[:, 1] > 13.0] for r in (plain, env)]
    np.testing.assert_allclose(strong[0][:, :2], strong[1][:, :2], rtol=0.002)
    assert plain.template is None and tmpl.template is not None
    b = out.choice["bic"]
    assert out.choice["taken"] == ("template" if b["template"]["bic"] < b["plain"]["bic"]
                                   else "plain")
    v = C_KMS * np.log(s.x.value / V_LYA)
    np.testing.assert_array_equal(out.cont[v > 2000.0], plain.cont[v > 2000.0])


def test_bal_recheck():
    """A true trough is kept; one that is only the stiff continuum of the
    search passing over the flux is dropped."""
    z_em = 2.5
    x = 105.0 * (1 + z_em) * np.exp(np.arange(0, 118000.0, 30.0) / C_KMS)
    cont = ct.composite(x / (1 + z_em))
    v = C_KMS * np.log(154.95 * (1 + z_em) / x)
    dy = np.full(x.size, 0.01)
    good = np.ones(x.size, bool)
    opts = sa.BALOptions(recheck=True)
    trough = (v > 6000.0) & (v < 10000.0)
    for depth, kept in ((0.5, True), (0.0, False)):
        y = cont * np.where(trough, 1.0 - depth, 1.0)
        st = fp._State(x=x, xmin=x, xmax=x, y=y, dy=dy, resol=np.full(x.size, 8900.0),
                       telluric=None, v=C_KMS * np.log(x / x[0]),
                       spline=fp.GlobalSpline(x, z_em), z_em=z_em)
        ranges = [(5500.0, 10500.0)]
        regions = sa.bal_regions(x, z_em, ranges, opts.ions)
        a, b = fp._recheck_bal(st, y, dy, good, opts, ranges, regions)
        assert (a, b) == ((ranges, []) if kept else ([], ranges))
        width = sa.trough_width(x, y, z_em, good, opts, cont, ranges[0])
        assert width == pytest.approx(4000.0 if kept else 0.0, abs=100.0)


def test_polish_holds_the_coefficients_asked():
    # The refit of `fork`: the forest at its start, the red side refitted
    x = np.exp(np.linspace(np.log(380.0), np.log(480.0), 6000))
    z_em = 2.4
    st = SimpleNamespace(
        spline=fp.GlobalSpline(x, z_em), x=x, y=1.0 + 0.002 * (x - 380.0),
        dy=np.full(len(x), 0.02), scale=1.0, prior=None, stiffness=None)
    st.spline.c = np.ones(st.spline.n)
    hold = st.spline.peak < 299792.458 * np.log(fp.LYA_NM * (1 + z_em) / x[0])
    old, fp._model_flux = fp._model_flux, lambda s: s.spline()
    try:
        fp._polish(st, hold=hold)
    finally:
        fp._model_flux = old
    assert hold.any() and not hold.all()
    np.testing.assert_array_equal(st.spline.c[hold], 1.0)
    red = x > 440.0
    np.testing.assert_allclose(st.spline()[red], st.y[red], rtol=5e-3)
