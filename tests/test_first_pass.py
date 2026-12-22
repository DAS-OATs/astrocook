"""The prototype of step 1 (phase 7, PR 7e.2, ``astrocook.fitting.first_pass``):
the zones, the windows, the knots, the density of the lines, the scale of
the errors, and the first pass on a small mock with known lines."""
import math

import numpy as np
import pytest

from astrocook.fitting import evidence as ev
from astrocook.fitting import first_pass as fp
from astrocook.mocks import MockComponent, MockTruth, generate
from astrocook.mocks.physics import C_KMS


def test_zones():
    z_em = 3.0
    x = np.array([LYB - 1, LYB + 1, LYA - 1, LYA + 1]) * (1 + z_em)
    assert list(fp.zone_of(x, z_em)) == ["lyb", "forest", "forest", "red"]


LYA, LYB = fp.LYA_NM, fp.LYB_NM


def test_tiling_partitions_the_spectrum():
    """The cores tile the spectrum from the Ly-a emission, without holes or
    overlaps; each window is its core with half the overlap on each side."""
    z_em = 3.0
    x = np.exp(np.linspace(np.log(440.0), np.log(700.0), 20000))
    v = C_KMS * np.log(x / x[0])
    red, blue = fp._tiling(v, z_em, x[0])
    v_lya = C_KMS * math.log(LYA * (1 + z_em) / x[0])
    cores = sorted([c for _, _, c in red + blue])
    assert cores[0][0] == -np.inf and cores[-1][1] == np.inf
    for (_, hi), (lo, _) in zip(cores[:-1], cores[1:], strict=True):
        assert hi == pytest.approx(lo)
    assert any(c[0] == pytest.approx(v_lya) for _, _, c in red)
    for lo, hi, (clo, chi) in red + blue:
        assert clo - lo == pytest.approx(fp.OVERLAP_KMS / 2) or clo == -np.inf
        assert hi - chi == pytest.approx(fp.OVERLAP_KMS / 2) or chi == np.inf


def test_knots_by_zone():
    """Knots every 4000 km/s in the forest, 2000 on the red side, 1000
    near an emission line."""
    z_em = 3.0
    x = np.exp(np.linspace(np.log(430.0), np.log(760.0), 30000))
    sp = fp.GlobalSpline(x, z_em)
    lam = x[0] * np.exp(sp.inner[:-1] / C_KMS)
    step = np.diff(sp.inner)
    zone = fp.zone_of(lam, z_em)
    near = np.array([any(abs(C_KMS * math.log(lm / (e * (1 + z_em)))) < fp.EMISSION_HALF_KMS
                         for e in fp.EMISSION_NM) for lm in lam])
    inner = np.arange(len(step)) < len(step) - 1  # the last interval fits the end
    assert np.allclose(step[(zone == "forest") & ~near & inner], 4000.0)
    assert np.allclose(step[(zone == "red") & ~near & inner], 2000.0)
    assert np.allclose(step[near & inner], 1000.0)
    # The basis is a partition of unity
    assert np.allclose(np.asarray(sp.basis.sum(axis=1)).ravel(), 1.0)


def test_density_order_of_magnitude():
    """Section 5.3: the H I at z 4.07 at log N 12.5 about 0.02 lines per
    km/s per dex. The red side at 720 nm: 85 times fewer in the estimate of
    5.3, made before the incidence of the CIV was corrected (F182, 10 -> 40)
    and with one line per doublet; with both lines and the corrected CIV
    about 10 times fewer, with the other metals at the placeholder rate
    about 4 times fewer (section 9)."""
    z_em = 4.5
    dens = fp.LineDensity(z_em, unidentified_rate=1e-6, proximity_kms=0.0)
    b = 25.0
    g = math.exp(ev.B_FOREST.terms(b)[0])
    lam_forest = 1215.67 * 5.07 / 10.0
    forest = dens(lam_forest, 12.5, b) / g
    # The H I alone, from the population
    pop = ev.POPULATIONS["HI"]
    hi = math.exp(pop.log_rate(4.07) + pop.logn_terms(12.5)[0]) * 5.07 / C_KMS
    assert forest == pytest.approx(hi, rel=0.05)
    assert 0.01 < hi < 0.04
    g_metal = math.exp(ev.B_METAL.terms(10.0)[0])
    red = dens(720.0, 12.5, 10.0) / g_metal
    core = fp.LineDensity(z_em, unidentified_rate=1e-6, other_metals=False)
    red_core = core(720.0, 12.5, 10.0) / g_metal
    assert 2 < forest / red < 10
    assert 8 < forest / red_core < 30
    # Just redward of the Ly-a emission the H I is gone (the edge at z_em)
    lam_red = 1215.67 * 5.5 / 10.0 * math.exp(2000.0 / C_KMS)
    assert dens(lam_red, 12.5, b) < 0.1 * dens(lam_forest, 12.5, b)


def test_density_proximity():
    """The H I density lowered towards z_em (the placeholder ramp)."""
    z_em = 3.0
    far = fp.LineDensity(z_em, proximity_kms=0.0)
    near = fp.LineDensity(z_em, proximity_kms=3000.0, proximity_floor=0.3)
    lam = LYA * (1 + z_em) * math.exp(-1500.0 / C_KMS)
    assert near(lam, 13.0, 25.0) < 0.8 * far(lam, 13.0, 25.0)
    lam = LYA * (1 + z_em) * math.exp(-10000.0 / C_KMS)
    assert near(lam, 13.0, 25.0) == pytest.approx(far(lam, 13.0, 25.0))


def test_error_scale_s0():
    """s_0 finds the scale of white noise, and its lags agree."""
    rng = np.random.default_rng(1)
    n = 20000
    x = np.exp(np.linspace(np.log(600.0), np.log(700.0), n))
    dy = np.full(n, 0.01)
    y = 1.0 + 1.3 * dy * rng.standard_normal(n)
    out = fp.error_scale_s0(x, y, dy, np.ones(n), np.ones(n, bool))
    assert out["s0"] == pytest.approx(1.3, rel=0.03)
    assert out["by_lag"][2] == pytest.approx(1.3, rel=0.03)


def _mock(snr=50.0, seed=3):
    comps = [MockComponent("CIV", 3.42, 13.6, 12.0), MockComponent("CIV", 3.62, 13.2, 8.0),
             MockComponent("SiIV", 3.92, 13.4, 9.0)]
    truth = MockTruth(components=comps, lam_min_nm=680.0, lam_max_nm=720.0, dv_kms=3.0,
                      resol=45000.0, snr=snr, z_em=4.0, seed=seed, oversample=3)
    return truth, generate(truth)


@pytest.mark.parametrize("rule", fp.RULES)
def test_first_pass_red_side(rule):
    """On a red window with three metal systems: every line found, the
    continuum within 0.5 per cent, the errors not rescaled; under the
    fallback (BIC) at most one line more, under the density of 5.3 more
    (the weak metal lines that the literature expects and the mock does not
    have: section 9)."""
    truth, spec = _mock()
    x = spec.x.value
    r = fp.first_pass_arrays(x, spec.xmin.value, spec.xmax.value, spec.y.value, spec.dy.value,
                             truth.resol, truth.z_em, rule=rule)
    lam_true = np.array([c_lam for c in truth.components for c_lam in _lams(c)])
    lam_fit = r.lam_nm
    found = [np.min(np.abs(C_KMS * np.log(lam_fit / lt))) < 20.0 for lt in lam_true]
    assert all(found)
    if rule == "fallback":
        assert len(lam_fit) <= len(lam_true) + 1
    else:
        assert len(lam_fit) <= 4 * len(lam_true)
    cont = spec.get_column("cont").value
    inner = (x > x[0] * 1.002) & (x < x[-1] / 1.002)
    assert np.max(np.abs(r.cont[inner] / cont[inner] - 1)) < 0.005
    assert r.error_scale["used"] == 1.0
    assert r.error_scale["s1"] == pytest.approx(1.0, abs=0.08)
    assert all(not w["cap_reached"] for w in r.windows)
    assert r.errors.shape == r.lines.shape


def test_first_pass_error_scale():
    """The error column 1.5 times too large: s_1 finds it, the stop uses
    it, and the lines are the same as with the right errors."""
    truth, spec = _mock()
    x = spec.x.value
    r = fp.first_pass_arrays(x, spec.xmin.value, spec.xmax.value, spec.y.value,
                             1.5 * spec.dy.value, truth.resol, truth.z_em, rule="fallback")
    assert r.error_scale["s1"] == pytest.approx(1 / 1.5, rel=0.08)
    assert r.error_scale["used"] == r.error_scale["s1"]
    assert r.error_scale["red_rerun"]
    assert len(r.lines) >= 6


def test_literature_density_is_lower_on_the_red_side():
    """The variant of the literature (no placeholder metals, f(N) not
    continued below the measured columns) expects fewer weak lines on the
    red side, and the same H I in the forest above the measured columns."""
    full, lit = fp.LineDensity(4.0), fp.literature_density(4.0)
    assert lit(700.0, 11.5, 5.0) < 0.2 * full(700.0, 11.5, 5.0)
    lam_forest = 1215.67 * 4.6 / 10.0
    assert lit(lam_forest, 13.0, 25.0) == pytest.approx(full(lam_forest, 13.0, 25.0), rel=0.2)


def test_first_pass_rule_checked():
    truth, spec = _mock()
    with pytest.raises(ValueError, match="unknown rule"):
        fp.first_pass_arrays(spec.x.value, spec.xmin.value, spec.xmax.value, spec.y.value,
                             spec.dy.value, truth.resol, truth.z_em, rule="aic")


def test_first_pass_spectrum():
    """The entry point on a Spectrum reads the column resol and z_em."""
    truth, spec = _mock()
    spec = spec.with_properties(z_em=truth.z_em)
    r = fp.first_pass(spec, rule="fallback", resol=truth.resol)
    assert len(r.lines) >= 6
    assert r.cont.shape == spec.x.value.shape


def _lams(comp):
    from astrocook.core.atomic_data import ATOM_DATA
    from astrocook.mocks.physics import transitions
    return [ATOM_DATA[t]["wave"] / 10.0 * (1 + comp.z) for t in transitions(comp.series)]


# --- The prior on the forest (PR 7e.2-bis) ---------------------------------

def test_mean_transmission_literature():
    """F(z) of Becker et al. 2013 (eq. 5) and FG08: 0.40 and 0.35 at z 4.07
    (F187: the mocks of the grid ``robustness`` 0.398 there)."""
    assert float(fp.mean_transmission_becker13(4.07)) == pytest.approx(0.395, abs=0.005)
    assert float(fp.mean_transmission_fg08(4.07)) == pytest.approx(0.353, abs=0.005)
    assert float(fp.mean_transmission_becker13(2.5)) == pytest.approx(0.80, abs=0.02)


def test_prior_state_pixels_and_sigma():
    """The pixels of the prior are the forest less the proximity zone and
    the blue edge; sigma from the length of the forest; the residual is 0
    when the mean of y / C is the target."""
    z_em = 3.5
    x = np.exp(np.linspace(np.log(440.0), np.log(620.0), 40000))
    good = np.ones(x.size, bool)
    st = fp._PriorState.build(fp.ForestPrior(), x, z_em, good)
    assert st is not None
    xm = x[st.mask]
    assert xm[0] > LYB * (1 + z_em) and xm[-1] < LYA * (1 + z_em)
    assert C_KMS * math.log(LYA * (1 + z_em) / xm[-1]) == pytest.approx(fp.PRIOR_EDGE_KMS,
                                                                        abs=10.0)
    n = C_KMS * math.log(xm[-1] / xm[0]) / fp.PRIOR_STRETCH_KMS
    assert st.sigma == pytest.approx(math.hypot(fp.PRIOR_SIGMA_LIT,
                                                fp.PRIOR_SIGMA_STRETCH / math.sqrt(n)), rel=1e-3)
    # One stretch: the scatter of one window; the whole forest: tighter
    assert st.sigma_of(10) == pytest.approx(math.hypot(fp.PRIOR_SIGMA_LIT,
                                                       fp.PRIOR_SIGMA_STRETCH))
    assert st.sigma < st.sigma_of(10)
    z = x / (fp.LYA["wave"] / 10.0) - 1.0
    y = np.asarray(fp.mean_transmission_becker13(z))
    assert st.residual(y, np.ones(x.size)) == pytest.approx(
        (np.mean(y[st.mask]) - st.target) / st.sigma)
    # The ratio of the sums: a continuum twice as high halves the mean
    assert st.residual(y, 2 * np.ones(x.size)) == pytest.approx(
        (np.mean(y[st.mask]) / 2 - st.target) / st.sigma)
    assert st.residual(st.target * np.ones(x.size), np.ones(x.size)) == pytest.approx(0.0)
    # A continuum 5 per cent low gives a positive residual
    assert st.residual(y, 0.95 * np.ones(x.size)) > 0
    strong = fp._PriorState.build(fp.ForestPrior(sigma=0.01, scale=0.5), x, z_em, good)
    assert strong is not None and strong.sigma == pytest.approx(0.005)


def _forest_mock(seed=4):
    """A short forest at z_em 3, dense lines of known mean transmission."""
    rng = np.random.default_rng(seed)
    z_em = 3.0
    lo, hi = 470.0, 482.0
    zs = rng.uniform(lo / 121.567 - 1, hi / 121.567 - 1, 70)
    comps = [MockComponent("Ly_a", float(z), float(rng.uniform(12.8, 14.2)),
                           float(rng.uniform(20.0, 35.0))) for z in zs]
    truth = MockTruth(components=comps, lam_min_nm=lo, lam_max_nm=hi, dv_kms=8.0,
                      resol=8900.0, snr=30.0, z_em=z_em, seed=seed, oversample=3)
    return truth, generate(truth)


# Slow: 220 s on 4 workers without coverage (22 December 2026)
@pytest.mark.slow
def test_first_pass_forest_prior_moves_the_continuum():
    """The prior pulls the mean of y / C towards its target: a target far
    from the data with a narrow sigma raises the continuum, everywhere it
    acts (the windows, the polish); off, nothing changes."""
    truth, spec = _forest_mock()
    args = (spec.x.value, spec.xmin.value, spec.xmax.value, spec.y.value, spec.dy.value,
            truth.resol, truth.z_em)
    off = fp.first_pass_arrays(*args)
    assert off.forest_prior is None
    prior = fp.ForestPrior(transmission=lambda z: np.full(np.shape(z), 0.5), sigma=0.005)
    on = fp.first_pass_arrays(*args, forest_prior=prior)
    info = on.forest_prior
    assert info is not None and info["target"] == pytest.approx(0.5)
    mean_off = float(np.mean(spec.y.value / off.cont))
    assert abs(info["mean"] - 0.5) < abs(mean_off - 0.5)
    assert np.median(on.cont / off.cont) > 1.0


def test_stiffness_terms_derivatives():
    """The residuals of the stiffness (c[j-1] - 2 c[j] + c[j+1]) / (s c[j]):
    zero on a straight line of coefficients, the analytic derivatives equal
    the finite differences."""
    truth, spec = _forest_mock()
    sp = fp.GlobalSpline(spec.x.value, truth.z_em)
    assert len(sp.stiff_rows) > 0
    sp.c = 1.0 + 0.1 * np.arange(sp.n)
    r, _ = sp.stiffness_terms(sp.c, 0.05)
    assert np.allclose(r, 0.0, atol=1e-9)
    rng = np.random.default_rng(1)
    c = 1.0 + 0.2 * rng.random(sp.n)
    r, jac = sp.stiffness_terms(c, 0.05)
    num = np.zeros(jac.shape)
    for k in range(sp.n):
        dc = np.zeros(sp.n)
        dc[k] = 1e-6
        num[:, k] = (sp.stiffness_terms(c + dc, 0.05)[0] - r) / 1e-6
    assert np.allclose(jac.toarray(), num, rtol=1e-4, atol=1e-4)


# Slow: 166 s on 4 workers without coverage (22 December 2026)
@pytest.mark.slow
def test_first_pass_forest_stiffness():
    """Off: no change; on with a tight s: the continuum of the forest is
    smoother (smaller second differences of the coefficients) and the
    result records s."""
    truth, spec = _forest_mock()
    args = (spec.x.value, spec.xmin.value, spec.xmax.value, spec.y.value, spec.dy.value,
            truth.resol, truth.z_em)
    off = fp.first_pass_arrays(*args)
    again = fp.first_pass_arrays(*args, forest_stiffness=None)
    assert off.forest_stiffness is None
    assert np.array_equal(off.cont, again.cont)
    on = fp.first_pass_arrays(*args, forest_stiffness=0.002)
    assert on.forest_stiffness == 0.002
    assert np.all(np.isfinite(on.cont))
    d2 = lambda c: float(np.sum(np.diff(c, 2) ** 2))  # noqa: E731
    assert d2(on.cont) <= d2(off.cont) * 1.0001
    with pytest.raises(ValueError):
        fp.first_pass_arrays(*args, forest_stiffness=0.0)
