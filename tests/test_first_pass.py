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
