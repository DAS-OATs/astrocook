"""The realistic mocks (phase 7, PR 7a.1-bis): the forest of Inoue et al.
2014, the metal systems of several species, the damped systems, the
parametric continuum, the realistic errors, the given pixels, the
tellurics of a combined spectrum and the builder."""
import numpy as np
import pytest

from astrocook.core.telluric import TELLURIC_COLUMN
from astrocook.mocks import (
    ContinuumShape, GivenPixels, MockComponent, MockTruth, NoiseModel,
    TelluricExposures, TelluricModel, civ_systems, continuum, crowded_system,
    damped_metals, generate, inoue_absorbers, make_grid,
    mean_transmission_becker13, normalized_flux, realistic_truth,
    saturated_fraction, truth_map,
)
from astrocook.mocks.generate import rebinned_noise, snr_factor
from astrocook.mocks.igm import (
    INOUE_DLA, INOUE_LAF, column_fraction, expected_absorbers, hui_rutledge_b,
)
from astrocook.mocks.physics import C_KMS, LYMAN_SERIES
from astrocook.mocks.systems import (
    DEPLETION, ION_SERIES, SOLAR, mgii_systems, tau0_weak_line,
    thermal_b,
)


def _truth(components=(), **kwargs):
    base = dict(lam_min_nm=600.0, lam_max_nm=640.0, dv_kms=5.0, resol=30000.0,
                snr=None, z_em=3.5, seed=1, oversample=2)
    base.update(kwargs)
    return MockTruth(components=list(components), **base)


# --- Defaults and the truth -------------------------------------------------

def test_new_fields_are_off_by_default():
    t = _truth()
    assert (t.continuum_shape, t.noise_model, t.pixels, t.telluric_exposures,
            t.tau_floor) == (None, None, None, None, None)
    assert snr_factor(t, np.array([500.0])) == pytest.approx(1.0)


def test_truth_round_trip_with_the_new_fields(tmp_path):
    x, xmin, xmax = make_grid(600.0, 601.0, 5.0)
    t = _truth(
        continuum_shape=ContinuumShape(125.0, -0.24, 0.03, 4000.0),
        noise_model=NoiseModel(blaze_depth=0.2, arm_gaps_nm=((600.2, 600.4),),
                               rebin_pixel=0.8, error_scale=1.2),
        pixels=GivenPixels.from_arrays(xmin, xmax, sigma=np.full(len(x), 0.1)),
        telluric_exposures=TelluricExposures(
            (TelluricModel(1.2, 3.0, 10.0), TelluricModel(1.5, 2.0, -5.0)),
            weights=(1.0, 2.0), column=True),
        tau_floor=1e-5)
    path = tmp_path / "truth.json"
    t.to_json(str(path))
    assert MockTruth.from_json(str(path)) == t


def test_tau_floor_is_exact_to_its_value():
    comps = inoue_absorbers(np.random.default_rng(2), 3.85, 4.15)
    comps.append(MockComponent(LYMAN_SERIES, 3.95, 20.5, 25.0))
    exact = normalized_flux(_truth(comps, lam_min_nm=580.0, lam_max_nm=610.0))[1]
    fast = normalized_flux(_truth(comps, lam_min_nm=580.0, lam_max_nm=610.0,
                                  tau_floor=1e-6))[1]
    assert np.max(np.abs(fast - exact)) < 1e-4


# --- The forest of Inoue et al. 2014 (F187) -----------------------------------

def test_inoue_incidence_against_kim_2002():
    # Above log N 13.64: 179 and 326 per unit z at z 3 and 4, against 187
    # and 325 of Kim et al. 2002 (the source of the prior of the evidence)
    for z, kim in ((3.0, 6.1 * 4.0**2.47), (4.0, 6.1 * 5.0**2.47)):
        inoue = float(INOUE_LAF.dndz(z)) * column_fraction(INOUE_LAF, (13.64, 23.0))
        assert inoue == pytest.approx(kim, rel=0.05)


def test_inoue_numbers_and_columns():
    rng = np.random.default_rng(3)
    comps = inoue_absorbers(rng, 3.0, 3.5)
    expected = (expected_absorbers(INOUE_LAF, 3.0, 3.5)
                + expected_absorbers(INOUE_DLA, 3.0, 3.5))
    assert abs(len(comps) - expected) < 4 * np.sqrt(expected)
    logn = np.array([c.logN for c in comps])
    p = column_fraction(INOUE_LAF, (13.0, 23.0))
    assert abs(np.mean(logn > 13.0) - p) < 4 * np.sqrt(p * (1 - p) / len(logn))
    assert all(c.series == LYMAN_SERIES and 3.0 <= c.z <= 3.5 for c in comps)


def test_hui_rutledge_b():
    b = hui_rutledge_b(np.random.default_rng(4), 200000)
    # Mean Gamma(3/4) b_sigma = 28.2 km/s (Inoue et al. 2014: 28)
    assert np.mean(b) == pytest.approx(28.18, rel=0.01)
    assert np.mean(b < 23.0) == pytest.approx(np.exp(-1.0), abs=0.005)


@pytest.mark.parametrize("z", [3.0, 3.8, 4.0, 4.5])
def test_inoue_forest_mean_transmission(z):
    # The forest recalibrated (F187): the mean transmission against Becker
    # et al. 2013, averaged over 6 seeds (scatter of one window 0.02-0.05);
    # measured 0.669, 0.461, 0.409, 0.296 against 0.669, 0.461, 0.412, 0.298
    lam = 121.567 * (1 + np.array([z - 0.1, z + 0.1]))
    fluxes = []
    for seed in range(6):
        comps = inoue_absorbers(np.random.default_rng(seed), z - 0.13, z + 0.13)
        truth = MockTruth(components=comps, lam_min_nm=lam[0], lam_max_nm=lam[1],
                          dv_kms=5.0, resol=None, snr=None, oversample=2,
                          tau_floor=1e-5)
        fluxes.append(np.mean(normalized_flux(truth)[1]))
    assert np.mean(fluxes) == pytest.approx(float(mean_transmission_becker13(z)),
                                            abs=0.03)


# --- Metal systems ---------------------------------------------------------------

@pytest.fixture(scope="module")
def civ_sample():
    return civ_systems(np.random.default_rng(1), 2.0, 32.0)


def test_civ_incidence(civ_sample):
    civ = [c for s in civ_sample for c in s if c.series == "CIV"]
    # 65.5 components per unit z above log N 12.5 (Boksenberg & Sargent 2015)
    assert sum(c.logN >= 12.5 for c in civ) / 30.0 == pytest.approx(65.5, rel=0.1)
    assert min(c.logN for c in civ) >= 12.0 and max(c.logN for c in civ) <= 15.0


def test_civ_kinematics(civ_sample):
    n, spans = [], []
    for s in civ_sample:
        z = np.array([c.z for c in s if c.series == "CIV"])
        n.append(len(z))
        spans.append((z.max() - z.min()) / (1 + z.mean()) * C_KMS)
    # Boksenberg & Sargent 2015: median 4 components (quartiles 2, 6), 16
    # per cent single; spans median 68 km/s, 90th percentile 235
    assert np.median(n) == 4
    assert 0.1 < np.mean(np.array(n) == 1) < 0.25
    assert 50.0 < np.median(spans) < 90.0
    assert 180.0 < np.percentile(spans, 90) < 300.0


def test_civ_species_share_the_velocities(civ_sample):
    for s in civ_sample[:50]:
        civ_z = {c.z for c in s if c.series == "CIV"}
        assert all(c.z in civ_z for c in s)
        for c in s:
            if c.series == "SiIV":
                civ = next(x for x in s if x.series == "CIV" and x.z == c.z)
                assert c.b / civ.b == pytest.approx(0.84, abs=0.005)
    assert float(thermal_b(10.0, "CIV")) == pytest.approx(10.0)


def test_civ_saturated_fraction_against_the_source(civ_sample):
    # Reported, not tuned: tau_0 > 3 in CIV 1550 for 0.6 per cent of the
    # components of Boksenberg & Sargent 2015 (1.1 above log N 12.5); the
    # mocks of the grid full have 44 per cent (block 7d)
    civ = [c for s in civ_sample for c in s if c.series == "CIV"]
    assert saturated_fraction(civ) < 0.02
    assert saturated_fraction(civ, logn_min=12.5) < 0.04


def test_crowded_system():
    s = crowded_system(np.random.default_rng(5), 3.0)
    civ = [c for c in s if c.series == "CIV"]
    assert 8 <= len(civ) <= 12
    z = np.array([c.z for c in civ])
    assert (z.max() - z.min()) / 4.0 * C_KMS <= 300.0
    assert saturated_fraction(civ) > 0.2


def test_tau0_of_the_weak_line():
    c = MockComponent("CIV", 2.0, 14.0, 10.0)
    assert tau0_weak_line(c) == pytest.approx(1.497e-15 * 1e14 * 0.0952 * 1550.78 / 10,
                                              rel=0.01)


def test_mgii_systems():
    systems = mgii_systems(np.random.default_rng(6), 0.5, 20.5)
    assert len(systems) / 20.0 > 2.5
    for s in systems:
        assert {c.series for c in s} == {"MgII", ION_SERIES["FeII"], ION_SERIES["MgI"]}


def test_damped_metals():
    comps, p = damped_metals(np.random.default_rng(7), 3.0, 20.5, metallicity=-1.0)
    total = {}
    for c in comps:
        total[c.series] = total.get(c.series, 0.0) + 10**c.logN
    zn_fe = p["zn_fe"]
    for ion, el in (("OI", "O"), ("FeII", "Fe"), ("SiII", "Si")):
        a, b = DEPLETION[el]
        expected = 20.5 - 1.0 + a + b * zn_fe + SOLAR[el] - 12.0
        assert np.log10(total[ION_SERIES[ion]]) == pytest.approx(expected, abs=1e-6)
    # Ledoux et al. 2006: about 10^((-1 + 4.33) / 1.55) = 140 km/s
    widths = [damped_metals(np.random.default_rng(i), 3.0, 20.5, metallicity=-1.0)[1]["dv90_kms"]
              for i in range(200)]
    assert np.median(widths) == pytest.approx(10 ** (3.33 / 1.55), rel=0.1)


# --- Continuum -----------------------------------------------------------------

def test_broken_power_law_and_perturbation():
    z_em = 3.0
    shape = ContinuumShape(125.0, -0.24)
    t = _truth(lam_min_nm=450.0, lam_max_nm=600.0, z_em=z_em, cont_slope=-1.31,
               cont_ref_nm=580.0, continuum_shape=shape)
    x = make_grid(450.0, 600.0, 5.0)[0]
    cont = continuum(t, x)
    x_break = 125.0 * (1 + z_em)
    assert np.max(np.abs(np.diff(cont))) < 1e-3
    blue, red = x < x_break - 1, x > x_break + 1
    slope = np.polyfit(np.log(x[blue]), np.log(cont[blue]), 1)[0]
    assert slope == pytest.approx(-0.24, abs=1e-6)
    assert np.polyfit(np.log(x[red]), np.log(cont[red]), 1)[0] == pytest.approx(-1.31)
    pert = _truth(lam_min_nm=450.0, lam_max_nm=600.0, z_em=z_em,
                  continuum_shape=ContinuumShape(perturbation_rms=0.03,
                                                 perturbation_scale_kms=5000.0))
    p = continuum(pert, x) - 1.0
    assert 0.01 < np.std(p) < 0.05
    np.testing.assert_array_equal(continuum(pert, x), continuum(pert, x))


# --- Errors ---------------------------------------------------------------------

def test_rebinned_noise_is_correlated_with_unit_variance():
    e = rebinned_noise(np.random.default_rng(8), 200000, 0.8, 0.37)
    assert np.std(e) == pytest.approx(1.0, abs=0.01)
    assert np.corrcoef(e[:-1], e[1:])[0, 1] > 0.1


def test_noise_model_blaze_gaps_and_error_scale():
    t = _truth(snr=50.0, noise_model=NoiseModel(
        blaze_depth=0.3, arm_gaps_nm=((610.0, 612.0),), error_scale=1.3,
        rebin_pixel=0.8))
    x = make_grid(600.0, 640.0, 5.0)[0]
    f = snr_factor(t, x)
    assert f.min() == pytest.approx(0.7, abs=0.01) and f.max() == pytest.approx(1.0, abs=0.01)
    spec = generate(t)
    xs = spec.x.value
    assert not np.any((xs >= 610.0) & (xs <= 612.0))
    assert len(truth_map(t).x_nm) == len(xs)
    pull = (spec.y.value - spec.get_column("mock_flux").value) / spec.dy.value
    # The noise is drawn with the true sigma, dy is 1.3 times it
    assert np.std(pull) == pytest.approx(1 / 1.3, rel=0.05)


def test_blue_fall():
    t = _truth(noise_model=NoiseModel(blue_fall_nm=330.0, blue_fall_width_nm=15.0))
    f = snr_factor(t, np.array([280.0, 330.0, 400.0]))
    assert f == pytest.approx([0.02, 0.5, 1.0], abs=0.01)


# --- Given pixels ----------------------------------------------------------------

def test_given_pixels_reproduce_the_grid():
    comps = [MockComponent("CIV", 2.95, 13.5, 8.0)]
    t = _truth(comps, oversample=4)
    x, xmin, xmax = make_grid(t.lam_min_nm, t.lam_max_nm, t.dv_kms)
    given = _truth(comps, oversample=4, pixels=GivenPixels.from_arrays(xmin, xmax))
    # The sub-pixels differ by a fraction of their width
    assert normalized_flux(given)[1] == pytest.approx(normalized_flux(t)[1], abs=5e-4)


def test_given_pixels_error_and_continuum():
    x, xmin, xmax = make_grid(600.0, 640.0, 5.0)
    keep = np.arange(len(x)) % 7 != 3                    # a grid with holes
    sigma = np.linspace(0.05, 0.2, keep.sum())
    cont = np.linspace(2.0, 1.0, keep.sum())
    t = _truth(snr=None, pixels=GivenPixels.from_arrays(xmin[keep], xmax[keep], sigma, cont))
    spec = generate(t)
    np.testing.assert_allclose(spec.dy.value, sigma)
    np.testing.assert_allclose(spec.get_column("cont").value, cont)
    assert np.std((spec.y.value - cont) / sigma) == pytest.approx(1.0, abs=0.1)


# --- Tellurics of a combined spectrum -------------------------------------------

def test_one_exposure_is_the_single_telluric_model():
    model = TelluricModel(1.3, 4.0, 12.0)
    single = normalized_flux(_truth(lam_min_nm=685.0, lam_max_nm=700.0, telluric=model))[1]
    exp = normalized_flux(_truth(lam_min_nm=685.0, lam_max_nm=700.0,
                                 telluric_exposures=TelluricExposures((model,))))[1]
    np.testing.assert_allclose(exp, single)


def test_combined_exposures():
    exps = tuple(TelluricModel(1.0 + 0.2 * i, 2.0 + i, -20.0 + 13.0 * i) for i in range(4))
    t = _truth(lam_min_nm=685.0, lam_max_nm=700.0, snr=40.0,
               telluric_exposures=TelluricExposures(exps, column=True, column_residual=0.03))
    spec = generate(t)
    column = spec.get_column(TELLURIC_COLUMN).value
    mean = np.mean([normalized_flux(_truth(lam_min_nm=685.0, lam_max_nm=700.0,
                                           telluric=e))[1] for e in exps], axis=0)
    np.testing.assert_allclose(spec.get_column("mock_flux").value, mean)
    assert column.min() < 0.5
    pull = (spec.y.value - spec.get_column("mock_flux").value) / spec.dy.value
    # Off the telluric lines the combination is the mean; on them the
    # clipping rejects the exposures whose lines are shifted or deeper, so
    # the combined absorption is not the mean of the exposures (the point
    # of the case, block 7e)
    clear = mean > 0.995
    assert np.std(pull[clear]) == pytest.approx(1.0, abs=0.1)
    assert np.std(pull[mean < 0.8]) > 1.5
    # The column is the transmission of the combination (F189): the flux
    # (here the tellurics alone) is the column without its residual, within
    # the noise, also on the telluric lines
    effective = column ** (1 / 1.03)
    pull = (spec.y.value - effective) / spec.dy.value
    assert np.std(pull) == pytest.approx(1.0, abs=0.1)
    assert np.std(pull[mean < 0.8]) == pytest.approx(1.0, abs=0.2)
    # Within the transmissions of the exposures
    t_e = np.array([normalized_flux(_truth(lam_min_nm=685.0, lam_max_nm=700.0,
                                           telluric=e))[1] for e in exps])
    assert np.all(effective >= t_e.min(axis=0) - 1e-12)
    assert np.all(effective <= t_e.max(axis=0) + 1e-12)
    unclipped = generate(_truth(lam_min_nm=685.0, lam_max_nm=700.0, snr=40.0,
                                telluric_exposures=TelluricExposures(exps, clip_sigma=None)))
    pull = (unclipped.y.value - mean) / unclipped.dy.value
    assert np.std(pull) == pytest.approx(1.0, abs=0.1)
    tm = truth_map(t)
    np.testing.assert_allclose(tm.depth["telluric"], 1.0 - mean, atol=1e-12)


# --- The builder -----------------------------------------------------------------

def test_realistic_truth():
    m = realistic_truth(3.5, resol=8900.0, snr=30.0, seed=3, errors=True,
                        n_exposures=3, telluric_column=True)
    kinds = {s["kind"] for s in m.systems}
    assert {"civ", "crowded"} <= kinds
    t = m.truth
    assert t.lam_min_nm == pytest.approx(98.0 * 4.5) and t.lam_max_nm == pytest.approx(170.0 * 4.5)
    lya = 121.567 * 4.5
    # Metals inside the forest
    assert any(any(c.z > 0 and 154.8 * (1 + c.z) < lya for c in s["components"])
               for s in m.systems if s["kind"] == "civ")
    spec = generate(t, truth_columns=False)
    assert TELLURIC_COLUMN in spec._data.aux_cols
    assert np.all(np.isfinite(spec.y.value)) and np.all(spec.dy.value > 0)
    assert len(truth_map(t).x_nm) == len(spec.x.value)
    again = realistic_truth(3.5, resol=8900.0, snr=30.0, seed=3, errors=True,
                            n_exposures=3, telluric_column=True)
    assert again.truth == t
