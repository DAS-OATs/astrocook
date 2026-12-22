"""The tellurics as parts of the model (phase 7, PR 7e.3,
``astrocook.fitting.tellurics`` and the option ``tellurics`` of the first
pass): the template read by the core, the template model against the
tellurics of the mocks (one exposure, several, the clipping), the nuisance
components, and the first pass with the layers 2 and 3."""
import numpy as np
import pytest

from astrocook.core.telluric import is_o2, telluric_template
from astrocook.fitting import first_pass as fp
from astrocook.fitting import tellurics as tl
from astrocook.mocks import MockComponent, MockTruth, TelluricModel, generate
from astrocook.mocks.generate import exposure_transmissions, pixel_grid
from astrocook.mocks.physics import C_KMS
from astrocook.mocks.telluric import telluric_optical_depth, template
from astrocook.mocks.truth import TelluricExposures


def test_template_read_by_the_core_is_that_of_the_mocks():
    lam, tau, meta = telluric_template()
    lam_m, tau_m, _ = template()
    assert lam is lam_m and tau is tau_m
    assert lam[0] == pytest.approx(550.0) and meta["pwv_mm"] == 2.5
    assert is_o2(np.array([762.0, 700.0])).tolist() == [True, False]


def _truth(telluric=None, exposures=None, snr=None, lam=(755.0, 775.0), comps=()):
    return MockTruth(components=list(comps), lam_min_nm=lam[0], lam_max_nm=lam[1], dv_kms=2.5,
                     resol=45000.0, snr=snr, z_em=4.0, seed=1, oversample=3,
                     telluric=telluric, telluric_exposures=exposures)


def test_template_model_reproduces_one_exposure():
    """The template model at the depths of the mock (the airmass for O2,
    the airmass and the PWV for H2O, relative to the template) and its
    shift gives the telluric transmission of a mock of one exposure, the
    LSF of the spectrum applied to it."""
    model = TelluricModel(airmass=1.5, pwv_mm=4.0, shift_kms=3.0)
    truth = _truth(telluric=model)
    spec = generate(truth)
    x = spec.x.value
    tm = tl.TelluricTemplate(x, spec.xmin.value, spec.xmax.value, np.full(len(x), 45000.0),
                             tl.TelluricOptions(shifts_kms=(3.0,)))
    theta = np.array([1.5 / 1.1, 1.5 * 4.0 / (1.1 * 2.5), 0.0])
    t, _ = tm.transmission(theta)
    true_t = spec.y.value / spec.get_column("cont").value
    inner = slice(20, -20)
    assert np.max(np.abs(tm.full(t)[inner] - true_t[inner])) < 0.02
    assert np.median(np.abs(tm.full(t)[inner] - true_t[inner])) < 2e-3


def test_template_fit_recovers_the_depths_of_one_exposure():
    model = TelluricModel(airmass=1.3, pwv_mm=2.0, shift_kms=-4.0)
    truth = _truth(telluric=model, snr=100.0)
    spec = generate(truth)
    x = spec.x.value
    cont = spec.get_column("cont").value
    fit, _ = tl.fit_tellurics(x, spec.xmin.value, spec.xmax.value, spec.y.value, spec.dy.value,
                              45000.0, cont, np.ones(len(x), bool), tl.TelluricOptions())
    assert fit.depths[0, 0] == pytest.approx(1.3 / 1.1, rel=0.03)
    assert fit.shift_kms == pytest.approx(-4.0, abs=0.3)
    assert fit.chi2 / fit.n_pix < 1.5


def test_exposures_without_clipping_are_their_weighted_mean():
    """Several exposures, no clipping, no noise: the combined transmission
    of the model at the true depths is the weighted mean of those of the
    exposures of the mock."""
    exps = (TelluricModel(1.2, 2.0, -10.0), TelluricModel(1.6, 5.0, 12.0))
    truth = _truth(exposures=TelluricExposures(exps, weights=(1.0, 3.0), clip_sigma=None))
    x, xmin, xmax = pixel_grid(truth)
    t_e = np.array(exposure_transmissions(truth))
    want = 0.25 * t_e[0] + 0.75 * t_e[1]
    opts = tl.TelluricOptions(shifts_kms=(-10.0, 12.0), weights=(1.0, 3.0))
    tm = tl.TelluricTemplate(x, xmin, xmax, 45000.0, opts)
    d = [[e.airmass / 1.1 for e in exps], [e.airmass * e.pwv_mm / 2.75 for e in exps]]
    theta = np.concatenate([np.ravel(d), [0.0]])
    t, j = tm.transmission(theta, jac=True)
    assert np.max(np.abs(tm.full(t)[20:-20] - want[20:-20])) < 0.02
    # the derivatives by the depths against finite differences
    k = 1
    th2 = theta.copy()
    th2[k] += 1e-5
    t2, _ = tm.transmission(th2)
    assert np.allclose((t2 - t) / 1e-5, j[:, k], atol=1e-3)


def test_clipping_weights_reject_the_exposure_far_from_the_median():
    exps = (TelluricModel(1.1, 2.5, 0.0),) * 3
    truth = _truth(exposures=TelluricExposures(exps))
    x, xmin, xmax = pixel_grid(truth)
    tm = tl.TelluricTemplate(x, xmin, xmax, 45000.0,
                             tl.TelluricOptions(shifts_kms=(0.0, 0.0, 0.0), clip_sigma=3.0))
    t_e = np.ones((3, len(tm.rows)))
    t_e[2] = 0.5
    q = tm.exposure_weights(t_e, np.ones(len(x)), np.full(len(x), 0.01))
    assert np.all(q[2] < 1e-3) and np.allclose(q[0], 1 / 3, rtol=3e-3)  # Phi(3)
    # without the clipping, the weights of the combination
    tm.clip_sigma = None
    q = tm.exposure_weights(t_e, np.ones(len(x)), np.full(len(x), 0.01))
    assert np.allclose(q, 1 / 3)


def test_nuisance_derivatives():
    v = np.linspace(-30, 30, 121)
    comps = np.array([[2.0, 0.4, 5.0], [-8.0, -0.2, 3.0]])
    d = tl.nuisance_derivatives(v, comps)
    for k in range(6):
        c2 = comps.ravel().copy()
        c2[k] += 1e-6
        num = (tl.nuisance_tau(v, c2) - tl.nuisance_tau(v, comps)) / 1e-6
        assert np.allclose(num, d[:, k], atol=1e-4)


def test_template_lines_in_the_a_band():
    """The places of the nuisance components: the lines of the A band,
    their range covering the shifts of the exposures plus the FWHM, their
    width not below the instrumental one."""
    x = np.exp(np.linspace(np.log(758.0), np.log(772.0), 6000))
    t = np.exp(-telluric_optical_depth(x, TelluricModel()))
    lines = tl.template_lines(x, t, 45000.0, (-10.0, 20.0))
    assert len(lines) > 20
    fwhm = C_KMS / 45000.0
    lo_kms = C_KMS * np.log(lines.lo_nm / lines.lam_nm)
    hi_kms = C_KMS * np.log(lines.hi_nm / lines.lam_nm)
    assert np.allclose(lo_kms, -10.0 - fwhm, atol=0.05)
    assert np.allclose(hi_kms, 20.0 + fwhm, atol=0.05)
    assert np.all(lines.sigma_min == pytest.approx(fwhm / 2.3548))
    assert np.all(lines.sigma_max > lines.sigma_min)
    assert 0 in lines.near(float(lines.lam_nm[0]))


def _combined(snr=60.0):
    exps = (TelluricModel(1.2, 2.0, -12.0), TelluricModel(1.5, 4.0, 3.0),
            TelluricModel(1.0, 3.0, 15.0))
    comps = [MockComponent("CIV", 3.92, 13.5, 10.0)]
    truth = _truth(exposures=TelluricExposures(exps), snr=snr, lam=(745.0, 785.0), comps=comps)
    return truth, generate(truth)


# Slow: 479 s on 4 workers without coverage (22 December 2026)
@pytest.mark.slow
def test_first_pass_tellurics_off_is_the_default():
    truth, spec = _combined()
    x = spec.x.value
    args = (x, spec.xmin.value, spec.xmax.value, spec.y.value, spec.dy.value, 45000.0, 4.0)
    r = fp.first_pass_arrays(*args)
    assert r.tellurics is None and r.telluric is None and r.on_telluric is None


# Slow: 159 s on 4 workers without coverage (22 December 2026)
@pytest.mark.slow
def test_first_pass_with_the_template_and_the_nuisance_components():
    """A combined spectrum of three exposures with a CIV doublet on the A
    band: with the template model (the shifts known, the clipping emulated)
    the telluric residuals are small and fewer lines are fitted than
    without it; with the nuisance components too, the residuals are not
    larger; the CIV lines are found and flagged on the tellurics where they
    are."""
    truth, spec = _combined()
    x = spec.x.value
    args = (x, spec.xmin.value, spec.xmax.value, spec.y.value, spec.dy.value, 45000.0, 4.0)
    shifts = tuple(e.shift_kms for e in truth.telluric_exposures.exposures)
    r0 = fp.first_pass_arrays(*args)
    r2 = fp.first_pass_arrays(*args, tellurics=tl.TelluricOptions(shifts_kms=shifts,
                                                                    clip_sigma=3.0))
    r3 = fp.first_pass_arrays(*args, tellurics=tl.TelluricOptions(
        shifts_kms=shifts, clip_sigma=3.0, nuisance=True))
    assert r2.tellurics["layer"] == 2 and r2.tellurics["fit"]["n_pix"] > 1000
    assert r3.tellurics["n_places"] > 20
    assert len(r3.tellurics["nuisance"]) == r3.tellurics["n_nuisance"]
    assert len(r2.lines) < len(r0.lines) and len(r3.lines) <= len(r2.lines)

    def chi2(r):
        return float(np.mean(((spec.y.value - r.model) / spec.dy.value) ** 2))
    assert chi2(r3) <= chi2(r2) + 0.01
    assert chi2(r2) < 2.0
    from astrocook.core.atomic_data import ATOM_DATA
    for t in ("CIV_1548", "CIV_1550"):
        lam = ATOM_DATA[t]["wave"] / 10.0 * 4.92
        assert np.min(np.abs(C_KMS * np.log(r3.lam_nm / lam))) < 10.0
    assert r3.on_telluric.shape == (len(r3.lines),)
