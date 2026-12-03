"""The tabulated LSF (phase 7, PR 7d.8): the table, its convolution in the
fitter in place of the Gaussian, the mocks with a copy of their own, the
archive, the recipe ``import_lsf``, the profiles of the System Inspector
and the Details panel."""
import json
import warnings

import numpy as np
import pytest
from scipy.integrate import trapezoid
from scipy.special import ndtr

from astrocook.core.lsf_table import META_KEY, LSFTable
from astrocook.core.structures import ComponentData, SystemListData
from astrocook.core.system_list import SystemList
from astrocook.fitting.lsf import C_KMS, FWHM_TO_SIGMA, TABLE, PixelLSF
from astrocook.fitting.voigt_fitter import VoigtFitter, voigt_optical_depth
from astrocook.mocks import (
    MockComponent, MockTruth, convolve_table, convolve_velocity, espresso_like_lsf, generate,
)
from astrocook.mocks.lsf import MockLSF

LAM = (612.0, 618.0)
Z = 2.97


def _pixels(width_kms, n=300, lam0=6150.0):
    edges = lam0 * np.exp(np.arange(n + 1) * width_kms / C_KMS)
    return edges[:-1], edges[1:]


def _systs(*comps):
    return SystemList(SystemListData(components=[
        ComponentData(id=i + 1, z=c.z, dz=None, logN=c.logN, dlogN=None, b=c.b, db=None,
                      series=c.series) for i, c in enumerate(comps)]))


def _espresso_mock(comps, snr=None, seed=1, oversample=10):
    truth = MockTruth(components=list(comps), lam_min_nm=LAM[0], lam_max_nm=LAM[1],
                      dv_kms=0.5, resol=140000.0, snr=snr, z_em=3.1, seed=seed,
                      oversample=oversample, lsf=espresso_like_lsf(*LAM))
    return generate(truth)


COMPS = (MockComponent("CIV", Z, 13.5, 3.0), MockComponent("CIV", Z + 2e-4, 13.0, 6.0))


# --- The table ----------------------------------------------------------------------

def test_the_kernels_have_unit_area_and_their_cumulative_is_exact():
    u = np.linspace(-5.0, 5.0, 11)
    table = LSFTable(np.array([600.0]), u, np.array([np.maximum(0.0, 5.0 - np.abs(u))]))
    assert trapezoid(table.kernels[0], u) == pytest.approx(1.0)
    assert table.cdf(0, np.array([-6.0, -5.0, 0.0, 5.0, 7.0])) == pytest.approx(
        [0.0, 0.0, 0.5, 1.0, 1.0])
    # A triangle of half-width 5: C(-5 + d) = d^2 / 50, also between samples
    assert table.cdf(0, np.array([-4.5, -2.3])) == pytest.approx([0.25 / 50, 2.7**2 / 50])
    assert table.fwhm_at(600.0) == pytest.approx(5.0)


def test_a_table_of_gaussians_has_their_cumulative_and_fwhm():
    table = LSFTable.gaussian([600.0], 45000.0)
    sigma = C_KMS / 45000.0 * FWHM_TO_SIGMA
    u = np.linspace(-12.0, 12.0, 41)
    np.testing.assert_allclose(table.cdf(0, u), ndtr(u / sigma), atol=1e-4)
    assert table.resolving_power_at(600.0) == pytest.approx(45000.0, rel=1e-3)


def test_the_kernel_is_interpolated_in_wavelength():
    table = LSFTable.gaussian([600.0, 620.0], [40000.0, 50000.0])
    mid = table.kernel_at(610.0)
    np.testing.assert_allclose(mid, 0.5 * (table.kernels[0] + table.kernels[1]))
    # Outside the references, the nearest one
    np.testing.assert_array_equal(table.kernel_at(590.0), table.kernels[0])
    np.testing.assert_array_equal(table.kernel_at(650.0), table.kernels[1])
    m, a = table.bracket(np.array([590.0, 600.0, 605.0, 620.0, 650.0]))
    assert list(m) == [0, 0, 0, 1, 1] and list(a) == [0.0, 0.0, 0.25, 0.0, 0.0]
    r = table.equivalent_resolution(np.array([590.0, 610.0, 650.0]))
    assert r == pytest.approx([40000.0, 45000.0, 50000.0], rel=2e-3)


@pytest.mark.parametrize("bad, match", [
    (dict(velocity=np.array([0.0, 1.0])), "at least 3"),
    (dict(kernels=-np.ones((1, 5))), "negative"),
    (dict(kernels=np.zeros((1, 5))), "no area"),
    (dict(wave_nm=np.array([600.0, 590.0]), kernels=np.ones((2, 5))), "increasing"),
    (dict(kernels=np.ones((2, 5))), "kernels must be"),
])
def test_a_table_that_is_not_valid_is_refused(bad, match):
    args = dict(wave_nm=np.array([600.0]), velocity=np.linspace(-2, 2, 5),
                kernels=np.ones((1, 5)))
    args.update(bad)
    with pytest.raises(ValueError, match=match):
        LSFTable(**args)


def test_the_file_of_the_table_is_read_back():
    table = espresso_like_lsf(*LAM).as_lsf_table()
    back = LSFTable.from_dict(json.loads(json.dumps(table.to_dict())))
    assert back == table and back.source == table.source
    with pytest.raises(ValueError, match="not an LSF table"):
        LSFTable.from_dict({**table.to_dict(), "schema": "other"})
    with pytest.raises(ValueError, match="version 2"):
        LSFTable.from_dict({**table.to_dict(), "schema_version": 2})


# --- The convolution ----------------------------------------------------------------

def _line_flux(lsf):
    tau = voigt_optical_depth(lsf.x_fine, np.array([1548.2]), np.array([0.19]),
                              np.array([2.6e8]), np.array([Z]), np.array([10**13.5]),
                              np.array([5.0]))
    return np.exp(-tau)


@pytest.mark.parametrize("n_pix", [300, 2700])  # with and without blocks (CHUNK)
def test_a_table_of_gaussians_is_the_gaussian_path(n_pix):
    table = LSFTable.gaussian([600.0, 630.0], 45000.0, step_kms=0.03)
    xmin, xmax = _pixels(2.5, n=n_pix)
    lsf = PixelLSF(xmin, xmax, r_min=45000.0, r_max=45000.0, b_min=5.0, table=table)
    flux = _line_flux(lsf)
    gaussian, tabulated = lsf.apply(flux, 45000.0), lsf.apply(flux, TABLE)
    np.testing.assert_allclose(tabulated, gaussian, atol=1e-6)
    # The matrix of the Jacobian and the path without cache are the same
    np.testing.assert_allclose(lsf.matrix(TABLE) @ flux, tabulated, atol=1e-14)
    once = PixelLSF(xmin, xmax, r_min=45000.0, r_max=45000.0, b_min=5.0, table=table,
                    cache=False)
    np.testing.assert_allclose(once.apply(flux, TABLE), tabulated, atol=1e-14)


def test_the_table_sets_the_reach_and_the_step_of_the_grid():
    xmin, xmax = _pixels(0.5)
    table = espresso_like_lsf(*LAM).as_lsf_table()
    lsf = PixelLSF(xmin, xmax, b_min=10.0, table=table)
    assert lsf.dv <= table.min_fwhm() * FWHM_TO_SIGMA / 2.0
    assert lsf.margin >= max(abs(u) for u in table.reach)
    plain = PixelLSF(xmin, xmax, b_min=10.0)
    with pytest.raises(ValueError, match="no"):
        plain.apply(np.ones(len(plain.x_fine)), TABLE)


# --- The mocks ------------------------------------------------------------------------

def test_the_mocks_convolve_a_table_of_gaussians_as_a_gaussian():
    dv = 0.25
    v = dv * np.arange(2000)
    flux = 1.0 - 0.8 * np.exp(-0.5 * ((v - 250.0) / 3.0) ** 2)
    lam = 615.0 * np.exp(v / C_KMS)
    table = LSFTable.gaussian([600.0], 45000.0, step_kms=0.02)
    lsf = MockLSF((600.0,), tuple(table.velocity), (tuple(table.kernels[0]),))
    np.testing.assert_allclose(convolve_table(flux, lam, dv, lsf),
                               convolve_velocity(flux, dv, 45000.0), atol=2e-4)


def test_a_mock_with_a_table_carries_it_and_its_truth_reads_back():
    spec = _espresso_mock(COMPS[:1])
    table = spec.lsf_table
    assert table is not None and table.n_ref == 5
    assert table.resolving_power_at(615.0) == pytest.approx(140000.0, rel=0.01)
    truth = MockTruth(components=[COMPS[0]], lam_min_nm=LAM[0], lam_max_nm=LAM[1],
                      dv_kms=0.5, lsf=espresso_like_lsf(*LAM))
    assert MockTruth.from_dict(json.loads(json.dumps(truth.to_dict()))) == truth
    # Without a table, nothing is attached
    assert generate(MockTruth(components=[COMPS[0]], lam_min_nm=LAM[0], lam_max_nm=LAM[1],
                              dv_kms=2.5)).lsf_table is None


# --- The fitter -----------------------------------------------------------------------

def test_the_model_with_the_table_is_the_mock():
    spec = _espresso_mock(COMPS)
    systs = _systs(*COMPS)
    tabulated = VoigtFitter(spec, systs).compute_model_flux()[1]
    np.testing.assert_allclose(tabulated, spec.y.value, atol=1e-4)
    # The Gaussian of the same R is far from it: what the table is for
    gaussian = VoigtFitter(spec.with_lsf_table(None), systs).compute_model_flux()[1]
    assert np.max(np.abs(gaussian - spec.y.value)) > 0.03


def test_the_fit_with_the_table_finds_the_truth():
    spec = _espresso_mock(COMPS[:1])
    start = _systs(MockComponent("CIV", Z + 1e-5, 13.3, 4.5))
    fitted = {}
    for name, s in (("table", spec), ("gaussian", spec.with_lsf_table(None))):
        fitted[name] = VoigtFitter(s, start).fit(model=False)[0].components[0]
    t, g = fitted["table"], fitted["gaussian"]
    assert abs(t.b - 3.0) < 0.01 and abs(t.logN - 13.5) < 0.005
    assert abs((t.z - Z) / (1 + Z) * C_KMS) < 0.01
    # The Gaussian is biased: the shoulder shifts the line, the flat top widens it
    assert (g.z - Z) / (1 + Z) * C_KMS > 0.2 and g.b - 3.0 > 0.05


def test_the_jacobian_with_the_table():
    from scipy.optimize._numdiff import approx_derivative
    spec = _espresso_mock(COMPS, snr=50.0)
    start = _systs(MockComponent("CIV", Z + 1e-5, 13.3, 4.5),
                   MockComponent("CIV", Z + 2.1e-4, 13.1, 5.0))
    fitter = VoigtFitter(spec, start)
    lower, upper = fitter.prepare_fit_context()
    p = np.clip(fitter._constraints.p_free_vector, lower, upper)
    analytic = fitter._jacobian(p)
    # Central differences with a step in z of 1e-8: with these narrow lines
    # (b 3-6 km/s on a kernel of 2 km/s) the 1e-7 of test_voigt_jacobian
    # is off by 1e-5 in z by its own truncation, with or without the table
    step = np.tile([1e-8, 1e-5, 1e-5], 2)
    numerical = approx_derivative(fitter._residual_function, p, method='3-point',
                                  abs_step=step, bounds=(lower, upper))
    scale = np.maximum(np.max(np.abs(numerical), axis=0), 1e-12)
    assert np.all(np.max(np.abs(analytic - numerical), axis=0) / scale < 1e-6)


def test_a_component_with_its_own_resolution_keeps_its_gaussian():
    spec = _espresso_mock(COMPS[:1])
    own = SystemList(SystemListData(components=[ComponentData(
        id=1, z=Z, dz=None, logN=13.5, dlogN=None, b=3.0, db=None, series="CIV",
        resol=140000.0)]))
    with_table = VoigtFitter(spec, own).compute_model_flux()[1]
    without = VoigtFitter(spec.with_lsf_table(None), own).compute_model_flux()[1]
    # The same Gaussian (the fine grid, finer for the table: 5e-8)
    np.testing.assert_allclose(with_table, without, atol=1e-6)


def test_the_flags_read_the_resolution_of_the_table():
    from astrocook.fitting.component_flags import flag_quantities, spectrum_pixels
    spec = _espresso_mock(COMPS[:1])
    comp = _systs(COMPS[0]).components[0]
    q, _ = flag_quantities(comp, spectrum_pixels(spec))
    lam = 0.1 * 1548.204 * (1 + Z)
    assert q.resol == pytest.approx(spec.lsf_table.equivalent_resolution(lam), rel=1e-3)


def test_the_window_of_a_hypothesis_reaches_the_kernels_of_the_table():
    from astrocook.fitting.evaluation_window import WINDOW_B, WINDOW_FWHM, window_mask
    spec = _espresso_mock(COMPS[:1])
    systs = _systs(COMPS[0])
    x = spec.x.value
    lam = 0.1 * 1548.204 * (1 + Z)
    half = (WINDOW_FWHM * spec.lsf_table.fwhm_at(lam) + WINDOW_B * 3.0) / C_KMS * lam
    mask = window_mask(spec, [systs])
    near = np.abs(x - lam) < 0.98 * half
    assert np.all(mask[near])


# --- The archive and the recipe --------------------------------------------------------

def _session(spec):
    from astrocook.session.session import Session
    return Session("lsf", None, spec=spec)


def test_the_table_is_saved_and_read_back(tmp_path):
    from astrocook.session.session import load_session_from_file
    s = _session(_espresso_mock(COMPS[:1]))
    path = tmp_path / "lsf.acs2"
    s.save(str(path))
    back = load_session_from_file(archive_path=str(path), name="lsf", gui_context=None,
                                  format_name="acs2")
    assert back.spec.lsf_table == s.spec.lsf_table
    assert META_KEY not in back.spec.meta or back.spec.meta[META_KEY] == s.spec.lsf_table


def _write_long_table(path, table):
    """One row per sample, the wavelength in nm (no unit), a commented header."""
    with open(path, "w") as f:
        f.write("# wave v response\n")
        for w, kernel in zip(table.wave_nm, table.kernels, strict=True):
            for v, r in zip(table.velocity, kernel, strict=True):
                f.write(f"{w:.6f} {v:.6f} {r:.10e}\n")


def test_import_lsf_from_a_text_table_and_from_an_archive(tmp_path):
    spec = _espresso_mock(COMPS[:1])
    table = spec.lsf_table
    s = _session(spec.with_lsf_table(None))
    text = tmp_path / "lsf.dat"
    _write_long_table(text, table)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got = s.file.import_lsf(file_path=str(text))
    read = got.spec.lsf_table
    assert read is not None and read.source == "lsf.dat"
    np.testing.assert_allclose(read.wave_nm, table.wave_nm)
    np.testing.assert_allclose(read.kernels, table.kernels, rtol=1e-8)
    # The JSON of an archive
    js = tmp_path / "t_lsf_table.json"
    js.write_text(json.dumps(table.to_dict()))
    assert s.file.import_lsf(file_path=str(js)).spec.lsf_table == table
    # Removed, the spectrum is as before
    removed = got.file.import_lsf(remove=True)
    assert removed.spec.lsf_table is None


def test_kernels_on_different_velocities_are_brought_onto_one_grid(tmp_path):
    from astrocook.io.lsf_file import read_lsf_table
    path = tmp_path / "two.txt"
    with open(path, "w") as f:
        f.write("wave velocity lsf\n")
        for v in np.arange(-3.0, 3.01, 0.5):
            f.write(f"600 {v} {np.exp(-v * v)}\n")
        for v in np.arange(-4.0, 4.01, 0.25):
            f.write(f"620 {v} {np.exp(-v * v / 2)}\n")
    table = read_lsf_table(str(path))
    assert table.n_ref == 2 and table.reach == (-4.0, 4.0)
    assert np.diff(table.velocity) == pytest.approx(0.25)
    assert table.fwhm_at(600.0) == pytest.approx(2 * np.sqrt(np.log(2)), rel=0.05)


@pytest.mark.parametrize("kwargs, match", [
    ({}, "one of the two"),
    ({"file_path": "x.dat", "remove": True}, "one of the two"),
    ({"remove": True}, "no tabulated LSF"),
    ({"file_path": "/does/not/exist.dat"}, "does not exist"),
])
def test_import_lsf_errors(kwargs, match):
    from astrocook.recipes.errors import RecipeError
    s = _session(generate(MockTruth(components=[COMPS[0]], lam_min_nm=LAM[0],
                                    lam_max_nm=LAM[1], dv_kms=2.5)))
    with pytest.raises(RecipeError, match=match):
        s.file.import_lsf(**kwargs)


def test_import_lsf_refuses_a_table_without_its_columns(tmp_path):
    from astrocook.recipes.errors import RecipeError
    path = tmp_path / "bad.dat"
    path.write_text("wave flux\n600 1\n601 2\n")
    s = _session(generate(MockTruth(components=[COMPS[0]], lam_min_nm=LAM[0],
                                    lam_max_nm=LAM[1], dv_kms=2.5)))
    with pytest.raises(RecipeError, match="velocity"):
        s.file.import_lsf(file_path=str(path))


# --- The System Inspector ----------------------------------------------------------------

def test_the_profile_of_the_inspector_is_the_model_of_the_fitter(qapp):
    import astropy.units as au

    from astrocook.core.atomic_data import ATOM_DATA
    from astrocook.gui.velocity_plot import calc_voigt_profile
    comp = MockComponent("CIV_1548", Z, 13.5, 3.0)
    spec = _espresso_mock([comp])
    model = VoigtFitter(spec, _systs(comp)).compute_model_flux()[1]
    atom = ATOM_DATA["CIV_1548"]
    profile = calc_voigt_profile(
        spec.x.to(au.Angstrom).value, atom["wave"], atom["f"], atom["gamma"], Z,
        10**comp.logN, comp.b, resol=140000.0, lsf_table=spec.lsf_table,
        edges_ang=(spec.xmin.to(au.Angstrom).value, spec.xmax.to(au.Angstrom).value))
    np.testing.assert_allclose(profile, model, atol=1e-6)


def test_the_details_panel_shows_the_kernel(qapp):
    from astrocook.fitting.component_flags import spectrum_pixels
    from astrocook.gui.inspector_details import LSF_IMAGE, DetailsPanel, lsf_html
    from test_inspector_details import _text
    spec = _espresso_mock(COMPS[:1])
    comp = _systs(COMPS[0]).components[0]
    pixels = spectrum_pixels(spec)
    html_ = lsf_html(comp, spec.lsf_table, pixels)
    text = _text(html_)
    assert "tabulated" in text and "ESPRESSO-like" in text and "614.64 nm" in text
    assert LSF_IMAGE in html_
    assert lsf_html(comp, None, pixels) == ""
    panel = DetailsPanel()
    panel.show_component(comp, [comp], {}, pixels, None, (), spec.lsf_table)
    assert "Instrumental profile: tabulated" in panel.text()
    image = panel.browser.images[LSF_IMAGE]
    assert not image.isNull() and image.width() > 0
    # Without a table, no section and no image
    panel.show_component(comp, [comp], {}, pixels, None, (), None)
    assert "Instrumental profile" not in panel.text()
    assert LSF_IMAGE not in panel.browser.images


def test_the_summary_of_the_mcp_says_the_table():
    from astrocook.mcp_server.outputs import spectrum_summary
    spec = _espresso_mock(COMPS[:1])
    assert "tabulated LSF at 5 wavelengths" in spectrum_summary(_session(spec)).lsf
    assert spectrum_summary(_session(spec.with_lsf_table(None))).lsf is None
