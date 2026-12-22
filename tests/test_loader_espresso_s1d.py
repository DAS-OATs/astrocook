"""The 1D products of the ESPRESSO pipeline not corrected for the tellurics
(F198).

Reported by a user (December 2026): ``*_S1D_SKYSUB_FLUXCAL_A_*.fits`` did not
open ("Failed to load session"): the generic loader knew no column
``wavelength``. The same user made a telluric model in the same layout (the
Molecfit transmission in ``flux_cal``, unit ``1``, and a copy of the science
error in ``error_cal``), to import with ``import_model``. The files here are
small synthetic copies of the structure of those files, made by the tests.
"""
import astropy.units as au
import numpy as np
import pytest
from astropy.io import fits

from astrocook.core.telluric import TELLURIC_COLUMN
from astrocook.core.units import ARBITRARY_FLUX
from astrocook.io.loaders import detect_file_format, get_loader
from astrocook.recipes.errors import RecipeFailed
from astrocook.session.session import load_session_from_file

N = 300
FLUX_UNIT = 'erg.s**(-1).cm**(-2).angstrom**(-1)'
FLAM = au.erg / au.s / au.cm**2 / au.Angstrom
WAVE_A = np.linspace(3772.0, 7900.0, N)
FLUX = np.linspace(1.0, 2.0, N) * 1e-15
ERR = np.full(N, 1e-17)
# The pixels without data: flux and error exactly 0, as on the real file
GAP = slice(10, 25)
FLUX[GAP] = 0.0
ERR[GAP] = 0.0
TRANS = np.where((WAVE_A > 6870) & (WAVE_A < 6920), 0.3, 1.00003)


def _primary(history=None):
    primary = fits.PrimaryHDU()
    primary.header['INSTRUME'] = 'ESPRESSO'
    primary.header['HIERARCH ESO PRO CATG'] = 'S1D_SKYSUB_FLUXCAL_A'
    primary.header['HIERARCH ESO PRO REC1 ID'] = 'espdr_sci_red'
    if history:
        primary.header['HISTORY'] = history
    return primary


def _table(columns):
    return fits.BinTableHDU.from_columns(
        [fits.Column(name, 'D', unit=unit, array=values) for name, unit, values in columns])


@pytest.fixture
def s1d(tmp_path):
    """A file with the structure of the S1D product of F198."""
    path = tmp_path / 'X_S1D_SKYSUB_FLUXCAL_A.fits'
    fits.HDUList([_primary(), _table([
        ('wavelength', 'angstrom', WAVE_A),
        ('flux_cal', FLUX_UNIT, FLUX),
        ('error_cal', FLUX_UNIT, ERR),
    ])]).writeto(path)
    return path


@pytest.fixture
def telluric(tmp_path):
    """The telluric model of F198: the S1D layout, the transmission in
    flux_cal, the science error in error_cal, more extensions after."""
    path = tmp_path / 'X_1A_TELLURIC.fits'
    fits.HDUList([
        _primary('Molecfit transmission; error_cal contains IVW proxies'),
        _table([('wavelength', 'angstrom', WAVE_A), ('flux_cal', '1', TRANS),
                ('error_cal', FLUX_UNIT, ERR)]),
        _table([('value', None, np.ones(3))]),
        fits.ImageHDU(np.zeros(N)),
    ]).writeto(path)
    return path


def _load(path):
    fmt = detect_file_format(str(path))
    return fmt, get_loader(fmt)(str(path))


def test_s1d_is_recognized(s1d):
    assert detect_file_format(str(s1d)) == 'espresso_s1d'


def test_s1d_reads_the_calibrated_spectrum(s1d):
    _, data = _load(s1d)
    assert data.x.unit == au.nm
    np.testing.assert_allclose(data.x.values, WAVE_A / 10)
    assert data.y.unit == FLAM and data.dy.unit == FLAM
    np.testing.assert_array_equal(data.y.values, FLUX)
    assert data.meta['ORIGIN'] == 'espresso_s1d_loader'
    assert data.meta['INSTRUME'] == 'ESPRESSO'


def test_s1d_pixels_without_error_are_not_valid(s1d):
    """Zero error: infinite, as in the other loaders; the flux is kept."""
    _, data = _load(s1d)
    assert np.all(np.isinf(data.dy.values[GAP]))
    good = np.ones(N, bool)
    good[GAP] = False
    np.testing.assert_array_equal(data.dy.values[good], ERR[good])
    assert len(data.y.values) == N


def test_s1d_reads_the_unit_of_the_axis(tmp_path):
    path = tmp_path / 's1d_nm.fits'
    fits.HDUList([_primary(), _table([
        ('wavelength', 'nm', WAVE_A / 10), ('flux_cal', FLUX_UNIT, FLUX),
        ('error_cal', FLUX_UNIT, ERR)])]).writeto(path)
    _, data = _load(path)
    np.testing.assert_allclose(data.x.values, WAVE_A / 10)


def test_s1d_not_calibrated_reads_flux_and_error(tmp_path):
    """Without flux_cal (S1D_A): the columns flux and error."""
    path = tmp_path / 'X_S1D_A.fits'
    fits.HDUList([_primary(), _table([
        ('wavelength', 'angstrom', WAVE_A), ('flux', 'e-', FLUX * 1e15),
        ('error', 'e-', ERR * 1e15)])]).writeto(path)
    fmt, data = _load(path)
    assert fmt == 'espresso_s1d'
    np.testing.assert_allclose(data.y.values, FLUX * 1e15)
    assert data.y.unit == ARBITRARY_FLUX  # counts: not a flux unit (PR 8-bis)


def test_s1d_prefers_the_calibrated_flux(tmp_path):
    path = tmp_path / 'X_S1D_FLUXCAL_A.fits'
    fits.HDUList([_primary(), _table([
        ('wavelength', 'angstrom', WAVE_A), ('flux', 'e-', FLUX * 7),
        ('error', 'e-', ERR * 7), ('flux_cal', FLUX_UNIT, FLUX),
        ('error_cal', FLUX_UNIT, ERR)])]).writeto(path)
    _, data = _load(path)
    np.testing.assert_array_equal(data.y.values, FLUX)


def test_a_table_of_another_instrument_is_not_s1d(tmp_path):
    path = tmp_path / 'other.fits'
    primary = fits.PrimaryHDU()
    primary.header['INSTRUME'] = 'UVES'
    fits.HDUList([primary, _table([
        ('wavelength', 'angstrom', WAVE_A), ('flux_cal', FLUX_UNIT, FLUX),
        ('error_cal', FLUX_UNIT, ERR)])]).writeto(path)
    assert detect_file_format(str(path)) != 'espresso_s1d'


def test_s1d_opens_as_a_session(s1d):
    session = load_session_from_file(str(s1d), 'qso', None, 'auto')
    assert session != 0
    assert len(session.spec.x) == N


# --- The telluric model in the S1D layout -------------------------------------------

def test_telluric_file_opens_as_its_columns_say(telluric):
    """Opened as a spectrum, the file is what its columns say: flux_cal
    (here the transmission, unit 1: arbitrary units) and error_cal. No
    heuristic guesses that flux_cal is a model."""
    fmt, data = _load(telluric)
    assert fmt == 'espresso_s1d'
    np.testing.assert_array_equal(data.y.values, TRANS)
    assert data.y.unit == ARBITRARY_FLUX


def test_telluric_file_is_imported_by_its_column(s1d, telluric):
    session = load_session_from_file(str(s1d), 'qso', None, 'auto')
    out = session.file.import_model(file_path=str(telluric), role='telluric',
                                    column='flux_cal')
    column = out.spec.get_column(TELLURIC_COLUMN)
    np.testing.assert_allclose(column.value, TRANS)
    assert column.unit == au.dimensionless_unscaled


def test_telluric_file_needs_the_name_of_its_column(s1d, telluric):
    session = load_session_from_file(str(s1d), 'qso', None, 'auto')
    with pytest.raises(RecipeFailed, match='Name the column of the model'):
        session.file.import_model(file_path=str(telluric), role='telluric')
