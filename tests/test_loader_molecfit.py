"""The Molecfit products and the axis of the files without a unit (F195).

Reported by users (December 2026): the 1D product of the ESPRESSO pipeline
corrected for the tellurics (``*_SCIENCE_TELLURIC_CORR*.fits``) was read by
the generic loader from its ``TELLURIC_DATA`` extension (the wavelength in
micron taken as Å, the flux not corrected, no error), and a Molecfit text
table in Å (``# wave flux error telluric corrected_flux``) was read in nm,
ten times too red. The files here are small synthetic copies of the
structure of those files, made by the tests.
"""
import astropy.units as au
import numpy as np
import pytest
from astropy.io import fits

from astrocook.core.telluric import TELLURIC_COLUMN, TELLURIC_CORRECTED
from astrocook.io.loaders import detect_file_format, get_loader

N = 200
WAVE_A = np.linspace(3772.0, 7900.0, N)
# The frame of the tellurics (topocentric), 8.4 km/s off, as on the real file
WAVE_TV_A = WAVE_A * 1.000028
MTRANS = np.where((WAVE_A > 6870) & (WAVE_A < 6920), 0.3, 0.99)
FLUX = np.linspace(1.0, 2.0, N) * 1e-15  # not corrected
CFLUX = FLUX / MTRANS
ERR = np.full(N, 1e-17)


def _load(path):
    fmt = detect_file_format(str(path))
    return fmt, get_loader(fmt)(str(path))


@pytest.fixture
def espresso_telluric_corr(tmp_path):
    """A file with the structure of the ESPRESSO product of F195."""
    flux_unit = 'erg.s**(-1).cm**(-2).angstrom**(-1)'
    primary = fits.PrimaryHDU()
    primary.header['INSTRUME'] = 'ESPRESSO'
    primary.header['HIERARCH ESO PRO CATG'] = 'SCIENCE_TELLURIC_CORR'
    spec = fits.BinTableHDU.from_columns([
        fits.Column('wavelength', 'D', unit='angstrom', array=WAVE_A),
        fits.Column('flux_cal', 'D', unit=flux_unit, array=CFLUX),
        fits.Column('error_cal', 'D', unit=flux_unit, array=ERR / MTRANS),
        fits.Column('WAVE_TV', 'D', unit='angstrom', array=WAVE_TV_A),
    ])
    params = fits.BinTableHDU.from_columns([
        fits.Column('parameter', '23A', array=np.array(['h2o'])),
        fits.Column('value', 'D', array=[1.0]),
        fits.Column('uncertainty', 'D', array=[0.1]),
    ], name='BEST_FIT_PARAMETERS')
    tell = fits.BinTableHDU.from_columns([
        fits.Column('chip', 'J', array=np.ones(N, dtype=int)),
        fits.Column('lambda', 'D', array=WAVE_TV_A / 1e4),  # micron, no unit
        fits.Column('flux', 'D', array=FLUX),
        fits.Column('mtrans', 'D', array=MTRANS),
        fits.Column('cflux', 'D', array=CFLUX),
    ], name='TELLURIC_DATA')
    path = tmp_path / 'X_SCIENCE_TELLURIC_CORR.fits'
    fits.HDUList([primary, spec, params, tell]).writeto(path)
    return path


def test_espresso_telluric_corr_is_recognized(espresso_telluric_corr):
    assert detect_file_format(str(espresso_telluric_corr)) == 'espresso_telluric_corr'


def test_espresso_telluric_corr_reads_the_corrected_spectrum(espresso_telluric_corr):
    _, data = _load(espresso_telluric_corr)
    # The wavelength of the first extension (the science frame), in nm
    assert data.x.unit == au.nm
    np.testing.assert_allclose(data.x.values, WAVE_A / 10)
    # The corrected flux and its error, in the unit of the file
    np.testing.assert_array_equal(data.y.values, CFLUX)
    np.testing.assert_array_equal(data.dy.values, ERR / MTRANS)
    assert data.y.unit == au.erg / au.s / au.cm**2 / au.Angstrom
    # The Molecfit transmission, and the flag of the corrected flux
    np.testing.assert_array_equal(data.aux_cols[TELLURIC_COLUMN].values, MTRANS)
    assert data.meta[TELLURIC_CORRECTED] is True


def test_espresso_telluric_corr_skips_a_transmission_of_another_length(
        tmp_path, caplog, espresso_telluric_corr):
    with fits.open(espresso_telluric_corr) as hdul:
        tell = hdul['TELLURIC_DATA']
        short = fits.BinTableHDU(tell.data[:N // 2], header=tell.header, name='TELLURIC_DATA')
        path = tmp_path / 'short.fits'
        fits.HDUList([hdul[0].copy(), hdul[1].copy(), hdul[2].copy(), short]).writeto(path)
    with caplog.at_level('WARNING', logger='astrocook.io.loaders'):
        _, data = _load(path)
    assert 'not read' in caplog.text
    assert TELLURIC_COLUMN not in data.aux_cols
    assert data.meta[TELLURIC_CORRECTED] is True


def test_molecfit_text_table_in_angstrom(tmp_path):
    """The table of F195: a commented header, the wavelength in Å."""
    path = tmp_path / 'spectrum_molecfit.txt'
    rows = np.column_stack([WAVE_A, FLUX, ERR, MTRANS, CFLUX])
    np.savetxt(path, rows, fmt='%.8e', header=' wave  flux  error  telluric  corrected_flux')
    fmt, data = _load(path)
    assert fmt == 'ascii_table'
    assert data.x.unit == au.nm
    np.testing.assert_allclose(data.x.values, WAVE_A / 10)
    np.testing.assert_allclose(data.xmin.values[1:], data.xmax.values[:-1])
    assert data.xmin.unit == au.nm
    # The flux of the column flux (not corrected), with the transmission
    np.testing.assert_allclose(data.y.values, FLUX)
    np.testing.assert_allclose(data.aux_cols[TELLURIC_COLUMN].values, MTRANS)
    assert not data.meta.get(TELLURIC_CORRECTED)


def test_text_table_in_nm_stays_in_nm(tmp_path):
    path = tmp_path / 'spectrum_nm.txt'
    rows = np.column_stack([WAVE_A / 10, FLUX, ERR])
    np.savetxt(path, rows, header='wave flux error')
    _, data = _load(path)
    assert data.x.unit == au.nm
    np.testing.assert_allclose(data.x.values, WAVE_A / 10)


def test_text_table_edges_without_unit_follow_the_axis(tmp_path):
    path = tmp_path / 'spectrum_edges.txt'
    step = WAVE_A[1] - WAVE_A[0]
    rows = np.column_stack([WAVE_A, WAVE_A - step / 2, WAVE_A + step / 2, FLUX, ERR])
    np.savetxt(path, rows, header='x xmin xmax y dy')
    _, data = _load(path)
    np.testing.assert_allclose(data.xmin.values, (WAVE_A - step / 2) / 10)
    np.testing.assert_allclose(data.xmax.values, (WAVE_A + step / 2) / 10)


def test_positional_csv_in_angstrom(tmp_path):
    path = tmp_path / 'spectrum.csv'
    np.savetxt(path, np.column_stack([WAVE_A, FLUX, ERR]), delimiter=',')
    fmt, data = _load(path)
    assert fmt == 'simple_csv'
    assert data.x.unit == au.nm
    np.testing.assert_allclose(data.x.values, WAVE_A / 10)


@pytest.mark.parametrize('unit, scale', [('um', 1e3), ('angstrom', 0.1), ('nm', 1.0)])
def test_generic_fits_reads_the_unit_of_the_axis(tmp_path, unit, scale):
    """The generic loader read the axis by its values only (F195)."""
    values = np.linspace(0.4, 0.8, N) / (scale / 1e3)  # 400-800 nm in the unit
    table = fits.BinTableHDU.from_columns([
        fits.Column('LAMBDA', 'D', unit=unit, array=values),
        fits.Column('FLUX', 'D', array=FLUX),
        fits.Column('ERR', 'D', array=ERR),
    ])
    path = tmp_path / 'generic.fits'
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(path)
    fmt, data = _load(path)
    assert fmt == 'generic_spectrum'
    assert data.x.unit == au.nm
    np.testing.assert_allclose(data.x.values, np.linspace(400, 800, N))
