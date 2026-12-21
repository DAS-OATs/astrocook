"""The telluric model of a product that a loader reads (F199).

Reported by a user (December 2026): ``import_model`` with the role
``telluric`` on a 1D ESPRESSO product corrected by Molecfit
(``*_SCIENCE_TELLURIC_CORR*.fits``, F195) read the table ``TELLURIC_DATA``
(it has ``mtrans``) on its own axis ``lambda``: in micron (refused as
"no overlap" without a ``TUNIT``, read as nm) and in the frame of the
tellurics, 8.4 km/s off the barycentric spectrum (with a ``TUNIT``, the
lines misplaced by about ten pixels, "copied" without a message). The
loaders take ``mtrans`` by the index of the pixel; ``import_model`` now
takes the transmission from them, on the grid of their spectrum. The same
for the X-Shooter products with ``TELLURIC_DATA``. The files are small
synthetic copies of the structure of those products, as in
``test_loader_molecfit.py``.
"""
import logging

import astropy.units as au
import numpy as np
import pytest
from astropy.io import fits

from astrocook.core.spectrum import Spectrum
from astrocook.core.telluric import TELLURIC_COLUMN
from astrocook.io.loaders import detect_file_format, get_loader
from astrocook.recipes.errors import RecipeFailed
from astrocook.session.session import Session

C_KMS = 299792.458
N = 3000
DV = 0.84  # km/s per pixel, ten pixels for the 8.4 km/s of F195
WAVE_A = 6850.0 * np.exp(np.arange(N) * DV / C_KMS)
# The frame of the tellurics (topocentric), as on the real file of F195
WAVE_TV_A = WAVE_A * 1.000028
FLUX_UNIT = 'erg.s**(-1).cm**(-2).angstrom**(-1)'


def _mtrans(wave_tv_a, n=None):
    """Telluric lines, narrow (a few pixels), at fixed topocentric
    wavelengths."""
    w = wave_tv_a if n is None else wave_tv_a[:n]
    out = np.ones(len(w))
    for c in (6862.0, 6870.0, 6881.5):
        out -= 0.7 * np.exp(-0.5 * ((w - c) / 0.04) ** 2)
    return out


def _espresso(path, lambda_unit='um', n_mtrans=N):
    primary = fits.PrimaryHDU()
    primary.header['INSTRUME'] = 'ESPRESSO'
    primary.header['HIERARCH ESO PRO CATG'] = 'SCIENCE_TELLURIC_CORR'
    spec = fits.BinTableHDU.from_columns([
        fits.Column('wavelength', 'D', unit='angstrom', array=WAVE_A),
        fits.Column('flux_cal', 'D', unit=FLUX_UNIT, array=np.full(N, 1e-15)),
        fits.Column('error_cal', 'D', unit=FLUX_UNIT, array=np.full(N, 1e-17)),
        fits.Column('WAVE_TV', 'D', unit='angstrom', array=WAVE_TV_A),
    ])
    lam = WAVE_TV_A[:n_mtrans] / 1e4
    tell = fits.BinTableHDU.from_columns([
        fits.Column('lambda', 'D', unit=lambda_unit, array=lam),
        fits.Column('mtrans', 'D', array=_mtrans(WAVE_TV_A, n_mtrans)),
        fits.Column('cflux', 'D', array=np.full(n_mtrans, 1e-15)),
    ], name='TELLURIC_DATA')
    fits.HDUList([primary, spec, tell]).writeto(path)
    return str(path)


def _xshooter(path, n_mtrans=N, with_lambda=True):
    """An X-Shooter product: SPECTRUM and TELLURIC_DATA, one row of arrays."""
    primary = fits.PrimaryHDU()
    primary.header['INSTRUME'] = 'XSHOOTER'
    spec = fits.BinTableHDU.from_columns([
        fits.Column('WAVE', f'{N}D', unit='nm', array=(WAVE_A / 10)[None]),
        fits.Column('FLUX', f'{N}D', unit=FLUX_UNIT, array=np.full((1, N), 1e-15)),
        fits.Column('ERR', f'{N}D', unit=FLUX_UNIT, array=np.full((1, N), 1e-17)),
    ], name='SPECTRUM')
    cols = [fits.Column('mtrans', f'{n_mtrans}D', array=_mtrans(WAVE_TV_A, n_mtrans)[None])]
    if with_lambda:
        cols.insert(0, fits.Column('lambda', f'{n_mtrans}D', unit='um',
                                   array=(WAVE_TV_A[:n_mtrans] / 1e4)[None]))
    tell = fits.BinTableHDU.from_columns(cols, name='TELLURIC_DATA')
    fits.HDUList([primary, spec, tell]).writeto(path)
    return str(path)


def _session_of(path):
    fmt = detect_file_format(path)
    data = get_loader(fmt)(path)
    return Session("qso", None, spec=Spectrum(data)), data


def _imported(session, path, **kw):
    return np.asarray(session.file.import_model(file_path=path, **kw)
                      .spec.get_column(TELLURIC_COLUMN).value)


@pytest.mark.parametrize('lambda_unit', ['um', None])
def test_espresso_product_gives_the_transmission_of_its_loader(tmp_path, lambda_unit, caplog):
    # With a TUNIT the lines went ten pixels to the red, "copied"; without
    # one the axis in micron was read as nm and refused ("no overlap")
    path = _espresso(tmp_path / 'X_SCIENCE_TELLURIC_CORR.fits', lambda_unit)
    session, data = _session_of(path)
    assert detect_file_format(path) == 'espresso_telluric_corr'
    with caplog.at_level(logging.INFO):
        tel = _imported(session, path)
    np.testing.assert_array_equal(tel, data.aux_cols[TELLURIC_COLUMN].values)
    assert np.argmin(tel) == np.argmin(_mtrans(WAVE_TV_A))
    assert "by the loader espresso_telluric_corr" in caplog.text
    assert "copied" in caplog.text


def test_espresso_product_on_another_grid_keeps_the_frame(tmp_path):
    # Onto a spectrum rebinned to 2.52 km/s (three pixels in one): the
    # lines stay at the wavelengths of the science product
    path = _espresso(tmp_path / 'X_SCIENCE_TELLURIC_CORR.fits')
    _, data = _session_of(path)
    from astrocook.core.structures import DataColumn, SpectrumData
    x = data.x.values[1::3][:-1]
    lo, hi = data.xmin.values[0::3][:len(x)], data.xmax.values[2::3][:len(x)]
    coarse = SpectrumData(
        x=DataColumn(x, au.nm), xmin=DataColumn(lo, au.nm), xmax=DataColumn(hi, au.nm),
        y=DataColumn(np.ones(len(x)), au.dimensionless_unscaled),
        dy=DataColumn(np.full(len(x), 0.01), au.dimensionless_unscaled), aux_cols={})
    tel = _imported(Session("coarse", None, spec=Spectrum(coarse)), path)
    expected = data.aux_cols[TELLURIC_COLUMN].values[:3 * len(x)].reshape(-1, 3).mean(axis=1)
    # (the edges of the loader are halfway between the centres: the
    # weights of the average are not exactly a third; ten pixels off the
    # line would differ by 0.5)
    np.testing.assert_allclose(tel, expected, atol=1e-5)


@pytest.mark.parametrize('column', ['telluric', 'mtrans', 'MTRANS'])
def test_espresso_product_with_the_column_named(tmp_path, column):
    # The user named the column "telluric": "has no column telluric: its
    # columns are wavelength, flux_cal, error_cal, WAVE_TV"
    path = _espresso(tmp_path / 'X_SCIENCE_TELLURIC_CORR.fits')
    session, data = _session_of(path)
    np.testing.assert_array_equal(_imported(session, path, column=column),
                                  data.aux_cols[TELLURIC_COLUMN].values)


def test_espresso_product_refuses_another_column(tmp_path):
    path = _espresso(tmp_path / 'X_SCIENCE_TELLURIC_CORR.fits')
    session, _ = _session_of(path)
    with pytest.raises(RecipeFailed, match="espresso_telluric_corr.*frame of the tellurics"):
        session.file.import_model(file_path=path, column='cflux')


def test_espresso_product_without_a_transmission_on_the_grid(tmp_path):
    # mtrans of another length: the loader does not read it (a WARNING),
    # import_model refuses instead of using the axis lambda
    path = _espresso(tmp_path / 'X_SCIENCE_TELLURIC_CORR.fits', n_mtrans=N // 2)
    session, _ = _session_of(path)
    with pytest.raises(RecipeFailed, match=f"has {N // 2} values, the spectrum {N} pixels"):
        session.file.import_model(file_path=path)


@pytest.mark.parametrize('with_lambda', [True, False])
def test_xshooter_product_gives_the_transmission_of_its_loader(tmp_path, with_lambda):
    # Before: TELLURIC_DATA on its own lambda (micron, the frame of the
    # tellurics), or on the WAVE of SPECTRUM borrowed by length
    path = _xshooter(tmp_path / 'xsh.fits', with_lambda=with_lambda)
    session, data = _session_of(path)
    assert detect_file_format(path) == 'xshooter_fits'
    tel = _imported(session, path)
    np.testing.assert_array_equal(tel, data.aux_cols[TELLURIC_COLUMN].values)


def test_xshooter_product_without_a_transmission_on_the_grid(tmp_path):
    path = _xshooter(tmp_path / 'xsh.fits', n_mtrans=N - 10)
    session, data = _session_of(path)
    assert TELLURIC_COLUMN not in data.aux_cols
    with pytest.raises(RecipeFailed, match="xshooter_fits.*has 2990 values"):
        session.file.import_model(file_path=path)


def test_other_roles_still_read_the_table(tmp_path):
    # Only the role telluric goes through the loader: a continuum named in
    # the first extension is read by name, as before
    path = _espresso(tmp_path / 'X_SCIENCE_TELLURIC_CORR.fits')
    session, data = _session_of(path)
    out = session.file.import_model(file_path=path, role='cont', column='flux_cal')
    np.testing.assert_allclose(out.spec.get_column('cont').to_value(data.y.unit), 1e-15)


def test_missing_column_names_the_other_extensions(tmp_path):
    # A FITS that no loader of a product recognizes: the message lists the
    # columns of every extension, not of the first only
    spec = fits.BinTableHDU.from_columns([
        fits.Column('wavelength', 'D', unit='nm', array=WAVE_A / 10),
        fits.Column('flux', 'D', array=np.ones(N))])
    other = fits.BinTableHDU.from_columns([
        fits.Column('lam', 'D', unit='nm', array=WAVE_A / 10),
        fits.Column('trans', 'D', array=np.ones(N))], name='MODEL')
    path = str(tmp_path / 'm.fits')
    fits.HDUList([fits.PrimaryHDU(), spec, other]).writeto(path)
    session, _ = _session_of(_espresso(tmp_path / 'X_SCIENCE_TELLURIC_CORR.fits'))
    with pytest.raises(RecipeFailed, match="the extension MODEL has lam, trans"):
        session.file.import_model(file_path=path, column='telluric')
