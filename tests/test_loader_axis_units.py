"""The unit of the wavelength axis in the loaders of tables that call the
heuristic (F200): the ``TUNIT`` of the axis is read; the heuristic (Å, in nm
above 3000) only without one; the X-Shooter loader takes the values below
3000 without a unit in nm.

Before F200 the X-Shooter loader ignored the ``TUNIT`` of ``WAVE``: the ESO
products give it in nm (300-2500), read as Å, ten times too blue, without a
message. Synthetic files (no real X-Shooter or PypeIt file in the
repository), as ``test_flux_units.py`` and ``test_telluric_column.py``.
"""
import logging

import astropy.units as au
import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from astrocook.io import loaders

N = 50
WAVE_NM = np.linspace(550.0, 560.0, N)        # UVB/VIS, in nm
WAVE_NM_NIR = np.linspace(1500.0, 1510.0, N)  # NIR, in nm
FLUX_UNIT = 'erg cm**(-2) s**(-1) angstrom**(-1)'


def _xshooter(path, wave, unit, name='WAVE'):
    cols = [fits.Column(name=name, format=f'{N}D', array=[wave], unit=unit),
            fits.Column(name='FLUX', format=f'{N}D', array=[np.ones(N)], unit=FLUX_UNIT),
            fits.Column(name='ERR', format=f'{N}D', array=[np.full(N, 0.1)], unit=FLUX_UNIT)]
    prim = fits.PrimaryHDU()
    prim.header['INSTRUME'] = 'XSHOOTER'
    fits.HDUList([prim, fits.BinTableHDU.from_columns(cols, name='SPECTRUM')]).writeto(path)
    assert loaders.detect_file_format(str(path)) == 'xshooter_fits'
    return loaders.load_xshooter_fits(str(path))


def _in_nm(data):
    return data.x.quantity.to_value(au.nm)


@pytest.mark.parametrize('wave', [WAVE_NM, WAVE_NM_NIR])
@pytest.mark.parametrize('name', ['WAVE', 'LAMBDA'])
def test_xshooter_axis_in_nm_is_read_in_nm(tmp_path, wave, name):
    # Before F200: read as Angstrom (55.0-56.0 nm, 150-151 nm)
    data = _xshooter(tmp_path / 'x.fits', wave, 'nm', name)
    assert data.x.unit == au.nm
    np.testing.assert_array_equal(data.x.values, wave)
    assert data.xmin.unit == au.nm
    assert data.xmin.values[0] < wave[0] < data.xmax.values[0]


def test_xshooter_axis_in_micron(tmp_path):
    data = _xshooter(tmp_path / 'x.fits', WAVE_NM / 1e3, 'um')
    assert data.x.unit == au.nm
    np.testing.assert_allclose(data.x.values, WAVE_NM, rtol=1e-14)


@pytest.mark.parametrize('unit', ['angstrom', 'Angstrom', None])
def test_xshooter_axis_in_angstrom_or_without_unit_is_unchanged(tmp_path, unit):
    # The numbers of the files already read right do not change: the
    # heuristic, bit for bit (divided by 10, in nm, above 3000)
    wave = WAVE_NM * 10
    data = _xshooter(tmp_path / 'x.fits', wave, unit)
    x, x_unit = loaders._x_unit_heuristics(wave)
    assert data.x.unit == x_unit == au.nm
    np.testing.assert_array_equal(data.x.values, x)


@pytest.mark.parametrize('wave', [WAVE_NM, WAVE_NM_NIR])
def test_xshooter_without_unit_below_3000_is_nm(tmp_path, wave):
    # Without a TUNIT, values below 3000 are nm (the ESO products, 300-2500;
    # Guido, 21 December 2026); before, Angstrom, ten times too blue
    data = _xshooter(tmp_path / 'x.fits', wave, None)
    assert data.x.unit == au.nm
    np.testing.assert_array_equal(data.x.values, wave)


def test_pypeit_without_unit_below_3000_is_still_angstrom(tmp_path):
    # The other loaders keep the heuristic: Angstrom below 3000
    data = _pypeit_coadd(tmp_path / 's.fits', WAVE_NM, None)
    assert data.x.unit == au.Angstrom
    np.testing.assert_array_equal(data.x.values, WAVE_NM)


def test_xshooter_axis_with_an_unreadable_unit_uses_the_heuristic(tmp_path, caplog):
    with caplog.at_level(logging.INFO):
        data = _xshooter(tmp_path / 'x.fits', WAVE_NM * 10, 'not_a_unit')
    np.testing.assert_array_equal(data.x.values, WAVE_NM * 10 / 10.0)
    assert data.x.unit == au.nm
    assert "cannot be read as a length" in caplog.text
    caplog.clear()
    with caplog.at_level(logging.INFO):
        data = _xshooter(tmp_path / 'y.fits', WAVE_NM, 'not_a_unit')
    np.testing.assert_array_equal(data.x.values, WAVE_NM)
    assert data.x.unit == au.nm
    assert "in nm below" in caplog.text


# --- PypeIt ---------------------------------------------------------------------

def _pypeit_coadd(path, wave, unit):
    t = Table({'wave': wave, 'flux': np.ones(N), 'ivar': np.ones(N),
               'mask': np.ones(N, dtype=int)})
    if unit:
        t['wave'].unit = unit
    hdu = fits.table_to_hdu(t)
    hdu.name = 'SPECTRUM'
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path)
    return loaders.load_pypeit_coadd(str(path))


def _pypeit_spec1d(path, wave, unit):
    cols = [fits.Column(name='OPT_WAVE', format='D', array=wave, unit=unit),
            fits.Column(name='OPT_FLAM', format='D', array=np.ones(N)),
            fits.Column(name='OPT_FLAM_SIG', format='D', array=np.full(N, 0.1))]
    hdu = fits.BinTableHDU.from_columns(cols, name='SPAT0100-SLIT0001-DET01-ORDER0030')
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path)
    return loaders.load_pypeit_spec1d_multi(str(path))


def _pypeit_stack(path, wave, unit):
    cols = [fits.Column(name='wave_stack', format=f'{N}D', array=[wave], unit=unit),
            fits.Column(name='flux_stack', format=f'{N}D', array=[np.ones(N)]),
            fits.Column(name='ivar_stack', format=f'{N}D', array=[np.ones(N)])]
    fits.HDUList([fits.PrimaryHDU(),
                  fits.BinTableHDU.from_columns(cols, name='SPECTRUM')]).writeto(path)
    return loaders.load_pypeit_stack(str(path))


def _pypeit_tellmodel(path, wave, unit):
    cols = [fits.Column(name='WAVE', format=f'{N}D', array=[wave], unit=unit),
            fits.Column(name='TELLURIC', format=f'{N}D', array=[np.full(N, 0.9)]),
            fits.Column(name='OBJ_MODEL', format=f'{N}D', array=[np.ones(N)])]
    fits.HDUList([fits.PrimaryHDU(),
                  fits.BinTableHDU.from_columns(cols, name='MODEL')]).writeto(path)
    return loaders.load_pypeit_tellmodel(str(path))


PYPEIT = [_pypeit_coadd, _pypeit_spec1d, _pypeit_stack, _pypeit_tellmodel]


@pytest.mark.parametrize('make', PYPEIT)
def test_pypeit_axis_in_nm_is_read_in_nm(tmp_path, make):
    data = make(tmp_path / 's.fits', WAVE_NM, 'nm')
    assert data.x.unit == au.nm
    np.testing.assert_array_equal(data.x.values, WAVE_NM)


@pytest.mark.parametrize('make', PYPEIT)
@pytest.mark.parametrize('unit', ['Angstrom', None])
def test_pypeit_axis_in_angstrom_or_without_unit_is_unchanged(tmp_path, make, unit):
    wave = WAVE_NM * 10
    data = make(tmp_path / 's.fits', wave, unit)
    x, x_unit = loaders._x_unit_heuristics(wave)
    assert data.x.unit == x_unit
    np.testing.assert_array_equal(data.x.values, x)
    np.testing.assert_allclose(_in_nm(data), WAVE_NM, rtol=1e-14)
