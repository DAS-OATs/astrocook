"""The metadata of a spectrum are a ``dict``, whatever the loader (after #848).

A ``fits.Header`` refuses the values that are not FITS ones, so a Header in
``SpectrumData.meta`` made a recipe that stores a structure there fail
(``identify_lines`` on V1 sessions). Every loader with a test file is checked,
and the constructor of ``SpectrumData`` converts what it receives.
"""
from pathlib import Path

import astropy.units as au
import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from astrocook.core.structures import SpectrumData, DataColumn
from astrocook.io.loaders import get_loader
from astrocook.session.session import load_session_from_file

DATA = Path(__file__).parent / "data"
X = np.linspace(500.0, 510.0, 12)
Y = np.ones_like(X)


def _csv(tmp_path):
    p = tmp_path / "s.csv"
    p.write_text("".join(f"{x},{y},0.1\n" for x, y in zip(X, Y, strict=True)))
    return str(p), "simple_csv"


def _ascii(tmp_path):
    p = tmp_path / "s.txt"
    p.write_text("# x y dy\n" + "".join(f"{x} {y} 0.1\n" for x, y in zip(X, Y, strict=True)))
    return str(p), "ascii_table"


def _image(tmp_path):
    p = tmp_path / "s.fits"
    hdu = fits.PrimaryHDU(Y)
    hdu.header.update({'CRVAL1': 500.0, 'CDELT1': 0.9, 'CRPIX1': 1,
                       'CTYPE1': 'LINEAR', 'CUNIT1': 'nm'})
    hdu.writeto(p)
    return str(p), "fits_image_1d"


def _generic(tmp_path):
    p = tmp_path / "g.fits"
    t = Table({'WAVE': X, 'FLUX': Y, 'ERR': 0.1 * Y})
    fits.HDUList([fits.PrimaryHDU(), fits.table_to_hdu(t)]).writeto(p)
    return str(p), "generic_spectrum"


def _astrocook(tmp_path):
    p = tmp_path / "a.fits"
    Table({'x': X, 'y': Y, 'dy': 0.1 * Y}).write(p, format='fits')
    return str(p), "astrocook_fits"


@pytest.mark.parametrize("make", [_csv, _ascii, _image, _generic, _astrocook])
def test_loader_meta_is_a_dict(tmp_path, make):
    path, fmt = make(tmp_path)
    data = get_loader(fmt)(path)
    assert isinstance(data.meta, dict)


@pytest.mark.parametrize("name", ["v1_systems.acs", "v1_metals_constraints.acs",
                                  "J0103-1305_metallines_lya_new.acs2"])
def test_archive_meta_is_a_dict(name):
    session = load_session_from_file(str(DATA / name), "s", None, "auto")
    assert isinstance(session.spec._data.meta, dict)


def _data(meta):
    col = DataColumn(X, au.nm)
    return SpectrumData(x=col, xmin=col, xmax=col, y=col, dy=col, meta=meta)


def test_constructor_converts_a_fits_header():
    header = fits.Header({'OBJECT': 'qso', 'EXPTIME': 10.0})
    data = _data(header)
    assert type(data.meta) is dict
    assert data.meta == {'OBJECT': 'qso', 'EXPTIME': 10.0}
    data.meta['structure'] = object()  # a Header would refuse this


def test_constructor_keeps_a_dict():
    meta = {'a': 1}
    assert _data(meta).meta is meta


def test_constructor_accepts_none():
    assert _data(None).meta == {}


def test_system_list_constructor_converts_a_fits_header():
    from astrocook.core.structures import SystemListData
    data = SystemListData(meta=fits.Header({'OBJECT': 'qso'}))
    assert type(data.meta) is dict and data.meta == {'OBJECT': 'qso'}
    meta = {'a': 1}
    assert SystemListData(meta=meta).meta is meta
    assert SystemListData(meta=None).meta == {}


@pytest.mark.parametrize("name", ["v1_systems.acs", "J0103-1305_metallines_lya_new.acs2"])
def test_archive_system_list_meta_is_a_dict(name):
    session = load_session_from_file(str(DATA / name), "s", None, "auto")
    assert isinstance(session.systs._data.meta, dict)
