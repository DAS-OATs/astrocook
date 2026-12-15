"""The twins (phase 7, PR 7a.3): the loader of the UVES_popler spectra and
the mock on the pixels of a spectrum. Synthetic files only: the real
spectra and the published lists live in the private astrocook-data."""
import dataclasses

import numpy as np
import pytest
from astropy.io import fits

from astrocook.core.spectrum import Spectrum
from astrocook.core.structures import ComponentData, SystemListData
from astrocook.core.system_list import SystemList
from astrocook.core.units import ARBITRARY_FLUX
from astrocook.io import loaders
from astrocook.mocks import MockComponent, MockTruth, generate
from astrocook.mocks.physics import C_KMS
from astrocook.mocks.twins import (
    CIV_NM, LYA_NM, components_from_systems, red_side_window, twin_truth,
)

def _popler_file(path, n=400, start_aa=4000.0, disp_kms=2.5):
    step = np.log10(1 + disp_kms / C_KMS)
    flux = np.full(n, 0.9)
    err = np.full(n, 0.02)
    err[5] = -1.0                       # no information
    cont = np.linspace(10.0, 12.0, n)
    status = np.ones(n)
    status[7] = -5                      # clipped
    data = np.vstack([flux, err, err, cont, status, np.ones((4, n))])
    hdr = fits.Header()
    hdr["CTYPE1"] = "LOGLIN"
    hdr["CRPIX1"] = 1
    hdr["CRVAL1"] = np.log10(start_aa)
    hdr["CD1_1"] = step
    hdr["OBJECT"] = "q0000m000"
    hdr["UP_ZEM"] = 2.5
    for k, name in enumerate(["Normalized flux spectrum", "Normalized error",
                              "Norm. expected fluctuation",
                              "Continuum by which data are normalized", "Status",
                              "NPIX before clip", "NPIX after clip",
                              "chisq. before clip", "chisq. after clip"], start=1):
        hdr[f"ARRAY{k}"] = name
    info = fits.BinTableHDU.from_columns([
        fits.Column("Wavelength", "D", array=[3900.0, 4010.0, 4020.0, 5000.0]),
        fits.Column("NomResolPower", "D", array=[0.0, 47000.0, 48000.0, 40000.0]),
        fits.Column("ArcResolPower", "D", array=[0.0, 49000.0, 50000.0, 41000.0]),
    ], name="CombinedSpecInfo")
    fits.HDUList([fits.PrimaryHDU(data, hdr), info]).writeto(path)
    return step


def test_uves_popler_loader(tmp_path):
    path = tmp_path / "q.fits"
    step = _popler_file(path)
    assert loaders.detect_file_format(str(path)) == "uves_popler"
    spec = Spectrum(loaders.get_loader("uves_popler")(str(path)))
    # The pixels not valid (no error, clipped) are dropped
    assert len(spec.x) == 398
    x, xmin, xmax = (q.to_value("nm") for q in (spec.x, spec.xmin, spec.xmax))
    assert x[0] == pytest.approx(400.0)
    assert xmax[0] == pytest.approx(xmin[1])
    assert np.log10(xmax[0] / xmin[0]) == pytest.approx(step)
    # Flux and error in the units of the continuum, the continuum a column
    assert spec.y.unit == ARBITRARY_FLUX
    assert spec.y.value[0] == pytest.approx(9.0) and spec.dy.value[0] == pytest.approx(0.2)
    assert spec.get_column("cont").value[0] == pytest.approx(10.0)
    # R of the arcs, interpolated on the pixels; z_em from the header
    r = spec.resolution()
    assert r[0] == pytest.approx(49000.0)          # below the first sample
    i = np.argmin(np.abs(x - 401.5))
    assert r[i] == pytest.approx(49000.0 + 1000.0 * (x[i] - 401.0))
    assert spec._data.z_em == 2.5


def test_uves_popler_loader_refuses_a_linear_grid(tmp_path):
    path = tmp_path / "lin.fits"
    hdr = fits.Header()
    hdr["CTYPE1"] = "LINEAR"
    fits.PrimaryHDU(np.ones((9, 10)), hdr).writeto(path)
    assert loaders.detect_file_format(str(path)) != "uves_popler"
    with pytest.raises(ValueError, match="not a UVES_popler"):
        loaders.load_uves_popler(str(path))


def test_red_side_window():
    lo, hi = red_side_window(2.5)
    assert (lo, hi) == pytest.approx((LYA_NM * 3.5, CIV_NM * 3.5))
    # Widened to hold a line beyond z_em, with the margin
    comp = MockComponent("CIV", 2.52, 13.0, 10.0)
    _, hi = red_side_window(2.5, [comp], margin_kms=500.0)
    assert hi == pytest.approx(CIV_NM * 3.52 * (1 + 500.0 / C_KMS))


def _spectrum(keep=None):
    """A spectrum with an error and a continuum (a mock without lines), with
    a gap where ``keep`` is False."""
    truth = MockTruth([], 463.0, 466.5, 2.5, resol=45000.0, snr=20.0, z_em=2.1,
                      cont_slope=-1.0, seed=2)
    spec = generate(truth)
    if keep is not None:
        spec = Spectrum(dataclasses.replace(spec._data, **{
            name: dataclasses.replace(getattr(spec._data, name),
                                      values=getattr(spec._data, name).values[keep])
            for name in ("x", "xmin", "xmax", "y", "dy")},
            aux_cols={k: dataclasses.replace(c, values=c.values[keep])
                      for k, c in spec._data.aux_cols.items()}))
    return spec


def test_twin_of_a_spectrum():
    systs = SystemList(SystemListData(components=[
        ComponentData(id=1, z=2.0, dz=None, logN=13.5, dlogN=None, b=10.0, db=None,
                      series="CIV")]))
    comps = components_from_systems(systs)
    assert comps == [MockComponent("CIV", 2.0, 13.5, 10.0, 0.0)]
    keep = np.ones(len(_spectrum().x), dtype=bool)
    keep[100:110] = False                # a gap: the pixels need not be contiguous
    spec = _spectrum(keep)
    t = twin_truth(comps, spec, seed=3)
    assert t.dv_kms == pytest.approx(2.5, rel=1e-6)
    assert t.resol == pytest.approx(45000.0) and t.z_em == pytest.approx(2.1)
    twin = generate(t)
    assert len(twin.x) == keep.sum()
    assert np.allclose(twin.dy.value, spec.dy.value)
    assert np.allclose(twin.get_column("cont").value, spec.get_column("cont").value)
    # The same model as a mock on the same grid made without the given pixels
    ref = MockTruth(comps, 463.0, 466.5, 2.5, resol=45000.0, snr=None, z_em=2.1,
                    oversample=5)
    model = twin.get_column("mock_flux").value / twin.get_column("cont").value
    assert np.allclose(model, generate(ref).y.value[keep], atol=2e-3)
    assert model.min() < 0.5


def test_twin_window_and_resolution():
    spec = _spectrum()
    t = twin_truth([], spec, window_nm=(464.0, 465.0), resol=30000.0)
    assert t.resol == 30000.0
    assert t.pixels.xmin_nm[0] >= 464.0 and t.pixels.xmax_nm[-1] <= 465.0


def test_twin_needs_pixels_and_a_continuum():
    spec = _spectrum()
    with pytest.raises(ValueError, match="at least one pixel"):
        twin_truth([], spec, window_nm=(300.0, 301.0))
    no_cont = Spectrum(dataclasses.replace(spec._data, aux_cols={}))
    with pytest.raises(ValueError, match="column 'cont'"):
        twin_truth([], no_cont)
