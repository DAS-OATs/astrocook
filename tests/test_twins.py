"""The twins and the import of the published analysis (phase 7, PR 7a.3):
the lists of CIV components of D'Odorico et al. (2010), the UVES_popler
spectra and the mock on their pixels. Synthetic files only: the real lists
and spectra live in the private astrocook-data."""
import numpy as np
import pytest
from astropy.io import fits

from astrocook.io.component_lists import DODORICO2010, read_dodorico2010
from astrocook.io.popler import read_popler
from astrocook.mocks import MockComponent, MockTruth, generate, make_grid
from astrocook.mocks.physics import C_KMS
from astrocook.mocks.twins import (
    CIV_NM, LYA_NM, components_from_systems, red_side_window, twin_truth,
)

LIST = """\
 1.7957535 4328.397    0.011   12.415    0.037    9.232    1.385

 2.3888781 5246.675    0.001   13.036    0.004    6.738    0.096
"""


def test_read_dodorico2010(tmp_path):
    path = tmp_path / "x_civ.list"
    path.write_text("# a comment\n" + LIST)
    systs = read_dodorico2010(str(path))
    c = systs.components
    assert [x.series for x in c] == ["CIV", "CIV"]
    assert [x.id for x in c] == [1, 2]
    assert c[0].z == 1.7957535 and c[0].logN == 12.415 and c[0].b == 9.232
    assert (c[0].dlogN, c[0].db) == (0.037, 1.385)
    assert c[0].dz == pytest.approx(0.011 / 1548.2049)
    # The wavelength of the list is that of CIV 1548 at the z of the list
    assert 1548.204 * (1 + c[1].z) == pytest.approx(5246.675, abs=1e-3)
    assert systs._data.meta["source"] == DODORICO2010


def test_read_dodorico2010_refuses_a_wrong_line(tmp_path):
    path = tmp_path / "bad.list"
    path.write_text(" 1.79 4328.4 0.01 12.4 0.04 9.2\n")
    with pytest.raises(ValueError, match="line 1: expected 7 columns"):
        read_dodorico2010(str(path))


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


def test_read_popler(tmp_path):
    path = tmp_path / "q.fits"
    step = _popler_file(path)
    p = read_popler(str(path))
    assert (p.object_name, p.z_em) == ("q0000m000", 2.5)
    # Centres and edges of the log-linear pixels, in nm
    assert p.x_nm[0] == pytest.approx(400.0)
    assert p.xmax_nm[0] == pytest.approx(p.xmin_nm[1])
    assert np.log10(p.xmax_nm[0] / p.xmin_nm[0]) == pytest.approx(step)
    # Flux and error in the units of the continuum
    assert p.flux[0] == pytest.approx(9.0) and p.dy[0] == pytest.approx(0.2)
    assert not p.valid[5] and not p.valid[7] and p.valid.sum() == 398
    assert p.resolving_power(400.5, 402.5) == 49500.0
    assert p.resolving_power(400.5, 402.5, arc=False) == 47500.0
    assert p.resolving_power(380.0, 395.0) is None


def test_read_popler_refuses_a_linear_grid(tmp_path):
    path = tmp_path / "lin.fits"
    hdr = fits.Header()
    hdr["CTYPE1"] = "LINEAR"
    fits.PrimaryHDU(np.ones((9, 10)), hdr).writeto(path)
    with pytest.raises(ValueError, match="not a log-linear"):
        read_popler(str(path))


def test_red_side_window():
    lo, hi = red_side_window(2.5)
    assert (lo, hi) == pytest.approx((LYA_NM * 3.5, CIV_NM * 3.5))
    # Widened to hold a line beyond z_em, with the margin
    comp = MockComponent("CIV", 2.52, 13.0, 10.0)
    _, hi = red_side_window(2.5, [comp], margin_kms=500.0)
    assert hi == pytest.approx(CIV_NM * 3.52 * (1 + 500.0 / C_KMS))


def test_twin_on_given_pixels(tmp_path):
    path = tmp_path / "x_civ.list"
    path.write_text(" 2.0 4644.615 0.01 13.5 0.01 10.0 0.1\n")
    comps = components_from_systems(read_dodorico2010(str(path)))
    assert comps == [MockComponent("CIV", 2.0, 13.5, 10.0, 0.0)]
    x, xmin, xmax = make_grid(463.0, 466.5, 2.5)
    keep = np.ones(len(x), dtype=bool)
    keep[100:110] = False                # a gap: the pixels need not be contiguous
    sigma = np.full(keep.sum(), 0.05)
    cont = np.linspace(2.0, 3.0, keep.sum())
    t = twin_truth(comps, xmin[keep], xmax[keep], sigma, cont, 45000.0, 2.1, seed=3)
    assert t.dv_kms == pytest.approx(2.5, rel=1e-6)
    spec = generate(t)
    assert len(spec.x) == keep.sum()
    assert np.allclose(spec.dy.value, sigma)
    assert np.allclose(spec.get_column("cont").value, cont)
    # The same model as a mock on the same grid made without the given pixels
    ref = MockTruth(comps, 463.0, 466.5, 2.5, resol=45000.0, snr=None, z_em=2.1,
                    oversample=5)
    model = spec.get_column("mock_flux").value / cont
    assert np.allclose(model, generate(ref).y.value[keep], atol=2e-3)
    assert model.min() < 0.5


def test_twin_needs_pixels():
    with pytest.raises(ValueError, match="at least one pixel"):
        twin_truth([], [], [], [], [], 45000.0, 2.0)
