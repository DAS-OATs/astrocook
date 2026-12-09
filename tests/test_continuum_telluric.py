"""The continuum of ``estimate_auto`` with a column ``telluric`` (F188).

``Spectrum.norm`` is the continuum times the telluric transmission (phase
7-ter, T1): the column ``cont`` is the intrinsic continuum. The estimate
of the continuum (``find_absorbed`` and ``fit_continuum``, the chain of
``estimate_auto``) worked on the flux as observed, so where a telluric band
is the continuum followed part of it and the normalization counted it
twice (F188, found in PR 7a.1-ter: 0.858 of the true continuum in the A
band of the mocks). Since the fix the estimate works on the flux divided
by the transmission, and the pixels where it is below
``TELLURIC_MIN_TRANSMISSION`` are taken as absorbed.

The characterization tests (written on master before the change) fix what
must not change: a spectrum without the column, with a column of ones, or
with its flux already corrected (the flag ``TELLURIC_CORRECTED``).
"""
import astropy.units as au
import numpy as np

from astrocook.core.spectrum import Spectrum
from astrocook.core.structures import DataColumn, SpectrumData
from astrocook.session.session import Session

FLUX = au.erg / au.cm**2 / au.s / au.nm
X = np.linspace(600.0, 700.0, 20001)


def _cont():
    return 2.0 * (X / 650.0) ** -1.3


def _band():
    """A deep band (down to 0.3, at 650 nm) and a shallow one (0.9, at 620
    nm), as the telluric A and B bands of the mocks."""
    return (1.0 - 0.7 * np.exp(-0.5 * ((X - 650.0) / 0.8) ** 2)) * \
        (1.0 - 0.1 * np.exp(-0.5 * ((X - 620.0) / 0.5) ** 2))


def _lines():
    """A few absorption lines away from the bands."""
    t = np.ones_like(X)
    for c in (605.0, 633.0, 671.0, 688.0):
        t *= 1.0 - 0.6 * np.exp(-0.5 * ((X - c) / 0.02) ** 2)
    return t


def _spectrum(trans=None, column=None, corrected=False, seed=1):
    rng = np.random.default_rng(seed)
    flux = _cont() * _lines() * (trans if trans is not None else 1.0)
    sigma = 0.01 * _cont()
    aux = {}
    if column is not None:
        aux["telluric"] = DataColumn(column, au.dimensionless_unscaled)
    data = SpectrumData(
        x=DataColumn(X, au.nm), xmin=DataColumn(X - 0.0025, au.nm),
        xmax=DataColumn(X + 0.0025, au.nm),
        y=DataColumn(flux + sigma * rng.standard_normal(X.size), FLUX),
        dy=DataColumn(sigma, FLUX), aux_cols=aux, z_em=2.0,
        meta={"TELLURIC_CORRECTED": True} if corrected else {})
    return Spectrum(data)


def _estimate(spec):
    return Session("t", None, spec=spec).continuum.estimate_auto().spec


# --- Characterization: what must not change -----------------------------------

def test_a_column_of_ones_leaves_the_continuum_alone():
    without = _estimate(_spectrum())
    ones = _estimate(_spectrum(column=np.ones_like(X)))
    np.testing.assert_array_equal(ones.get_column("cont").value,
                                  without.get_column("cont").value)
    np.testing.assert_array_equal(ones.get_column("abs_mask").value,
                                  without.get_column("abs_mask").value)


def test_a_corrected_flux_ignores_the_column():
    """With ``TELLURIC_CORRECTED`` the flux has no tellurics: the column
    enters neither the normalization nor the estimate."""
    without = _estimate(_spectrum())
    corrected = _estimate(_spectrum(column=_band(), corrected=True))
    np.testing.assert_array_equal(corrected.get_column("cont").value,
                                  without.get_column("cont").value)


# --- The fix (F188) ---------------------------------------------------------------

def test_the_continuum_does_not_follow_a_telluric_band():
    """The flux with the bands and the column: the continuum is the
    intrinsic one across the bands, and the normalization is the continuum
    times the transmission (the bands counted once)."""
    band = _band()
    spec = _estimate(_spectrum(trans=band, column=band))
    ratio = spec.get_column("cont").value / _cont()
    for centre in (620.0, 650.0):
        near = np.abs(X - centre) < 1.0
        assert np.all(np.abs(ratio[near] - 1.0) < 0.01), centre
    np.testing.assert_allclose(spec.norm.value, spec.get_column("cont").value * band)


def test_the_deep_pixels_of_a_band_are_absorbed():
    """Below TELLURIC_MIN_TRANSMISSION the pixels are taken as absorbed:
    the continuum is interpolated across them."""
    from astrocook.core.spectrum_continuum import TELLURIC_MIN_TRANSMISSION
    band = _band()
    spec = _estimate(_spectrum(trans=band, column=band))
    mask = spec.get_column("abs_mask").value.astype(bool)
    assert np.all(mask[band < TELLURIC_MIN_TRANSMISSION])
