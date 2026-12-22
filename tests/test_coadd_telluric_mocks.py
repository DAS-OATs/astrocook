"""Co-add carries the column ``telluric`` (F190), on mocks: the exposures of
one object, each with its own tellurics, noise and flux scale. The rule is
the one of the mocks of a combined spectrum (F189, ``mocks/generate.py``):
the transmissions with the weights and the rejection of the flux.

In a file of its own because the mocks with tellurics are not in the 2.8.x
line; the tests of the rule without mocks are in ``test_spectrum_combine.py``.
"""
import astropy.units as au
import numpy as np
import pytest

from astrocook.core.spectrum_operations import compute_flux_scaling
from astrocook.core.telluric import TELLURIC_COLUMN
from astrocook.mocks import MockTruth, TelluricExposures, TelluricModel, generate

DV = 5.0
#: Airmass, PWV and shift of the tellurics, S/N and flux scale of each
#: exposure: the scales far apart, as spectra that are not flux-calibrated
EXPOSURES = [(1.0, 2.0, -20.0, 40.0, 1.0), (1.4, 4.0, 0.0, 60.0, 30.0),
             (1.8, 6.0, 25.0, 30.0, 0.02)]


def _exposure(i, airmass, pwv, shift, snr, scale):
    truth = MockTruth(components=[], lam_min_nm=685.0, lam_max_nm=700.0, dv_kms=DV,
                      resol=30000.0, snr=snr, z_em=3.5, seed=i + 1, oversample=2,
                      noise_floor=0.2,
                      telluric_exposures=TelluricExposures(
                          (TelluricModel(airmass, pwv, shift),), column=True,
                          column_residual=0.0))
    return generate(truth).scale_flux(scale)


@pytest.fixture(scope="module")
def exposures():
    return [_exposure(i, *e) for i, e in enumerate(EXPOSURES)]


def _coadd(specs, **kwargs):
    """On the pixels of the inputs, so that the rule can be applied pixel by
    pixel."""
    first = specs[0]
    new = first.coadd(specs[1:], first.xmin[0], None, DV * au.km / au.s, **kwargs)
    n = len(first.x)
    np.testing.assert_allclose(new.x.value[:n - 1], first.x.value[:-1], rtol=1e-6)
    return new


def _scaled(specs):
    """The fluxes, errors and transmissions, scaled to the first spectrum."""
    ref = specs[0]
    scales = [1.0] + [compute_flux_scaling(ref.x.value, ref.y.value, s.x.value, s.y.value,
                                           order=0) for s in specs[1:]]
    return (np.array([s.y.value * k for s, k in zip(specs, scales, strict=True)]),
            np.array([s.dy.value * k for s, k in zip(specs, scales, strict=True)]),
            np.array([s.get_column(TELLURIC_COLUMN).value for s in specs]))


def _mean(values, ivar):
    return (ivar * values).sum(axis=0) / ivar.sum(axis=0)


INNER = slice(1, -2)


def test_coadded_telluric_is_the_transmission_of_the_combined_flux(exposures):
    new = _coadd(exposures, kappa=None, equalize_order=0)
    y, dy, trans = _scaled(exposures)
    n = y.shape[1]
    column = new.get_column(TELLURIC_COLUMN).value[:n]
    np.testing.assert_allclose(new.y.value[:n][INNER], _mean(y, dy**-2)[INNER], rtol=2e-3)
    np.testing.assert_allclose(column[INNER], _mean(trans, dy**-2)[INNER], rtol=2e-3)
    assert np.nanmin(column) < 0.5

    # The flux is the continuum times the column within the noise, on the
    # telluric lines too
    cont = exposures[0].get_column("cont").value
    pull = ((new.y.value[:n] - cont * column) / new.dy.value[:n])[INNER]
    deep = column[INNER] < 0.8
    assert np.std(pull) == pytest.approx(1.0, abs=0.15)
    assert np.std(pull[deep]) == pytest.approx(1.0, abs=0.25)

    # The case of the user: the tellurics stacked apart, with the errors as
    # they are before the scaling, are not the transmission of this flux
    apart = _mean(trans, np.array([s.dy.value for s in exposures])**-2)
    pull_apart = ((new.y.value[:n] - cont * apart) / new.dy.value[:n])[INNER]
    assert np.std(pull_apart[deep]) > 2.0


def test_coadded_telluric_follows_the_clipping(exposures):
    # A spike on a telluric line of one exposure: its transmission is
    # rejected with its flux
    trans = [s.get_column(TELLURIC_COLUMN).value for s in exposures]
    pixel = 5 + int(np.argmax(np.abs(trans[1] - trans[0])[5:-5]))
    spiked = exposures[1]
    y = spiked.y.value.copy()
    y[pixel] += 1000.0 * spiked.dy.value[pixel]
    specs = [exposures[0], spiked.update_column("y", y * spiked.y.unit), exposures[2]]

    new = _coadd(specs, kappa=50.0, equalize_order=0)
    y_s, dy_s, t_s = _scaled(specs)
    ivar = dy_s**-2
    ivar[1, pixel] = 0.0
    n = y_s.shape[1]
    column = new.get_column(TELLURIC_COLUMN).value[:n]
    np.testing.assert_allclose(new.y.value[:n][INNER], _mean(y_s, ivar)[INNER], rtol=5e-3)
    np.testing.assert_allclose(column[INNER], _mean(t_s, ivar)[INNER], rtol=5e-3)
    assert abs(column[pixel] - _mean(t_s, dy_s**-2)[pixel]) > 0.02
