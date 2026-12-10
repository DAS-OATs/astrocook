"""Apply Expression on the axis (#874; refused before, F127): the same
expression transforms λ, λmin and λmax, in the unit of the axis; the new
axis must be finite and increasing, within the edges of its pixels."""
import astropy.units as au
import numpy as np
import pytest

from astrocook.core.spectrum import Spectrum
from astrocook.core.structures import DataColumn, SpectrumData
from astrocook.recipes.errors import RecipeFailed
from astrocook.session.session import Session

FLUX = au.erg / au.cm**2 / au.s / au.nm
C_KMS = 299792.458


@pytest.fixture
def session():
    x = np.arange(380.0, 381.0, 0.02)
    cont = np.ones_like(x)
    spec = Spectrum(SpectrumData(
        x=DataColumn(x, au.nm), xmin=DataColumn(x - 0.01, au.nm),
        xmax=DataColumn(x + 0.01, au.nm), y=DataColumn(cont * 2, FLUX),
        dy=DataColumn(cont * 0.1, FLUX), aux_cols={"cont": DataColumn(cont, FLUX)},
        z_em=2.5))
    return Session("s", None, spec=spec)


@pytest.mark.parametrize("target", ["λ", "lam", "x"])
def test_a_velocity_shift_moves_the_axis_and_its_edges(session, target):
    out = session.edit.apply_expression(target_col=target,
                                        expression=f"λ * (1 + 30 / {C_KMS})")
    factor = 1 + 30 / C_KMS
    spec, old = out.spec, session.spec
    np.testing.assert_allclose(spec.x.value, old.x.value * factor)
    np.testing.assert_allclose(spec.xmin.value, old.xmin.value * factor)
    np.testing.assert_allclose(spec.xmax.value, old.xmax.value * factor)
    assert spec.x.unit == au.nm and spec.xmin.unit == au.nm
    # The flux and the other columns are left as they are
    np.testing.assert_array_equal(spec.y.value, old.y.value)
    np.testing.assert_array_equal(spec.get_column("cont").value,
                                  old.get_column("cont").value)
    assert spec._data.z_em == 2.5
    assert "Apply: x = " in spec.history[-1]


def test_the_unit_is_kept(session):
    # A change of unit is x_convert's: the numbers change, the unit does not
    out = session.edit.apply_expression(target_col="λ", expression="λ + 1")
    assert out.spec.x.unit == au.nm
    np.testing.assert_allclose(out.spec.x.value, session.spec.x.value + 1)


@pytest.mark.parametrize("expression,reason", [
    ("λ * 0 + 1", "not strictly increasing"),
    ("1000 - λ", "not strictly increasing"),
    ("log(λ - 380.5)", "not finite"),
    ("λ + where(λ > 380.505, 0, 0.015)", "do not enclose"),
])
def test_an_invalid_axis_is_refused(session, expression, reason):
    with pytest.raises(RecipeFailed, match=reason):
        session.edit.apply_expression(target_col="λ", expression=expression)
    assert session.spec.x.value[0] == 380.0
