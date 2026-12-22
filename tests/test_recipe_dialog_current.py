"""Parameters of the recipe dialogs whose default is '_current_' (F63):
they show the current value of the session, and Run without editing them
changes nothing. Before, the dialog showed "0.0" for the parameters
without an attribute of the same name in the spectrum data, so that Run
renamed the session "0.0", wrote "0.0" into OBJECT and converted the
velocities relative to z = 0."""
import astropy.units as au
import numpy as np
import pytest

from astrocook.session.session import Session
from astrocook.core.structures import DataColumn
from astrocook.mocks import MockComponent, MockTruth, generate


def _session(resol_col=None):
    spec = generate(MockTruth(components=[MockComponent("CIV", 2.97, 13.5, 10.0)],
                              lam_min_nm=612.0, lam_max_nm=618.0, dv_kms=2.5,
                              resol=45000.0, snr=30.0, z_em=3.2, seed=1))
    spec = spec.with_properties(z_em=3.2, object_name="QSO J1234")
    if resol_col is not None:
        import dataclasses
        from astrocook.core.spectrum import Spectrum
        aux = dict(spec._data.aux_cols)
        aux["resol"] = DataColumn(resol_col(len(spec.x)), au.dimensionless_unscaled)
        spec = Spectrum(dataclasses.replace(spec._data, aux_cols=aux))
    return Session("my session", None, spec=spec)


def _run(session, category, name):
    """Open the dialog, press Run without editing; the parameters it sends."""
    from astrocook.gui.recipe_dialog import RecipeDialog
    dialog = RecipeDialog(category, name, session)
    sent = []
    dialog.recipe_requested.connect(lambda cat, rec, params, aliases: sent.append(params))
    dialog.accept()
    return dialog, sent[0]


def test_set_properties_unchanged(qapp):
    session = _session()
    dialog, params = _run(session, "edit", "set_properties")
    assert dialog.input_widgets["name"].text() == "my session"
    assert dialog.input_widgets["object"].text() == "QSO J1234"
    assert dialog.input_widgets["resol"].text() == "45000"
    out = session.edit.set_properties(**params)
    assert out.name == "my session"
    assert out.spec.meta["OBJECT"] == "QSO J1234"
    assert out.spec._data.z_em == pytest.approx(3.2)
    np.testing.assert_allclose(out.spec.resolution(), 45000.0)


def test_set_properties_keeps_a_varying_resolution(qapp):
    session = _session(resol_col=lambda n: np.linspace(40000.0, 50000.0, n))
    dialog, params = _run(session, "edit", "set_properties")
    assert dialog.input_widgets["resol"].text() == ""
    assert "varies" in dialog.input_widgets["resol"].placeholderText()
    assert params["resol"] == "_current_"
    out = session.edit.set_properties(**params)
    np.testing.assert_allclose(out.spec.resolution(), session.spec.resolution())


@pytest.mark.parametrize("name, param", [("x_convert", "z_ref"), ("trim_common", "z_target")])
def test_redshifts_default_to_z_em(qapp, name, param):
    dialog, params = _run(_session(), "edit", name)
    assert float(params[param]) == pytest.approx(3.2)


def test_z_ref_of_an_axis_in_velocity_is_its_own(qapp):
    """An axis in velocity: the z_ref it keeps, not z_em (F84, phase 7-bis,
    B6), so Run without editing converts it back where it was."""
    conv = _session().edit.x_convert(z_ref="2.5", xunit="km/s")
    dialog, params = _run(conv, "edit", "x_convert")
    assert float(params["z_ref"]) == pytest.approx(2.5)


# --- The kinds of the parameters (phase 6-bis, PR 6c) -------------------------

def _window_with(*names):
    from PySide6.QtWidgets import QWidget

    class History:
        def __init__(self, name):
            self.display_name = name
            self.current_state = _session()

    window = QWidget()
    window.session_histories = [History("my session")] + [History(n) for n in names]
    return window


@pytest.mark.parametrize("category, name, param", [
    ("edit", "import_systems", "source_session"), ("flux", "equalize", "reference_session"),
    ("flux", "resample", "target_session"), ("absorbers", "detect_anchor", "sibling_name")])
def test_the_session_buttons_fill_the_session(qapp, category, name, param):
    # F105: the buttons of the sessions wrote into a field 'expression' that
    # these dialogs do not have, and did nothing; detect_anchor had none
    from PySide6.QtWidgets import QPushButton
    from astrocook.gui.recipe_dialog import RecipeDialog
    window = _window_with("blue", "red")
    dialog = RecipeDialog(category, name, _session(), parent=window)
    buttons = [b for b in dialog.findChildren(QPushButton) if "(red)" in b.text()]
    assert len(buttons) == 1
    buttons[0].click()
    assert dialog.input_widgets[param].text() == "red"
    dialog.reject()


def test_the_choices_are_a_list(qapp):
    from PySide6.QtWidgets import QComboBox
    _, sent = _run(_session(), "absorbers", "refit_all")
    assert sent["region_limit"] == "None"
    from astrocook.gui.recipe_dialog import RecipeDialog
    dialog = RecipeDialog("absorbers", "refit_all", _session())
    box = dialog.input_widgets["region_limit"]
    assert isinstance(box, QComboBox)
    assert [box.itemText(i) for i in range(box.count())] == [
        "None", "lya_forest", "all_ly_forest", "red_side"]
    box.setCurrentText("red_side")
    sent = []
    dialog.recipe_requested.connect(lambda cat, rec, params, aliases: sent.append(params))
    dialog.accept()
    assert sent[0]["region_limit"] == "red_side"
