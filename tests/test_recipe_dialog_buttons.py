"""The buttons of the reference pane of the expression dialogs (#874): a
column goes into the field the user was writing in, not always into the
expression; in the expression it is inserted at the cursor."""
from PySide6.QtCore import QEvent
from PySide6.QtGui import QFocusEvent
from PySide6.QtWidgets import QApplication

from astrocook.mocks import MockComponent, MockTruth, generate
from astrocook.session.session import Session


def _dialog(name="apply_expression"):
    from astrocook.gui.recipe_dialog import RecipeDialog
    spec = generate(MockTruth(components=[MockComponent("CIV", 2.97, 13.5, 10.0)],
                              lam_min_nm=612.0, lam_max_nm=618.0, dv_kms=2.5,
                              resol=45000.0, snr=30.0, z_em=3.2, seed=1))
    return RecipeDialog("edit", name, Session("s", None, spec=spec))


def _focus(dialog, param):
    widget = dialog.input_widgets[param]
    QApplication.sendEvent(widget, QFocusEvent(QEvent.Type.FocusIn))
    return widget


def test_a_column_goes_into_the_target_column_when_it_has_the_focus(qapp):
    dialog = _dialog()
    target = _focus(dialog, "target_col")
    target.setText("old")
    dialog._insert_text_into_expression("dF")
    assert target.text() == "dF"
    assert dialog.input_widgets["expression"].text() == ""


def test_an_operator_goes_into_the_expression_even_from_the_target(qapp):
    dialog = _dialog()
    _focus(dialog, "target_col")
    dialog._insert_text_into_expression("/")
    assert dialog.input_widgets["target_col"].text() == ""
    assert dialog.input_widgets["expression"].text() == "/"


def test_the_expression_is_built_at_the_cursor(qapp):
    dialog = _dialog("mask_expression")
    expression = _focus(dialog, "expression")
    expression.setText("F / cont")
    expression.setCursorPosition(1)
    dialog._insert_text_into_expression("*")
    dialog._insert_text_into_expression("dF")
    assert expression.text() == "F * dF / cont"
    assert dialog.input_widgets["target_col"].text() == "F"
