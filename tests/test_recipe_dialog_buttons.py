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


def test_the_sessions_of_resample_are_one_per_row(qapp):
    """F202: tall buttons, one per row, which scroll when they are many; the
    label of the only parameter is above its field."""
    from PySide6.QtWidgets import QFormLayout, QPushButton, QScrollArea, QWidget

    from astrocook.gui.recipe_dialog import SESSIONS_SHOWN, RecipeDialog

    session = _dialog().session

    class History:
        def __init__(self, name):
            self.display_name = name
            self.current_state = session

    for n in (3, SESSIONS_SHOWN + 3):
        parent = QWidget()
        parent.session_histories = [History("s")] + [History(f"other_{i}") for i in range(n)]
        dialog = RecipeDialog("flux", "resample", session, parent)
        dialog.show()
        qapp.processEvents()
        buttons = [b for b in dialog.findChildren(QPushButton) if "(other_" in b.text()]
        assert len(buttons) == n
        assert len({b.x() for b in buttons}) == 1
        assert len({b.y() for b in buttons}) == n
        assert min(b.height() for b in buttons) >= 36
        assert bool(dialog.findChildren(QScrollArea)) == (n > SESSIONS_SHOWN)
        assert (dialog.findChild(QFormLayout).rowWrapPolicy()
                == QFormLayout.RowWrapPolicy.WrapAllRows)
        buttons[1].click()
        assert dialog.input_widgets["target_session"].text() == "other_1"
        dialog.close()


def test_resample_warns_of_a_finer_target(qapp):
    """F205: the warning of oversampling follows the field of the target."""
    from PySide6.QtWidgets import QPushButton, QWidget

    from astrocook.gui.recipe_dialog import RecipeDialog

    def history(name, dv_kms, lam=(612.0, 618.0)):
        spec = generate(MockTruth(components=[], lam_min_nm=lam[0], lam_max_nm=lam[1],
                                  dv_kms=dv_kms, resol=45000.0, snr=30.0, z_em=3.2, seed=1))

        class History:
            display_name = name
            current_state = Session(name, None, spec=spec)
        return History()

    parent = QWidget()
    parent.session_histories = [
        history("s", 2.5), history("finer", 1.0), history("coarser", 5.0),
        history("same", 2.5),
        # Fewer pixels than the spectrum, but narrower ones
        history("short", 1.0, (614.0, 615.0)),
        history("elsewhere", 1.0, (700.0, 706.0))]
    session = parent.session_histories[0].current_state
    dialog = RecipeDialog("flux", "resample", session, parent)
    dialog.show()
    warning = dialog.oversample_warning_label
    field = dialog.input_widgets["target_session"]
    assert not warning.isVisible()
    for name, shown in [("finer", True), ("coarser", False), ("short", True),
                        ("same", False), ("finer", True), ("elsewhere", False),
                        ("s", False), ("no such session", False), ("", False)]:
        field.setText(name)
        qapp.processEvents()
        assert warning.isVisible() == shown, name
        assert dialog.height() == dialog.sizeHint().height(), name
    # The button of a session of the list
    next(b for b in dialog.findChildren(QPushButton) if "(finer)" in b.text()).click()
    assert warning.isVisible()
    # A target already chosen when the dialog opens (the caller of the dialog
    # fills the field before it is shown)
    opened = RecipeDialog("flux", "resample", session, parent)
    opened.input_widgets["target_session"].setText("finer")
    opened.show()
    assert opened.oversample_warning_label.isVisible()
