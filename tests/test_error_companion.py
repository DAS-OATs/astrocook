"""The error array in a file of its own (X.fits and Xe.fits, the output of
XSHOOTER_REDUCE): the loader of 1D images with a linear WCS, the pairing of
the two files (explicit with ``error_file=``, proposed by the name in the
window). The files are synthetic copies of the layout of a real X-Shooter NIR
spectrum (log10 wavelength in Angstrom, no units, 554 cards of header)."""
import numpy as np
import pytest
from astropy.io import fits
from PySide6.QtWidgets import QMessageBox

from astrocook.io import error_companion, loaders
from astrocook.session.session import load_session_from_file

from test_gui_follow import _new_window

N = 200


def _write(path, data, crval=3.992077, cdelt=1.4486e-5, **extra):
    h = fits.PrimaryHDU(np.asarray(data, dtype=">f4"))
    h.header["CRVAL1"] = crval
    h.header["CDELT1"] = cdelt
    h.header["CRPIX1"] = 1
    h.header["CTYPE1"] = "LINEAR"
    h.header["INSTRUME"] = "XSHOOTER"
    for k, v in extra.items():
        h.header[k] = v
    h.writeto(path, overwrite=True)


@pytest.fixture
def pair(tmp_path):
    rng = np.random.default_rng(1)
    err = np.full(N, 0.1)
    err[[0, 50]] = 0.0           # pixels without data, as in the real files
    flux = rng.normal(1.0, 0.1, N)
    flux[[0, 50]] = 0.0
    flux[100] = -0.2             # noise below zero, as in a real spectrum
    _write(tmp_path / "QSO_NIR.fits", flux)
    _write(tmp_path / "QSO_NIRe.fits", err)
    return tmp_path / "QSO_NIR.fits", tmp_path / "QSO_NIRe.fits", flux


def test_detected_as_image(pair):
    assert loaders.detect_file_format(str(pair[0])) == "fits_image_1d"
    assert loaders.detect_file_format(str(pair[1])) == "fits_image_1d"


def test_flux_alone_has_wavelength_and_no_error(pair):
    d = loaders.load_fits_image_1d(str(pair[0]))
    x = 10 ** (3.992077 + np.arange(N) * 1.4486e-5)
    np.testing.assert_allclose(d.x.value, x / 10)          # nm
    assert str(d.x.unit) == "nm"
    assert np.all(d.dy.value == 0)
    assert d.meta["ORIGIN"] == "fits_image_1d_loader"
    assert "ERRFILE" not in d.meta


def test_error_file_zero_pixels_are_masked(pair):
    d = loaders.load_fits_image_1d(str(pair[0]), error_file=str(pair[1]))
    assert d.meta["ERRFILE"] == "QSO_NIRe.fits"
    assert np.isinf(d.dy.value[[0, 50]]).all()
    assert np.all(d.dy.value[1:50] == pytest.approx(0.1))
    assert d.y.value.shape == d.dy.value.shape == (N,)


def test_error_file_checks(pair, tmp_path):
    flux, err, _ = pair
    _write(tmp_path / "short.fits", np.ones(N - 1))
    with pytest.raises(ValueError, match="not its error"):
        loaders.load_fits_image_1d(str(flux), error_file=str(tmp_path / "short.fits"))
    _write(tmp_path / "other.fits", np.ones(N), crval=3.8)
    with pytest.raises(ValueError, match="wavelength scale"):
        loaders.load_fits_image_1d(str(flux), error_file=str(tmp_path / "other.fits"))
    # flux and error exchanged: the "error" has negative values
    with pytest.raises(ValueError, match="negative"):
        loaders.load_fits_image_1d(str(err), error_file=str(flux))


def test_linear_wavelength_with_unit(tmp_path):
    _write(tmp_path / "a.fits", np.ones(10), crval=1.0, cdelt=0.001, CUNIT1="um")
    d = loaders.load_fits_image_1d(str(tmp_path / "a.fits"))
    assert d.x.value[0] == pytest.approx(1000.0)            # nm
    _write(tmp_path / "b.fits", np.ones(10), crval=5000.0, cdelt=0.5)
    d = loaders.load_fits_image_1d(str(tmp_path / "b.fits"))
    assert d.x.value[0] == pytest.approx(500.0)
    _write(tmp_path / "c.fits", np.ones(10), crval=1.0, cdelt=0.001)
    with pytest.raises(ValueError, match="unit of the wavelength"):
        loaders.load_fits_image_1d(str(tmp_path / "c.fits"))


def test_find_companions(pair, tmp_path):
    flux, err, _ = pair
    assert error_companion.find_error_companion(str(flux)) == str(err)
    assert error_companion.find_flux_companion(str(err)) == str(flux)
    assert error_companion.find_error_companion(str(err)) is None
    # same name but another size: not a companion
    _write(tmp_path / "B.fits", np.ones(N))
    _write(tmp_path / "B_err.fits", np.ones(N + 5))
    assert error_companion.find_error_companion(str(tmp_path / "B.fits")) is None


def test_pair_selection(pair, tmp_path):
    flux, err, _ = pair
    _write(tmp_path / "other.fits", np.ones(N))
    paths = [str(err), str(flux), str(tmp_path / "other.fits")]
    left, errors = error_companion.pair_selection(paths)
    assert left == [str(flux), str(tmp_path / "other.fits")]
    assert errors == {str(flux): str(err)}


def test_session_with_error_file(pair):
    s = load_session_from_file(str(pair[0]), "q", None, "auto", error_file=str(pair[1]))
    dy = s.spec.dy.value
    assert np.isinf(dy[0]) and dy[10] == pytest.approx(0.1)
    # a format that has no separate error is refused, not ignored
    assert load_session_from_file(str(pair[0]), "q", None, "generic_spectrum",
                                  error_file=str(pair[1])) == 0


def _answer(win, monkeypatch, button):
    """The window asks with its own message box (the one with the logo)."""
    asked = []

    def message(title, header, text, *a, **k):
        asked.append(text)
        return button
    monkeypatch.setattr(win, "_show_custom_message", message)
    return asked


def test_window_proposes_the_companion(qtbot, monkeypatch, tmp_path, pair):
    win = _new_window(qtbot, monkeypatch, tmp_path)
    asked = _answer(win, monkeypatch, QMessageBox.StandardButton.Yes)
    win.open_files([str(pair[0])])
    assert len(asked) == 1 and "QSO_NIRe.fits" in asked[0]
    assert np.isinf(win.active_history.current_state.spec.dy.value[0])


def test_window_user_refuses(qtbot, monkeypatch, tmp_path, pair):
    win = _new_window(qtbot, monkeypatch, tmp_path)
    _answer(win, monkeypatch, QMessageBox.StandardButton.No)
    win.open_files([str(pair[0])])
    assert np.all(win.active_history.current_state.spec.dy.value == 0)


def test_window_error_file_alone_opens_the_flux(qtbot, monkeypatch, tmp_path, pair):
    win = _new_window(qtbot, monkeypatch, tmp_path)
    asked = _answer(win, monkeypatch, QMessageBox.StandardButton.Yes)
    win.open_files([str(pair[1])])
    assert len(asked) == 1
    spec = win.active_history.current_state.spec
    assert np.isinf(spec.dy.value[0]) and spec.y.value[1] != 0.1


def test_window_both_selected_no_question(qtbot, monkeypatch, tmp_path, pair):
    win = _new_window(qtbot, monkeypatch, tmp_path)
    asked = _answer(win, monkeypatch, QMessageBox.StandardButton.No)
    win.open_files([str(pair[0]), str(pair[1])])
    assert asked == []
    assert len(win.session_histories) == 1
    assert np.isinf(win.active_history.current_state.spec.dy.value[0])


def test_resolve_error_files_asks_for_a_single_file(pair):
    """The command line uses the same function as the window: one file only
    gets the question, in both directions; both files, none."""
    flux, err, _ = pair
    asked = []

    def ask(title, header, text):
        asked.append(title)
        return True
    assert error_companion.resolve_error_files([str(flux)], ask) == (
        [str(flux)], {str(flux): str(err)})
    assert error_companion.resolve_error_files([str(err)], ask) == (
        [str(flux)], {str(flux): str(err)})
    assert asked == ["Error array found", "Flux file found"]
    asked.clear()
    assert error_companion.resolve_error_files([str(flux), str(err)], ask)[1] \
        == {str(flux): str(err)}
    assert asked == []
    # refused: opened alone
    assert error_companion.resolve_error_files(
        [str(flux)], lambda *a: False) == ([str(flux)], {})


def test_files_that_are_not_images_are_left_alone(tmp_path):
    """An archive, a text file with a .fits name, a binary one: no companion,
    no warning (warnings are errors in the tests)."""
    from test_gui_smoke import SESSION_FILE
    bad = tmp_path / "bad.fits"
    bad.write_text("not a spectrum")
    binary = tmp_path / "binary.fits"
    binary.write_bytes(bytes(range(256)) * 20)
    for p in (SESSION_FILE, bad, binary):
        assert error_companion.find_error_companion(str(p)) is None
        assert error_companion.find_flux_companion(str(p)) is None
        assert not error_companion.is_fits_image_1d(str(p))


def test_the_question_has_the_logo_with_and_without_a_window(qtbot, monkeypatch):
    """The command line asks before the window exists: the same message box
    (logo, bold header) as the window's, from the one function."""
    from astrocook.gui import message_box
    seen = {}

    def exec_(self):
        seen["logo"] = not self.iconPixmap().isNull()
        seen["text"] = self.text()
        seen["parent"] = self.parent()
        return QMessageBox.StandardButton.Yes
    monkeypatch.setattr(QMessageBox, "exec", exec_)
    yes = QMessageBox.StandardButton.Yes
    assert message_box.show_custom_message(
        None, "Error array found", "Read it?", "Xe.fits looks like...",
        buttons=yes | QMessageBox.StandardButton.No) == yes
    assert seen["logo"] and "Read it?" in seen["text"] and seen["parent"] is None


def test_no_plain_message_boxes_left_in_the_gui():
    """Every message of the GUI is the box of Astrocook (``show_custom_message``,
    with its logo): no ``QMessageBox.warning/critical/information/question``
    is left in ``gui/`` (F181, 30 November 2026)."""
    import pathlib
    import re
    gui = pathlib.Path(__file__).parent.parent / "astrocook" / "gui"
    pattern = re.compile(r"QMessageBox\.(warning|critical|information|question)\(")
    offenders = [f"{p.name}:{i + 1}" for p in gui.glob("*.py")
                 for i, line in enumerate(p.read_text().splitlines())
                 if pattern.search(line)]
    assert offenders == []
