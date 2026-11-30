"""The message box of Astrocook, with its logo: the one function that builds
it, for the main window (``MainWindow._show_custom_message``) and for the
places where there is no window yet (the questions of the command line)."""
import html
import os

from PySide6.QtCore import Qt
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import QCheckBox, QMessageBox, QTextEdit

from astrocook.core.utils import resource_path


def plain(text) -> str:
    """``text`` as it must be given to the box, whose text is HTML: for an
    exception, a file name or a number the user typed (``<`` and ``&`` shown
    as written)."""
    return html.escape(str(text))


def show_custom_message(parent, title, header, text, icon_name="icon_3d_HR.png",
                         buttons=QMessageBox.StandardButton.Ok, 
                         default_btn=None, 
                         checkbox_text=None,
                         detailed_text=None,
                         button_texts=None):
    """The message box of Astrocook (its logo, a bold header above the text),
    shown modal. Returns the button pressed, and with ``checkbox_text`` the
    pair (button, checked). Without a window (the command line, before the
    main window exists) ``parent`` is None. The window's
    ``_show_custom_message`` is this function with the window as parent."""
    msg_box = QMessageBox(parent)
    msg_box.setWindowTitle(title)

    # Convert standard \n line breaks to HTML <br> tags
    formatted_body = text.replace('\n', '<br>')

    formatted_text = (
        f"<p style='font-size: 13pt; font-weight: bold; margin: 0px;'>{header}</p>"
        f"<p style='font-size: 12pt; font-weight: normal; margin-top: 8px;'>{formatted_body}</p>"
    )
    msg_box.setText(formatted_text)

    try:
        icon_path = resource_path(os.path.join("assets", icon_name))
        pixmap = QPixmap(icon_path)
        if not pixmap.isNull():
            pixmap = pixmap.scaled(64, 64, Qt.KeepAspectRatio, Qt.SmoothTransformation)
            msg_box.setIconPixmap(pixmap)
    except OSError:
        msg_box.setIcon(QMessageBox.Icon.Information)

    msg_box.setStandardButtons(buttons)
    for button, label in (button_texts or {}).items():
        msg_box.button(button).setText(label)
    if default_btn:
        msg_box.setDefaultButton(default_btn)

    msg_box.setWindowModality(Qt.WindowModal)

    msg_box.setStyleSheet("""
        QLabel { padding-top: 10px; }
        QCheckBox { margin-top: 10px; font-size: 12pt; }
    """)

    # --- Permanently visible scrollable box ---
    if detailed_text:
        details_box = QTextEdit(msg_box)
        details_box.setReadOnly(True)
        details_box.setPlainText(detailed_text)
        details_box.setMinimumWidth(500)
        details_box.setMinimumHeight(200)
        details_box.setMaximumHeight(400)
        # Add some spacing above it and a slightly darker background to inset it
        #details_box.setStyleSheet("""
        #    QTextEdit {
        #        font-family: monospace; 
        #        margin-top: 15px; 
        #        background-color: #f4f5f7;
        #        border: 1px solid #dcdcdc;
        #        border-radius: 5px;
        #        padding: 5px;
        #    }
        #    QScrollBar:vertical {
        #        border: none;
        #        background: transparent;
        #        width: 10px;
        #        margin: 2px;
        #    }
        #    QScrollBar::handle:vertical {
        #        background: #c1c1c1;
        #        min-height: 30px;
        #        border-radius: 4px;
        #    }
        #    QScrollBar::handle:vertical:hover {
        #        background: #a8a8a8;
        #    }
        #    QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical {
        #        height: 0px; /* Hides the ugly up/down arrow buttons */
        #    }
        #    QScrollBar::add-page:vertical, QScrollBar::sub-page:vertical {
        #        background: none; /* Removes the dark background track */
        #    }
        #""")

        # Set the monospace font natively without invoking the CSS engine
        font = details_box.font()
        font.setFamily("monospace")
        details_box.setFont(font)

        # Inject it into the QMessageBox's internal grid layout
        grid = msg_box.layout()
        # Add it at the bottom, spanning all columns
        grid.addWidget(details_box, grid.rowCount(), 0, 1, grid.columnCount())

    # Add Checkbox if requested
    cb = None
    if checkbox_text:
        cb = QCheckBox(checkbox_text)
        msg_box.setCheckBox(cb)

    ret = msg_box.exec()

    if cb:
        return ret, cb.isChecked()
    return ret
