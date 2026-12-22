import logging
from typing import Any, Dict, Optional, Set, cast
import html
import webbrowser
import astropy.units as au
import numpy as np
from PySide6.QtWidgets import (
    QDialog, QFormLayout, QFrame, QGridLayout, QLabel, QLineEdit, QCheckBox,
    QPushButton, QDialogButtonBox, QWidget, QComboBox, QMessageBox, QVBoxLayout, QApplication,
    QFileDialog, QHBoxLayout, QScrollArea, QLayout
)
from PySide6.QtGui import QIntValidator, QDoubleValidator
from PySide6.QtCore import Qt, QLocale, Signal, QEvent

from astrocook.gui.message_box import plain, show_custom_message
from astrocook.core.column_names import display_columns, is_core_column
from astrocook.session.session import Session
from astrocook.recipes.registry import get_recipe
from .theme import (ACCENT, BUTTON_BACKGROUND, BUTTON_BORDER, BUTTON_PRESSED, DANGER, FOCUS_BORDER,
                    INPUT_BORDER, WARNING, themed)

logger = logging.getLogger(__name__)

#: Width of the labels of the parameters (points): they wrap within it
LABEL_WIDTH = 340
#: Width of the description of the recipe (points), the label and the field
DIALOG_TEXT_WIDTH = LABEL_WIDTH + 260
#: Height of the buttons that choose a session, and how many are shown
#: before their list scrolls
SESSION_BUTTON_HEIGHT = 36
SESSIONS_SHOWN = 6
#: Width of the texts of a dialog whose labels are above their fields
STACKED_WIDTH = 480

class RecipeDialog(QDialog):
    """
    A dynamic dialog box for configuring and running Astrocook V2 recipes.
    """

    recipe_requested = Signal(str, str, dict, dict)

    def __init__(self, recipe_category: str, recipe_name: str,
                 session: Session, parent=None, param_docs: Optional[dict] = None):
        """``param_docs`` replaces the descriptions of some parameters in
        this dialog only (e.g. the number of values that Equalize and
        Stitch expects); the registry is not changed (F79)."""
        super().__init__(parent)
        self._param_docs = dict(param_docs or {})
        self.recipe_category = recipe_category
        self.recipe_name = recipe_name
        self.session = session
        self.parent_window = parent 

        self.input_widgets: Dict[Any, Any] = {}
        self._current_params: Set[Any] = set()  # parameters whose default is "_current_"
        self._last_focused_widget = None
                
        # 1. Operators 
        self.operator_list = ["+", "-", "*", "/", "**"]
        # 2. Functions 
        self.function_list = ["log", "log10", "exp", "sqrt", "abs",]
        # 3. Booleans 
        self.boolean_list = ['&', '|', '~', '(', ')']
        # 4. Session alias map
        self.session_alias_map = self._build_alias_map()

        try:
            self.schema = get_recipe(recipe_category, recipe_name)
        except KeyError as e:
            logger.error(f"There is no description of the recipe {recipe_category}.{recipe_name}: {e}")
            self.schema = None  # type: ignore[assignment]  # no description of the recipe: the dialog stops at `if not self.schema`

        self._apply_styles()
        self._setup_ui()

    def _apply_styles(self):
        """Applies consistent rounded styling to inputs and helper buttons only."""
        pal = QApplication.palette()
        text_col = pal.color(pal.ColorRole.Text).name()
        base_col = pal.color(pal.ColorRole.Base).name()
        btn_col = pal.color(pal.ColorRole.Button).name()
        
        self.setStyleSheet(f"""
            /* Input Fields */
            QLineEdit, QComboBox {{
                padding: 4px;
                border-radius: 6px;
                background-color: {base_col};
                color: {text_col};
                border: 1px solid {themed(INPUT_BORDER)};
            }}
            QLineEdit:focus, QComboBox:focus {{
                {FOCUS_BORDER}
            }}
            
            /* Reference Pane Frame */
            QFrame#ReferencePane {{
                background-color: {base_col}; 
                border: 1px solid {themed(INPUT_BORDER)};
                border-radius: 8px;
            }}

            /* Helper Buttons (Specific to the pane ONLY) */
            QFrame#ReferencePane QPushButton {{
                background-color: {btn_col};
                border: 1px solid {themed(INPUT_BORDER)};
                border-radius: 6px;
                padding: 4px 8px;
                min-width: 20px;
            }}
            QFrame#ReferencePane QPushButton:hover {{
                background-color: {themed(BUTTON_BACKGROUND)};
                border: 1px solid {themed(BUTTON_BORDER)};
            }}
            QFrame#ReferencePane QPushButton:pressed {{
                background-color: {themed(BUTTON_PRESSED)};
            }}

            QLabel {{ margin-right: 5px; }}
        """)

    def _get_available_columns(self) -> list[str]:
        if not self.session or not self.session.spec:
            return []
        try:
            return display_columns(self.session.spec.t.colnames)
        except AttributeError:
            return []
            
    def _build_alias_map(self) -> dict:
        alias_map = {}
        s_index = 1
        if self.parent_window and hasattr(self.parent_window, 'session_histories'):
            current_session_name = self.session.name
            for hist in self.parent_window.session_histories:
                if hist.display_name != current_session_name:
                    alias = f"s{s_index}"
                    alias_map[alias] = hist.display_name
                    s_index += 1
        return alias_map

    def eventFilter(self, source, event):
        if event.type() == QEvent.FocusIn:
            if isinstance(source, QLineEdit) and source in self.input_widgets.values():
                self._last_focused_widget = source
        return super().eventFilter(source, event)

    def _setup_ui(self):
        """Creates the dialog's layout and widgets."""
        if not self.schema:
            from PySide6.QtCore import QTimer
            QTimer.singleShot(0, self.reject)
            return

        self.setWindowTitle(f"Recipe: {self.schema.title}")
        main_layout = QVBoxLayout(self)
        main_layout.setSpacing(15) 

        # Resample has one parameter: its label above the field, both as wide
        # as the description and the list of sessions below (F202)
        stacked = self.recipe_name == 'resample'

        # 1. Description
        if self.schema.details:
            desc_label = QLabel(self.schema.details)
            desc_label.setWordWrap(True)
            desc_label.setMaximumWidth(DIALOG_TEXT_WIDTH)
            if stacked:
                # A fixed width: the height of the wrapped text, and of the
                # dialog, comes out right
                desc_label.setFixedWidth(STACKED_WIDTH)
            main_layout.addWidget(desc_label)

        # 2. Parameters Form
        form_widget = QWidget()
        form_layout = QFormLayout(form_widget)
        if stacked:
            form_layout.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapAllRows)
            form_layout.setFieldGrowthPolicy(
                QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
            form_layout.setContentsMargins(0, 0, 0, 0)
        
        params = self.schema.params
        if not params:
            form_layout.addRow(QLabel("This recipe takes no parameters."))
        else:
            for param in params:
                if param.gui_hidden: continue
                
                param_name = param.name
                param_type = param.type
                param_doc = self._param_docs.get(param_name, param.doc)
                # A required parameter (a default None that is not a value,
                # e.g. z of Add component; phase 6-quater, PR 10) starts empty
                param_default = ("" if param.default is None and not param.optional
                                 else str(param.default))

                is_current = param_default == "_current_"
                current_hint = ""
                if is_current:
                    param_default, current_hint = self._current_value(param_name)

                # The descriptions are sentences (phase 6-bis, PR 6a): the
                # label wraps, so that the dialog keeps a reasonable width
                label = QLabel(f"{param_doc.rstrip('.')}:")
                label.setWordWrap(True)
                label.setFixedWidth(STACKED_WIDTH if stacked else LABEL_WIDTH)
                # As rich text, which Qt wraps (a plain one is one line)
                tooltip = f"<p>{html.escape(param_doc)}</p>"
                label.setToolTip(tooltip)

                widget = None
                
                if param.choices:
                    # The values allowed, as a list (phase 6-bis, PR 6c)
                    widget = QComboBox(); widget.addItems(list(param.choices))
                    widget.setCurrentText(param_default)
                elif param_type == str or (param_type in (int, float)
                                         and (param.optional or param.allow_nan)):
                    # A number that can be None or NaN: no validator, which
                    # would not let the user write 'None' or 'nan'
                    widget = QLineEdit(param_default); widget.setMinimumWidth(200)
                elif param_type == int:
                    widget = QLineEdit(param_default); widget.setValidator(QIntValidator()); widget.setMinimumWidth(200)
                elif param_type == float:
                    widget = QLineEdit(param_default); val = QDoubleValidator(); val.setLocale(QLocale.C); widget.setValidator(val); widget.setMinimumWidth(200)
                elif param_type == bool:
                    def_c = param.default
                    if isinstance(def_c, str): def_c = def_c.lower() == 'true'
                    # The text in the label, which wraps (that of a check
                    # box does not)
                    widget = QCheckBox(); widget.setChecked(def_c)
                else:
                    widget = QLineEdit(param_default)

                widget.setToolTip(tooltip)
                if is_current and isinstance(widget, QLineEdit):
                    # Left empty, the parameter keeps its current value (F63)
                    widget.setPlaceholderText(current_hint or "current value")
                    self._current_params.add(param_name)

                if widget:
                    self.input_widgets[param_name] = widget
                    if param_name == 'file_path' and isinstance(widget, QLineEdit):
                        # A file chosen with a Browse button (Import Model,
                        # phase 7-ter, T2), or written in the field
                        form_layout.addRow(label, self._file_field(widget))
                    else:
                        form_layout.addRow(label, widget)
                    
                    if isinstance(widget, QLineEdit):
                        widget.installEventFilter(self)
                        if self._last_focused_widget is None:
                            self._last_focused_widget = widget

        if self.recipe_name == 'resample':
            self.oversample_warning_label = QLabel(
                "⚠️ Warning: Target grid is finer. This will oversample the data.")
            self.oversample_warning_label.setTextFormat(Qt.TextFormat.PlainText)
            self.oversample_warning_label.setWordWrap(True)
            self.oversample_warning_label.setFixedWidth(STACKED_WIDTH)
            self.oversample_warning_label.setStyleSheet(f"color: {themed(WARNING)};")
            self.oversample_warning_label.setVisible(False)
            form_layout.addRow(self.oversample_warning_label)
            # Typed, chosen with a button of the list, or filled in by the
            # caller of the dialog
            target = self.input_widgets['target_session']
            target.textChanged.connect(self._check_oversample)
            self._check_oversample(target.text())

        main_layout.addWidget(form_widget)

        # Trigger Helper Pane
        if (self.recipe_name in ("export_ascii", "apply_expression", "mask_expression", "split", "delete")
                or self._session_param() is not None):
            self._setup_usability_pane(main_layout) 

        # 3. Buttons
        button_box = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel | QDialogButtonBox.Help)
        button_box.button(QDialogButtonBox.Ok).setText("Run") 
        button_box.accepted.connect(self.accept) 
        button_box.rejected.connect(self.reject) 
        button_box.helpRequested.connect(self._show_help) 
        main_layout.addWidget(button_box)

    def _file_field(self, line_edit: QLineEdit) -> QWidget:
        """The field of a file with its Browse button."""
        container = QWidget()
        layout = QHBoxLayout(container)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(line_edit)
        button = QPushButton("Browse...")
        button.setObjectName("BrowseButton")
        button.clicked.connect(lambda: self._browse_file(line_edit))
        layout.addWidget(button)
        self.browse_button = button
        return container

    def _browse_file(self, line_edit: QLineEdit):
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Select the File", line_edit.text(),
            "Tables (*.dat *.txt *.csv *.ecsv *.fits *.fit *.json);;All Files (*)")
        if file_path:
            line_edit.setText(file_path)
        # The dialog back in front (Guido, T2: it stayed behind the main
        # window, as if the recipe had already run)
        self.raise_()
        self.activateWindow()

    def _session_list_area(self, buttons: QWidget) -> QWidget:
        """``buttons``, the list of the sessions, scrollable if there are
        more than :data:`SESSIONS_SHOWN`."""
        if len(self.session_alias_map) <= SESSIONS_SHOWN:
            return buttons
        area = QScrollArea()
        area.setWidgetResizable(True)
        area.setFrameShape(QFrame.Shape.NoFrame)
        area.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        area.setWidget(buttons)
        area.setFixedHeight(SESSIONS_SHOWN * (SESSION_BUTTON_HEIGHT + 6))
        # No horizontal bar: the area is as wide as the longest name
        area.setMinimumWidth(buttons.sizeHint().width()
                             + area.verticalScrollBar().sizeHint().width())
        return area

    def _session_param(self):
        """The parameter of the recipe that names an open session, or None."""
        return next((p for p in self.schema.params if p.kind == 'session'), None)

    def _setup_usability_pane(self, main_layout):
        available_cols = self._get_available_columns()
        
        ref_container = QFrame(self)
        ref_container.setObjectName("ReferencePane")
        ref_container.setFrameShape(QFrame.StyledPanel) 
        ref_layout = QVBoxLayout(ref_container)
        ref_layout.setSpacing(12) # Increased spacing for clarity
        ref_layout.setContentsMargins(10, 10, 10, 10)

        # --- DEDICATED EXPORT ASCII VIEW ---
        if self.recipe_name == "export_ascii":
            caption = QLabel(
                "Choose the entire structure or individual columns."
            )
            caption.setWordWrap(True)
            caption.setTextFormat(Qt.RichText)
            ref_layout.addWidget(caption)

            # --- SPEC SECTION (Dynamic) ---
            ref_layout.addWidget(QLabel("<b>Spectrum (spec):</b><br><small><i>Exported tables include wavelength ('x') by default.</i></small>"))
            spec_grid = QGridLayout()
            spec_grid.setSpacing(4)
            
            btn_spec_all = QPushButton("spec (all)")
            btn_spec_all.setStyleSheet(f"font-weight: bold; color: {ACCENT};")
            # Helper to select all current spec columns
            btn_spec_all.clicked.connect(lambda: self._insert_text_into_expression(", ".join(available_cols)))
            spec_grid.addWidget(btn_spec_all, 0, 0)

            # Map all dynamic columns from the spectrum (excluding 'x' which is auto-added)
            # available_cols is already defined at the top of this method
            spec_cols = [c for c in available_cols if c != 'x']
            for i, col in enumerate(spec_cols):
                btn = QPushButton(col)
                btn.clicked.connect(lambda checked=False, t=col: self._insert_text_into_expression(t))
                spec_grid.addWidget(btn, (i+1)//4, (i+1)%4)
            
            ref_layout.addLayout(spec_grid)

            # --- SYSTEMS SECTION (Dynamic) ---
            ref_layout.addSpacing(5)
            ref_layout.addWidget(QLabel("<b>System List (systems):</b><br><small><i>Exported tables include transitions and redshift ('z') by default.</i></small>"))
            syst_grid = QGridLayout()
            syst_grid.setSpacing(4)
            
            btn_syst_all = QPushButton("systems (all)")
            btn_syst_all.setStyleSheet(f"font-weight: bold; color: {themed(WARNING)};")
            btn_syst_all.clicked.connect(lambda: self._insert_text_into_expression("systems"))
            syst_grid.addWidget(btn_syst_all, 0, 0)

            # Extract colnames from the SystemList table
            if self.session.systs:
                syst_available = self.session.systs.t.colnames
                # Exclude internal/contextual columns already handled by 'systems (all)'
                syst_params = [c for c in syst_available if c not in ['id', 'series', 'func']]
                for i, col in enumerate(syst_params):
                    btn = QPushButton(col)
                    btn.clicked.connect(lambda checked=False, t=col: self._insert_text_into_expression(t))
                    syst_grid.addWidget(btn, (i+1)//4, (i+1)%4)

            ref_layout.addLayout(syst_grid)
            
            main_layout.addWidget(ref_container)
            return

        # --- BLOCK 1: SESSION SELECTION ---
        # For every recipe with a parameter that names a session (the key
        # 'kind' of the registry, phase 6-bis PR 6c; it was for three
        # recipes written here)
        session_param = self._session_param()
        if session_param is not None:
            titles = {'resample': "<b>Select Target Session:</b>",
                      'equalize': "<b>Select Reference Session:</b>",
                      'import_systems': "<b>Select Source Session:</b>",
                      'import_model': "<b>Or Select the Session of the Model:</b>"}
            title_text = titles.get(self.recipe_name, "<b>Select Session:</b>")
                
            title = QLabel(title_text)
            ref_layout.addWidget(title)
            
            if not self.session_alias_map:
                ref_layout.addWidget(QLabel("(No other sessions open)"))
            else:
                # One per row, as wide as the dialog and tall enough to be
                # clicked (F202: three columns of small buttons)
                sess_list_widget = QWidget()
                sess_list = QVBoxLayout(sess_list_widget)
                sess_list.setSpacing(6)
                sess_list.setContentsMargins(0, 0, 0, 0)
                sorted_aliases = sorted(self.session_alias_map.items(), key=lambda item: int(item[0][1:]))
                
                for alias, full_name in sorted_aliases:
                    button = QPushButton(full_name) 
                    button.setText(f"{alias} ({full_name})")
                    button.setStyleSheet("text-align: left; padding: 6px 12px;")
                    button.setMinimumHeight(SESSION_BUTTON_HEIGHT)
                    
                    # On click, the name goes in the parameter of the session
                    # (F105: it went to a field 'expression' that these
                    # dialogs do not have, and nothing happened)
                    button.clicked.connect(
                        lambda checked=False, t=full_name, p=session_param.name:
                        self._set_param_text(p, t))
                    sess_list.addWidget(button)
                
                ref_layout.addWidget(self._session_list_area(sess_list_widget))

        # --- BLOCK 2: DELETE ---
        elif self.recipe_name == "delete":
            del_title = QLabel("<b>Select elements to delete:</b>")
            ref_layout.addWidget(del_title)
            
            del_button_grid_widget = QWidget()
            del_button_grid = QGridLayout(del_button_grid_widget)
            del_button_grid.setSpacing(6)
            
            max_cols_per_row = 4
            current_col_idx = 0; current_row_idx = 0

            # Define core columns using their UI names as returned by _get_available_columns()
            filtered_cols = [c for c in available_cols if not is_core_column(c)]
            items_to_show = ["systems"] + filtered_cols

            # Define standard columns that get filled with NaNs instead of removed
            standard_ui_cols = {'cont', 'model'}

            for item_name in items_to_show:
                if current_col_idx >= max_cols_per_row:
                    current_col_idx = 0; current_row_idx += 1
                
                display_label = item_name
                button = QPushButton(display_label)
                
                if item_name == "systems":
                    display_label = "systems (lines)"
                    button.setText(display_label)
                    button.setStyleSheet(f"color: {themed(DANGER)}; font-weight: bold;") 
                elif item_name in standard_ui_cols:
                    # Give standard columns a distinct color (e.g., orange) to indicate a different behavior
                    button.setStyleSheet(f"color: {themed(WARNING)};")

                # --- [FIX 2] Add the Warning Intercept ---
                # We use a helper function to handle the click logic cleanly
                def make_click_handler(col_name):
                    def handler():
                        if col_name in standard_ui_cols:
                            # Try to use the Main Window's custom styled message box
                            if self.parent_window and hasattr(self.parent_window, '_show_custom_message'):
                                self.parent_window._show_custom_message(
                                    title="Standard Column",
                                    header=f"Clearing '{col_name}'",
                                    text=f"'{col_name}' is a standard Astrocook column.<br><br>Deleting it will clear its contents (fill with NaNs) rather than removing the column entirely.",
                                    buttons=QMessageBox.StandardButton.Ok,
                                    parent=self  # <--- THIS FIXES THE FOCUS ISSUE
                                )
                            else:
                                # Fallback just in case
                                show_custom_message(
                                    self, "Standard Column Selected",
                                    f"Clearing '{plain(col_name)}'",
                                    f"'{plain(col_name)}' is a standard column. Deleting it will clear its contents (fill with NaNs).")
                        self._insert_text_into_expression(col_name)
                    return handler

                button.clicked.connect(make_click_handler(item_name))
                
                del_button_grid.addWidget(button, current_row_idx, current_col_idx)
                current_col_idx += 1

            ref_layout.addWidget(del_button_grid_widget)

        # --- BLOCK 3: EXPRESSIONS (Default fallback) ---
        else: 
            cols_title = QLabel("<b>Available Columns:</b>")
            ref_layout.addWidget(cols_title)
            
            col_button_grid_widget = QWidget()
            col_button_grid = QGridLayout(col_button_grid_widget)
            col_button_grid.setSpacing(6)
            col_button_grid.setContentsMargins(0, 0, 0, 0)
            
            max_cols_per_row = 5 
            for i, col_name in enumerate(available_cols):
                row = i // max_cols_per_row
                col = i % max_cols_per_row
                button = QPushButton(col_name)
                button.clicked.connect(lambda checked=False, text=col_name: self._insert_text_into_expression(text))
                col_button_grid.addWidget(button, row, col)
            
            ref_layout.addWidget(col_button_grid_widget)

            # ... (Session/Operator/Function/Boolean blocks) ...
            if self.session_alias_map:
                sess_title = QLabel("<b>Available Sessions (e.g., s1.F):</b>")
                sess_title.setContentsMargins(0, 8, 0, 0)
                ref_layout.addWidget(sess_title)
                sess_button_widget = QWidget()
                sess_button_layout = QVBoxLayout(sess_button_widget)
                sess_button_layout.setSpacing(5); sess_button_layout.setContentsMargins(0, 0, 0, 0)
                for alias, full_name in self.session_alias_map.items():
                    btn_txt = f"{full_name} ({alias})"
                    button = QPushButton(btn_txt) 
                    button.setStyleSheet("text-align: left; padding: 4px;")
                    button.setToolTip(f"Inserts '{alias}.' into expression") 
                    button.clicked.connect(lambda checked=False, text=alias: self._insert_text_into_expression(text))
                    sess_button_layout.addWidget(button)
                ref_layout.addWidget(sess_button_widget)

            op_title = QLabel("<b>Operators:</b>")
            op_title.setContentsMargins(0, 8, 0, 0)
            ref_layout.addWidget(op_title)
            op_button_grid_widget = QWidget()
            op_button_grid = QGridLayout(op_button_grid_widget)
            op_button_grid.setSpacing(6); op_button_grid.setContentsMargins(0, 0, 0, 0)
            for i, op_name in enumerate(self.operator_list):
                button = QPushButton(op_name)
                button.clicked.connect(lambda checked=False, text=op_name: self._insert_text_into_expression(text))
                op_button_grid.addWidget(button, 0, i)
            ref_layout.addWidget(op_button_grid_widget)

            if self.recipe_name == "apply_expression":
                funcs_title = QLabel("<b>Functions:</b>")
                funcs_title.setContentsMargins(0, 8, 0, 0) 
                ref_layout.addWidget(funcs_title)
                func_button_grid_widget = QWidget()
                func_button_grid = QGridLayout(func_button_grid_widget)
                func_button_grid.setSpacing(6); func_button_grid.setContentsMargins(0, 0, 0, 0)
                for i, func_name in enumerate(self.function_list):
                    row = i // max_cols_per_row
                    col = i % max_cols_per_row
                    button = QPushButton(func_name)
                    button.clicked.connect(lambda checked=False, text=func_name: self._insert_text_into_expression(text))
                    func_button_grid.addWidget(button, row, col)
                ref_layout.addWidget(func_button_grid_widget)

            elif self.recipe_name in ("mask_expression", "split"):
                bool_title = QLabel("<b>Boolean Operators:</b>")
                bool_title.setContentsMargins(0, 8, 0, 0)
                ref_layout.addWidget(bool_title)
                bool_button_grid_widget = QWidget()
                bool_button_grid = QGridLayout(bool_button_grid_widget)
                bool_button_grid.setSpacing(6); bool_button_grid.setContentsMargins(0, 0, 0, 0)
                for i, bool_name in enumerate(self.boolean_list):
                    display_text = bool_name.replace('&', '&&')
                    button = QPushButton(display_text)
                    button.clicked.connect(lambda checked=False, text=bool_name: self._insert_text_into_expression(text))
                    bool_button_grid.addWidget(button, 0, i)
                ref_layout.addWidget(bool_button_grid_widget)

        main_layout.addWidget(ref_container)

    def _set_param_text(self, param_name: str, text: str):
        """Write ``text`` in the field of a parameter."""
        widget = self.input_widgets.get(param_name)
        if isinstance(widget, QLineEdit):
            widget.setText(text)
            widget.setFocus()

    def _insert_text_into_expression(self, text):
        """
        Smart insertion for recipe parameters. 
        Handles comma-separated lists (export, delete) and 
        space-separated expressions (apply_expression).
        """
        # 1. Identify the target widget (usually 'targets' or 'expression')
        target_name = 'targets' if self.recipe_name in ["export_ascii", "delete", "remove_columns"] else 'expression'
        target_widget = self.input_widgets.get(target_name)
        
        if not target_widget:
            # Fallback if the parameter name varies
            return

        current_text = target_widget.text().strip()

        # --- MODE A: COMMA-SEPARATED LISTS (Export, Delete, etc.) ---
        if self.recipe_name in ["export_ascii", "delete", "remove_columns", "resample"]:
            # Split current and new text into sets of terms to handle duplicates
            current_terms = [t.strip() for t in current_text.split(',') if t.strip()]
            new_terms = [t.strip() for t in text.split(',') if t.strip()]
            
            for term in new_terms:
                if term not in current_terms:
                    current_terms.append(term)
            
            final_string = ", ".join(current_terms)
            target_widget.setText(final_string)
        
        # --- MODE B: EXPRESSION BUILDING (Apply Expression, Split) ---
        else:
            # The field the user was writing in (#874: a column went always
            # into the expression, even with target_col selected). A column
            # name replaces the text of a field that names one column
            # (target_col); elsewhere the text is inserted at the cursor.
            focused = self._last_focused_widget
            if (isinstance(focused, QLineEdit) and focused is not target_widget
                    and focused in self.input_widgets.values()):
                name = next(n for n, w in self.input_widgets.items() if w is focused)
                param = next((p for p in self.schema.params if p.name == name), None)
                if param is not None and param.kind == 'column':
                    if text in self._get_available_columns():
                        focused.setText(text)
                        focused.setFocus()
                        return
                    # An operator or a function is not a column name: it
                    # goes into the expression
                else:
                    target_widget = focused
            self._insert_at_cursor(target_widget, text)

        target_widget.setFocus()

    @staticmethod
    def _insert_at_cursor(widget: QLineEdit, text: str):
        """Insert ``text`` in ``widget`` at its cursor, separated by a space
        from the text around it (the cursor of a field that never had the
        focus is at the end)."""
        current = widget.text()
        pos = widget.cursorPosition()
        before, after = current[:pos], current[pos:]
        if before and not before.endswith((' ', '(')):
            text = ' ' + text
        if after and not after.startswith((' ', ')')):
            text = text + ' '
        widget.setText(before + text + after)
        widget.setCursorPosition(len(before) + len(text))

    def _check_oversample(self, target_name: str):
        """Show the warning of *Resample on Grid* if the pixels of the target
        session are narrower than those of this one, where the two overlap."""
        shown = self._is_finer(target_name.strip())
        label = self.oversample_warning_label
        if shown == (not label.isHidden()):
            return
        label.setVisible(shown)
        if self.isVisible():
            # The dialog makes room for the line (or gives it back): the list
            # of the sessions below was squeezed
            cast(QLayout, cast(QWidget, label.parentWidget()).layout()).activate()
            cast(QLayout, self.layout()).activate()
            self.adjustSize()

    def _is_finer(self, target_name: str) -> bool:
        """Whether the median pixel width of the session ``target_name``, in
        nm, is below that of the spectrum, both over their common range (the
        width of a pixel changes with wavelength, and the ranges may differ).
        False without such a session or a common range."""
        histories = getattr(self.parent_window, 'session_histories', [])
        target = next((h.current_state.spec for h in histories
                       if h.display_name == target_name), None)
        spec = self.session.spec
        if spec is None or target is None:
            return False
        try:
            x, x_t = spec.x.to_value(au.nm), target.x.to_value(au.nm)
            width = (spec.xmax - spec.xmin).to_value(au.nm)
            width_t = (target.xmax - target.xmin).to_value(au.nm)
        except au.UnitConversionError:
            return False    # an axis in velocity: the recipe fails on it
        common = (x >= np.nanmin(x_t)) & (x <= np.nanmax(x_t))
        common_t = (x_t >= np.nanmin(x)) & (x_t <= np.nanmax(x))
        if not common.any() or not common_t.any():
            return False
        # The margin leaves out the rounding between two copies of one grid
        return bool(np.nanmedian(width_t[common_t])
                    < (1 - 1e-3) * np.nanmedian(width[common]))

    def _current_value(self, param_name: str):
        """Text and placeholder of a parameter whose default is
        ``'_current_'``: its current value in the session (F63: before, the
        attribute of the same name of the spectrum data, and "0.0" when
        there was none, so that Run renamed the session "0.0", wrote "0.0"
        into OBJECT, and converted velocities relative to z = 0)."""
        spec = self.session.spec if self.session else None
        if spec is None:
            return "", ""
        if param_name == 'name':
            return str(self.session.name or ""), ""
        if param_name == 'object':
            return str(spec.meta.get('OBJECT', '') or ""), "no object name"
        if param_name == 'z_ref' and spec.x.unit.is_equivalent(au.km / au.s):
            # The zero of the axis already in velocity (F84, phase 7-bis, B6)
            return f"{spec.axis_z_ref():g}", ""
        if param_name in ('z_em', 'z_ref', 'z_target'):
            return f"{spec._data.z_em:g}", ""
        if param_name == 'resol':
            from astrocook.core.resolution import resolution_summary
            median, variable = resolution_summary(spec)
            if median <= 0:
                return "", "not set"
            if variable:
                # A single value would replace a resolution that varies
                return "", f"varies with wavelength (median R {median:.0f}): leave empty to keep"
            return f"{median:.0f}", ""
        value = getattr(spec._data, param_name, None)
        return ("" if value is None else str(value)), ""

    def accept(self):
        if not self.schema:
            super().reject(); return

        params_to_pass = {}
        for param_name, widget in self.input_widgets.items():
            if isinstance(widget, QLineEdit):
                text = widget.text()
                if param_name in self._current_params and not text.strip():
                    text = "_current_"   # empty: keep the current value (F63)
                params_to_pass[param_name] = text
            elif isinstance(widget, QCheckBox):
                params_to_pass[param_name] = str(widget.isChecked())
            elif isinstance(widget, QComboBox):
                params_to_pass[param_name] = widget.currentText() 

        self.recipe_requested.emit(
            self.recipe_category,
            self.recipe_name,
            params_to_pass,
            self.session_alias_map
        )
        super().accept()

    def reject(self):
        super().reject() 

    def _show_help(self):
        if self.schema and self.schema.doc_url:
            url = self.schema.doc_url
            try:
                webbrowser.open(url) 
            except (webbrowser.Error, OSError) as e:
                show_custom_message(self, "Help Error", "Could not open the help page",
                                    plain(e))
        else:
            show_custom_message(self, "No Help", "No documentation",
                                "No documentation URL is available for this recipe.")