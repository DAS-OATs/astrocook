"""The recipes run from the main window: the requirements (z_em,
resolution) and the recipe resumed after Set Properties, the recipe
dialog, the checks before a recipe runs (export of ASCII files, overwrite
of a variable resolution, co-add with mixed resolutions), the progress
dialog and the worker, the result (log, warnings, cancellation), errors
and Stop.

Moved out of ``main_window.py`` in phase 5 (split of the GUI), as a mixin
of ``MainWindow``.
"""
import logging
import time
from typing import Any, Dict, Optional, cast

from PySide6.QtCore import QTimer
from PySide6.QtWidgets import (QApplication, QDialog, QFileDialog, QLineEdit,
                               QMessageBox, QProgressDialog)

from astrocook.gui.message_box import plain
from astrocook.core.resolution import resolution_summary
from astrocook.session.history import SessionHistory
from astrocook.core.structures import HistoryLog
from astrocook.recipes._spectrum import spec_of
from astrocook.recipes.errors import RecipeError
from astrocook.recipes.params import resolve_params
from astrocook.recipes.prerequisites import missing
from astrocook.recipes.registry import find_recipe

from .qt_workers import RecipeWorker
from .recipe_dialog import RecipeDialog
from .recipe_progress import (LogSignalBridge, QtLogHandler, RecipeProgressDialog,
                              WarningCaptureHandler)

from astrocook.gui.errors import QT_ERRORS
from astrocook.gui._window_host import HostBase
logger = logging.getLogger(__name__)


#: The longest message of a recipe shown whole in its box (characters)
MAX_MESSAGE_CHARS = 2000


def _cut(text: str, limit: int) -> str:
    """``text``, cut at ``limit`` characters with a note if it is longer."""
    if len(text) <= limit:
        return text
    return (text[:limit] + f"... ({len(text) - limit} more characters: "
            "the whole message is in the log)")


def _add_log_entry(history, recipe_name: str, params: dict) -> None:
    """Record a recipe in the log of a session history (phase 6).

    A log manager that is not a ``HistoryLog`` cannot happen today: it is an
    ERROR, instead of the silent skip of before. The entry holds the values
    the recipe used, defaults included (phase 6-bis, #573 item 3).
    """
    if isinstance(history.log_manager, HistoryLog):
        history.log_manager.add_entry(recipe_name, resolve_params(recipe_name, params))
    else:
        logger.error(f"The log of the session has an unknown type "
                     f"({type(history.log_manager).__name__}): {recipe_name} is not recorded.")


def region_expression(xmin: float, xmax: float) -> str:
    """The expression on λ (the x of the data, nm) that selects a region."""
    return f"(λ > {xmin:.4f}) & (λ < {xmax:.4f})"


class MainRecipesMixin(HostBase):
    """The recipes of ``MainWindow``.

    Uses the window's ``active_history``, ``session_histories``,
    ``thread_pool``, ``progress_dialog``, ``active_recipe_dialog``, the
    pending recipe and the refit warning flag (set in ``__init__``),
    ``_show_custom_message``, ``plot_viewer`` and the session machinery
    (``update_gui_session_state``, ``_update_view_for_session``).
    """

    def _check_and_handle_requirements(self, category, name, params=None, mode='dialog') -> bool:
        """True if the session has what the recipe requires (the registry,
        :func:`astrocook.recipes.prerequisites.missing`). Otherwise the user
        is asked how to fill the first gap, the recipe is kept pending and
        resumed after the recipe that fills it, and False is returned
        (phase 6-bis, PR 5b: the continuum too, besides z_em and the
        resolution).
        """
        if not self.active_history or not self.active_history.current_state.spec:
            return True # Let validation fail downstream if no session

        recipe = find_recipe(name)
        if recipe is None:
            return True
        gaps = missing(self.active_history.current_state, recipe)
        if not gaps:
            return True
        gap = gaps[0]
        if gap.name == 'continuum':
            return self._ask_for_the_continuum(category, name, params, mode, recipe)

        if gap.name == 'z_em':
            title, header = "Emission Redshift Required", "Emission Redshift (z_em) is required."
            text = "This recipe cannot run without z_em."
        else:
            title, header = "Resolution Required", "Instrument Resolution is missing."
            text = "This recipe needs resolution (FWHM or R) for accurate fitting."
        ret = self._show_custom_message(
            title=title, header=header,
            text=text + "\nDo you want to open 'Set Properties' to set it now?",
            buttons=QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel,
            default_btn=QMessageBox.StandardButton.Yes
        )
        if ret == QMessageBox.StandardButton.Yes:
            self._set_pending_action(category, name, params, mode, after="set_properties")
            self._launch_recipe_dialog("edit", "set_properties")
        return False

    def _ask_for_the_continuum(self, category, name, params, mode, recipe) -> bool:
        """The spectrum has no continuum: estimate it with the defaults of
        Auto-estimate Continuum, open its dialog, or cancel (phase 6-bis,
        PR 5b, Guido); the recipe is resumed after the estimate."""
        ret = self._show_custom_message(
            title="Continuum Required",
            header="The spectrum has no continuum.",
            text=(f"{recipe.brief.rstrip('.')} needs a continuum. Estimate it now with "
                  "the defaults of Auto-estimate Continuum, or open its dialog to "
                  "choose the parameters; the recipe then runs."),
            buttons=(QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Open
                     | QMessageBox.StandardButton.Cancel),
            default_btn=QMessageBox.StandardButton.Yes,
            button_texts={QMessageBox.StandardButton.Yes: "Estimate",
                          QMessageBox.StandardButton.Open: "Open Auto-estimate Continuum…"}
        )
        if ret == QMessageBox.StandardButton.Yes:
            self._set_pending_action(category, name, params, mode, after="estimate_auto")
            self._on_recipe_requested("continuum", "estimate_auto", {}, {})
        elif ret == QMessageBox.StandardButton.Open:
            self._set_pending_action(category, name, params, mode, after="estimate_auto")
            self._launch_recipe_dialog("continuum", "estimate_auto")
        return False

    def _set_pending_action(self, category, name, params, mode, after="set_properties"):
        """The recipe to resume after the recipe ``after``, which provides
        what it lacked."""
        logger.debug(f"Pending recipe: {name} ({mode}), after {after}.")
        self._pending_recipe = {
            'category': category,
            'name': name,
            'params': params,
            'mode': mode,
            'after': after,
        }

    def _launch_recipe_dialog(self, category, name, initial_params: Optional[dict] = None,
                              param_docs: Optional[dict] = None):
        if self.active_recipe_dialog:
            self.active_recipe_dialog.activateWindow()
            return
        # Before the dialog is filled: a followed session is read only
        if self._refuse_recipe_if_followed(category, name):
            return
        if not self.active_history: # Simple check
            self._show_custom_message("No Session", "No spectrum loaded",
                                      "Please load a spectrum.")
            return
        
        if name == 'set_properties':
            current_params = {}
            # Name
            current_params['name'] = self.active_history.display_name
            
            # Object, z_em, Resol
            spec = self.active_history.current_state.spec
            if spec:
                meta = spec.meta
                current_params['object'] = meta.get('OBJECT', '')
                current_params['z_em'] = f"{spec._data.z_em:.5f}"
                
                median_r = resolution_summary(spec)[0]
                # No resolution: the field stays empty, with the placeholder
                # of the dialog ("not set", F63); "0" was refused by the
                # recipe and the recipe that waited was lost (FT8)
                if median_r > 0:
                    current_params['resol'] = f"{median_r:.0f}"
            
            # Merge with any passed initial_params (which take precedence)
            if initial_params:
                current_params.update(initial_params)
            initial_params = current_params

        # [FIX] Use centralized check (mode='dialog')
        if not self._check_and_handle_requirements(category, name, initial_params, mode='dialog'):
            return

        # Switch off Pan/Zoom while the dialog is open
        if self.plot_viewer and self.plot_viewer.toolbar:
            try:
                self.plot_viewer.toolbar.deactivate_tools()
            except QT_ERRORS: pass

        logger.debug(f"Opening the dialog of {category}.{name}.")
        
        current_state = self.active_history.current_state
        dialog = RecipeDialog(category, name, current_state, self, param_docs=param_docs)

        if initial_params:
            for param_name, value in initial_params.items():
                if param_name in dialog.input_widgets:
                    widget = dialog.input_widgets[param_name]
                    if isinstance(widget, QLineEdit):
                        widget.setText(str(value))
        
        dialog.recipe_requested.connect(self._on_recipe_requested)
        dialog.finished.connect(self._on_recipe_dialog_finished)
        dialog.show() 
        self.active_recipe_dialog = dialog

    def _on_stop_recipe(self):
        """Slot called when Stop button is clicked."""
        if hasattr(self, '_current_worker') and self._current_worker:
            self._current_worker.stop()
            
            # Update UI immediately
            if self.progress_dialog and hasattr(self.progress_dialog, 'stop_btn'):
                self.progress_dialog.stop_btn.setEnabled(False)
                self.progress_dialog.stop_btn.setText("Stopping...")
                self.progress_dialog.status_label.setText("Aborting process...")
        else:
            # If state is weird (no worker), just close
            self._cleanup_progress_ui()

    def _on_recipe_requested(self, category: str, recipe_name: str, 
                             params: dict, alias_map: dict):
        """
        Slot called when a recipe is requested (Dialog OR Context Menu).
        """
        if not self.active_history: return
        # The window that asked for it, where its messages open (7d.9)
        self._recipe_origin = QApplication.activeWindow()

        # --- 1. THE INTERCEPT (MUST BE AT THE TOP) ---
        if recipe_name == "export_ascii":
            # 1. CLEAN PARSING OF TARGETS
            raw_targets = params.get('targets', '')

            # The files the export writes, as the recipe decides them (F82:
            # decided here from the internal names of the columns only, an
            # existing spectrum file could be overwritten without asking)
            outputs = self.active_history.current_state.file.export_ascii_outputs(raw_targets)
            has_spec = 'spec' in outputs
            has_systems = 'systems' in outputs
        
            # 2. SMART FILENAME SUGGESTION (REFINED)
            session_name = self.active_history.current_state.name
            if has_spec and not has_systems:
                suggested_name = f"{session_name}_spec.csv"
            elif has_systems and not has_spec:
                suggested_name = f"{session_name}_systems.csv"
            else:
                # Mixed export: Suggested name is just the prefix (no .csv)
                suggested_name = session_name
            
            full_path, _ = QFileDialog.getSaveFileName(
                self, "Export ASCII Table", suggested_name, 
                "CSV Files (*.csv);;Text Files (*.txt);;All Files (*)"
            )
            
            if not full_path: return
        
            import os
            folder = os.path.dirname(full_path)
            # Extract prefix and strip redundant suffixes if user clicked an existing file
            filename_prefix = os.path.splitext(os.path.basename(full_path))[0]
            filename_prefix = filename_prefix.replace('_spec', '').replace('_systems', '')
        
            # 3. OVERWRITE SAFETY CHECK
            conflicts = []
            if has_spec:
                spec_path = os.path.join(folder, f"{filename_prefix}_spec.csv")
                if os.path.exists(spec_path): conflicts.append(os.path.basename(spec_path))
            if has_systems:
                syst_path = os.path.join(folder, f"{filename_prefix}_systems.csv")
                if os.path.exists(syst_path): conflicts.append(os.path.basename(syst_path))
        
            if conflicts:
                conflict_list = "\n".join([f"• {c}" for c in conflicts])
                ret = self._show_custom_message(
                    title="Confirm Overwrite",
                    header="Files already exist",
                    text=f"The following files will be overwritten:\n\n{conflict_list}\n\nDo you want to proceed?",
                    buttons=QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    default_btn=QMessageBox.StandardButton.No
                )
                if ret != QMessageBox.StandardButton.Yes: return
        
            # 4. EXECUTION
            try:
                # The user was asked above (F82): the recipe would refuse
                # to overwrite otherwise (F106)
                saved = self.active_history.current_state.file.export_ascii(
                    targets=raw_targets,
                    folder=folder,
                    prefix=filename_prefix,
                    overwrite=True
                )
            except RecipeError as e:
                # The recipe raises the reason, logged here once (phase
                # 6-bis, PR 3; it returned False and logged it)
                logger.error(str(e))
                self._show_custom_message(
                    "Export Failed", "The data could not be exported", plain(e))
                return

            if saved:
                files_created = []
                if has_spec: files_created.append(f"• {filename_prefix}_spec.csv")
                if has_systems: files_created.append(f"• {filename_prefix}_systems.csv")

                self._show_custom_message(
                    title="Export Complete",
                    header="Data exported successfully",
                    text=f"Saved in {folder}:\n\n" + "\n".join(files_created)
                )
            else:
                self._show_custom_message(
                    "Export Failed", "There is nothing to export",
                    "No column or structure of the session matches the targets.")
            return

        # A followed session is read only (phase 6-ter, PR 5-bis); the
        # recipes that open new sessions are allowed
        if self._refuse_recipe_if_followed(category, recipe_name):
            return

        # --- [NEW] GUI-Thread Pre-checks ---
        if recipe_name == "set_properties":
            new_resol = str(params.get('resol', '_current_'))
            # If the user is actively changing the resolution
            if new_resol != '_current_':
                # Ask only if the resolution varies with wavelength: a flat
                # or missing one is always replaced (#526)
                if (self.active_history
                        and resolution_summary(self.active_history.current_state.spec)[1]):
                    # Find the currently active floating window/dialog
                    active_win = QApplication.activeWindow()
                    if active_win is None:
                        active_win = self
                        
                    reply = self._show_custom_message(
                        title="Overwrite Resolution Column?",
                        header="The resolution varies with wavelength.",
                        text="This spectrum has a resolution that varies with wavelength (the 'resol' column).\n\nDo you want to replace it with a single value?",
                        buttons=QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                        default_btn=QMessageBox.StandardButton.No,
                        parent=active_win  # <--- [FIX] Parent to the active floating window!
                    )
                    # Inject the user's choice into the params before sending to the worker
                    params['overwrite_resol_col'] = (reply == QMessageBox.StandardButton.Yes)

        if recipe_name == "coadd":
            names_str = params.get('session_names', '')
            names_list = [n.strip() for n in names_str.split(',') if n.strip()]
            
            if names_list and hasattr(self, 'session_histories'):
                # Find the actual Session objects requested
                specs_to_coadd = []
                for hist in self.session_histories:
                    if hist.display_name in names_list:
                        specs_to_coadd.append(hist.current_state.spec)
                
                # Count how many have defined resolutions
                if specs_to_coadd:
                    resol_count = 0
                    for s in specs_to_coadd:
                        if resolution_summary(s)[0] > 0:  # #526
                            resol_count += 1
                            
                    # Mismatch detected!
                    if 0 < resol_count < len(specs_to_coadd):
                        active_win = QApplication.activeWindow()
                        if active_win is None: active_win = self
                            
                        reply = self._show_custom_message(
                            title="Resolution Mismatch",
                            header="Missing Resolution Data",
                            text=f"Only {resol_count} out of {len(specs_to_coadd)} selected sessions have a defined resolution.\n\nMixing known and unknown resolutions means the final LSF cannot be calculated accurately. The co-added spectrum will NOT have a resolution column.\n\nDo you want to proceed anyway?",
                            buttons=QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                            default_btn=QMessageBox.StandardButton.No,
                            parent=active_win
                        )
                        if reply == QMessageBox.StandardButton.No:
                            return  # Abort the recipe dispatch!

        # --- 2. STANDARD RECIPE PREPARATION ---

        # [FIX] Re-inject the hidden session names for equalize_and_stitch
        if recipe_name == "equalize_and_stitch" and hasattr(self, '_hidden_stitch_sessions'):
            params['other_sessions'] = self._hidden_stitch_sessions
            del self._hidden_stitch_sessions
        
        if not self._check_and_handle_requirements(category, recipe_name, params, mode='direct'):
            return

        self._last_attempted_recipe = {
            'category': category,
            'recipe_name': recipe_name,
            'params': params,
        }

        self._ask_to_renormalize_model(recipe_name, params)

        # Attach Warning Capturing (for ALL recipes)
        self.warning_capture_handler = WarningCaptureHandler()
        # We assume standard formatting is fine, or set a formatter if you wish
        logging.getLogger().addHandler(self.warning_capture_handler)

        # 1. Clean up old dialogs
        if self.progress_dialog: 
            self.progress_dialog.close()
            self.progress_dialog = None
        
        # 2. Decide: Simple Dialog vs. Detailed Dialog
        long_running_recipes = {
            'doublets_auto', 'lya_auto', 'forest_auto', 
            'refit_all', 'metals_auto', 'add_component', 'fit_component', 'fit_bayesian'
        }
        
        is_long_running = recipe_name in long_running_recipes

        if recipe_name == 'import_systems':
            # Check if refit is requested (handles both boolean True and string 'True')
            if str(params.get('refit', False)) == 'True':
                is_long_running = True

        if is_long_running:
            # A. Create Detailed Dialog
            self.progress_dialog = RecipeProgressDialog(f"{recipe_name}", self)

            # Determine if we should show an indeterminate bar.
            # 1. add_component and fit_component are always indeterminate.
            # 2. refit_all is indeterminate ONLY if selected_uuids is provided (Consolidated mode).
            is_indeterminate = recipe_name in {'add_component', 'fit_component'}
            
            if recipe_name == 'refit_all' and params.get('selected_uuids') is not None:
                is_indeterminate = True

            if is_indeterminate:
                self.progress_dialog.progress_bar.setRange(0, 0) # Indeterminate mode
                self.progress_dialog.progress_bar.setTextVisible(False) # Hide "%" text

            self.progress_dialog.stop_requested.connect(self._on_stop_recipe)
            self.progress_dialog.show()

            # B. Setup Log Tapping
            self.log_bridge = LogSignalBridge()
            self.log_bridge.new_log_message.connect(self.progress_dialog.update_log)
            
            self.qt_log_handler = QtLogHandler(self.log_bridge)
            self.qt_log_handler.setLevel(logging.INFO)
            
            # Attach to Root Logger to capture everything from core/recipes
            logging.getLogger().addHandler(self.qt_log_handler)
            
        else:
            # Standard "Short" Dialog
            self.progress_dialog = QProgressDialog(f"Running {recipe_name}...", "Cancel", 0, 0, self)
            self.progress_dialog.setWindowTitle("Recipe Running")
            self.progress_dialog.setCancelButton(None) 
            self.progress_dialog.setModal(True)
            self.progress_dialog.setFixedWidth(400)
            self.progress_dialog.show()
            
            # No log tapping for short recipes
            self.qt_log_handler = None


        # For the outcome in the status bar: when, what, and the components
        # before (_report_recipe_outcome)
        systs = self.active_history.current_state.systs
        self._recipe_started = (time.perf_counter(), category, recipe_name,
                                len(systs.components) if systs else 0)

        # Start Worker (Existing Code)
        worker = RecipeWorker(
            session=self.active_history.current_state,
            category=category,
            recipe_name=recipe_name,
            params=params,
            alias_map=alias_map
        )
        self._current_worker = worker
        worker.signals.finished.connect(self._on_recipe_finished)
        worker.signals.error.connect(self._on_recipe_error)
        worker.signals.stopped.connect(self._on_recipe_stopped)
        self.thread_pool.start(worker)

    def _result_parent(self):
        """The parent of the messages of the result of a recipe: the window
        that asked for it (e.g. the System Inspector), if it is still shown,
        else the main window. Before (reported by Guido in PR 7d.9), the
        warnings of a refit from the inspector opened on the main window,
        which came to the front."""
        origin = getattr(self, '_recipe_origin', None)
        try:
            if origin is not None and origin.isVisible():
                return origin
        except RuntimeError:  # the window was deleted
            pass
        return self

    def _report_recipe_outcome(self, recipe_name: str, new_state):
        """One line in the status bar: the recipe, its time, the change of
        the number of components, the warnings (their dialog stays). A
        recipe that succeeded said nothing (phase 5-bis)."""
        started = getattr(self, '_recipe_started', None)
        if not started or started[2] != recipe_name:
            return
        t0, category, _, n_before = started
        self._recipe_started = None
        recipe = find_recipe(recipe_name)
        brief = recipe.brief if recipe else recipe_name
        text = f"{brief.rstrip('.')}: done in " \
               f"{time.perf_counter() - t0:.1f} s"
        systs = getattr(new_state, 'systs', None)
        n_after = len(systs.components) if systs else 0
        if n_after != n_before:
            text += f", {n_before} \u2192 {n_after} components"
        warnings = [w for w in dict.fromkeys(getattr(self, '_captured_warnings', None) or [])
                    if "Recipe" not in w and "Aborted" not in w]
        # What the user should know of the result (phase 6-bis, PR 4c,
        # Guido): the components removed and why, those discarded, those not
        # fitted; counted here, said in full in the tooltip and in the log
        result = getattr(self, 'last_recipe_result', None)
        notes: Any = ()
        if result is not None and result.recipe.split('.')[-1] == recipe_name:
            notes = result.notes
            if result.counts:
                text += ", " + ", ".join(result.counts)
            for note in notes:
                logger.info(f"{brief.rstrip('.')}: {note}.")
        if warnings:
            text += f", with {len(warnings)} warning{'s' if len(warnings) > 1 else ''}"
        self.show_status(text, "\n".join(f"{note}." for note in notes))

    def _process_recipe_result(self, result_data: tuple):
        """The actual GUI update."""
        try:
            new_session_payload, recipe_name, params = result_data
            
            # --- 1. HANDLE MULTI-RETURN (LISTS) ---
            # Normalize payload to a list so we can loop
            if isinstance(new_session_payload, list):
                new_sessions = new_session_payload
            else:
                new_sessions = [new_session_payload]

            # Store the ORIGINAL active history (the parent of these operations)
            # This is critical for "Sibling" branching (A->B, A->C) instead of "Chain" (A->B->C)
            original_parent_history = cast(SessionHistory, self.active_history)

            # The recipes run first to provide what the session lacked (PR 5,
            # Guido): each a state and a log entry of its own, before the
            # recipe; the replay runs them and gives the same numbers
            result = getattr(self, 'last_recipe_result', None)
            if result is not None and result.recipe.split('.')[-1] == recipe_name:
                for step in result.provided:
                    _add_log_entry(original_parent_history, step.recipe.split('.')[1],
                                   dict(step.params))
                    original_parent_history.add_state(step.session)

            # Loop through all returned sessions
            for i, new_session_state in enumerate(new_sessions):
                
                # --- 2. LOGGING ---
                # A linear recipe is logged once on the parent. A branching
                # recipe is logged in each new session it opens, after the
                # branch has copied the parent log: the parent session does
                # not change, so its log does not either (F41, #575)
                recipe = find_recipe(recipe_name)
                branching = bool(recipe and recipe.branching)
                params_to_log = params.copy()
                params_to_log.pop('alias_map', None)
                # Written before the new state is applied (an error here, a
                # bug, reaches the boundary below: the log and the state stay
                # together; it was dropped silently, and the replay diverged)
                if i == 0 and not branching:
                    _add_log_entry(original_parent_history, recipe_name, params_to_log)

                # --- 3. IDENTIFY LINES LOGIC ---
                auto_show_col = None
                if recipe_name in ['identify_lines', 'doublets_auto', 'populate_from_identification']:
                    if new_session_state.spec.has_aux_column('abs_ids'):
                        auto_show_col = 'abs_ids'
                    elif new_session_state.spec.has_aux_column('abs_mask'):
                        auto_show_col = 'abs_mask'

                elif recipe_name == 'fit_powerlaw':
                    if new_session_state.spec.has_aux_column('cont_pl'):
                        auto_show_col = 'cont_pl'

                should_autoscale = recipe_name in {'calibrate_from_magnitudes'}

                # set_properties no longer writes the resolution into the
                # components (#526, F47): they follow the spectrum unless the
                # user set their own value
                original_history_index = self.session_histories.index(original_parent_history)
                
                # --- 4. PREPARE PARENT FOR BRANCHING ---
                # If we are branching multiple times (e.g. extract_preset="lya, red"), 
                # we must ensure the 'active_history' is reset to the PARENT 
                # before creating the next branch.
                if branching and len(new_sessions) > 1:
                    self.active_history = original_parent_history

                # --- 5. UPDATE GUI ---
                self.update_gui_session_state(
                    new_session_state,
                    original_session_index=original_history_index, 
                    is_branching=branching,
                    auto_show_aux=auto_show_col,
                    force_autoscale=should_autoscale
                )

                # The branch exists only now: its entry follows its creation
                branch_history = cast(SessionHistory, self.active_history)
                if branching and branch_history is not original_parent_history:
                    _add_log_entry(branch_history, recipe_name, params_to_log)
                    if (self.log_scripter_dialog and self.log_scripter_dialog.isVisible()
                            and self.log_scripter_dialog.log_object is branch_history.log_manager):
                        try:
                            self.log_scripter_dialog.refresh()
                        except QT_ERRORS as e:
                            logger.debug(f"Log window not refreshed: {e}")

            # After loop, the *last* created session will be active (set by update_gui_session_state).
            # This is usually the desired behavior.

            # --- 6. WARNINGS (Run once at the end) ---
            # (Keep existing warning logic using self.active_history or original params)
            warn_resolution = False
            warn_refit = False

            if recipe_name == 'set_properties' \
                and 'resol' in params \
                and str(params['resol']) != '_current_' \
                and spec_of(cast(SessionHistory, self.active_history).current_state).has_aux_column('model') \
                and not self._suppress_refit_warning:
                warn_resolution = True
            elif recipe_name == 'update_component' and 'resol' in params and not self._suppress_refit_warning:
                 warn_resolution = True
            elif recipe_name in ['update_component', 'update_constraint'] and not self._suppress_refit_warning:
                 warn_refit = True

            if warn_resolution or warn_refit:
                msg_parent = self._result_parent()

                title = "Resolution Updated" if warn_resolution else "Parameters Updated"
                header = "Resolution updated internally." if warn_resolution else "Component parameters updated."
                text = "To see the effect on the absorption model (green line), please refit the components."
                
                ret, is_checked = self._show_custom_message(
                    title=title,
                    header=header,
                    text=text,
                    buttons=QMessageBox.StandardButton.Ok,
                    parent=msg_parent,
                    checkbox_text="Don't show this again"
                )
                
                if is_checked:
                    self._suppress_refit_warning = True
                    logger.debug("Refit warnings suppressed for this session.")

            # [NEW] Show Captured Warnings (if any)
            if hasattr(self, '_captured_warnings') and self._captured_warnings:
                # Filter out duplicate messages to be clean
                unique_warnings = list(dict.fromkeys(self._captured_warnings))

                # Don't show if it's just the "Recipe Aborted" warning we handle elsewhere
                real_warnings = [w for w in unique_warnings if "Recipe" not in w and "Aborted" not in w]

                if real_warnings:
                    count = len(real_warnings)
                    msg_text = f"The recipe finished, but generated {count} warning(s):<ul>"
                    for w in real_warnings:
                        msg_text += f"<li>{w}</li>"
                    msg_text += "</ul>"


                    self._show_custom_message(
                        title="Warnings Issued",
                        header="Process completed with warnings",
                        text=msg_text,
                        buttons=QMessageBox.StandardButton.Ok,
                        icon_name="icon_3d_HR.png", # or a warning icon
                        parent=self._result_parent()
                    )

            self._report_recipe_outcome(recipe_name, new_sessions[-1])

            # --- Resume Pending Action ---
            pending = self._pending_recipe
            if pending and recipe_name == pending['after']:
                self._pending_recipe = None
                
                logger.debug(f"Resuming the pending recipe {pending['name']}.")
                
                if pending['mode'] == 'dialog':
                    QTimer.singleShot(0, lambda: self._launch_recipe_dialog(
                        pending['category'], pending['name'], pending.get('params')
                    ))
                elif pending['mode'] == 'direct':
                    QTimer.singleShot(0, lambda: self._on_recipe_requested(
                        pending['category'], pending['name'], pending['params'], {}
                    ))

        except Exception as e:
            # The boundary of the update of the GUI after a recipe (B)
            logger.error(f"Could not show the result of the recipe: {e}", exc_info=True)
            self._show_custom_message(
                "GUI Error", "Could not show the result of the recipe", plain(e))

        finally:
            QApplication.restoreOverrideCursor()
            QTimer.singleShot(0, self._force_restack_floating_widgets)

    def _on_recipe_dialog_finished(self, result: int):
        """
        Slot called when a RecipeDialog is closed (Accepted, Rejected, or 'X').
        This is crucial for cleanup.
        """
        # If the user clicked "Cancel" or "X" (result=Rejected) in the dialog
        # of the recipe that the pending one waits for, drop the pending one
        if (result == QDialog.DialogCode.Rejected and 
            self._pending_recipe is not None and
            self.active_recipe_dialog and 
            self.active_recipe_dialog.recipe_name == self._pending_recipe['after']):
            
            logger.debug(f"{self._pending_recipe['after']} cancelled: the pending recipe "
                         "is dropped.")
            self._pending_recipe = None

        # We must set this to None so a new dialog can be opened,
        # regardless of how it was closed.
        logger.debug(f"Recipe dialog closed (result: {result}), clearing active dialog lock.")
        self.active_recipe_dialog = None

        # [FIX] Clear the hidden string if the user cancelled the dialog
        if hasattr(self, '_hidden_stitch_sessions'):
            del self._hidden_stitch_sessions

    def _ask_to_renormalize_model(self, recipe_name: str, params: Dict[str, Any]):
        """
        Checks if a recipe will modify 'cont' and asks the user
        if they want to re-normalize 'model'. Modifies params in-place.
        """
        target_col = params.get('target_col')
        
        # Check for:
        # 1. smooth_column targeting 'cont'
        is_cont_target = (recipe_name == 'smooth_column' and target_col == 'cont')
        # 2. Any of these recipes, which *always* create/modify 'cont'
        is_cont_recipe = recipe_name in ['fit_continuum', 'estimate_auto', 'update_from_knots']
        # 3. An external continuum (import_model, phase 7-ter, T3)
        is_cont_target = is_cont_target or (recipe_name == 'import_model'
                                            and params.get('role') == 'cont')

        if (is_cont_target or is_cont_recipe):
            # If it's a cont recipe, check if a model exists
            if spec_of(cast(SessionHistory, self.active_history).current_state).has_aux_column('model'):
                ret = self._show_custom_message(
                    title="Re-normalize Model?",
                    header="Update Model normalization?",
                    text="You are modifying the continuum. Do you want to automatically re-normalize the 'model' column to match?", # Normale
                    buttons=QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    default_btn=QMessageBox.StandardButton.Yes
                )

                # Set the hidden parameter based on the user's answer
                if ret == QMessageBox.StandardButton.Yes:
                    params['renorm_model'] = 'True'
                else:
                    params['renorm_model'] = 'False'
            
        return params

    # --- *** 5. NEW: Callback slots for single recipes *** ---
    def _cleanup_progress_ui(self):
        # [NEW] Retrieve and Detach Warnings
        self._captured_warnings = []
        if hasattr(self, 'warning_capture_handler') and self.warning_capture_handler:
            self._captured_warnings = self.warning_capture_handler.warnings[:] # Copy list
            logging.getLogger().removeHandler(self.warning_capture_handler)
            self.warning_capture_handler = None

        try:
            # 1. Detach Log Handler
            if hasattr(self, 'qt_log_handler') and self.qt_log_handler:
                # Remove from root logger to be sure
                logging.getLogger().removeHandler(self.qt_log_handler)
                self.qt_log_handler = None
                self.log_bridge = None

            # 2. Close Dialog safely
            self._safely_close_progress_dialog()
            
        except QT_ERRORS as e:
            logger.debug(f"Progress dialog not closed cleanly ({e}): closed by force.")
            # Fallback: force close if something failed
            if self.progress_dialog:
                self.progress_dialog.close()
                self.progress_dialog = None

    def _on_recipe_finished(self, result_data: tuple):
        """Slot called when the RecipeWorker succeeds."""
        # 1. Cleanup UI immediately
        self._cleanup_progress_ui()
        
        # 2. Restore Cursor (Important!)
        QApplication.restoreOverrideCursor()

        new_session_state, recipe_name, params = result_data
        # The structured result (phase 6-bis, PR 4): what changed, the
        # warnings, the steps; kept for the windows and the scripts
        self.last_recipe_result = getattr(getattr(self, '_current_worker', None),
                                          'result', None)

        # 3. Schedule the data processing
        # We pass the data to the processor
        QTimer.singleShot(10, lambda: self._process_recipe_result(result_data))

    def _on_recipe_stopped(self, recipe_name: str):
        """Slot called when the RecipeWorker was stopped by the user: the
        history is not changed (phase 6-ter, PR 7-quater)."""
        self._pending_recipe = None
        self._recipe_started = None
        self._cleanup_progress_ui()
        QApplication.restoreOverrideCursor()
        logger.info("The recipe was stopped: the session is as before it.")
        self._update_view_for_session(cast(SessionHistory, self.active_history).current_state)

    def _on_recipe_error(self, error_data: tuple):
        """Slot called when the RecipeWorker fails."""
        title, message, trace = error_data
        # Set Properties, opened as a prerequisite, failed (e.g. a resolution
        # that is refused): its dialog opens again with what was typed and the
        # recipe still waits, instead of being lost in silence (FT8). Any
        # other recipe that fails drops the one waiting for it (PR 5b).
        pending = self._pending_recipe
        last = self._last_attempted_recipe
        retry_prerequisite = bool(
            pending and last and not trace and pending['after'] == 'set_properties'
            and last['recipe_name'] == 'set_properties')
        if pending and not retry_prerequisite:
            self._pending_recipe = None
            if last and last['recipe_name'] == pending['after']:
                message = (f"{message}\n\nThe recipe {pending['name']} did not run: "
                           f"it was waiting for {pending['after']}.")
        
        # 1. Cleanup UI
        self._cleanup_progress_ui()

        # A message can hold the repr of a whole structure (that of the
        # identification was 113 000 characters, from a V1 archive, 2
        # December 2026): laid out in the label of the box it hung the GUI
        # on macOS. The box shows its start; the log has all of it
        message = _cut(message, MAX_MESSAGE_CHARS)

        # 2. Build the scrollable details text (Traceback + Warnings)
        details_text = ""
        
        if trace:
            details_text += "Traceback:\n" + "-"*40 + "\n"
            # Truncate if massive to prevent Qt from lagging
            if len(trace) > 5000:
                details_text += trace[:5000] + "\n... (traceback truncated)"
            else:
                details_text += trace
            details_text += "\n\n"

        # Check for captured warnings and add them to the details box
        if hasattr(self, '_captured_warnings') and self._captured_warnings:
            unique_warnings = list(dict.fromkeys(self._captured_warnings))
            if unique_warnings:
                details_text += "Previous Warnings:\n" + "-"*40 + "\n"
                details_text += "\n".join(_cut(w, MAX_MESSAGE_CHARS)
                                           for w in unique_warnings)

        if retry_prerequisite:
            # --- CASE C: the prerequisite is asked again (FT8) ---
            assert pending is not None and last is not None
            self._show_custom_message(
                parent=self._result_parent(),
                title="Recipe Failed",
                header=title,
                text=f"{message}\n\nThe recipe {pending['name']} is waiting: "
                     "Set Properties opens again.",
                detailed_text=details_text if details_text else None,
                buttons=QMessageBox.StandardButton.Ok,
            )
            QTimer.singleShot(0, lambda: self._launch_recipe_dialog(
                'edit', 'set_properties', last.get('params')))
        elif trace:
            # --- CASE A: System Crash (Show Traceback) ---
            self._show_custom_message(
                parent=self._result_parent(),
                title="Internal Error",
                header=title, # e.g. "Recipe Error: fit_continuum"
                text=message,
                detailed_text=details_text if details_text else None, # <--- Both go here now
                buttons=QMessageBox.StandardButton.Ok,
                icon_name="icon_3d_HR.png" 
            )

        else:
            # --- CASE B: User Error (Offer Retry) ---
            ret = self._show_custom_message(
                parent=self._result_parent(),
                title="Recipe Failed",
                header=title,   
                text=message,   
                detailed_text=details_text if details_text else None, # <--- Both go here now
                buttons=QMessageBox.StandardButton.Retry | QMessageBox.StandardButton.Cancel,
                default_btn=QMessageBox.StandardButton.Retry
            )
            
            # If user clicked Retry (mapped from "Try Again"), re-launch
            if ret == QMessageBox.StandardButton.Retry:
                if self._last_attempted_recipe:
                    logger.debug("Retry: the dialog is opened again.")
                    self._launch_recipe_dialog(
                        self._last_attempted_recipe['category'],
                        self._last_attempted_recipe['recipe_name']
                    )

    def launch_split_from_current_view(self):
        """
        Launches the 'split' recipe using the current plot view limits (zoom).
        """
        if not self.plot_viewer or not self.active_history:
            return

        # 1. Get current X-limits from the plot (always in nm in Astrocook V2?)
        # We check _update_limit_boxes_from_plot to confirm logic: 
        # "xlim_nm = self.plot_viewer.canvas.axes.get_xlim()"
        try:
            xlim_nm = self.plot_viewer.canvas.axes.get_xlim()
            xmin, xmax = xlim_nm[0], xlim_nm[1]
        except QT_ERRORS as e:
            logger.error(f"The limits of the plot are not available: {e}")
            return

        self.launch_split_from_region(xmin, xmax)

    def launch_split_from_region(self, xmin: float, xmax: float):
        """The dialog of the 'split' recipe, filled in with a region (x in
        the unit of the data, nm): from the current view, or from a region
        selected with the Select tool of the main plot (F73)."""
        expression = region_expression(xmin, xmax)
        logger.info(f"Splitting the region {expression}.")
        self._launch_recipe_dialog("edit", "split", initial_params={"expression": expression})

    def _safely_close_progress_dialog(self):
        """
        Aggressively close and destroy the progress dialog.
        Uses a QTimer to ensure this happens on the next event loop cycle,
        clearing any pending update signals first.
        """
        if not self.progress_dialog:
            return

        dialog_ref = self.progress_dialog  # Capture local reference
        self.progress_dialog = None        # Clear instance ref immediately
        
        def _destroy():
            try:
                logger.debug("Force-closing progress dialog...")
                
                # 1. Break Log Connections (Stop incoming text)
                if hasattr(self, 'log_bridge') and self.log_bridge:
                    try:
                        self.log_bridge.new_log_message.disconnect(dialog_ref.update_log)
                    except QT_ERRORS:
                        pass 

                # 2. Hard Close
                dialog_ref.hide()               # Visual removal
                dialog_ref.done(QDialog.Rejected) # Logical rejection
                dialog_ref.close()              # Event close
                dialog_ref.deleteLater()        # Memory cleanup
                
            except QT_ERRORS as e:
                logger.debug(f"Progress dialog not destroyed cleanly: {e}")

        # Execute on the next frame of the GUI loop (0ms delay)
        # This allows pending log signals to flush safely before we kill the receiver.
        QTimer.singleShot(0, _destroy)
