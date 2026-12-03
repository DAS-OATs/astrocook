from astrocook._renamed import renamed
import json
import logging
import os
import shutil
import tarfile 
import tempfile
from typing import Any, List, Optional, Union

from astrocook.io.adapter import load_and_migrate_structure, save_archive_v2
from astrocook.io.v1_archive import V1ArchiveManager
from astrocook.recipes.continuum import RecipeContinuum
from astrocook.recipes.absorbers import RecipeAbsorbers
from astrocook.recipes.edit import RecipeEdit
from astrocook.recipes.file import RecipeFile
from astrocook.recipes.flux import RecipeFlux
from astrocook.core.spectrum import Spectrum
from astrocook.core.structures import (
    SystemListData, HistoryLog
)
from astrocook.core.system_list import SystemList

logger = logging.getLogger(__name__)

# Define the type for the log manager
LogManager = HistoryLog

def load_session_from_file(archive_path: str, name: str, gui_context: Any, format_name: str,
                           error_file: Optional[str] = None) -> Union['Session', int]:
    """
    Orchestrate the loading of a session from a file or archive.

    This function handles various input formats, including legacy Astrocook V1 archives (``.acs``),
    modern V2 archives (``.acs2``), and raw FITS files. It automatically handles
    V1-to-V2 migration of structures.

    Parameters
    ----------
    archive_path : str
        The full path to the file to load.
    name : str
        The display name to assign to the new session.
    gui_context : Any
        A reference to the main GUI window (for logging and dialog parenting),
        or a mock object if running in a script.
    format_name : str
        A format identifier string (e.g., ``'generic_spectrum'``, ``'eso_midas'``)
        used to select the appropriate loader for raw files. Use ``'auto'`` to attempt detection.
    error_file : str, optional
        The file that holds the error array, for a flux in a 1D FITS image
        (format ``'fits_image_1d'``, e.g. XSHOOTER_REDUCE: ``X.fits`` and
        ``Xe.fits``). Refused for any other format.

    Returns
    -------
    Session or int
        The loaded :class:`~astrocook.session.session.Session` object if successful.
        Returns ``0`` (integer) if the loading process failed.

    Raises
    ------
    FileNotFoundError
        If the archive path is invalid or internal files are missing.
    RuntimeError
        If the V1 archive unpacking fails.
    """
    archive_manager = None 
    temp_dir = None
    archive_root = ""
    v2_metadata = None
    
    archive_path_lower = archive_path.lower()
    is_v2_archive = archive_path_lower.endswith('.acs2') or archive_path_lower.endswith('.tar.gz')

    # --- 1. V2 NATIVE LOADERS (Only for RAW files, NOT archives) ---
    from astrocook.io.loaders import get_loader, detect_file_format

    if not is_v2_archive and not archive_path_lower.endswith('.acs'):
        if format_name == 'auto' or format_name is None:
            try:
                format_name = detect_file_format(archive_path)
            except (OSError, ValueError, KeyError, AttributeError, TypeError) as e:
                # The detection is a heuristic: the generic loader reports
                # its own error if it cannot read the file either
                logger.debug(f"The format of {archive_path} was not recognized "
                             f"({e}): it is read as a generic spectrum.")
                format_name = 'generic_spectrum'

        v2_loader = get_loader(format_name)
        if error_file is not None and format_name != 'fits_image_1d':
            logger.error(f"Could not read {os.path.basename(archive_path)}: "
                         f"a separate error file is read for 1D FITS images "
                         f"only, not for the format {format_name}.")
            return 0
        if v2_loader:
            try:
                kwargs = {} if error_file is None else {'error_file': error_file}
                spec_data = v2_loader(archive_path, **kwargs)
                return Session(name=name, gui=gui_context, spec=Spectrum(data=spec_data))
            except Exception as e:
                logger.error(f"Could not read {os.path.basename(archive_path)} "
                             f"as {format_name}: {e}", exc_info=True)
                return 0

    # --- 2. ARCHIVE & LEGACY HANDLING ---
    try:
        if is_v2_archive:
            logger.debug(f"Unpacking V2 archive: {archive_path}")
            temp_dir = tempfile.mkdtemp()
            with tarfile.open(archive_path, 'r:gz') as tar:
                # "data" filter: refuse members that would land outside
                # temp_dir (absolute paths, "..", links), F35
                tar.extractall(path=temp_dir, filter="data")
            
            # 1. FIND THE ACTUAL FITS FILE
            spec_file_path = None
            for fname in os.listdir(temp_dir):
                if fname.endswith('_spec.fits'):
                    spec_file_path = os.path.join(temp_dir, fname)
                    break
            
            if not spec_file_path:
                 raise FileNotFoundError("Could not find _spec.fits in .acs2 archive.")
            
            # 2. SET THE ROOT TO THE UNPACKED FILE (Crucial for the Adapter)
            archive_root = os.path.join(temp_dir, os.path.basename(spec_file_path).replace('_spec.fits', ''))
            
            # 3. LOAD METADATA
            meta_file_path = f"{archive_root}_meta.json"
            if os.path.exists(meta_file_path):
                with open(meta_file_path, 'r') as f:
                    v2_metadata = json.load(f)
            else:
                # Read the tables anyway (before phase 3 such an archive went
                # to the V1 reader, which replaced the spectrum with mock
                # data); the metadata (constraints, log, identifications)
                # are missing
                logger.warning(
                    f"{archive_path} has no metadata file (_meta.json): the "
                    "spectrum and the systems are read, without constraints, "
                    "session log and identifications.")
                v2_metadata = {}

        elif archive_path_lower.endswith('.acs'):
            # ... (V1 logic remains same) ...
            archive_manager = V1ArchiveManager(archive_path)
            temp_dir = archive_manager.unpack()
            spec_file_path = archive_manager.get_structure_path('spec')
            archive_root = os.path.splitext(spec_file_path)[0].replace('_spec', '')

            if format_name == 'auto' or format_name == 'acs':
                format_name = 'archive'

        else:
            # Single FITS file load
            temp_dir = None
            archive_root = os.path.splitext(archive_path)[0]
            spec_file_path = archive_path

        # --- 3. EXECUTE MIGRATION ---
        # archive_root MUST point to the directory/prefix where the .fits live
        spectrum_v2 = load_and_migrate_structure(
            archive_root, 'spec', gui_context, format_name, 
            spec_file_path=spec_file_path,
            v2_metadata=v2_metadata 
        )

        system_list_v2 = load_and_migrate_structure(
            archive_root, 'systs', gui_context, format_name,
            v2_metadata=v2_metadata
        )

        # Component resolutions saved before #526: stamped values cleared,
        # legacy FWHM converted to R
        from astrocook.core.resolution import migrate_component_resolutions
        system_list_v2 = migrate_component_resolutions(system_list_v2, spectrum_v2)
        if is_v2_archive:
            # The structured data, files of their own (PR 7c.3; F28)
            from astrocook.io.archive_data import read_data
            read_data(archive_root, spectrum_v2, system_list_v2)
        session = Session(name=name, gui=gui_context, spec=spectrum_v2, systs=system_list_v2)
        if v2_metadata:
            # Not recorded before 2.1 (F45)
            session.saved_with_version = v2_metadata.get('astrocook_version')
            logger.info(f"{os.path.basename(archive_path)} was saved by Astrocook "
                         f"{session.saved_with_version or '2.0.3 or earlier'}.")
        if v2_metadata and v2_metadata.get('log_type') == 'v2':
            try:
                log = HistoryLog.from_dict(v2_metadata.get('log_history_json'))
                # The parameters renamed since the archive was saved, by
                # their new names (phase 6-quater, PR 2); the archive is not
                # changed
                from astrocook.recipes.registry import canonical_params
                for entry in log.entries:
                    entry.params = canonical_params(entry.recipe_name, entry.params)
                session.log_manager = log
            except (KeyError, TypeError, AttributeError, ValueError) as e:
                logger.warning(f"Could not restore the session log ({e}): "
                               "the session is opened with an empty log.")
        return session

    except Exception as e:
        logger.error(f"Could not open {os.path.basename(archive_path)}: {e}",
                     exc_info=True)
        return 0
    finally:
        # Cleanup temp files
        if archive_manager: archive_manager.cleanup()
        if temp_dir and os.path.exists(temp_dir): shutil.rmtree(temp_dir)
            

class Session:
    """
    The central coordinator for an Astrocook analysis session.

    This class encapsulates the state of a single spectrum and its associated
    models (systems, components). It serves as the primary entry point for
    high-level analysis workflows ("Recipes").

    .. note::
       **Immutability Pattern**: In Astrocook V2, the ``Session`` object is designed
       to be treated as immutable within the undo/redo history stack. Operations that
       modify data (like smoothing flux or fitting a continuum) do not modify the object
       in-place; instead, they return a *new* ``Session`` instance containing the
       updated data structures.

    Attributes
    ----------
    name : str
        The display name of the session (e.g., filename without extension).
    saved_with_version : str or None
        The version of Astrocook that saved the ``.acs2`` archive this session
        was opened from; ``None`` if it was not opened from an ``.acs2``
        archive, or if the archive does not record it (versions up to 2.0.3).
    systs : astrocook.core.system_list.SystemList, optional
        The container for identified absorption systems and Voigt profile components.
    file : astrocook.recipes.file.RecipeFile
        Access to file import/export recipes (e.g., ``import_ascii``, ``export_ascii``).
    edit : astrocook.recipes.edit.RecipeEdit
        Access to editing recipes (e.g., ``set_properties``, ``convert_x_axis``).
    flux : astrocook.recipes.flux.RecipeFlux
        Access to flux manipulation recipes (e.g., ``smooth``, ``rebin``).
    continuum : astrocook.recipes.continuum.RecipeContinuum
        Access to continuum estimation and fitting recipes.
    absorbers : astrocook.recipes.absorbers.RecipeAbsorbers
        Access to line identification and fitting recipes.
    """
    def __init__(self,
                 name: str,
                 gui: Any, 
                 spec: Optional[Spectrum] = None, 
                 systs: Optional[SystemList] = None):

        self._gui = gui
        self.name = name
        self.log_manager: Optional[LogManager] = None
        # Documented in "Attributes" above (F45)
        self.saved_with_version: Optional[str] = None
        self._current_spectrum = spec
        self.systs = systs if systs is not None else SystemList(data=SystemListData())
        
        self.file = RecipeFile(self)
        self.edit = RecipeEdit(self)
        self.flux = RecipeFlux(self)
        self.continuum = RecipeContinuum(self)
        self.absorbers = RecipeAbsorbers(self)

        self.cb = self.edit
        self._shade = False 
        self._open_twin = False
        self._clicks: List[Any] = []  
        self._z_sel = 0.0   
        self._series_sel = 'Ly_a' 
        logger.debug(f"Session '{self.name}' initialized.")

    def __getattr__(self, name):
        if hasattr(self.flux, name):
            return getattr(self.flux, name)
        if hasattr(self.edit, name):
            return getattr(self.edit, name)
        if hasattr(self.continuum, name):
            return getattr(self.continuum, name)
        if hasattr(self.absorbers, name):
            return getattr(self.absorbers, name)
        raise AttributeError(f"'{self.__class__.__name__}' object has no attribute '{name}'")

    @property
    def spec(self) -> Optional[Spectrum]: 
        """
        The main container for spectral data (flux, wavelength, error, etc.).
        """
        return self._current_spectrum
    
    @property
    def lines(self):
        return self._lines 

    @classmethod
    def open_new(cls, file_path: str, name: str, gui_context: Any, format_name: str) -> Union['Session', int]:        
        """
        Factory method: Create a new Session by loading data from a file.

        Parameters
        ----------
        file_path : str
            The system path to the file (FITS or ACS/ACS2 archive).
        name : str
            The name to give the new session.
        gui_context : Any
            The GUI parent object (used for logging/dialogs).
        format_name : str
            Hint for the file format loader (e.g. ``'generic_spectrum'``).

        Returns
        -------
        Session or int
            A new Session instance, or 0 on failure.
        """
        # load_session_from_file reports its own failures and returns 0
        return load_session_from_file(
            archive_path=file_path,
            name=name,
            gui_context=gui_context,
            format_name=format_name
        )

    def with_new_spectrum(self, new_spectrum: Optional[Spectrum]) -> 'Session':
        """
        Return a new Session instance with an updated spectrum.

        This is used by recipes that modify spectral data (e.g., smoothing,
        continuum fitting) to ensure history preservation.

        Parameters
        ----------
        new_spectrum : Spectrum or None
            The new spectral data object (``None``: a session without
            spectrum is copied as it is).

        Returns
        -------
        Session
            A shallow copy of the session pointing to the new spectrum.
        """
        constructor_args = {
            'name': self.name,
            'gui': self._gui,
            'spec': new_spectrum,
            'systs': self.systs,
        }
        new_session = Session(**constructor_args)
        new_session.log_manager = self.log_manager 
        new_session.saved_with_version = self.saved_with_version
        new_session._drop_stale_limits()
        return new_session

    def with_new_system_list(self, new_systs: SystemList) -> 'Session':
        """
        Return a new Session instance with an updated system list.

        Parameters
        ----------
        new_systs : SystemList
            The new system list object.

        Returns
        -------
        Session
            A shallow copy of the session pointing to the new system list.
        """
        # A list built anew (not from the old one) keeps the upper limits of
        # the session, then checked as any other change (phase 7, PR 7d.7)
        from astrocook.core.upper_limits import META_KEY, limits_of, with_limits
        if (new_systs is not None and META_KEY not in new_systs._data.meta
                and limits_of(self.systs)):
            new_systs = with_limits(new_systs, limits_of(self.systs))
        constructor_args = {
            'name': self.name,
            'gui': self._gui,
            'spec': self.spec,
            'systs': new_systs,
        }
        new_session = Session(**constructor_args)
        new_session.log_manager = self.log_manager
        new_session.saved_with_version = self.saved_with_version
        new_session._drop_stale_limits()
        return new_session

    def _drop_stale_limits(self) -> None:
        """Remove the upper limits that no longer describe the data and the
        model on their pixels (phase 7, PR 7d.7, Guido, 27 November 2026):
        a limit is not recomputed, it is removed with a WARNING that says
        why, and listed in ``extra['upper_limits_removed']`` of the result
        of the recipe."""
        from astrocook.core.upper_limits import limits_of
        if not limits_of(self.systs):
            return
        from astrocook.fitting.upper_limits import drop_stale
        from astrocook.recipes.result import report
        self.systs, removed = drop_stale(self.spec, self.systs)
        for lim, why in removed:
            logger.warning(f"The upper limit on {lim.series} at z = {lim.z:.5f} was removed: "
                           f"{why}. Run Upper Limit again to compute it on the new state.")
        if removed:
            report("upper_limits_removed", [
                {"uuid": lim.uuid, "series": lim.series, "z": lim.z, "reason": why}
                for lim, why in removed])
    
    def save(self, file_path: str, 
             initial_session: Optional['Session'] = None, 
             models: bool = False):
        """
        Save the current session state to an ``.acs2`` archive.

        The archive contains the full session state, metadata, the session
        log and (if ``initial_session`` is provided) the original data.
        Saving in the V1 ``.acs`` format is no longer supported: V1
        archives can still be opened, and Astrocook 1.9.0 can still write
        them.

        Parameters
        ----------
        file_path : str
            The destination path. ``.acs2`` is appended if missing.
        initial_session : Session, optional
            The state of the session *before* any modifications, saved in the
            archive so that it contains the original raw data for
            reproducibility.
        models : bool, optional
            Unused; kept for backward compatibility of the signature.

        Returns
        -------
        int
            Returns 0 on success.

        Raises
        ------
        ValueError
            If ``file_path`` has the V1 ``.acs`` extension.
        """
        if file_path.lower().endswith('.acs'):
            raise ValueError(
                "Saving in the V1 .acs format is no longer supported: save as "
                ".acs2, or use Astrocook 1.9.0 to write .acs archives.")
        if not file_path.lower().endswith('.acs2'):
            file_path += '.acs2'
        # Pass *both* the initial and final (self) session states
        save_archive_v2(
            session_v2_final=self, 
            session_v2_initial=initial_session,
            file_path=file_path
        )
        logger.info(f"Session saved to {file_path}.")
        return 0

# Old names (phase 6-quater, PR 6): see astrocook/_renamed.py
__getattr__ = renamed(__name__, {"SessionV2": "Session"})
