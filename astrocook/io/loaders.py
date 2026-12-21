from astropy.io import fits
from astropy.table import Table
import astropy.units as au
import itertools
import logging
import numpy as np
import os
import re
from typing import Callable, Dict, Optional, Tuple

# Import V2 structures from the core
from astrocook.core.structures import SpectrumData, DataColumn
from astrocook.core.model_grid import auto_edges
from astrocook.core.telluric import TELLURIC_COLUMN, TELLURIC_CORRECTED, TELLURIC_NAMES
from astrocook.core.units import (ARBITRARY_FLUX, FLUX_AUX_COLUMNS, known_unit,
                                  parse_flux_unit)
from astrocook.io import error_companion, tables

logger = logging.getLogger(__name__)

# --- The Registry ---
_LOADER_REGISTRY: Dict[str, Callable] = {}

def register_loader(format_name: str):
    """Decorator to register a new loader function."""
    def decorator(func):
        _LOADER_REGISTRY[format_name] = func
        return func
    return decorator

def get_loader(format_name: str) -> Optional[Callable]:
    return _LOADER_REGISTRY.get(format_name)

# --- Helpers ---

def _auto_limits(x_arr: np.ndarray, x_unit: au.Unit) -> Tuple[DataColumn, DataColumn]:
    """
    Calculates xmin/xmax (pixel edges) from centers, assuming contiguous pixels
    (the rule of :func:`astrocook.core.model_grid.auto_edges`, shared with
    ``import_model``, phase 7-ter, T2).
    """
    xmin, xmax = auto_edges(x_arr)
    return DataColumn(xmin, x_unit), DataColumn(xmax, x_unit)

def _x_unit_heuristics(x_arr: np.ndarray) -> au.Unit:
    """
    Heuristic to adjust wavelength unit if necessary.
    If unit is Angstrom and median > 3000, convert to nm.
    """
    x_unit = au.Angstrom
    if np.median(x_arr) > 3000: 
        x_arr = x_arr / 10.0
        x_unit = au.nm
    return x_arr, x_unit

def _axis_in_nm(x_arr: np.ndarray, unit_text, where: str, nm_below_3000: bool = False):
    """The axis of a table in the unit of its file (``TUNITn``), as
    ``(x, unit)`` (F200, as F195 did for the generic loader): converted to
    nm, except an axis in Å, which is left to :func:`_x_unit_heuristics`
    (in nm above 3000, as before: the numbers of the files already read
    right do not change). Without a unit, or with one that is not a length
    or cannot be read, the heuristic (Å, in nm above 3000), as before; with
    ``nm_below_3000`` the values below 3000 are taken in nm instead (the rule
    of :func:`tables.default_axis_unit`; the X-Shooter loader, F200: the ESO
    products give the axis in nm, 300-2500)."""
    unit = tables._fits_unit(unit_text)
    if unit is None or unit.physical_type != 'length':
        below = "nm" if nm_below_3000 else "Angstrom"
        if unit_text is not None and str(unit_text).strip():
            logger.info(f"The unit of the wavelength in {where} ({unit_text!r}) "
                        "cannot be read as a length: the wavelength is taken in "
                        f"Angstrom above 3000, in {below} below.")
        if nm_below_3000 and not np.nanmedian(np.asarray(x_arr, dtype=float)) > 3000:
            return np.asarray(x_arr, dtype=float), au.nm
        return _x_unit_heuristics(x_arr)
    if unit == au.Angstrom:
        return _x_unit_heuristics(x_arr)
    x = np.asarray(x_arr, dtype=float)
    if unit == au.nm:
        return x, au.nm
    return (x * unit).to_value(au.nm), au.nm


def _flux_unit(text, where: str):
    """The unit of the flux read in a header (``BUNIT``, ``TUNITn``), or the
    arbitrary flux of Astrocook if there is none or it cannot be read (phase
    6-quater, PR 8-bis: the loaders gave a physical unit, or none, whatever
    the file said)."""
    unit = parse_flux_unit(text)
    if unit is None:
        if text is not None and str(text).strip():
            logger.info(f"The unit of the flux in {where} ({text!r}) cannot be "
                        "read: the flux is in arbitrary units.")
        return ARBITRARY_FLUX
    return unit


def detect_file_format(file_path: str) -> str:
    path_lower = file_path.lower()
    if path_lower.endswith(('.acs', '.acs2')):
        return "archive"

    try:
        with fits.open(file_path, mode='readonly', memmap=True) as hdul:
            header = hdul[0].header
            ext_names = [h.name.upper() for h in hdul]
            
            # 0. Astrocook Checks (Header OR Columns)
            # A. Check Header Origin
            if 'ORIGIN' in header and 'Astrocook' in header['ORIGIN']:
                return "astrocook_fits"
            
            # B. Check Column Names (Robust fallback)
            # Look inside binary tables for 'x' and 'y' columns
            for hdu in hdul:
                if isinstance(hdu, (fits.BinTableHDU, fits.TableHDU)):
                    cols = [c.name.lower() for c in hdu.columns]
                    # If it has 'x' and 'y' (and maybe 'dy'), it's likely Astrocook
                    if 'x' in cols and 'y' in cols:
                        return "astrocook_fits"
            
            # 1. PypeIt spec1d (Multi-Extension Order-by-Order)
            # Look for HDU names like 'OBJ...-ORDER...'
            if any('ORDER' in en for en in ext_names):
                return "pypeit_spec1d_multi"

            # 2. PypeIt Coadds/Stacks
            if 'SPECTRUM' in ext_names:
                cols = hdul['SPECTRUM'].columns.names
                if any(c == 'wave_stack' for c in cols):
                    return "pypeit_stack"
                if 'ivar' in cols or 'sigma' in cols:
                    return "pypeit_coadd"

            # 2.5 PypeIt Telluric Models
            if 'MODEL' in ext_names:
                cols = hdul['MODEL'].columns.names
                if 'TELLURIC' in cols and 'OBJ_MODEL' in cols:
                    return "pypeit_tellmodel"
                
            # 3. ESPRESSO S2D
            if 'SCIDATA' in ext_names and \
               any(w in ext_names for w in ['WAVEDATA_VAC_BARY', 'WAVEDATA_AIR']):
                return "espresso_s2d_fits"

            # 3.5 ESPRESSO 1D product corrected for the tellurics by Molecfit
            # (F195: the generic loader took the TELLURIC_DATA extension,
            # its wavelength in micron as Å, its flux not corrected, no error)
            if _is_espresso_telluric_corr(hdul):
                return "espresso_telluric_corr"

            # 3.6 ESPRESSO 1D product not corrected for the tellurics
            # (S1D_*, F198: the generic loader knew no column wavelength)
            if _espresso_s1d_columns(hdul) is not None:
                return "espresso_s1d"

            # 4. X-Shooter Binary Table (Standard ESO)
            instrume = hdul[0].header.get('INSTRUME', '').upper()
            if ('XSHOOTER' in instrume) and 'BinTableHDU' in str(type(hdul[-1])):
                return "xshooter_fits"

            # 4.5 UVES_popler combined spectrum (e.g. SQUAD DR1, phase 7,
            # PR 7a.3)
            if _is_uves_popler(header):
                return "uves_popler"

            # 5. 1D image with a linear WCS (e.g. XSHOOTER_REDUCE: flux and
            # error in two files); the error file is given by error_file=
            if error_companion.is_fits_image_1d(file_path):
                return "fits_image_1d"
            
    except (OSError, fits.VerifyError):
        pass

    # CSV/ASCII checks
    try:
        with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
            # At most 10 lines: a shorter file is read too (F97: next() raised
            # StopIteration, and a CSV file of fewer than 10 lines went to the
            # generic loader, which reads FITS only)
            head = list(itertools.islice(f, 10))
        head_str = "".join(head).upper()
        # A table whose header names a telluric model (FT1: TRANS_MOLECFIT
        # sent it to a loader that read wave, flux, error only): read by
        # name, or refused as a model (phase 7-ter, T2)
        if _names_a_telluric_model(file_path): return "ascii_table"
        if "RESVEL" in head_str: return "ascii_resvel_header"
        if path_lower.endswith('.csv'): return "simple_csv"
        # Any other text table, read by the names of its columns (FT2: it
        # went to the generic loader, which reads FITS only)
        if tables.is_text_table(file_path): return "ascii_table"
    except OSError:
        pass

    return "generic_spectrum"

def _names_a_telluric_model(file_path: str) -> bool:
    """Whether the header of a text table names a telluric model column."""
    try:
        names = tables.text_column_names(file_path)
    except (ValueError, UnicodeDecodeError):
        return False
    lower = {n.lower() for n in names or ()}
    return any(n.lower() in lower for n in TELLURIC_NAMES[1:])


# --- Loader Implementations ---

@register_loader("astrocook_fits")
def load_astrocook_fits(file_path: str, **kwargs) -> SpectrumData:
    """
    Loader for FITS files generated by Astrocook.
    Expects columns: 'x' (Wave), 'y' (Flux), 'dy' (Error).
    """
    # Load the table (Astrocook saves to the first extension)
    # The units are read without a warning, arb_flux included (PR 8-bis)
    t = Table.read(file_path, format='fits', unit_parse_strict='silent')

    # 1. Identify Core Columns
    # Astrocook saves data as 'x', 'y', 'dy'.

    if 'x' in t.colnames: 
        x = t['x'].data
    elif 'wave' in t.colnames: 
        x = t['wave'].data
    else: 
        raise ValueError("Astrocook FITS must have 'x' or 'wave' column.")

    flux_name = 'y' if 'y' in t.colnames else 'flux'
    if 'y' in t.colnames: 
        y = t['y'].data
    elif 'flux' in t.colnames: 
        y = t['flux'].data
    else: 
        raise ValueError("Astrocook FITS must have 'y' or 'flux' column.")

    if 'dy' in t.colnames: 
        dy = t['dy'].data
    elif 'error' in t.colnames: 
        dy = t['error'].data
    else: 
        dy = np.zeros_like(y)

    # 2. Units
    # Astrocook V2 internal unit for 'x' is nm. 
    # We verify the unit if present, otherwise default to nm.
    x_unit = au.nm
    if hasattr(t['x'], 'unit') and t['x'].unit == au.Angstrom:
         x = x / 10.0

    # The unit of the file (PR 8-bis: it was always erg/(Angstrom s cm2))
    y_unit = known_unit(t[flux_name].unit)
    if y_unit is None or y_unit == au.dimensionless_unscaled:
        y_unit = ARBITRARY_FLUX

    # 3. Handle Auxiliary Columns
    # Automatically load 'cont', 'model', or other columns
    aux_cols = {}
    core_names = {'x', 'y', 'dy', 'xmin', 'xmax', 'wave', 'flux', 'err', 'error'}

    for col_name in t.colnames:
        if col_name not in core_names:
            data = t[col_name].data

            # Check for Continuum or Model to load with correct units
            if col_name in ['cont', 'continuum']:
                aux_cols['cont'] = DataColumn(data, y_unit, "Continuum")
            elif col_name in ['model']:
                aux_cols['model'] = DataColumn(data, y_unit, "Model")
            else:
                # General Aux (masks, etc.)
                aux_cols[col_name] = DataColumn(data, au.dimensionless_unscaled, col_name)

    # 4. Pixel Limits
    # If Astrocook saved xmin/xmax, use them. Otherwise calculate.
    if 'xmin' in t.colnames and 'xmax' in t.colnames:
        xmin = t['xmin'].data
        xmax = t['xmax'].data
        # Adjust units if necessary
        if hasattr(t['xmin'], 'unit') and t['xmin'].unit == au.Angstrom:
            xmin = xmin / 10.0
            xmax = xmax / 10.0
        xmin_col = DataColumn(xmin, x_unit)
        xmax_col = DataColumn(xmax, x_unit)
    else:
        xmin_col, xmax_col = _auto_limits(x, x_unit)

    # 5. Metadata
    with fits.open(file_path) as hdul:
        header = hdul[0].header
    meta = dict(header)
    meta['ORIGIN'] = 'astrocook_fits_loader'
    meta['FILENAME'] = file_path

    return SpectrumData(
        x=DataColumn(x, x_unit, "Wavelength"), 
        xmin=xmin_col, 
        xmax=xmax_col,
        y=DataColumn(y, y_unit, "Flux"), 
        dy=DataColumn(dy, y_unit, "Error"),
        aux_cols=aux_cols,
        meta=meta
    )


@register_loader("pypeit_coadd")
def load_pypeit_coadd(file_path: str, **kwargs) -> SpectrumData:
    """
    Loader for PypeIt 'Coadd' 1D files.
    Features: Sorts wavelength and removes negative/bad values.
    """
    data = Table.read(file_path, hdu='SPECTRUM')

    x = data['wave'].data
    y = data['flux'].data

    # Error handling: prefer sigma, fallback to IVAR
    if 'sigma' in data.columns:
        dy = data['sigma'].data
    elif 'ivar' in data.columns:
        ivar = data['ivar'].data
        with np.errstate(divide='ignore', invalid='ignore'):
            dy = np.sqrt(1.0 / ivar)
        dy[~np.isfinite(dy)] = np.inf 
    else:
        dy = np.zeros_like(y)

    mask_in = data['mask'].data if 'mask' in data.columns else np.zeros_like(y, dtype=int)

    # --- CRITICAL FIX: CLEAN AND SORT ---
    # 1. Filter invalid wavelengths (<= 0) and NaNs
    valid_mask = (x > 1.0) & np.isfinite(x) & np.isfinite(y)

    x = x[valid_mask]
    y = y[valid_mask]
    dy = dy[valid_mask]
    mask_in = mask_in[valid_mask]

    # 2. Sort by Wavelength
    sort_idx = np.argsort(x)
    x = x[sort_idx]
    y = y[sort_idx]
    dy = dy[sort_idx]
    mask_in = mask_in[sort_idx]

    # 3. Units (the TUNIT of wave; without one, the heuristic: F200)
    x, x_unit = _axis_in_nm(x, data['wave'].unit, "the TUNIT of wave")
    # Arbitrary (PR 8-bis: dimensionless); the unit of a fluxed spectrum
    # (FLUXED) waits for a sample file
    y_unit = ARBITRARY_FLUX

    # 4. Build Structure
    x_col = DataColumn(x, x_unit, "Wavelength")
    xmin_col, xmax_col = _auto_limits(x, x_unit)
    aux_cols = {'quality': DataColumn(mask_in, au.dimensionless_unscaled, "PypeIt Mask")}

    with fits.open(file_path) as hdul:
        meta = dict(hdul[0].header)
    meta['ORIGIN'] = 'pypeit_coadd'

    return SpectrumData(
        x=x_col, xmin=xmin_col, xmax=xmax_col,
        y=DataColumn(y, y_unit), 
        dy=DataColumn(dy, y_unit),
        aux_cols=aux_cols,
        meta=meta
    )

@register_loader("pypeit_spec1d_multi")
def load_pypeit_spec1d_multi(file_path: str, **kwargs) -> SpectrumData:
    """
    Loader for PypeIt 'spec1d' Multi-Extension FITS.
    Stitches echelle orders (extensions named 'ORDERxxxx') into one structure.
    """
    x_list, y_list, dy_list, mask_list, order_list = [], [], [], [], []
    wave_unit = None  # the TUNIT of OPT_WAVE of the first order (F200)

    with fits.open(file_path) as hdul:
        meta = dict(hdul[0].header)

        # Iterate over all HDUs
        for hdu in hdul:
            # Identify Order extensions
            if isinstance(hdu, (fits.BinTableHDU, fits.TableHDU)) and 'ORDER' in hdu.name:

                # Extract Order Number from name (e.g. "...ORDER0030")
                try:
                    order_num = int(re.search(r'ORDER(\d+)', hdu.name).group(1))
                except (AttributeError, ValueError):
                    # No ORDER<n> in the name of the extension
                    order_num = 0

                data = hdu.data

                # Grab Optimal Extraction columns (OPT_*)
                if 'OPT_WAVE' not in data.names: continue

                wave = data['OPT_WAVE']
                if wave_unit is None:
                    wave_unit = hdu.columns['OPT_WAVE'].unit
                flux = data['OPT_FLAM'] # Flux density

                # Error (SIG preferred)
                if 'OPT_FLAM_SIG' in data.names:
                    err = data['OPT_FLAM_SIG']
                elif 'OPT_FLAM_IVAR' in data.names:
                    ivar = data['OPT_FLAM_IVAR']
                    with np.errstate(divide='ignore', invalid='ignore'):
                        err = np.sqrt(1.0 / ivar)
                    err[~np.isfinite(err)] = np.inf
                else:
                    err = np.zeros_like(flux)

                mask = data['OPT_MASK'] if 'OPT_MASK' in data.names else np.zeros_like(flux, dtype=int)

                # Filter valid pixels within the order immediately
                valid = (wave > 1.0) & np.isfinite(wave) & np.isfinite(flux)

                x_list.append(wave[valid])
                y_list.append(flux[valid])
                dy_list.append(err[valid])
                mask_list.append(mask[valid])
                order_list.append(np.full_like(wave[valid], order_num))

    if not x_list:
        raise ValueError("No valid 'ORDER' extensions found in PypeIt spec1d file.")

    # Concatenate all orders
    x = np.concatenate(x_list)
    y = np.concatenate(y_list)
    dy = np.concatenate(dy_list)
    q = np.concatenate(mask_list)
    o = np.concatenate(order_list)

    # Sort the stitched result by wavelength
    sort_idx = np.argsort(x)
    x = x[sort_idx]
    y = y[sort_idx]
    dy = dy[sort_idx]
    q = q[sort_idx]
    o = o[sort_idx]

    # Units (the TUNIT of OPT_WAVE; without one, the heuristic: F200)
    x, x_unit = _axis_in_nm(x, wave_unit, "the TUNIT of OPT_WAVE")
    # Arbitrary (PR 8-bis: dimensionless); OPT_FLAM of a fluxed spectrum
    # waits for a sample file
    y_unit = ARBITRARY_FLUX

    # Build structure
    x_col = DataColumn(x, x_unit, "Wavelength")
    xmin_col, xmax_col = _auto_limits(x, x_unit)

    aux_cols = {
        'quality': DataColumn(q, au.dimensionless_unscaled, "PypeIt Mask"),
        'order': DataColumn(o, au.dimensionless_unscaled, "Echelle Order")
    }

    meta['ORIGIN'] = 'pypeit_spec1d_multi'
    meta['plot_style'] = 'scatter' # Suggest scatter for echelle data

    return SpectrumData(
        x=x_col, xmin=xmin_col, xmax=xmax_col,
        y=DataColumn(y, y_unit), 
        dy=DataColumn(dy, y_unit),
        aux_cols=aux_cols,
        meta=meta
    )


@register_loader("pypeit_stack")
def load_pypeit_stack(file_path: str, **kwargs) -> SpectrumData:
    """
    Loader for PypeIt 'OrderStack' files (Arrays stored in a single table row).
    """
    # Load the table, accessing the first row immediately
    t = Table.read(file_path, hdu='SPECTRUM')
    row = t[0] # The data is in the cells of the first row

    # 1. Wavelength
    x = row['wave_stack']
    # The TUNIT of wave_stack; without one, the heuristic (F200)
    x, x_unit = _axis_in_nm(x, t['wave_stack'].unit, "the TUNIT of wave_stack")

    # 2. Flux
    y = row['flux_stack']
    y_unit = ARBITRARY_FLUX  # PR 8-bis: dimensionless

    # 3. Error
    if 'sigma_stack' in t.columns:
         dy = row['sigma_stack']
    elif 'ivar_stack' in t.columns:
         ivar = row['ivar_stack']
         with np.errstate(divide='ignore', invalid='ignore'):
             dy = np.sqrt(1.0 / ivar)
         dy[~np.isfinite(dy)] = np.inf
    else:
         dy = np.zeros_like(y)

    # 4. Aux
    aux_cols = {}
    if 'mask_stack' in t.columns:
        aux_cols['quality'] = DataColumn(
            row['mask_stack'], au.dimensionless_unscaled, "PypeIt Stack Mask"
        )

    # 5. Metadata
    with fits.open(file_path) as hdul:
        meta = dict(hdul[0].header)
    meta['ORIGIN'] = 'pypeit_stack'

    x_col = DataColumn(x, x_unit)
    xmin_col, xmax_col = _auto_limits(x, x_unit)

    return SpectrumData(
        x=x_col, xmin=xmin_col, xmax=xmax_col,
        y=DataColumn(y, y_unit), 
        dy=DataColumn(dy, y_unit),
        aux_cols=aux_cols,
        meta=meta
    )

@register_loader("pypeit_tellmodel")
def load_pypeit_tellmodel(file_path: str, **kwargs) -> SpectrumData:
    """
    Loader for PypeIt Telluric Model files.
    Extracts the 1D arrays from the 'MODEL' extension's single row.
    """
    with fits.open(file_path) as hdul:
        # The data is located in the 'MODEL' extension
        data = hdul['MODEL'].data

        # Flatten the arrays (extracting them from the 1-row table format)
        x = data['WAVE'].flatten()
        y = data['TELLURIC'].flatten()
        dy = np.zeros_like(y) # Models typically don't have pixel-by-pixel errors here

        obj_model = data['OBJ_MODEL'].flatten()

        # 1. Filter invalid padding (<= 0) and NaNs
        valid_mask = (x > 0.0) & np.isfinite(x) & np.isfinite(y)

        x = x[valid_mask]
        y = y[valid_mask]
        dy = dy[valid_mask]
        obj_model = obj_model[valid_mask]

        # 2. Sort by Wavelength
        sort_idx = np.argsort(x)

        x = x[sort_idx]
        y = y[sort_idx]
        dy = dy[sort_idx]
        obj_model = obj_model[sort_idx]

        # The TUNIT of WAVE; without one, the heuristic (Angstrom, in nm
        # above 3000; F200)
        x, x_unit = _axis_in_nm(x, hdul['MODEL'].columns['WAVE'].unit,
                                "the TUNIT of WAVE")
        y_unit = au.dimensionless_unscaled

        # Build Core Columns
        x_col = DataColumn(x, x_unit, "Wavelength")
        xmin_col, xmax_col = _auto_limits(x, x_unit)

        y_col = DataColumn(y, y_unit, "Telluric Transmission")
        dy_col = DataColumn(dy, y_unit, "Error")

        # Stash the Quasar/Object model as an auxiliary column
        aux_cols = {
            # A flux (PR 8-bis: dimensionless, as the transmission)
            'obj_model': DataColumn(obj_model, ARBITRARY_FLUX, "Object Model"),
            # The transmission in its column too (phase 7-ter, T1, FT4); the
            # file is a model, not a spectrum: its import is T2's
            TELLURIC_COLUMN: DataColumn(y.copy(), au.dimensionless_unscaled,
                                        "Telluric Transmission"),
        }

        meta = dict(hdul[0].header)
        meta['ORIGIN'] = 'pypeit_tellmodel_loader'

        return SpectrumData(
            x=x_col, xmin=xmin_col, xmax=xmax_col,
            y=y_col, dy=dy_col,
            aux_cols=aux_cols,
            meta=meta
        )


def _first_line_is_numeric(file_path: str) -> bool:
    """True if the first line with data (not empty, not a comment) of a CSV
    file holds numbers only, that is, the file has no header."""
    with open(file_path, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            try:
                [float(v) for v in line.split(',')]
            except ValueError:
                return False
            return True
    return False


def _is_ecsv(file_path: str) -> bool:
    """Whether the file is an ECSV file (``# %ECSV`` on the first line), as
    ``export_ascii`` writes since phase 6-quater, PR 8-bis."""
    with open(file_path, 'r', encoding='utf-8', errors='replace') as f:
        return f.readline().startswith('# %ECSV')


@register_loader("simple_csv")
def load_simple_csv(file_path: str, **kwargs) -> SpectrumData:
    """
    Loader of CSV files.

    - The files of ``export_ascii`` (ECSV, phase 6-quater, PR 8-bis): the
      columns by name (``lam``, ``lammin``, ``lammax``, ``F``, ``dF``, or
      ``x``, ..., ``dy``), with their units and the emission redshift; the
      other columns (``cont``, ...) are read too (F129: they were lost, and
      the units assumed).
    - A file whose header names ``x``, ``y`` and ``dy`` (written by
      ``export_ascii`` before PR 8-bis): the columns by name, the axis in
      nm (Å above 3000, F195), the flux in arbitrary units (F129: by position, so the file of the
      whole spectrum, ``x,xmin,xmax,y,dy,...``, gave ``xmin`` as the flux).
    - Any other: the first three columns are x (nm; Å above 3000, F195),
      y and dy, by position,
      with a header of any names or without one (F100: the first line was
      always taken as the names, and a file of numbers only did not open);
      the flux in arbitrary units (PR 8-bis: erg/(Angstrom s cm2) was
      assumed).
    """
    if _is_ecsv(file_path):
        return _load_named_csv(Table.read(file_path, format='ascii.ecsv'), file_path)
    if _first_line_is_numeric(file_path):
        data = Table.read(file_path, format='ascii.no_header', delimiter=',',
                          comment='#')
    else:
        data = Table.read(file_path, format='ascii.csv', comment='#')
        if {'x', 'y', 'dy'} <= set(data.colnames):
            return _load_named_csv(data, file_path)
    if len(data.colnames) < 3:
        raise ValueError(f"The file has {len(data.colnames)} columns: three are "
                         "needed (x, y, dy).")

    # 1. Extract raw numpy arrays
    x, y, dy = (np.asarray(data[name], dtype=float) for name in data.colnames[:3])

    # 2. Define Units: the axis by the rule of the files without a unit, in
    # nm (F195: always nm, and an axis in Å was read ten times too red)
    x = x * (1 * tables.default_axis_unit(x)).to_value(au.nm)
    x_unit = au.nm
    y_unit = ARBITRARY_FLUX  # PR 8-bis: erg/(Angstrom s cm2) was assumed

    # 3. Create Data Columns
    x_col = DataColumn(x, x_unit, "Wavelength")
    y_col = DataColumn(y, y_unit, "Flux")
    dy_col = DataColumn(dy, y_unit, "Error")

    # 4. Use helper for limits
    xmin_col, xmax_col = _auto_limits(x, x_unit)

    # 5. Metadata
    meta = {'ORIGIN': 'simple_csv_loader', 'FILE': file_path}

    # 6. Return the Data Core
    return SpectrumData(
        x=x_col, xmin=xmin_col, xmax=xmax_col,
        y=y_col, dy=dy_col,
        aux_cols={},
        meta=meta
    )


def _load_named_csv(table: Table, file_path: str) -> SpectrumData:
    """A CSV file whose columns are known by name (see :func:`load_simple_csv`):
    without a unit, the axis is in Å above 3000 and in nm below (F195) and
    the flux in arbitrary units."""
    return spectrum_from_table(table, file_path, 'simple_csv_loader')


def _model_not_spectrum(file_path: str, column: str) -> ValueError:
    return ValueError(
        f"{file_path} has a telluric model ({column}) and no flux: it is a model, "
        "not a spectrum. Open the spectrum, then import the model into it with "
        "File > Import Model... (the recipe import_model).")


def spectrum_from_table(table: Table, file_path: str, origin: str) -> SpectrumData:
    """A spectrum from a table whose columns are known by name (the names of
    :mod:`astrocook.io.tables`: ``x``/``lam``/``wave``, ``y``/``F``/``flux``,
    ``dy``/``dF``/``err``, the edges ``xmin``/``lammin`` and
    ``xmax``/``lammax``); the other columns are auxiliary. Without a unit,
    the axis is in Å above 3000 and in nm below
    (:func:`astrocook.io.tables.default_axis_unit`, F195) and the flux in
    arbitrary units; a flux column
    (``cont``, ``model``) without a unit is in the unit of the flux, any
    other dimensionless. A telluric transmission (``trans_molecfit``,
    ``mtrans``, ``TELLURIC``) goes to ``telluric`` (phase 7-ter, T2;
    ``telluric_model`` is renamed when the spectrum is built). A table with
    a telluric model and no flux is refused: it is imported with
    ``import_model`` (FT1). The emission redshift and the zero of an axis
    in velocity are read from the metadata (ECSV of ``export_ascii``)."""
    used: list = []

    def take(names):
        name = tables.find_column(table, names, exclude=used)
        if name is not None:
            used.append(name)
        return name

    x_name = take(tables.AXIS_NAMES)
    y_name = take(tables.FLUX_NAMES)
    if y_name is None:
        model = tables.find_column(table, TELLURIC_NAMES, exclude=used)
        if model is not None:
            raise _model_not_spectrum(file_path, model)
    dy_name = take(tables.ERROR_NAMES)
    missing = [n for n, got in (('x', x_name), ('y', y_name), ('dy', dy_name)) if got is None]
    if missing:
        raise ValueError(f"The file has no column {', '.join(missing)} (or lam, F, dF).")
    lo_name = take(tables.XMIN_NAMES)
    hi_name = take(tables.XMAX_NAMES)

    def values_unit(name):
        return np.asarray(table[name], dtype=float), known_unit(table[name].unit)

    x, x_unit = values_unit(x_name)
    # Without a unit, the axis by the rule of the files without one, in nm as
    # the FITS loaders (F195: always nm, and an axis in Å read ten times too
    # red); edges without a unit are in the unit of the axis
    scale = 1.0
    if x_unit is None or x_unit == au.dimensionless_unscaled:
        scale = (1 * tables.default_axis_unit(x)).to_value(au.nm)
        x, x_unit = x * scale, au.nm
    y, y_unit = values_unit(y_name)
    y_unit = y_unit if y_unit is not None and y_unit != au.dimensionless_unscaled \
        else ARBITRARY_FLUX
    dy, dy_unit = values_unit(dy_name)
    x_col = DataColumn(x, x_unit, "Wavelength")
    if lo_name is not None and hi_name is not None:
        def edge(name):
            values, unit = values_unit(name)
            if unit is None or unit == au.dimensionless_unscaled:
                return DataColumn(values * scale, x_unit)
            return DataColumn(values, unit)
        xmin_col, xmax_col = edge(lo_name), edge(hi_name)
    else:
        if lo_name is not None:
            used.remove(lo_name)
        if hi_name is not None:
            used.remove(hi_name)
        xmin_col, xmax_col = _auto_limits(x, x_unit)
    telluric = tables.find_column(table, TELLURIC_NAMES[2:], exclude=used)
    aux = {}
    for name in table.colnames:
        if name in used:
            continue
        values = np.asarray(table[name])
        unit = known_unit(table[name].unit)
        out_name = name
        if name == telluric and TELLURIC_COLUMN not in table.colnames:
            out_name = TELLURIC_COLUMN
        if unit is None:
            # A flux column without a unit is in the unit of the flux
            unit = y_unit if out_name in FLUX_AUX_COLUMNS else au.dimensionless_unscaled
        aux[out_name] = DataColumn(values, unit)
    return SpectrumData(
        x=x_col, xmin=xmin_col, xmax=xmax_col,
        y=DataColumn(y, y_unit, "Flux"),
        dy=DataColumn(dy, dy_unit or y_unit, "Error"),
        aux_cols=aux, meta={'ORIGIN': origin, 'FILE': file_path},
        z_em=float(table.meta.get('z_em', 0.0)),
        # The zero of an axis in velocity, written by Astrocook (F84)
        z_ref=(float(table.meta['z_ref'])
               if table.meta.get('z_ref') is not None and x_unit.is_equivalent(au.km / au.s)
               else None))


# The loader of the ASCII telluric models before 2.8.0 (FT1), absorbed: its
# format name is kept for the scripts that pass it
@register_loader("ascii_telluric_model")
@register_loader("ascii_table")
def load_ascii_table(file_path: str, **kwargs) -> SpectrumData:
    """
    Loader of text tables (phase 7-ter, T2, FT2): columns separated by
    spaces, tabs or commas, named by a header line, also commented
    (``# x xmin xmax y dy``), read by :func:`astrocook.io.tables.read_table`
    and taken by name (:func:`spectrum_from_table`). Without a header, the
    first three columns are x, y and dy, by position, as for the CSV
    files (x in Å above 3000, nm below, F195). A file with a telluric model and no flux (e.g. the Molecfit
    models ``# x xmin xmax trans_molecfit dy``) is refused, with a message
    that points to *File > Import Model...* (FT1: the loader of
    ``TRANS_MOLECFIT`` files read the columns wave, flux, error separated by
    tabs only, and wrote the transmission in ``model`` too).
    """
    table = tables.read_table(file_path)
    if table.colnames and table.colnames[0] == 'col1':
        if len(table.colnames) < 3:
            raise ValueError(f"The file has {len(table.colnames)} columns: three are "
                             "needed (x, y, dy).")
        table = Table([table[c] for c in table.colnames[:3]], names=['x', 'y', 'dy'])
    return spectrum_from_table(table, file_path, 'ascii_table_loader')


@register_loader("ascii_resvel_header")
def load_ascii_with_resvel_header(file_path: str, **kwargs) -> SpectrumData:
    """
    Robust loader for ASCII files with 'RESVEL' headers and inline source tags.
    Handles files where data rows might be split across lines or mixed with tags.
    """
    meta = {'ORIGIN': 'ascii_resvel_loader', 'FILE': file_path}
    resol_values = []
    all_values = []

    # Use utf-8-sig to handle potential Byte Order Marks (BOM)
    with open(file_path, 'r', encoding='utf-8-sig', errors='replace') as f:
        for line in f:
            line = line.strip()
            if not line: continue

            # 1. Extract RESVEL metadata (and skip line if it's purely metadata)
            if 'RESVEL' in line:
                match = re.search(r'RESVEL\s*[:=]?\s*([0-9\.]+)', line)
                if match:
                    resol_values.append(float(match.group(1)))
                # We assume lines with RESVEL don't contain spectral data points
                continue

            # 2. Remove tags which might appear mid-stream
            # Regex removes "" but leaves the numbers around it
            line_clean = re.sub(r'\\', '', line)

            # 3. Extract numbers
            # This handles cases where X is on one line and Y DY are on the next
            try:
                # Split by whitespace and convert to float
                # We iterate so we can catch non-numeric garbage without losing the whole line
                for token in line_clean.split():
                    try:
                        all_values.append(float(token))
                    except ValueError:
                        pass # Ignore non-numeric tokens
            except (ValueError, TypeError):
                continue

    # 4. Reshape Data
    # We expect a multiple of 3 (Wave, Flux, Err)
    total_points = len(all_values)
    if total_points == 0:
        raise ValueError(f"No numeric data found in {file_path}")

    if total_points % 3 != 0:
        logger.warning(f"{total_points} values, not a multiple of 3 (x, y, dy): "
                       "the last ones are dropped.")
        valid_len = (total_points // 3) * 3
        all_values = all_values[:valid_len]

    data = np.array(all_values).reshape(-1, 3)

    x = data[:, 0]
    y = data[:, 1]
    dy = data[:, 2]

    # 5. Units (Assumption: Angstrom for X, dimensionless for Y)
    # Heuristic: If median > 500, it's almost certainly Angstroms (UV/Optical)
    # Lya is 1215 A (121.5 nm). 
    if np.median(x) > 500:
        logger.info("Wavelengths read in Å (median above 500) and converted to nm.")
        x = x / 10.0
        x_unit = au.nm
    else:
        logger.info("Wavelengths read in nm (median below 500).")
        x_unit = au.nm

    y_unit = ARBITRARY_FLUX  # PR 8-bis: dimensionless

    # 6. Build Columns
    x_col = DataColumn(x, x_unit, "Wavelength")
    y_col = DataColumn(y, y_unit, "Flux")
    dy_col = DataColumn(dy, y_unit, "Error")
    xmin_col, xmax_col = _auto_limits(x, x_unit)

    # 7. Handle Resolution
    aux_cols = {}
    if resol_values:
        # Use the median if multiple RESVELs found (e.g. multiple sources stitched in file)
        final_resol = np.median(resol_values)
        c_kms = 299792.458
        # The column only, in km/s (#526)
        resol_arr = np.full_like(x, final_resol)
        aux_cols['resol'] = DataColumn(resol_arr, au.km/au.s, "Resolution (FWHM km/s)")
        logger.info(f"{len(x)} pixels read; resolution FWHM {final_resol} km/s "
                    f"(R = {c_kms / final_resol:.0f}).")

    return SpectrumData(
        x=x_col, xmin=xmin_col, xmax=xmax_col,
        y=y_col, dy=dy_col,
        aux_cols=aux_cols,
        meta=meta
    )


@register_loader("espresso_s2d_fits")
def load_espresso_s2d_fits(file_path: str, **kwargs) -> SpectrumData:
    """
    Loader for ESPRESSO S2D (Order-by-Order) FITS files.
    Correctly handles pixel widths by computing them in 2D before flattening.
    """
    with fits.open(file_path) as hdul:
        header = hdul[0].header

        # Helper to safely get data or return None
        def get_data(key):
            if key in hdul: return hdul[key].data
            return None

        wave_data = get_data('WAVEDATA_VAC_BARY')
        if wave_data is None: wave_data = get_data('WAVEDATA_AIR') # Fallback

        sci_data = get_data('SCIDATA')
        # BUNIT of the flux, per pixel: divided by the width of the pixel in
        # Angstrom below (PR 8-bis: dimensionless)
        bunit = (hdul['SCIDATA'].header.get('BUNIT') if 'SCIDATA' in hdul else None) \
            or header.get('BUNIT')
        err_data = get_data('ERRDATA')
        qual_data = get_data('QUALDATA')
        tell_data = get_data('TELLURIC_CORRECTION') 

        if wave_data is None or sci_data is None:
            raise ValueError("Essential extensions (WAVEDATA, SCIDATA) missing.")

        # --- CRITICAL FIX START ---
        # 1. Compute pixel widths and limits in 2D (per order)
        # This preserves the physical dispersion of the instrument.
        pixel_widths = np.gradient(wave_data, axis=1)

        # Divide Flux and Error by dlambda to get Flux Density
        with np.errstate(divide='ignore', invalid='ignore'):
            sci_data = sci_data / pixel_widths
            if err_data is not None:
                err_data = err_data / pixel_widths

        # Calculate physical edges (2D)
        half_widths = np.abs(pixel_widths) / 2.0
        xmin_data = wave_data - half_widths
        xmax_data = wave_data + half_widths
        # --- CRITICAL FIX END ---

        # 2. Create 'Order' Index Array
        n_orders, n_pixels = wave_data.shape
        order_idx = np.repeat(np.arange(n_orders), n_pixels).reshape(n_orders, n_pixels)

        # 3. Flatten (Ravel) 2D arrays into 1D
        x = np.ravel(wave_data)/10
        y = np.ravel(sci_data)
        dy = np.ravel(err_data) if err_data is not None else np.zeros_like(y)
        q = np.ravel(qual_data) if qual_data is not None else np.zeros_like(y, dtype=int)
        o = np.ravel(order_idx)
        t = np.ravel(tell_data) if tell_data is not None else None

        # Flatten the pre-computed limits (convert to nm)
        xmin = np.ravel(xmin_data)/10
        xmax = np.ravel(xmax_data)/10

        # 4. Filter Valid Wavelengths
        valid_wave = (x > 0)
        x, y, dy, q, o = x[valid_wave], y[valid_wave], dy[valid_wave], q[valid_wave], o[valid_wave]
        xmin, xmax = xmin[valid_wave], xmax[valid_wave]
        if t is not None: t = t[valid_wave]

        # 5. Sort by Wavelength
        # We sort everything to keep V2 algorithms happy, but we carry 
        # the physically correct xmin/xmax with us.
        sort_idx = np.argsort(x)
        x = x[sort_idx]
        y = y[sort_idx]
        dy = dy[sort_idx]
        q = q[sort_idx]
        o = o[sort_idx]
        xmin = xmin[sort_idx]
        xmax = xmax[sort_idx]
        if t is not None: t = t[sort_idx]

        # 6. Apply Quality Cut
        good_quality = (q < 1)
        x, y, dy, q, o = x[good_quality], y[good_quality], dy[good_quality], q[good_quality], o[good_quality]
        xmin, xmax = xmin[good_quality], xmax[good_quality]
        if t is not None: t = t[good_quality]

        # 7. Units and Columns
        x_unit = au.nm
        y_unit = _flux_unit(bunit, 'BUNIT')
        if y_unit != ARBITRARY_FLUX:
            y_unit = y_unit / au.Angstrom

        # DO NOT call _auto_limits(x). Use our pre-computed columns.
        xmin_col = DataColumn(xmin, x_unit)
        xmax_col = DataColumn(xmax, x_unit)

        aux_cols = {
            'quality': DataColumn(q, au.dimensionless_unscaled, "Quality Flag"),
            'order': DataColumn(o, au.dimensionless_unscaled, "Echelle Order Index")
        }
        if t is not None:
            aux_cols['telluric_corr'] = DataColumn(t, au.dimensionless_unscaled, "Telluric Correction")

        meta = dict(header)
        meta['ORIGIN'] = 'espresso_s2d_loader'
        meta['plot_style'] = 'scatter' 

        return SpectrumData(
            x=DataColumn(x, x_unit), xmin=xmin_col, xmax=xmax_col,
            y=DataColumn(y, y_unit), dy=DataColumn(dy, y_unit),
            aux_cols=aux_cols,
            meta=meta
        )

    
def _is_espresso_telluric_corr(hdul) -> bool:
    """Whether a FITS file is a 1D product of the ESPRESSO pipeline corrected
    for the tellurics by Molecfit (``PRO CATG = SCIENCE_TELLURIC_CORR``): the
    first extension a table with ``wavelength`` and ``flux_cal``, and the
    Molecfit extension ``TELLURIC_DATA``."""
    if len(hdul) < 2 or not isinstance(hdul[1], fits.BinTableHDU):
        return False
    names = {h.name.upper() for h in hdul}
    cols = {c.name.lower() for c in hdul[1].columns}
    return 'TELLURIC_DATA' in names and {'wavelength', 'flux_cal', 'error_cal'} <= cols


@register_loader("espresso_telluric_corr")
def load_espresso_telluric_corr(file_path: str, **kwargs) -> SpectrumData:
    """
    Loader of the 1D products of the ESPRESSO pipeline corrected for the
    tellurics by Molecfit (``*_SCIENCE_TELLURIC_CORR*.fits``, F195).

    The first extension holds the spectrum: ``wavelength`` (Å, the frame of
    the science product), ``flux_cal`` and ``error_cal`` (with their
    ``TUNIT``); ``WAVE_TV`` is the wavelength in the frame of the tellurics
    (topocentric), not read. The flux is already corrected: on the file of
    F195 ``flux_cal`` is the ``cflux`` of ``TELLURIC_DATA``, which is its
    ``flux`` divided by ``mtrans``; so the spectrum has the flag
    ``TELLURIC_CORRECTED``. The Molecfit transmission ``mtrans`` of
    ``TELLURIC_DATA`` (one row per pixel, the same order) goes to the column
    ``telluric``, for the identification and the masks; it is not read if
    its length differs.
    """
    with fits.open(file_path) as hdul:
        header = hdul[0].header
        table = tables._hdu_table(hdul[1])
        mtrans = None
        tell = hdul['TELLURIC_DATA'].data
        if tell is not None and 'mtrans' in tell.columns.names:
            mtrans = np.asarray(tell['mtrans'], dtype=float).reshape(-1)

        wave = table['wavelength']
        x_file_unit = known_unit(wave.unit) or au.Angstrom
        x = (np.asarray(wave, dtype=float) * x_file_unit).to_value(au.nm)
        y = np.asarray(table['flux_cal'], dtype=float)
        dy = np.asarray(table['error_cal'], dtype=float)
        y_unit = _flux_unit(hdul[1].columns['flux_cal'].unit, "the TUNIT of flux_cal")

        aux_cols = {}
        if mtrans is not None and len(mtrans) == len(x):
            aux_cols[TELLURIC_COLUMN] = DataColumn(
                mtrans, au.dimensionless_unscaled, "Telluric Model Transmission")
        elif mtrans is not None:
            logger.warning(f"The telluric transmission (mtrans) of {file_path} has "
                           f"{len(mtrans)} pixels, the spectrum {len(x)}: not read.")

        order = np.argsort(x, kind='stable')
        x, y, dy = x[order], y[order], dy[order]
        aux_cols = {k: DataColumn(c.values[order], c.unit, c.description)
                    for k, c in aux_cols.items()}

        x_col = DataColumn(x, au.nm, "Wavelength")
        xmin_col, xmax_col = _auto_limits(x, au.nm)
        meta = dict(header)
        meta['ORIGIN'] = 'espresso_telluric_corr_loader'
        meta['FILENAME'] = file_path
        meta[TELLURIC_CORRECTED] = True

        return SpectrumData(
            x=x_col, xmin=xmin_col, xmax=xmax_col,
            y=DataColumn(y, y_unit, "Flux"), dy=DataColumn(dy, y_unit, "Error"),
            aux_cols=aux_cols,
            meta=meta
        )


#: The flux and error of an ESPRESSO S1D product, in order of preference:
#: the flux-calibrated ones (``*_FLUXCAL_*``), then the others (F198)
ESPRESSO_S1D_FLUX = (('flux_cal', 'error_cal'), ('flux', 'error'))


def _espresso_s1d_columns(hdul) -> Optional[Tuple[str, str]]:
    """The names of the flux and of the error of a 1D product of the ESPRESSO
    pipeline (``INSTRUME = ESPRESSO``, the first extension a table with
    ``wavelength``, and ``flux_cal``-``error_cal`` or ``flux``-``error``),
    or None if the file is not one. The product corrected by Molecfit
    (with ``TELLURIC_DATA``) has a loader of its own."""
    if 'ESPRESSO' not in str(hdul[0].header.get('INSTRUME', '')).upper():
        return None
    if len(hdul) < 2 or not isinstance(hdul[1], fits.BinTableHDU):
        return None
    if 'TELLURIC_DATA' in {h.name.upper() for h in hdul}:
        return None
    cols = {c.name.lower(): c.name for c in hdul[1].columns}
    if 'wavelength' not in cols:
        return None
    for flux, error in ESPRESSO_S1D_FLUX:
        if flux in cols and error in cols:
            return cols[flux], cols[error]
    return None


@register_loader("espresso_s1d")
def load_espresso_s1d(file_path: str, **kwargs) -> SpectrumData:
    """
    Loader of the 1D products of the ESPRESSO pipeline not corrected for the
    tellurics (``*_S1D_*.fits``, e.g. ``S1D_SKYSUB_FLUXCAL_A``; F198), the
    counterpart of :func:`load_espresso_telluric_corr`.

    The first extension holds the spectrum: ``wavelength`` (the frame of
    the product, barycentric; in its ``TUNIT``, Å without one), and the
    flux with its error, ``flux_cal`` and ``error_cal`` if the file has
    them, otherwise ``flux`` and ``error`` (in the ``TUNIT`` of the flux;
    arbitrary units without one). The other columns are not read. A pixel
    whose error is zero or not finite is not valid: its error is set to
    infinity (the rule of :func:`load_fits_image_1d` and of ``ivar = 0``;
    the pipeline writes flux and error 0 where it has no data). The pixels
    without a finite wavelength or flux are dropped.
    """
    with fits.open(file_path) as hdul:
        names = _espresso_s1d_columns(hdul)
        if names is None:
            raise ValueError(f"{os.path.basename(file_path)} is not an ESPRESSO S1D "
                             "product: its first extension has no wavelength with "
                             "flux_cal and error_cal (or flux and error).")
        flux_name, error_name = names
        header = hdul[0].header
        table = tables._hdu_table(hdul[1])
        x_name = tables.find_column(table, ['wavelength'])
        if x_name is None or flux_name not in table.colnames \
                or error_name not in table.colnames:
            raise ValueError(f"{os.path.basename(file_path)}: the columns of the "
                             "spectrum are not one value per pixel.")
        wave = table[x_name]
        x_file_unit = known_unit(wave.unit) or au.Angstrom
        x = (np.asarray(wave, dtype=float) * x_file_unit).to_value(au.nm)
        y = np.asarray(table[flux_name], dtype=float)
        dy = np.asarray(table[error_name], dtype=float)
        y_unit = _flux_unit(hdul[1].columns[flux_name].unit,
                            f"the TUNIT of {flux_name}")
        meta = dict(header)

    invalid = ~np.isfinite(dy) | (dy == 0)
    dy[invalid] = np.inf
    order = np.argsort(x, kind='stable')
    x, y, dy = x[order], y[order], dy[order]
    keep = np.isfinite(x) & (x > 0) & np.isfinite(y)
    x, y, dy = x[keep], y[keep], dy[keep]

    xmin_col, xmax_col = _auto_limits(x, au.nm)
    meta['ORIGIN'] = 'espresso_s1d_loader'
    meta['FILENAME'] = file_path
    return SpectrumData(
        x=DataColumn(x, au.nm, "Wavelength"), xmin=xmin_col, xmax=xmax_col,
        y=DataColumn(y, y_unit, "Flux"), dy=DataColumn(dy, y_unit, "Error"),
        aux_cols={}, meta=meta)


@register_loader("xshooter_fits")
def load_xshooter_fits(file_path: str, **kwargs) -> SpectrumData:
    """
    Loader for ESO X-Shooter 1D spectra (Binary Table FITS).
    Handles standard formats, 1-row array tables (Phase 3), 
    and extracts telluric models when available.
    """
    with fits.open(file_path) as hdul:
        # 1. Safely find the SPECTRUM extension (fallback to ext 1)
        ext_idx = 1
        for i, hdu in enumerate(hdul):
            if hdu.name.upper() == 'SPECTRUM':
                ext_idx = i
                break

        data = hdul[ext_idx].data
        header = hdul[0].header

        # Extract Arrays (Handle standard column naming variations)
        cols = data.columns.names

        # Wavelength
        if 'WAVE' in cols: x_name = 'WAVE'
        elif 'LAMBDA' in cols: x_name = 'LAMBDA'
        else: raise ValueError("Could not find wavelength column (WAVE/LAMBDA)")
        x = data[x_name]

        # Flux
        if 'FLUX' in cols: y = data['FLUX']
        else: raise ValueError("Could not find flux column (FLUX)")

        # Error
        if 'ERR' in cols: dy = data['ERR']
        elif 'ERROR' in cols: dy = data['ERROR']
        else: dy = np.zeros_like(y)

        # *** CRITICAL FIX: Flatten arrays ***
        # Phase 3 products often store data as a 1-row table with N-element arrays.
        if x.ndim > 1: x = x.flatten()
        if y.ndim > 1: y = y.flatten()
        if dy.ndim > 1: dy = dy.flatten()

        # 2. Units: the TUNIT of the axis (the ESO products give WAVE in nm);
        # without one, nm below 3000, Angstrom above (F200: the TUNIT was
        # ignored, and an axis in nm was read as Angstrom, ten times too
        # blue; Guido, 21 December 2026: nm without a unit)
        x, x_unit = _axis_in_nm(x, data.columns[x_name].unit, f"the TUNIT of {x_name}",
                                nm_below_3000=True)
        # The TUNIT of FLUX, unless FLUXCAL says that it is not calibrated
        # (PR 8-bis: always erg/(Angstrom s cm2))
        if str(header.get('FLUXCAL', '')).strip().upper() == 'UNCALIBRATED':
            y_unit = ARBITRARY_FLUX
        else:
            y_unit = _flux_unit(data.columns['FLUX'].unit, 'TUNIT of FLUX')

        # 3. Build Columns
        x_col = DataColumn(x, x_unit)
        y_col = DataColumn(y, y_unit)
        dy_col = DataColumn(dy, y_unit)
        xmin_col, xmax_col = _auto_limits(x, x_unit)

        # 4. Handle Auxiliary Columns
        aux_cols = {}

        # Quality flag
        if 'QUAL' in cols:
            qual = data['QUAL'].flatten() if data['QUAL'].ndim > 1 else data['QUAL']
            aux_cols['quality'] = DataColumn(qual, au.dimensionless_unscaled, "Quality Flag")

        # Telluric-corrected pipelines often include the uncorrected/reduced flux too
        if 'FLUX_REDUCED' in cols:
            flux_red = data['FLUX_REDUCED'].flatten() if data['FLUX_REDUCED'].ndim > 1 else data['FLUX_REDUCED']
            aux_cols['flux_reduced'] = DataColumn(flux_red, y_unit, "Flux Reduced")

        # Extract Telluric transmission if a TELLURIC_DATA extension is present
        if 'TELLURIC_DATA' in hdul:
            tell_data = hdul['TELLURIC_DATA'].data
            if 'mtrans' in tell_data.columns.names:
                mtrans = tell_data['mtrans']
                # TELLURIC_DATA is sometimes formatted as a standard N-row table instead of a 1-row table
                if mtrans.ndim > 1: mtrans = mtrans.flatten()

                if len(mtrans) == len(x):
                    # The column of the transmission (phase 7-ter, T1, FT4;
                    # 'telluric_transmission' before, read by nothing)
                    aux_cols[TELLURIC_COLUMN] = DataColumn(
                        mtrans, au.dimensionless_unscaled, "Telluric Model Transmission"
                    )

        # 5. Metadata
        meta = dict(header)
        meta['ORIGIN'] = 'xshooter_fits_loader'
        if TELLURIC_COLUMN in aux_cols:
            # The FLUX of a product that carries the Molecfit model is taken
            # as already corrected, so that the normalization stays the
            # continuum alone, as before 2.8.0 (T1). Not established on a
            # real file nor in the ESO documentation: to be checked by
            # Guido (FT4); without the flag it would be cont × telluric
            meta[TELLURIC_CORRECTED] = True

        return SpectrumData(
            x=x_col, xmin=xmin_col, xmax=xmax_col,
            y=y_col, dy=dy_col,
            aux_cols=aux_cols,
            meta=meta
        )


def _image_wavelength(header, n: int):
    """The wavelength of the pixels of a 1D image from its linear WCS, as
    ``(x, unit)`` (Angstrom or nm). The scale is logarithmic (log10 of the
    wavelength in Angstrom) with ``DC-FLAG = 1`` or, with no ``CUNIT1``, when
    all the values lie between 2.5 and 6 (316 Angstrom to 1e6 Angstrom: a
    linear scale in microns would be 0.3-5 at most in the optical-NIR, and
    declares its ``CUNIT1``)."""
    crval = float(header['CRVAL1'])
    cdelt = float(header.get('CDELT1', header.get('CD1_1')))
    crpix = float(header.get('CRPIX1', 1.0))
    w = crval + (np.arange(n) + 1.0 - crpix) * cdelt
    cunit = str(header.get('CUNIT1', '')).strip()
    log = int(header.get('DC-FLAG', 0)) == 1
    if not cunit and not log and 2.5 <= w.min() and w.max() <= 6.0:
        log = True
    if log:
        return _x_unit_heuristics(10.0 ** w)
    if cunit:
        try:
            return (w * au.Unit(cunit)).to(au.nm).value, au.nm
        except (ValueError, au.UnitConversionError) as e:
            raise ValueError(f"cannot read CUNIT1 = {cunit!r} as a "
                             f"wavelength unit: {e}") from e
    if w.max() < 2.5:
        raise ValueError("cannot tell the unit of the wavelength (CRVAL1 "
                         f"{crval}, no CUNIT1)")
    return _x_unit_heuristics(w)


@register_loader("fits_image_1d")
def load_fits_image_1d(file_path: str, error_file: Optional[str] = None,
                       **kwargs) -> SpectrumData:
    """
    Loader for a 1D FITS image with a linear WCS (the flux in the primary
    HDU), e.g. the spectra of XSHOOTER_REDUCE.

    The error is in a file of its own, a second image with the same shape and
    wavelength scale: ``error_file`` (the windows propose it, see
    :mod:`astrocook.io.error_companion`). Without it the error is zero.
    A pixel where the error is zero or not finite is not valid: its error is
    set to infinity (as the loaders do for ``ivar = 0``). The flux has no
    unit (``arb_flux``) unless ``BUNIT`` says so.
    """
    with fits.open(file_path) as hdul:
        header = hdul[0].header
        y = np.asarray(hdul[0].data, dtype=float)
        meta = dict(header)
        bunit = header.get('BUNIT')
    if y.ndim != 1:
        raise ValueError(f"{os.path.basename(file_path)} is not a 1D image.")
    x, x_unit = _image_wavelength(header, len(y))
    x = np.asarray(x, dtype=float)

    if error_file is None:
        dy = np.zeros_like(y)
    else:
        with fits.open(error_file) as hdul:
            dy = np.asarray(hdul[0].data, dtype=float)
            eheader = hdul[0].header
        if dy.shape != y.shape:
            raise ValueError(
                f"{os.path.basename(error_file)} has {dy.size} pixels, "
                f"{os.path.basename(file_path)} {y.size}: not its error.")
        ex, _ = _image_wavelength(eheader, len(dy))
        if not np.allclose(ex, x, rtol=1e-9, atol=0.0):
            raise ValueError(f"{os.path.basename(error_file)} has not the "
                             "wavelength scale of the flux file.")
        if np.nanmin(dy) < 0:
            raise ValueError(f"{os.path.basename(error_file)} has negative "
                             "values: it is not an error array (are flux "
                             "and error exchanged?).")
        invalid = ~np.isfinite(dy) | (dy == 0)
        dy[invalid] = np.inf
        meta['ERRFILE'] = os.path.basename(error_file)

    # In increasing wavelength; the pixels without a finite flux are dropped
    order = np.argsort(x)
    x, y, dy = x[order], y[order], dy[order]
    keep = np.isfinite(x) & (x > 0) & np.isfinite(y)
    x, y, dy = x[keep], y[keep], dy[keep]

    y_unit = _flux_unit(bunit, 'BUNIT')
    xmin_col, xmax_col = _auto_limits(x, x_unit)
    meta['ORIGIN'] = 'fits_image_1d_loader'
    return SpectrumData(
        x=DataColumn(x, x_unit, "Wavelength"), xmin=xmin_col, xmax=xmax_col,
        y=DataColumn(y, y_unit, "Flux"), dy=DataColumn(dy, y_unit, "Error"),
        aux_cols={}, meta=meta)


def _is_uves_popler(header) -> bool:
    """Whether a primary header is that of a UVES_popler spectrum: a
    log-linear image whose rows are named by ``ARRAYn``."""
    return (str(header.get('CTYPE1', '')).strip().upper() == 'LOGLIN'
            and int(header.get('NAXIS', 0)) == 2 and 'ARRAY1' in header)


def _popler_row(header, name: str) -> int:
    for k in range(1, int(header['NAXIS2']) + 1):
        if str(header.get(f'ARRAY{k}', '')).strip().lower().startswith(name):
            return k - 1
    raise ValueError(f"No row '{name}' in the UVES_popler header.")


@register_loader("uves_popler")
def load_uves_popler(file_path: str, **kwargs) -> SpectrumData:
    """
    Loader for a combined echelle spectrum of UVES_popler (M. T. Murphy),
    the format of the SQUAD DR1 spectra (Murphy et al. 2019, MNRAS 482,
    3458; phase 7, PR 7a.3).

    The file is an image of rows on a log-linear grid, named by the keywords
    ``ARRAYn`` of the header: the normalised flux, the normalised error (no
    information where it is not positive), the continuum by which they are
    normalised and the status of the pixel (1: valid) are read. The centre
    of pixel ``i`` (from 0) is ``10 ** (CRVAL1 + (i + 1 - CRPIX1) * CD1_1)``
    Angstrom, its edges half a step away in log.

    The flux and the error are in the units of the continuum (the normalised
    values times it, ``arb_flux``), with the continuum in the column
    ``cont``, as for the other loaders; the pixels that are not valid
    (status other than 1, error not positive or not finite, continuum not
    positive) are dropped. The resolving power along the spectrum, from the
    table ``CombinedSpecInfo`` (``ArcResolPower``, measured on the arc
    lines; ``NomResolPower``, from the slit, where the arcs give none), is
    interpolated onto the pixels in the column ``resol``. ``UP_ZEM`` is the
    emission redshift.
    """
    with fits.open(file_path) as hdul:
        header = hdul[0].header
        if not _is_uves_popler(header):
            raise ValueError(f"{os.path.basename(file_path)} is not a UVES_popler spectrum.")
        data = np.asarray(hdul[0].data, dtype=float)
        info = None
        for hdu in hdul[1:]:
            if hdu.name.upper() == 'COMBINEDSPECINFO':
                info = hdu.data
        meta = {k: header[k] for k in ('OBJECT', 'DATE', 'UP_ZEM', 'UP_DISP', 'UP_NEXP',
                                       'UP_TEXP') if k in header}
        step = float(header.get('CD1_1', header.get('CDELT1')))
        log_c = (float(header['CRVAL1'])
                 + (np.arange(data.shape[1]) + 1 - float(header.get('CRPIX1', 1))) * step)
        cont = data[_popler_row(header, 'continuum')]
        y = data[_popler_row(header, 'normalized flux')] * cont
        dy = data[_popler_row(header, 'normalized error')] * cont
        status = data[_popler_row(header, 'status')]
        if info is not None:
            rw = np.asarray(info['Wavelength'], dtype=float) / 10.0
            r = np.asarray(info['ArcResolPower'], dtype=float)
            nominal = np.asarray(info['NomResolPower'], dtype=float)
            r = np.where(r > 0, r, nominal)
        else:
            rw = r = np.array([])
    keep = ((status == 1) & np.isfinite(y) & np.isfinite(dy) & (dy > 0)
            & np.isfinite(cont) & (cont > 0))
    x = 10 ** log_c[keep] / 10.0
    xmin = 10 ** (log_c[keep] - 0.5 * step) / 10.0
    xmax = 10 ** (log_c[keep] + 0.5 * step) / 10.0
    nm = au.nm
    aux = {'cont': DataColumn(cont[keep], ARBITRARY_FLUX, "Continuum")}
    resol = 0.0
    good = r > 0 if rw.size else np.array([], dtype=bool)
    if np.any(good):
        resol_x = np.interp(x, rw[good], r[good])
        aux['resol'] = DataColumn(resol_x, au.dimensionless_unscaled, "Resolving power")
        resol = float(np.median(resol_x))
    meta['ORIGIN'] = 'uves_popler_loader'
    meta['FILENAME'] = os.path.basename(file_path)
    return SpectrumData(
        x=DataColumn(x, nm, "Wavelength"), xmin=DataColumn(xmin, nm),
        xmax=DataColumn(xmax, nm),
        y=DataColumn(y[keep], ARBITRARY_FLUX, "Flux"),
        dy=DataColumn(dy[keep], ARBITRARY_FLUX, "Error"),
        aux_cols=aux, meta=meta, z_em=float(header.get('UP_ZEM', 0.0)), resol=resol)


@register_loader("generic_spectrum")
def load_generic_spectrum(file_path: str, **kwargs) -> SpectrumData:
    """
    Robust generic loader for FITS Binary Tables.
    Iterates through HDUs to find spectral data (Wave/Flux/Err).
    """
    with fits.open(file_path) as hdul:
        # 1. Find the first suitable Table HDU
        data = None
        header = hdul[0].header

        for hdu in hdul:
            if isinstance(hdu, (fits.BinTableHDU, fits.TableHDU)):
                # Check if it looks like a spectrum
                col_names = [c.name.upper() for c in hdu.columns]
                # Heuristic: Must have some form of FLUX or DATA
                if any(key in col_names for key in ['FLUX', 'DATA', 'SCI', 'SPEC', 'LOGLAM']):
                    data = hdu.data
                    # Prefer this header if it has more info
                    if len(hdu.header) > len(header):
                        header = hdu.header
                    break

        if data is None:
            # Fallback: Just try the first extension if it's a table
            if len(hdul) > 1 and isinstance(hdul[1], (fits.BinTableHDU, fits.TableHDU)):
                data = hdul[1].data
            else:
                raise ValueError("No binary table with spectral data found.")

        # 2. Map Columns (Flexible Naming)
        cols = {c.name.upper(): c.name for c in data.columns}

        # -- Wavelength --
        x_name = None
        if 'WAVE' in cols: x_name = cols['WAVE']; x = data[x_name]
        elif 'LAMBDA' in cols: x_name = cols['LAMBDA']; x = data[x_name]
        elif 'LOGLAM' in cols: 
            x = 10**data[cols['LOGLAM']] # SDSS style
        else:
            # Try generating from WCS if no explicit column? 
            # For now, let's assume a column exists or fail.
            raise ValueError("Could not find Wavelength column (WAVE, LAMBDA, LOGLAM).")

        # -- Flux --
        if 'FLUX' in cols: flux_name = cols['FLUX']
        elif 'SCI' in cols: flux_name = cols['SCI']
        elif 'DATA' in cols: flux_name = cols['DATA']
        else: raise ValueError("Could not find Flux column (FLUX, SCI, DATA).")
        y = data[flux_name]
        # PR 8-bis: dimensionless whatever the file said
        y_unit = _flux_unit(data.columns[flux_name].unit, f"the TUNIT of {flux_name}")

        # -- Error --
        if 'ERR' in cols: dy = data[cols['ERR']]
        elif 'ERROR' in cols: dy = data[cols['ERROR']]
        elif 'SIGMA' in cols: dy = data[cols['SIGMA']]
        elif 'IVAR' in cols:
            ivar = data[cols['IVAR']]
            with np.errstate(divide='ignore', invalid='ignore'):
                dy = np.sqrt(1.0 / ivar)
            dy[~np.isfinite(dy)] = np.inf
        else:
            dy = np.zeros_like(y)

        # 3. Handle Multidimensional columns (e.g. (1, N) arrays)
        if x.ndim > 1: x = x.flatten()
        if y.ndim > 1: y = y.flatten()
        if dy.ndim > 1: dy = dy.flatten()

        # 4. Filter invalid data
        valid_mask = (x > 0) & np.isfinite(x) & np.isfinite(y)
        x, y, dy = x[valid_mask], y[valid_mask], dy[valid_mask]

        # 5. Units & Sort
        # The unit of the file (TUNIT), in nm; without one, the heuristic
        # (F195: the TUNIT was ignored, and an axis in micron was read as Å)
        file_unit = tables._fits_unit(data.columns[x_name].unit) if x_name else None
        if file_unit is not None and file_unit.physical_type == 'length':
            x, x_unit = (np.asarray(x, dtype=float) * file_unit).to_value(au.nm), au.nm
        else:
            x, x_unit = _x_unit_heuristics(x)

        # Sort by wavelength (crucial for Astrocook)
        sort_idx = np.argsort(x)
        x, y, dy = x[sort_idx], y[sort_idx], dy[sort_idx]

        # 6. Build Structure
        x_col = DataColumn(x, x_unit, "Wavelength")
        y_col = DataColumn(y, y_unit, "Flux")
        dy_col = DataColumn(dy, y_unit, "Error")
        xmin_col, xmax_col = _auto_limits(x, x_unit)

        meta = dict(header)
        meta['ORIGIN'] = 'generic_fits_loader'
        meta['FILENAME'] = file_path

        return SpectrumData(
            x=x_col, xmin=xmin_col, xmax=xmax_col,
            y=y_col, dy=dy_col,
            aux_cols={},
            meta=meta
        )
