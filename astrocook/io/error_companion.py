"""The error array in a file of its own (phase 7-quater side PR, 30 November
2026).

Some pipelines (e.g. XSHOOTER_REDUCE) write the flux and its error as two
1D FITS images with the same header: ``X.fits`` and ``Xe.fits``. Nothing in
the files says which one is the error, only the name. Version 1 looked for
``*e.fits`` beside the flux without saying so; here the pairing is
explicit: the loader takes ``error_file=``, the windows (and the command
line) *propose* a companion found by the name and the user confirms. The
name only proposes: the shape and the wavelength scale of the two files must
agree, and the loader checks that the error is not negative.
"""

from __future__ import annotations

import os
import warnings
from typing import Callable, Dict, List, Optional, Tuple

from astropy.io import fits
import numpy as np

# The suffixes of the stem of the flux file that name its error file,
# in the order tried (the ``e`` of XSHOOTER_REDUCE first)
ERROR_SUFFIXES = ("e", "_e", "_err", "_error", "_sig", "_sigma")


def _grid(path: str):
    """``(n, crval, cdelt, crpix)`` of a 1D FITS image, or None if the file
    is not one (no data in the primary HDU, a table, more axes, no WCS, or
    not a FITS file: an archive, a text file). The warnings of astropy about
    a file that is not FITS are not ours to raise: the question is only
    whether it is one."""
    if not path.lower().endswith((".fits", ".fit", ".fts")):
        return None
    try:
        with warnings.catch_warnings(), \
                fits.open(path, mode="readonly", memmap=True) as hdul:
            warnings.simplefilter("ignore")
            if any(isinstance(h, (fits.BinTableHDU, fits.TableHDU)) for h in hdul):
                return None
            h = hdul[0].header
            if h.get("NAXIS") != 1 or "CRVAL1" not in h:
                return None
            cdelt = h.get("CDELT1", h.get("CD1_1"))
            if cdelt is None:
                return None
            return (int(h["NAXIS1"]), float(h["CRVAL1"]), float(cdelt),
                    float(h.get("CRPIX1", 1.0)))
    except (OSError, ValueError, TypeError, KeyError):  # UnicodeDecodeError is a ValueError
        return None


def is_fits_image_1d(path: str) -> bool:
    """Whether ``path`` is a 1D FITS image with a linear WCS (the layout
    read by the loader ``fits_image_1d``)."""
    return _grid(path) is not None


def _same_grid(a: str, b: str) -> bool:
    ga, gb = _grid(a), _grid(b)
    return (ga is not None and gb is not None and ga[0] == gb[0]
            and np.allclose(ga[1:], gb[1:], rtol=1e-9, atol=0.0))


def _split(path: str) -> Tuple[str, str]:
    stem, ext = os.path.splitext(path)
    return stem, ext


def find_error_companion(path: str) -> Optional[str]:
    """The error file that goes with the flux file ``path`` (``Xe.fits``,
    ``X_err.fits``, ... beside ``X.fits``, same shape and same wavelength
    scale), or None."""
    if not is_fits_image_1d(path):
        return None
    stem, ext = _split(path)
    for suffix in ERROR_SUFFIXES:
        candidate = stem + suffix + ext
        if os.path.isfile(candidate) and _same_grid(path, candidate):
            return candidate
    return None


def find_flux_companion(path: str) -> Optional[str]:
    """The flux file of which ``path`` looks like the error file (the
    reverse of :func:`find_error_companion`), or None."""
    if not is_fits_image_1d(path):
        return None
    stem, ext = _split(path)
    for suffix in ERROR_SUFFIXES:
        if stem.endswith(suffix) and len(stem) > len(suffix):
            candidate = stem[:-len(suffix)] + ext
            if os.path.isfile(candidate) and _same_grid(path, candidate):
                return candidate
    return None


def pair_selection(paths: List[str]) -> Tuple[List[str], Dict[str, str]]:
    """Pair the flux and the error files that were both selected: the error
    files leave the list, and ``{flux: error}`` says how to read the others.
    The user chose both files, so no confirmation is needed."""
    norm = {os.path.abspath(p): p for p in paths}
    errors: Dict[str, str] = {}
    used = set()
    for p in paths:
        c = find_error_companion(p)
        if c is not None and os.path.abspath(c) in norm \
                and os.path.abspath(p) not in used:
            errors[p] = norm[os.path.abspath(c)]
            used.add(os.path.abspath(c))
    return [p for p in paths if os.path.abspath(p) not in used], errors


def resolve_error_files(paths: List[str],
                        ask: Callable[[str, str, str], bool]) -> Tuple[List[str], Dict[str, str]]:
    """What to open and with which error files. Both files selected: paired
    (:func:`pair_selection`). One file selected: the companion found by the
    name is proposed through ``ask(title, header, text) -> bool`` and nothing is
    read silently (the window and the command line ask in their own way).
    Returns the paths to open and ``{flux: error}``."""
    paths, errors = pair_selection(paths)
    out = []
    for p in paths:
        if p not in errors:
            companion = find_error_companion(p)
            if companion is not None:
                if ask("Error array found",
                       f"Read {os.path.basename(companion)} as the error?",
                       f"{os.path.basename(companion)} looks like the error "
                       f"array of {os.path.basename(p)} (same size and "
                       f"wavelength scale)."):
                    errors[p] = companion
            else:
                flux = find_flux_companion(p)
                if flux is not None and ask(
                        "Flux file found",
                        f"Open {os.path.basename(flux)} with it as the error?",
                        f"{os.path.basename(p)} looks like the error array of "
                        f"{os.path.basename(flux)} (same size and wavelength "
                        f"scale)."):
                    out.append(flux)
                    errors[flux] = p
                    continue
        out.append(p)
    return out, errors
