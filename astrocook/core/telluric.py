"""The telluric transmission of a spectrum (phase 7-ter, PR T1).

The transmission is the auxiliary column ``telluric`` (dimensionless, 1
where there is no telluric absorption): the name of
``design/identification.md`` (section 7) and of phase 7, 7b. The core reads
it in one place, :func:`telluric_transmission`: the normalization
(``Spectrum.norm``) is ``cont × telluric``, unless the flux is already
corrected for the tellurics, which the spectrum says with the flag
``TELLURIC_CORRECTED`` of its metadata (then the normalization is ``cont``;
the column stays, for the identification).

:func:`migrate_telluric` is applied when a spectrum is built (as the
resolution, ``core/resolution.py``), so that every source (archives, files,
scripts) gives the same column:

- ``telluric_model``, the name read by the core before 2.8.0, becomes
  ``telluric``;
- a boolean ``telluric`` is the mask of V1's ``telluric_mask`` (True in the
  bands), not a transmission: it becomes ``telluric_mask``;
- a ``telluric`` already there when ``telluric_model`` is renamed (written
  by the ASCII telluric loader and read by nothing before 2.8.0) is kept as
  ``telluric_unused``: the normalization stays the one of
  ``telluric_model``.
"""
from __future__ import annotations

import dataclasses
import functools
import json
import logging
from importlib import resources
from typing import Mapping, Optional, Tuple

import numpy as np

logger = logging.getLogger(__name__)

#: The column of the transmission
TELLURIC_COLUMN = 'telluric'
#: Its name before 2.8.0, renamed when a spectrum is built
LEGACY_TELLURIC_COLUMN = 'telluric_model'
#: The V1 mask of the telluric bands (a boolean ``telluric`` column of V1)
V1_MASK_COLUMN = 'telluric_mask'
#: A ``telluric`` column met with ``telluric_model``, kept under this name
UNUSED_TELLURIC_COLUMN = 'telluric_unused'
#: The flag of the metadata: the flux is already corrected for the tellurics
TELLURIC_CORRECTED = 'TELLURIC_CORRECTED'
#: The names of a column of a telluric transmission in the files, in order
#: of preference (matched ignoring the case): Astrocook, before 2.8.0, the
#: Molecfit outputs (``trans_molecfit`` of the ASCII files of the request of
#: 7-ter, ``mtrans`` of its FITS tables), PypeIt (``TELLURIC``); T2
TELLURIC_NAMES = (TELLURIC_COLUMN, LEGACY_TELLURIC_COLUMN, 'trans_molecfit', 'mtrans')

_TRUE = {'t', 'true', 'yes', 'y', '1'}


def is_telluric_corrected(meta: Mapping) -> bool:
    """Whether the metadata say that the flux is already corrected for the
    tellurics (the flag ``TELLURIC_CORRECTED``: a bool, or ``T``/``F`` and
    the like as a FITS header or a user may write it); False without it."""
    value = meta.get(TELLURIC_CORRECTED)
    if value is None:
        # A HIERARCH card may be read back in another case
        value = next((v for k, v in meta.items()
                      if str(k).upper() == TELLURIC_CORRECTED), None)
    if value is None:
        return False
    if isinstance(value, str):
        return value.strip().lower() in _TRUE
    return bool(value)


def telluric_transmission(data) -> Optional[np.ndarray]:
    """The transmission that enters the normalization of a spectrum (its
    :class:`~astrocook.core.structures.SpectrumData`): the values of the
    ``telluric`` column, or None without it or when the flux is already
    corrected (``TELLURIC_CORRECTED``)."""
    col = data.aux_cols.get(TELLURIC_COLUMN)
    if col is None or is_telluric_corrected(data.meta):
        return None
    return col.values


def _free_name(base: str, names) -> str:
    name, i = base, 2
    while name in names:
        name, i = f"{base}_{i}", i + 1
    return name


def migrate_telluric(data):
    """``data`` with the telluric columns under their names (module
    docstring); the same object when there is nothing to rename. The order
    of the columns is kept."""
    cols = data.aux_cols
    renames: dict[str, str] = {}
    current = cols.get(TELLURIC_COLUMN)
    if current is not None and np.asarray(current.values).dtype == bool:
        renames[TELLURIC_COLUMN] = _free_name(V1_MASK_COLUMN, cols)
        logger.info(f"The boolean column '{TELLURIC_COLUMN}' (the mask of the "
                    f"telluric bands of V1) is renamed '{renames[TELLURIC_COLUMN]}': "
                    "it is not a transmission.")
    if LEGACY_TELLURIC_COLUMN in cols:
        if current is not None and TELLURIC_COLUMN not in renames:
            renames[TELLURIC_COLUMN] = _free_name(UNUSED_TELLURIC_COLUMN, cols)
            logger.warning(f"The column '{TELLURIC_COLUMN}' is renamed "
                           f"'{renames[TELLURIC_COLUMN]}': the transmission is "
                           f"'{LEGACY_TELLURIC_COLUMN}', which becomes '{TELLURIC_COLUMN}'.")
        renames[LEGACY_TELLURIC_COLUMN] = TELLURIC_COLUMN
    if not renames:
        return data
    new_cols = {renames.get(name, name): col for name, col in cols.items()}
    return dataclasses.replace(data, aux_cols=new_cols)


# --- The telluric template (phase 7, PR 7e.3) ------------------------------
#
# Read here, in the core, by the mocks (:mod:`astrocook.mocks.telluric`) and
# by the telluric model of the fit (:mod:`astrocook.fitting.tellurics`),
# neither of which imports the other. Moved from ``astrocook/mocks/data`` in
# PR 7e.3, the file unchanged.

#: The O2 bands (nm, vacuum): gamma, B and A. The optical depth of the
#: template is split by wavelength into an O2 part (within them) and an H2O
#: part (the rest): an approximation (PR 7a.1), the H2O lines within the O2
#: bands counted as O2 and the weak O2 lines outside them as H2O
O2_BANDS_NM = ((627.0, 634.0), (686.0, 697.0), (759.0, 772.0))
#: Airmass and PWV (mm) of the template
TEMPLATE_AIRMASS = 1.1
TEMPLATE_PWV_MM = 2.5
#: The molecules of the template, in the order of their parts
MOLECULES = ("O2", "H2O")


@functools.lru_cache(maxsize=1)
def telluric_template() -> Tuple[np.ndarray, np.ndarray, dict]:
    """Wavelengths (nm, vacuum), optical depth and metadata of the telluric
    template: the molecular absorption (``trans_ma``) of an ESO SkyCalc sky
    model for Paranal at airmass 1.1 and PWV 2.5 mm, without a line spread
    function, 550-1000 nm on its native grid of 0.005 nm
    (``astrocook/data/telluric_paranal.npz``; its metadata say where it
    comes from, ``benchmarks/make_telluric_template.py`` makes it)."""
    path = resources.files("astrocook").joinpath("data/telluric_paranal.npz")
    with resources.as_file(path) as p, np.load(p, allow_pickle=False) as data:
        tau = data["tau"].astype(float)
        lam = float(data["lam_start_nm"]) + float(data["lam_step_nm"]) * np.arange(len(tau))
        meta = json.loads(str(data["meta"]))
    return lam, tau, meta


def is_o2(lam_nm) -> np.ndarray:
    """True within the O2 bands of :data:`O2_BANDS_NM`."""
    lam = np.asarray(lam_nm, dtype=float)
    out = np.zeros(lam.shape, dtype=bool)
    for lo, hi in O2_BANDS_NM:
        out |= (lam >= lo) & (lam <= hi)
    return out
