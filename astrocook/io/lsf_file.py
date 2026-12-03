"""The reader of a file of a tabulated LSF (phase 7, PR 7d.8).

:func:`read_lsf_table` makes an :class:`~astrocook.core.lsf_table.LSFTable`
from:

- the JSON of the archive (``<name>_lsf_table.json``, the schema
  ``astrocook.lsf_table``): the table of another session;
- a table read by the names of its columns (:mod:`astrocook.io.tables`: a
  text table with a header, also commented, an ECSV, a FITS table), one row
  per sample: the reference wavelength (``x``, ``lam``, ``lambda``,
  ``wave``, ``wavelength``; in nm without a unit, or in the unit of the
  column), the velocity (``v``, ``u``, ``velocity``, ``dv``; km/s, or the
  unit of the column) and the response (``response``, ``lsf``,
  ``kernel``, ``y``). The rows of one wavelength make its kernel. Kernels
  sampled at different velocities are brought onto one grid (the range of
  all of them, the finest step), linear between the samples and 0 beyond
  them.

The format is documented in ``docs/lsf.md``.
"""
from __future__ import annotations

import json
import os

import astropy.units as au
import numpy as np

from astrocook.core.lsf_table import LSFTable
from astrocook.core.units import known_unit
from astrocook.io.tables import AXIS_NAMES, FORMAT_KEY, find_column, read_table

VELOCITY_NAMES = ('v', 'u', 'velocity', 'dv')
RESPONSE_NAMES = ('response', 'lsf', 'kernel', 'y')


def _quantity(table, name: str, default: au.UnitBase) -> au.Quantity:
    unit = known_unit(table[name].unit)
    if unit is None or unit == au.dimensionless_unscaled:
        unit = default
    return np.asarray(table[name], dtype=float) * unit


def read_lsf_table(path: str) -> LSFTable:
    """The tabulated LSF of a file (module docstring).

    Raises
    ------
    ValueError
        The file is not a table of an LSF, or the table is not valid.
    """
    name = os.path.basename(path)
    if path.lower().endswith('.json'):
        with open(path) as f:
            table = LSFTable.from_dict(json.load(f))
        return table if table.source else LSFTable(table.wave_nm, table.velocity,
                                                   table.kernels, name)
    data = read_table(path, wanted=VELOCITY_NAMES + RESPONSE_NAMES)
    w_name = find_column(data, AXIS_NAMES)
    v_name = find_column(data, VELOCITY_NAMES, exclude=(w_name,) if w_name else ())
    r_name = find_column(data, RESPONSE_NAMES, exclude=tuple(n for n in (w_name, v_name) if n))
    missing = [what for what, n in (("wavelength", w_name), ("velocity", v_name),
                                    ("response", r_name)) if n is None]
    if missing:
        raise ValueError(f"{name}: no column of the {' and '.join(missing)} of an LSF "
                         f"among {', '.join(data.colnames)}.")
    assert w_name is not None and v_name is not None and r_name is not None
    wave_default = (au.Angstrom if data.meta.get(FORMAT_KEY) == 'fits'
                    and np.nanmedian(np.asarray(data[w_name], dtype=float)) > 3000 else au.nm)
    try:
        wave = _quantity(data, w_name, wave_default).to_value(au.nm, equivalencies=au.spectral())
        vel = _quantity(data, v_name, au.km / au.s).to_value(au.km / au.s)
    except au.UnitConversionError as e:
        raise ValueError(f"{name}: {e}") from None
    resp = np.asarray(data[r_name], dtype=float)
    refs = np.unique(wave)
    groups = []
    for w in refs:
        sel = wave == w
        order = np.argsort(vel[sel])
        v, r = vel[sel][order], resp[sel][order]
        if np.any(np.diff(v) <= 0):
            raise ValueError(f"{name}: the kernel at {w:g} nm has repeated velocities.")
        groups.append((v, r))
    v_common = groups[0][0]
    if any(len(v) != len(v_common) or not np.allclose(v, v_common) for v, _ in groups):
        step = min(float(np.min(np.diff(v))) for v, _ in groups)
        lo = min(float(v[0]) for v, _ in groups)
        hi = max(float(v[-1]) for v, _ in groups)
        v_common = lo + step * np.arange(int(np.ceil((hi - lo) / step)) + 1)
        kernels = np.array([np.interp(v_common, v, r, left=0.0, right=0.0) for v, r in groups])
    else:
        kernels = np.array([r for _, r in groups])
    return LSFTable(refs, v_common, kernels, name)
