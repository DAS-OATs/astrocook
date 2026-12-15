"""The twins (phase 7, PR 7a.3): a mock with the components of a published
analysis on the pixels, the error, the continuum and the resolving power of
a real spectrum.

:func:`twin_truth` builds the :class:`~astrocook.mocks.MockTruth` from a
component list (:class:`~astrocook.mocks.MockComponent`, or a
:class:`~astrocook.core.system_list.SystemList` through
:func:`components_from_systems`) and a spectrum of any format Astrocook
reads: its pixel edges, its error (the true error of the twin) and its
continuum (the column ``cont``) become the given pixels
(:class:`~astrocook.mocks.GivenPixels`). The noise is drawn with that
error, independent of the flux of the twin.

A twin holds only what the list holds: from a list of CIV components, the
CIV, so a twin is made on a window (e.g. :func:`red_side_window`: from the
Ly-a emission to the CIV emission), without the other metals and the forest
of the real spectrum. The real error keeps the imprint of the real
absorption (lower in the cores of the real lines, by the photon noise); the
twin takes it as it is.
"""
from __future__ import annotations

from typing import Iterable, List, Optional, Sequence, Tuple

import astropy.units as au
import numpy as np

from astrocook.core.atomic_data import ATOM_DATA, series_lines
from astrocook.mocks.physics import C_KMS
from astrocook.mocks.truth import GivenPixels, MockComponent, MockTruth

#: Rest wavelengths (nm) of the emission lines that bound the red side.
LYA_NM = ATOM_DATA["Ly_a"]["wave"] / 10.0
CIV_NM = ATOM_DATA["CIV_1550"]["wave"] / 10.0


def components_from_systems(systs) -> List[MockComponent]:
    """The components of a system list as mock components (series, z,
    log N, b, b_tur)."""
    return [MockComponent(str(c.series), float(c.z), float(c.logN), float(c.b),
                          float(c.btur or 0.0))
            for c in systs.components]


def _line_waves_nm(components: Iterable[MockComponent]) -> np.ndarray:
    waves = [ATOM_DATA[t]["wave"] / 10.0 * (1.0 + c.z)
             for c in components for t in series_lines(c.series)]
    return np.array(waves, dtype=float)


def red_side_window(z_em: float, components: Sequence[MockComponent] = (),
                    margin_kms: float = 500.0) -> Tuple[float, float]:
    """The red side (nm): from Ly-a to CIV 1550 at ``z_em``, widened to
    hold every line of ``components`` with ``margin_kms`` on both sides."""
    lo, hi = LYA_NM * (1.0 + z_em), CIV_NM * (1.0 + z_em)
    waves = _line_waves_nm(components)
    if waves.size:
        f = 1.0 + margin_kms / C_KMS
        lo, hi = min(lo, waves.min() / f), max(hi, waves.max() * f)
    return float(lo), float(hi)


def twin_truth(components: Sequence[MockComponent], spectrum,
               window_nm: Optional[Tuple[float, float]] = None,
               resol: Optional[float] = None, seed: int = 0,
               dv_kms: Optional[float] = None, oversample: int = 5) -> MockTruth:
    """The truth of a twin of ``spectrum``
    (:class:`~astrocook.core.spectrum.Spectrum`, its axis a wavelength):
    ``components`` on its pixels inside ``window_nm`` (``None``: all of
    them) whose error and continuum are positive and finite, with that error
    and the continuum of the column ``cont``. The resolving power is
    ``resol``, or the median of the column ``resol`` in the window
    (``None`` if the spectrum has none: no instrumental broadening); the
    emission redshift that of the spectrum. The model is computed on
    sub-pixels of ``dv_kms / oversample`` (``dv_kms``: the median width of
    the pixels in km/s)."""
    cont_q = spectrum.get_column("cont")
    if cont_q is None:
        raise ValueError("a twin needs the continuum of the spectrum (column 'cont')")
    unit = spectrum.y.unit
    xmin = spectrum.xmin.to_value(au.nm)
    xmax = spectrum.xmax.to_value(au.nm)
    dy = spectrum.dy.to_value(unit)
    cont = cont_q.to_value(unit)
    keep = np.isfinite(dy) & (dy > 0) & np.isfinite(cont) & (cont > 0)
    if window_nm is not None:
        keep &= (xmin >= window_nm[0]) & (xmax <= window_nm[1])
    if not np.any(keep):
        raise ValueError("a twin needs at least one pixel")
    if resol is None:
        r = spectrum.resolution()[keep]
        r = r[np.isfinite(r) & (r > 0)]
        resol = float(np.median(r)) if r.size else None
    xmin, xmax = xmin[keep], xmax[keep]
    if dv_kms is None:
        dv_kms = float(np.expm1(np.median(np.log(xmax / xmin)))) * C_KMS
    return MockTruth(components=list(components),
                     lam_min_nm=float(xmin[0]), lam_max_nm=float(xmax[-1]),
                     dv_kms=float(dv_kms), resol=resol, snr=None,
                     z_em=float(spectrum._data.z_em or 0.0), seed=int(seed),
                     oversample=int(oversample),
                     pixels=GivenPixels.from_arrays(xmin, xmax, dy[keep], cont[keep]))
