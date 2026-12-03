"""The flags of the components whose values are not measured (phase 7, PR
7d.2; findings register F52, F116).

The fit leaves on each component it fits the flags of #517 (a parameter at
a bound, ``nan_errors``: ``voigt_fitter.COMPONENT_FLAGS``); this module adds
those that say a value is there but is not a measurement:

- ``unresolved``: b is not measured, the line is narrower than the
  resolution;
- ``saturated``: log N is not measured, the weakest line of the series in
  the fit is saturated;
- ``hidden_saturation``: log N may be underestimated, the apparent column
  of the weaker line of a doublet exceeds that of the stronger more in the
  data than in the model of the fit (a saturation that the fitted
  components do not show, F59, F176; phase 7, PR 7d.6);
- ``large_errors``: the errors have no meaning (F52);
- ``telluric_overlap``: a line of the series falls on a telluric
  absorption, so its errors are not to be trusted.

They describe the last fit, as those of #517, and are annotations only: no
number of the fit and no decision of a pipeline depends on them (design:
``ROADMAP.md``, phase 7, "The flags of 7d.2", agreed with Guido on 26
November 2026). :func:`measurement_flags` is a pure function of the
component, the atomic data, the resolution and the telluric column, called
by the fitter on the components it fits; ``hidden_saturation`` is a
property of the components of a series that lie together
(:func:`hidden_saturation`), passed to it.

The thresholds are heuristics; what supports each is written next to it,
and the measurement on the mocks is in the PR of 7d.2.
"""
from __future__ import annotations

import dataclasses
from dataclasses import dataclass
from typing import Callable, List, Optional, Sequence, Tuple, Union

import numpy as np
from scipy.special import wofz

from astrocook.core.atomic_data import ATOM_DATA, series_lines
from astrocook.core.structures import ComponentData

C_KMS = 299792.458

#: The flags of this module, in the order they are added to
#: ``ComponentData.flags`` (after those of #517)
MEASUREMENT_FLAGS = ('unresolved', 'saturated', 'hidden_saturation', 'large_errors',
                     'telluric_overlap')

#: FWHM / b of a Gaussian profile, 2 sqrt(ln 2): the b of the instrumental
#: profile of resolving power R is c / (1.665 R) (4.0 km/s at R = 45000)
FWHM_OVER_B = 2.0 * np.sqrt(np.log(2.0))

#: ``unresolved``: b below this fraction of the instrumental b. A line with
#: b < b_inst / 2 has an observed width within 12 per cent of the
#: instrumental one (sqrt(1 + 1/4) = 1.12), so its b is set by a few per
#: cent of the observed width, below what a fit at the usual S/N resolves
#: (F116: b = 1.4-2.8 km/s at R = 45000, b_inst = 4.0 km/s, judged
#: unreliable by both agents of the trials of PR 7 of phase 6-ter)
UNRESOLVED_RATIO = 0.5

#: ``saturated``: the central optical depth of the weakest line of the
#: series above this. tau_0 = 3 is a transmission of 5 per cent at the
#: centre of the intrinsic profile: from there the core is flat and log N
#: moves the equivalent width only through the wings (the flat part of the
#: curve of growth)
SATURATED_TAU = 3.0

#: A damped H I (log N at or above this) is not flagged ``saturated``: its
#: Lorentzian wings constrain log N
DAMPED_LOGN = 19.0

#: ``large_errors`` (F52): the error of log N above this (dex), the rule of
#: the benchmark since phase 4 (``_flags`` of ``validate_mocks.py``: a
#: factor of 10 in N is no measurement). The other two: db > b, and the
#: error of z in velocity above max(b, b_inst), the width of the line
LARGE_DLOGN = 1.0

#: ``telluric_overlap``: the telluric depth 1 - T above this within the
#: reach of a line. 5 per cent is about the noise of a pixel at S/N 20, the
#: lowest of the real spectra of the benchmark: a shallower telluric line
#: is below the noise of every spectrum of the sample (the threshold of the
#: plan of 7d.2; its counts on the mocks with tellurics are in the PR)
TELLURIC_DEPTH = 0.05

#: ``telluric_overlap``: the reach of a line, in units of max(b, b_inst)
#: around its centre: two Doppler widths hold the core of a Gaussian line
#: down to exp(-4), 2 per cent of its central depth
TELLURIC_REACH = 2.0

#: ``hidden_saturation`` (phase 7, PR 7d.6; F59, F176): the apparent column
#: (Savage & Sembach 1991, ApJ 379, 245) of the weakest line of the series
#: above that of the strongest by more than this many sigma of their
#: difference, beyond the difference in the model of the fit. For lines
#: that are not saturated the two are equal; a saturation that the
#: resolution hides lowers the apparent column of the stronger line more.
#: When the fitted components are saturated themselves (narrow, as at high
#: R) the model has the same difference and the column is measured; when
#: they are not (one broad component for a blend of narrow saturated ones,
#: as the chain at low R) only the data have it. Measured by ``benchmarks/f59_resolution.py`` on the
#: chain of ``validate_mocks.py`` at R = 8900 (the grid ``full``): of the
#: 115 systems without a flag ``saturated`` or ``unresolved``, 54 saturated
#: in the truth had their column low by 0.33 dex (median); at 2 sigma the
#: sign catches 45 of them (78 systems in all, median -0.20 dex) and
#: leaves 37 at -0.03 +- 0.13 dex
HIDDEN_SATURATION_SIGMA = 2.0

#: The pixels of the apparent columns: from the first to the last component
#: of the series that lie together, widened by this many FWHM of the
#: instrumental profile on each side (the reach of the convolved line); the
#: components of a series closer than this lie together
APPARENT_REACH_FWHM = 2.0

#: The normalised flux below which the apparent optical depth is not
#: measured (a saturated pixel): the flux is raised to this, so that the
#: apparent column is a lower limit there
APPARENT_FLUX_FLOOR = 0.02

#: The comparison needs a weakest line weaker than the strongest by at least
#: this factor in f lambda (2 for the doublets of CIV, SiIV, MgII)
APPARENT_MIN_RATIO = 1.5

#: m_e c / (pi e^2) in the units of the apparent column: N_a = K / (f
#: lambda) times the integral of tau_a dv (N in cm^-2, lambda in Angstrom,
#: v in km/s; Savage & Sembach 1991)
_APPARENT_K = 3.768e14

#: Prefactor of the central optical depth, pi e^2 / (m_e c) in the units of
#: the fitter (N in cm^-2, lambda in Angstrom, b in km/s): the same of
#: ``voigt_fitter._line_terms``
_TAU_PREFACTOR = 1.4974e-15


@dataclass(frozen=True)
class FitPixels:
    """What the flags read of the spectrum of a fit, on its pixels: the
    centres (Angstrom), the resolving power R of each (NaN where it is not
    known), the pixels of the fit (None: all), the telluric
    transmission (None: no ``telluric`` column), and the flux and its error
    over the continuum, and the model of the fit over the continuum (NaN
    where not computed), for the apparent columns (None: not known)."""
    wave: np.ndarray
    resol: np.ndarray
    fit_mask: Optional[np.ndarray] = None
    telluric: Optional[np.ndarray] = None
    flux: Optional[np.ndarray] = None
    error: Optional[np.ndarray] = None
    model: Optional[np.ndarray] = None


@dataclass(frozen=True)
class FlagQuantities:
    """The quantities of the criteria of a component, so that a flag can be
    checked (the panel of 7d.9 will show them): the instrumental b and R
    at the strongest line, the central optical depth of the weakest line,
    the largest telluric depth within the reach of its lines (None without
    the column)."""
    b_inst: float
    resol: float
    tau0_weakest: float
    telluric_depth: Optional[float]
    strongest: str = ""
    """The name of the strongest line (that of R and b_inst)."""
    weakest: str = ""
    """The name of the weakest line in the fit (that of tau_0)."""


def spectrum_pixels(spectrum) -> FitPixels:
    """What the flags read of a whole spectrum (:class:`FitPixels`, no
    pixels of a fit): for the quantities of the criteria shown by the
    Details panel of the System Inspector (7d.9), as the fitter takes them
    (with a tabulated LSF, 7d.8, the R of the Gaussian of the same FWHM:
    agreed with Guido, 3 December 2026, ``docs/lsf.md``)."""
    import astropy.units as au
    tell = spectrum.get_column('telluric')
    wave = spectrum.x.to(au.Angstrom).value
    table = spectrum.lsf_table
    resol = (np.asarray(spectrum.resolution(), dtype=float) if table is None
             else table.equivalent_resolution(0.1 * wave))
    norm = spectrum.norm
    flux = error = model = None
    if norm is not None:
        # The normalisation of the fitter (VoigtFitter)
        cont = np.asarray(norm.value, dtype=float)
        cont = np.where(cont > 0, cont, np.nan)
        flux = np.asarray(spectrum.y.value, dtype=float) / cont
        error = np.asarray(spectrum.dy.value, dtype=float) / cont
        model_col = spectrum.get_column('model')
        if model_col is not None:
            model = np.asarray(model_col.value, dtype=float) / cont
    return FitPixels(wave=wave,
                     resol=resol,
                     telluric=None if tell is None else np.asarray(tell.value, dtype=float),
                     flux=flux, error=error, model=model)


def b_instrumental(resol: float) -> float:
    """The b (km/s) of a Gaussian instrumental profile of resolving power
    ``resol``; 0 if it is not known."""
    if resol is None or not np.isfinite(resol) or resol <= 0:
        return 0.0
    return float(C_KMS / (FWHM_OVER_B * resol))


def _lines(series: str) -> List[dict]:
    return [ATOM_DATA[t] for t in series_lines(series) if t in ATOM_DATA]


def central_tau(atom: dict, logN: float, b_kms: float) -> float:
    """The optical depth at the centre of the intrinsic Voigt profile of a
    line (before the convolution with the instrumental profile)."""
    b_safe = max(float(b_kms), 0.1)  # as the fitter
    a = atom['gamma'] * atom['wave'] * 1e-13 / (4.0 * np.pi * b_safe)
    tau0 = _TAU_PREFACTOR * 10.0 ** logN * atom['f'] * atom['wave'] / b_safe
    return float(tau0 * wofz(1j * a).real)


def _window(pix: FitPixels, centre: float, half_kms: float) -> np.ndarray:
    """The indices of the pixels within ``half_kms`` of ``centre``; the
    nearest one if none."""
    half = centre * half_kms / C_KMS
    lo, hi = np.searchsorted(pix.wave, [centre - half, centre + half])
    if hi > lo:
        return np.arange(lo, hi)
    i = int(np.clip(np.searchsorted(pix.wave, centre), 0, len(pix.wave) - 1))
    if i > 0 and abs(pix.wave[i - 1] - centre) < abs(pix.wave[i] - centre):
        i -= 1
    return np.array([i])


def _resol_at(comp: ComponentData, pix: FitPixels, centre: float) -> float:
    """R at a wavelength, as the fit takes it: the component's own, else the
    spectrum's at the nearest pixel."""
    if comp.resol is not None and comp.resol > 0:
        return float(comp.resol)
    if not len(pix.wave):
        return float('nan')
    return float(pix.resol[_window(pix, centre, 0.0)[0]])


def flag_quantities(comp: ComponentData, pix: FitPixels
                    ) -> Tuple[Optional[FlagQuantities], List[dict]]:
    """The quantities of the criteria of ``comp`` and the lines of its
    series in the fit (those with a pixel of the fit within their reach;
    all those in the spectrum if none). ``(None, [])`` if no line of the
    series is known or falls in the spectrum."""
    lines = _lines(comp.series)
    if not lines or not len(pix.wave):
        return None, []
    lo, hi = pix.wave[0], pix.wave[-1]
    lines = [at for at in lines if lo <= at['wave'] * (1 + comp.z) <= hi]
    if not lines:
        return None, []
    b_tot = float(np.hypot(comp.b, comp.btur or 0.0))

    # R and b_inst at the strongest line (the largest f lambda)
    strongest = max(lines, key=lambda at: at['f'] * at['wave'])
    resol = _resol_at(comp, pix, strongest['wave'] * (1 + comp.z))
    b_inst = b_instrumental(resol)
    reach = TELLURIC_REACH * max(b_tot, b_inst)

    if pix.fit_mask is not None:
        fitted = [at for at in lines
                  if np.any(pix.fit_mask[_window(pix, at['wave'] * (1 + comp.z), reach)])]
        lines = fitted or lines
    weakest = min(lines, key=lambda at: at['f'] * at['wave'])
    tau0 = central_tau(weakest, comp.logN, b_tot)
    names = {id(ATOM_DATA[t]): t for t in series_lines(comp.series) if t in ATOM_DATA}

    depth: Optional[float] = None
    if pix.telluric is not None:
        depths = [1.0 - pix.telluric[_window(pix, at['wave'] * (1 + comp.z), reach)]
                  for at in lines]
        finite = np.concatenate(depths)
        finite = finite[np.isfinite(finite)]
        depth = float(finite.max()) if finite.size else None
    return FlagQuantities(b_inst=b_inst, resol=resol, tau0_weakest=tau0,
                          telluric_depth=depth, strongest=names.get(id(strongest), ""),
                          weakest=names.get(id(weakest), "")), lines


def large_error_params(comp: ComponentData, b_inst: float = 0.0) -> Tuple[str, ...]:
    """The parameters whose errors have no meaning (F52): ``'logN'`` if dlogN
    > 1, ``'b'`` if db > b, ``'z'`` if the error of z in velocity exceeds
    max(b, b_inst). Empty unless the three errors are finite (otherwise the
    flag is ``nan_errors``)."""
    dz, dlogN, db = comp.dz, comp.dlogN, comp.db
    if dz is None or dlogN is None or db is None or not np.all(np.isfinite([dz, dlogN, db])):
        return ()
    out = []
    if dlogN > LARGE_DLOGN:
        out.append('logN')
    if db > comp.b:
        out.append('b')
    if C_KMS * dz / (1.0 + comp.z) > max(comp.b, b_inst):
        out.append('z')
    return tuple(out)


def _is_hydrogen(series: str) -> bool:
    lines = _lines(series)
    return bool(lines) and all(at.get('mass', 99.0) < 2.0 for at in lines)


@dataclass(frozen=True)
class ApparentColumns:
    """The apparent columns of the strongest and the weakest line of a
    series over the components that lie together (:func:`apparent_columns`):
    their log N_a (cm^-2) in the data, the difference weakest - strongest
    (dex) and its error, the same difference in the model of the fit (None
    if not known), the velocity range (km/s, from the first component), the
    FWHM of the instrumental profile (km/s) and the pixels of the two
    lines."""
    strongest: str
    weakest: str
    logN_strongest: float
    logN_weakest: float
    difference: float
    error: float
    v_range: Tuple[float, float]
    fwhm: float
    model_difference: Optional[float] = None
    pixels: Optional[np.ndarray] = None

    @property
    def excess(self) -> float:
        """The difference of the data beyond that of the model (all of it
        without the model)."""
        return self.difference - (self.model_difference or 0.0)

    @property
    def hidden_saturation(self) -> bool:
        """The excess above :data:`HIDDEN_SATURATION_SIGMA` sigma."""
        return bool(self.excess > HIDDEN_SATURATION_SIGMA * self.error)


def _fwhm_at(comp: ComponentData, pix: FitPixels) -> float:
    """The FWHM (km/s) of the instrumental profile at the strongest line of
    the series of ``comp``; NaN if R is not known."""
    lines = _lines(comp.series)
    if not lines or not len(pix.wave):
        return float('nan')
    strongest = max(lines, key=lambda at: at['f'] * at['wave'])
    resol = _resol_at(comp, pix, strongest['wave'] * (1 + comp.z))
    return float(C_KMS / resol) if np.isfinite(resol) and resol > 0 else float('nan')


def series_groups(components: Sequence[ComponentData], pix: FitPixels
                  ) -> List[List[ComponentData]]:
    """The components of each series that lie together: sorted by z, a
    component joins the group of the previous one when it is within
    :data:`APPARENT_REACH_FWHM` FWHM of it (R at its strongest line)."""
    by_series: dict = {}
    for c in components:
        by_series.setdefault(c.series, []).append(c)
    groups = []
    for comps in by_series.values():
        comps = sorted(comps, key=lambda c: c.z)
        group = [comps[0]]
        for prev, c in zip(comps[:-1], comps[1:], strict=True):
            dv = (c.z - prev.z) / (1 + prev.z) * C_KMS
            fwhm = _fwhm_at(prev, pix)
            if np.isfinite(fwhm) and dv <= APPARENT_REACH_FWHM * fwhm:
                group.append(c)
            else:
                groups.append(group)
                group = [c]
        groups.append(group)
    return groups


def _apparent(flux: np.ndarray, error: np.ndarray, sel: np.ndarray, v: np.ndarray,
              at: dict) -> Tuple[float, float]:
    """The apparent column of a line and its error on the pixels ``sel``."""
    f = np.clip(flux[sel], APPARENT_FLUX_FLOOR, None)
    dv = np.gradient(v[sel])
    k = _APPARENT_K / (at['f'] * at['wave'])
    n = k * float(np.sum(np.log(1.0 / f) * dv))
    dn = k * float(np.sqrt(np.sum((error[sel] / f * dv) ** 2)))
    return n, dn


def apparent_columns(group: Sequence[ComponentData], pix: FitPixels
                     ) -> Optional[ApparentColumns]:
    """The apparent columns of the strongest and the weakest line (in f
    lambda) of the series of ``group`` (components of one series that lie
    together, :func:`series_groups`), each over the pixels from the first
    to the last component widened by :data:`APPARENT_REACH_FWHM` FWHM, on
    the flux over the continuum (raised to :data:`APPARENT_FLUX_FLOOR`),
    and their difference in the model of ``pix`` when it is known on all
    those pixels.
    All the pixels in that range count, also those outside the fit; an
    unrelated absorption on the weaker line raises its apparent column as
    a hidden saturation does. None without the flux, R, two lines of the
    series in the spectrum that differ by :data:`APPARENT_MIN_RATIO`, or
    for H I (its higher lines lie in the forest)."""
    if not group or pix.flux is None or pix.error is None or not len(pix.wave):
        return None
    series = group[0].series
    if _is_hydrogen(series):
        return None
    z_lo, z_hi = min(c.z for c in group), max(c.z for c in group)
    lo, hi = pix.wave[0], pix.wave[-1]
    names = {id(ATOM_DATA[t]): t for t in series_lines(series) if t in ATOM_DATA}
    lines = [at for at in _lines(series)
             if lo <= at['wave'] * (1 + z_lo) and at['wave'] * (1 + z_hi) <= hi]
    if len(lines) < 2:
        return None
    strongest = max(lines, key=lambda at: at['f'] * at['wave'])
    weakest = min(lines, key=lambda at: at['f'] * at['wave'])
    if strongest['f'] * strongest['wave'] < APPARENT_MIN_RATIO * weakest['f'] * weakest['wave']:
        return None
    first = min(group, key=lambda c: c.z)
    fwhm = _fwhm_at(first, pix)
    if not np.isfinite(fwhm):
        return None
    reach = APPARENT_REACH_FWHM * fwhm
    v_hi = (z_hi - z_lo) / (1 + z_lo) * C_KMS
    cols, model_cols = [], []
    pixels = np.zeros(len(pix.wave), dtype=bool)
    for at in (strongest, weakest):
        v = (pix.wave / (at['wave'] * (1 + z_lo)) - 1) * C_KMS
        sel = ((v > -reach) & (v < v_hi + reach) & np.isfinite(pix.flux)
               & np.isfinite(pix.error) & (pix.error > 0))
        if np.count_nonzero(sel) < 2:
            return None
        pixels |= sel
        n, dn = _apparent(pix.flux, pix.error, sel, v, at)
        if n <= 0:
            return None
        cols.append((n, dn))
        if pix.model is not None and np.all(np.isfinite(pix.model[sel])):
            model_cols.append(_apparent(pix.model, pix.error, sel, v, at)[0])
    (ns, dns), (nw, dnw) = cols
    model_difference = None
    if len(model_cols) == 2 and model_cols[0] > 0 and model_cols[1] > 0:
        model_difference = float(np.log10(model_cols[1] / model_cols[0]))
    return ApparentColumns(
        strongest=names.get(id(strongest), ""), weakest=names.get(id(weakest), ""),
        logN_strongest=float(np.log10(ns)), logN_weakest=float(np.log10(nw)),
        difference=float(np.log10(nw / ns)),
        error=float(np.hypot(dns / ns, dnw / nw) / np.log(10.0)),
        v_range=(-reach, v_hi + reach), fwhm=fwhm, model_difference=model_difference,
        pixels=pixels)


def hidden_saturation(components: Sequence[ComponentData], pix: FitPixels,
                      model: Union[None, np.ndarray,
                                   Callable[[np.ndarray], np.ndarray]] = None) -> set:
    """The uuids of the components of ``components`` whose group
    (:func:`series_groups`) has the sign of a hidden saturation
    (:attr:`ApparentColumns.hidden_saturation`). ``model``: the model of
    the fit over the continuum, or a function that gives it on a mask of
    the pixels (NaN elsewhere), called once on the groups whose data have
    the sign (the fitter: the model costs a convolution); None, the model
    of ``pix``."""
    out: set = set()
    candidates = []
    for group in series_groups(components, pix):
        cols = apparent_columns(group, pix)
        if cols is not None and cols.hidden_saturation:
            candidates.append((group, cols))
    if not candidates:
        return out
    if callable(model):
        mask = np.zeros(len(pix.wave), dtype=bool)
        for _, cols in candidates:
            if cols.pixels is not None:
                mask |= cols.pixels
        model = model(mask)
    if model is not None:
        pix = dataclasses.replace(pix, model=np.asarray(model, dtype=float))
    for group, cols in candidates:
        if model is not None:
            cols = apparent_columns(group, pix)
        if cols is not None and cols.hidden_saturation:
            out.update(c.uuid for c in group)
    return out


def measurement_flags(comp: ComponentData, pix: FitPixels,
                      hidden: bool = False) -> Tuple[str, ...]:
    """The flags of :data:`MEASUREMENT_FLAGS` of a fitted component, in their
    order: ``unresolved`` (b < 0.5 b_inst, R at the strongest line of the
    series), ``saturated`` (the central optical depth of the weakest line
    of the series in the fit above 3, on the intrinsic profile; not for a
    damped H I), ``hidden_saturation`` (``hidden``, from
    :func:`hidden_saturation`, if not ``saturated``: log N is already
    flagged as not measured), ``large_errors`` (:func:`large_error_params`),
    ``telluric_overlap`` (a line of the series in the fit where the
    ``telluric`` column has 1 - T > 0.05 within 2 max(b, b_inst) of its
    centre; never without the column)."""
    q, _ = flag_quantities(comp, pix)
    b_inst = q.b_inst if q is not None else 0.0
    flags = []
    if q is not None:
        b_tot = float(np.hypot(comp.b, comp.btur or 0.0))
        if b_inst > 0 and b_tot < UNRESOLVED_RATIO * b_inst:
            flags.append('unresolved')
        damped = _is_hydrogen(comp.series) and comp.logN >= DAMPED_LOGN
        if q.tau0_weakest > SATURATED_TAU and not damped:
            flags.append('saturated')
    if hidden and 'saturated' not in flags:
        flags.append('hidden_saturation')
    if large_error_params(comp, b_inst):
        flags.append('large_errors')
    if q is not None and q.telluric_depth is not None and q.telluric_depth > TELLURIC_DEPTH:
        flags.append('telluric_overlap')
    return tuple(flags)


def with_measurement_flags(flags: Sequence[str], new: Sequence[str]) -> Tuple[str, ...]:
    """``flags`` with those of :data:`MEASUREMENT_FLAGS` replaced by ``new``
    (the others kept, in their order)."""
    return tuple(f for f in flags if f not in MEASUREMENT_FLAGS) + tuple(new)
