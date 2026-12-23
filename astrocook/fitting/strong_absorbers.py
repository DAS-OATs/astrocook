"""The strong absorbers found before step 1: a prototype (phase 7, PR 7e.4;
``design/whole_model.md``, sections 4.5, 4.6 and 13).

Two things that the free lines of the first pass
(:mod:`astrocook.fitting.first_pass`) cannot describe, found first, on the
starting continuum, before the windows:

- *damped H I components* (:func:`find_damped`; sub-DLAs and DLAs, log N >=
  19): a Voigt component with its whole Lyman series, whose wings span
  thousands of km/s and are degenerate with the continuum. Seeded at the
  black runs of the spectrum (the core), confirmed by the fit of the core
  and its wings on an upper envelope of the flux (a local continuum free,
  the pixels below the model rejected: the forest absorbs on top of the
  wings) against the same pixels without the damped wings, and by the Ly-b
  at the same z where it is covered. The first pass then holds it in the
  model of every window it reaches, puts no knot of the spline where it
  absorbs more than ``knots_depth`` (but near the emission lines), and
  refits its z, log N and b after the forest with the lines and the
  continuum around it.
- *BAL regions* (:func:`find_bal_regions`): the troughs of a broad
  absorption line by the classical criterion (Weymann et al. 1991, ApJ 373,
  23: the flux below 0.9 of the continuum over more than 2000 km/s, from
  3000 to 25000 km/s blueward of the emission), searched in the frames of
  CIV and SiIV on the red side against a stiff continuum (knots every
  ``knots_kms``, the pixels below it rejected), the same velocities then
  marked for the other ions (NV, Ly-a, OVI: in the forest, where the
  criterion cannot be applied). Level 1 of 4.6: a region, masked in the
  first pass (no pixel fitted, no knot inside, no free line), the
  continuum interpolated across it.

Not here: the Lyman-limit systems (log N 17.2-19; a free line of the first
pass has its column up to 19, and their limit is not in the spectra of the
mocks: 4.5), the zero level (no offset in the mocks), the BAL troughs as
components (level 2 of 4.6), the low ions of the DLAs (step 2 of the
expert, 7e.5). A prototype: nothing of the package calls it but the first
pass, with its options ``damped`` and ``bal`` (None: off, the defaults).
"""
import dataclasses
import math
from typing import List, Optional, Sequence, Tuple

import numpy as np
from scipy.ndimage import median_filter
from scipy.optimize import least_squares

from astrocook.core.atomic_data import ATOM_DATA
from astrocook.fitting.lsf import C_KMS, PixelLSF
from astrocook.fitting.voigt_fitter import voigt_optical_depth

#: The Lyman series of a damped component (every Ly_ line with an
#: oscillator strength, as the mocks: ``astrocook.mocks.physics``)
LYMAN_LINES = tuple(k for k in ATOM_DATA if k.startswith("Ly_") and ATOM_DATA[k]["f"] > 0)
LYA_ANG = ATOM_DATA["Ly_a"]["wave"]
LYB_ANG = ATOM_DATA["Ly_b"]["wave"]
#: The fine grid of the LSF of the fits here (km/s): a damped core is wide
FINE_B_MIN = 3.0


@dataclasses.dataclass(frozen=True)
class DampedOptions:
    """The search and the treatment of the damped components (4.5).

    ``logn_min``: the smallest column accepted, as fitted by the search
    (above the cap of the free lines of the first pass, ``LOGN_BOUNDS``,
    19: below it a free line does the job). 19.5 and not 19: on the 134
    mocks of the grid ``realistic`` (``benchmarks/strong_search.py``) the
    search accepted 55 false components at 19 (all of 19.0-19.8: forest
    blends, two Lyman-limit systems together), 3 at 19.5, while the true
    ones of log N >= 20.3 were found the same (68 of 71) and those of
    19-20.3 went from 45 to 29 of 74 (section 13). ``span_depth``: the
    span of the component (its region ``dla``, the pixels of its refit),
    where it absorbs more than this (4.5: 1 per cent). ``knots_depth``: no
    knot of the spline where it absorbs more than this, the 1 per cent of
    4.5: on the mock ``dla`` 0.1 (knots in the wings beyond +-2000 km/s for
    log N 20.4) took the continuum of the wings from +0.3 to +40 per cent,
    the knots trading with the wings (section 13); the knots near the
    emission lines are kept in any case (two components of the mocks at z_em
    4.5 merged left 19000 km/s without knots over the Ly-a emission).
    ``min_core_kms``:
    the black runs tried as seeds (narrower ones are free lines).
    ``wings_chi2_n``: the largest chi2 / N of the pixels of the wings kept
    by the fit (outside the black run and its LSF): the wings of a wrong
    column, or of a blend of forest lines fitted as one damped component,
    leave the flux above the model, which the clipping keeps (on the
    development set the true components 1.1-1.6, one at 3.8 within 3000
    km/s of the Ly-a emission, where the quadratic continuum of the fit does
    not follow the emission line; the false ones 3.4-19).
    ``lyb_black``: the largest median flux at the core of the Ly-b, over
    the upper envelope around it, when the Ly-b is covered. ``refit``: z,
    log N and b refitted after the forest, with the free lines fixed and
    the coefficients of the spline around the component free. ``known``:
    the components given (z, log N, b), no search (the oracle of the
    measure: the treatment apart from the search)."""
    logn_min: float = 19.5
    span_depth: float = 0.01
    knots_depth: float = 0.01
    min_core_kms: float = 200.0
    wings_chi2_n: float = 2.0
    lyb_black: float = 0.3
    refit: bool = True
    known: Optional[Tuple[Tuple[float, float, float], ...]] = None


@dataclasses.dataclass(frozen=True)
class BALOptions:
    """The search of the BAL troughs as regions (4.6, level 1).

    ``depth``, ``min_width_kms``, ``v_range_kms``: the criterion of
    Weymann et al. (1991) (the smoothed flux below ``depth`` of the
    continuum over more than ``min_width_kms``, in the outflow velocities
    ``v_range_kms`` of the frame of each ion of ``frames``). ``smooth_kms``:
    the running median of the flux over the continuum (the narrow lines
    out). ``knots_kms``: the knots of the stiff continuum of the search on
    the red side (a trough of a few thousand km/s is not followed by it).
    ``edge_depth``, ``edge_max_kms``: each region extended outward while
    the smoothed flux stays below ``edge_depth``, by at most
    ``edge_max_kms`` (the edges of a trough absorb less than 1 - depth).
    ``ions``: the ions whose lines are marked at the velocities found.
    ``recheck`` (off by default; PR 7e.4-quater, section 16.2): each trough
    measured again on the continuum on the quasar composite interpolated
    across it, and dropped if the smoothed flux is not below ``depth`` over
    ``recheck_width_kms`` in one stretch (on the mocks the 16 true troughs
    give 2090 km/s and more, the false one of a mock and that of a real
    spectrum 1120 and 0: a first value between them).
    ``known``: the velocity ranges given (km/s, outflow positive), no
    search (the oracle of the measure)."""
    depth: float = 0.9
    min_width_kms: float = 2000.0
    v_range_kms: Tuple[float, float] = (3000.0, 25000.0)
    smooth_kms: float = 500.0
    knots_kms: float = 8000.0
    edge_depth: float = 0.97
    edge_max_kms: float = 1500.0
    frames: Tuple[str, ...] = ("CIV", "SiIV")
    ions: Tuple[str, ...] = ("CIV", "SiIV", "NV", "Ly_a", "OVI")
    recheck: bool = False
    recheck_width_kms: float = 1500.0
    known: Optional[Tuple[Tuple[float, float], ...]] = None


# --- The damped components ------------------------------------------------

def damped_tau(lam_ang: np.ndarray, comps) -> np.ndarray:
    """The optical depth of the damped components (z, log N, b each) on
    the wavelengths ``lam_ang`` (Angstrom), their whole Lyman series."""
    arr = np.asarray(comps, dtype=float).reshape(-1, 3)
    tau = np.zeros(len(lam_ang))
    if not len(arr):
        return tau
    lines = [ATOM_DATA[t] for t in LYMAN_LINES]
    n_l = len(lines)
    rep = np.repeat(arr, n_l, axis=0)
    return tau + voigt_optical_depth(
        np.asarray(lam_ang, dtype=float), np.tile([ln["wave"] for ln in lines], len(arr)),
        np.tile([ln["f"] for ln in lines], len(arr)),
        np.tile([ln["gamma"] for ln in lines], len(arr)),
        rep[:, 0], 10.0 ** rep[:, 1], rep[:, 2])


def damped_flux(x_nm: np.ndarray, xmin_nm: np.ndarray, xmax_nm: np.ndarray, resol: np.ndarray,
                comps, block: int = 3000) -> np.ndarray:
    """The transmission of the damped components on the pixels, through the
    LSF of each pixel (blocks of ``block`` pixels, as the model of the first
    pass)."""
    out = np.ones(len(x_nm))
    arr = np.asarray(comps, dtype=float).reshape(-1, 3)
    if not len(arr):
        return out
    reach = damped_mask(x_nm, arr, 1e-4)
    for lo in range(0, len(x_nm), block):
        sl = slice(lo, min(lo + block, len(x_nm)))
        if not np.any(reach[sl]):
            continue
        r = resol[sl]
        lsf = PixelLSF(xmin_nm[sl] * 10.0, xmax_nm[sl] * 10.0, r_min=float(np.min(r)),
                       r_max=float(np.max(r)), b_min=FINE_B_MIN, cache=False)
        out[sl] = lsf.apply(np.exp(-damped_tau(lsf.x_fine, arr)),
                            r if np.ptp(r) > 0 else float(r[0]))
    return out


def damped_mask(x_nm: np.ndarray, comps, depth: float) -> np.ndarray:
    """The pixels where the damped components absorb more than ``depth``
    (before the LSF: the wings are much wider than it)."""
    arr = np.asarray(comps, dtype=float).reshape(-1, 3)
    if not len(arr):
        return np.zeros(len(x_nm), bool)
    return (1.0 - np.exp(-damped_tau(np.asarray(x_nm) * 10.0, arr))) > depth


def intervals(mask: np.ndarray) -> List[Tuple[int, int]]:
    """The runs of True of a boolean array, as (first, last) indices."""
    m = np.concatenate([[False], np.asarray(mask, bool), [False]])
    d = np.diff(m.astype(int))
    starts = np.flatnonzero(d == 1)
    ends = np.flatnonzero(d == -1) - 1
    return list(zip(starts.tolist(), ends.tolist(), strict=True))


class _DampedFit:
    """The fit of one damped Ly-a on a stretch of pixels: a quadratic local
    continuum in velocity times the LSF of the damped transmission, on an
    upper envelope of the flux (the pixels below the model by more than
    ``CLIP`` sigma rejected, iteratively: the forest on the wings)."""

    CLIP = 2.0
    ITERATIONS = 8

    def __init__(self, x, xmin, xmax, y, dy, resol, z0):
        self.x, self.y, self.dy = x, y, dy
        self.v = C_KMS * np.log(x / (LYA_ANG / 10.0 * (1.0 + z0)))
        r = np.asarray(resol, dtype=float)
        lsf = PixelLSF(xmin * 10.0, xmax * 10.0, r_min=float(np.min(r)), r_max=float(np.max(r)),
                       b_min=FINE_B_MIN, cache=False)
        self.lam_fine = lsf.x_fine
        self.mat = lsf.matrix(r if np.ptp(r) > 0 else float(np.median(r)), key="w")
        self.u = self.v / max(float(np.max(np.abs(self.v))), 1.0)

    def model(self, p):
        z, logn, b, a0, a1, a2 = p
        cont = a0 * (1.0 + a1 * self.u + a2 * self.u ** 2)
        tau = voigt_optical_depth(self.lam_fine, np.array([LYA_ANG]),
                                  np.array([ATOM_DATA["Ly_a"]["f"]]),
                                  np.array([ATOM_DATA["Ly_a"]["gamma"]]), np.array([z]),
                                  np.array([10.0 ** logn]), np.array([b]))
        return cont * (self.mat @ np.exp(-tau))

    def fit(self, p0, lo, hi):
        """The parameters, the pixels kept and the residuals."""
        p = np.clip(np.asarray(p0, float), lo, hi)
        keep = np.ones(len(self.y), bool)
        for _ in range(self.ITERATIONS):
            def res(q, keep=keep):
                return ((self.y - self.model(q)) / self.dy)[keep]
            p = least_squares(res, p, bounds=(lo, hi), x_scale="jac", max_nfev=200).x
            r = (self.y - self.model(p)) / self.dy
            new = (r > -self.CLIP) & np.isfinite(r)
            # Grown by one pixel: the wings of a forest line
            new &= np.concatenate([[True], new[:-1]]) & np.concatenate([new[1:], [True]])
            if np.array_equal(new, keep) or new.sum() < 20:
                break
            keep = new
        r = (self.y - self.model(p)) / self.dy
        return p, keep, r


def find_damped(x, xmin, xmax, y, dy, resol, z_em: float, cont: np.ndarray, good: np.ndarray,
                opts: DampedOptions) -> Tuple[List[List[float]], List[dict]]:
    """The damped components (z, log N, b) found first, and the record of
    each seed tried (4.5): the black runs of the spectrum (the flux below
    max(2.5 dy, 0.05 ``cont``) with gaps of at most 3 pixels) at least
    ``min_core_kms`` wide, blueward of the Ly-a emission (3000 km/s redward
    allowed), the widest first; each fitted (:class:`_DampedFit`) on +-8000
    km/s, and accepted if its log N is at least ``logn_min``, if the chi2 /
    N of the pixels of its wings is at most ``wings_chi2_n``, and if its
    Ly-b, where covered, is black."""
    if opts.known is not None:
        return [list(map(float, c)) for c in opts.known], [dict(known=True)]
    x = np.asarray(x, float)
    resol = np.broadcast_to(np.asarray(resol, float), x.shape)
    black = good & (y < np.maximum(2.5 * dy, 0.05 * cont))
    # The runs, gaps of at most 3 pixels closed (the noise of a black core)
    gap = 3
    runs = []
    idx = np.flatnonzero(black)
    if idx.size:
        start = prev = int(idx[0])
        for i in idx[1:]:
            i = int(i)
            if i - prev > gap + 1:
                runs.append((start, prev))
                start = i
            prev = i
        runs.append((start, prev))
    lam_em = LYA_ANG / 10.0 * (1.0 + z_em) * math.exp(3000.0 / C_KMS)
    cands = []
    for i0, i1 in runs:
        width = C_KMS * math.log(x[i1] / x[i0])
        if width >= opts.min_core_kms and x[i1] < lam_em:
            cands.append((width, i0, i1))
    cands.sort(reverse=True)
    found: List[List[float]] = []
    records: List[dict] = []
    taken = np.zeros(len(x), bool)
    for width, i0, i1 in cands:
        if np.any(taken[i0:i1 + 1]):
            continue
        lam0 = math.sqrt(x[i0] * x[i1])
        z0 = lam0 * 10.0 / LYA_ANG - 1.0
        rec: dict = dict(lam=float(lam0), width_kms=float(width), z0=float(z0))
        records.append(rec)
        sel = good & (np.abs(C_KMS * np.log(x / lam0)) < 8000.0)
        if sel.sum() < 50:
            rec["reason"] = "few pixels"
            continue
        f = _DampedFit(x[sel], xmin[sel], xmax[sel], y[sel], dy[sel], resol[sel], z0)
        dz = 0.5 * width / C_KMS * (1.0 + z0)
        # The starting column from the width of the core: black over +-w/2
        # is about log N 19 at 190 km/s, 20 at 590, 21 at 1860 (b 20 km/s)
        logn0 = float(np.clip(19.0 + 2.0 * math.log10(max(width, 100.0) / 190.0), 18.5, 22.0))
        a0 = float(np.percentile(y[sel], 95))
        p0 = [z0, logn0, 20.0, a0, 0.0, 0.0]
        lo = [z0 - dz, 18.0, 5.0, 0.0, -2.0, -2.0]
        hi = [z0 + dz, 22.5, 60.0, 10.0 * a0 + 1e-30, 2.0, 2.0]
        p, keep, r = f.fit(p0, lo, hi)
        rec.update(z=float(p[0]), logN=float(p[1]), b=float(p[2]))
        # The wings: the kept pixels outside the black run (and its LSF)
        xs = x[sel]
        margin = 3.0 * C_KMS / float(np.median(resol[sel]))
        core = (xs >= x[i0] * math.exp(-margin / C_KMS)) & (xs <= x[i1] * math.exp(margin / C_KMS))
        wings = keep & ~core
        chi2_n = float(np.sum(r[wings] ** 2)) / max(int(wings.sum()), 1)
        rec.update(n_wings=int(wings.sum()), chi2_n_wings=chi2_n)
        if p[1] < opts.logn_min:
            rec["reason"] = "log N"
            continue
        if wings.sum() < 20 or chi2_n > opts.wings_chi2_n:
            rec["reason"] = "wings"
            continue
        # The Ly-b, where covered
        lyb = LYB_ANG / 10.0 * (1.0 + p[0])
        near = good & (np.abs(C_KMS * np.log(x / lyb)) < 50.0)
        if near.sum() >= 5:
            env = good & (np.abs(C_KMS * np.log(x / lyb)) < 3000.0)
            top = float(np.percentile(y[env], 95)) if env.sum() > 20 else float("nan")
            ratio = float(np.median(y[near])) / top if top > 0 else float("nan")
            rec["lyb"] = ratio
            if np.isfinite(ratio) and ratio > opts.lyb_black:
                rec["reason"] = "Ly-b"
                continue
        rec["accepted"] = True
        comp = [float(p[0]), float(p[1]), float(p[2])]
        found.append(comp)
        taken |= damped_mask(x, [comp], 0.5)
    return found, records


# --- The BAL regions ---------------------------------------------------------

#: The rest wavelengths (nm) of the frames and of the lines of the ions
#: marked: the frame of a doublet at its mean, its region from the bluer
#: line to the redder
_ION_LINES = {
    "CIV": ("CIV_1548", "CIV_1550"),
    "SiIV": ("SiIV_1393", "SiIV_1402"),
    "NV": ("NV_1238", "NV_1242"),
    "Ly_a": ("Ly_a",),
    "OVI": ("OVI_1031", "OVI_1037"),
}


def _waves_nm(ion: str) -> List[float]:
    return [ATOM_DATA[t]["wave"] / 10.0 for t in _ION_LINES[ion] if t in ATOM_DATA]


def _smoothed_ratio(x: np.ndarray, y, good: np.ndarray, opts: BALOptions,
                    cont: np.ndarray) -> Optional[np.ndarray]:
    """The running median (``smooth_kms``) of the flux over ``cont``, NaN on
    the pixels without data (None: too few)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(good & (cont > 0), y / cont, np.nan)
    dv_pix = float(np.median(np.abs(np.diff(C_KMS * np.log(x)))))
    size = max(3, int(round(opts.smooth_kms / dv_pix)) | 1)
    filled = ratio.copy()
    ok = np.isfinite(filled)
    if ok.sum() < 10:
        return None
    filled[~ok] = np.interp(np.flatnonzero(~ok), np.flatnonzero(ok), filled[ok])
    smooth = median_filter(filled, size=size, mode="nearest")
    smooth[~ok] = np.nan
    return smooth


def trough_width(x: np.ndarray, y, z_em: float, good: np.ndarray, opts: BALOptions,
                 cont: np.ndarray, v_range: Tuple[float, float]) -> float:
    """The widest stretch (km/s) of the range ``v_range`` of a trough where
    the smoothed flux is below ``opts.depth`` of ``cont``, in the frame of
    the ion that has it widest, redward of the Ly-a emission."""
    smooth = _smoothed_ratio(x, y, good, opts, cont)
    if smooth is None:
        return 0.0
    out = 0.0
    for frame in opts.frames:
        v = C_KMS * np.log(float(np.mean(_waves_nm(frame))) * (1.0 + z_em) / x)
        low = ((v >= v_range[0]) & (v <= v_range[1]) & (x > LYA_ANG / 10.0 * (1.0 + z_em))
               & (np.where(np.isfinite(smooth), smooth, np.inf) < opts.depth))
        out = max([out, *(float(v[i0] - v[i1]) for i0, i1 in intervals(low))])
    return out


def bal_regions(x: np.ndarray, z_em: float, ranges: Sequence[Tuple[float, float]],
                ions: Sequence[str]) -> List[dict]:
    """The regions that the velocity ranges of the troughs mark in the
    lines of ``ions``."""
    regions: List[dict] = []
    for v_lo, v_hi in ranges:
        for ion in ions:
            w = _waves_nm(ion)
            if not w:
                continue
            lam_lo = min(w) * (1.0 + z_em) * math.exp(-v_hi / C_KMS)
            lam_hi = max(w) * (1.0 + z_em) * math.exp(-v_lo / C_KMS)
            if lam_hi < x[0] or lam_lo > x[-1]:
                continue
            regions.append(dict(ion=ion, lam_lo=float(lam_lo), lam_hi=float(lam_hi),
                                v_lo=float(v_lo), v_hi=float(v_hi)))
    return regions


def find_bal_regions(x, y, dy, z_em: float, good: np.ndarray, opts: BALOptions,
                     detection_cont: Optional[np.ndarray] = None
                     ) -> Tuple[List[Tuple[float, float]], List[dict]]:
    """The velocity ranges of the BAL troughs (km/s, outflow positive) and
    the regions they mark (``ion``, ``lam_lo``, ``lam_hi`` in nm, ``v_lo``,
    ``v_hi``), by the criterion of Weymann et al. (1991) against the stiff
    continuum ``detection_cont`` (on the red side; see
    :class:`BALOptions`)."""
    x = np.asarray(x, float)
    ranges: List[Tuple[float, float]]
    if opts.known is not None:
        ranges = [(float(r[0]), float(r[1])) for r in opts.known]
    else:
        assert detection_cont is not None
        smooth = _smoothed_ratio(x, y, good, opts, detection_cont)
        if smooth is None:
            return [], []
        lam_lya = LYA_ANG / 10.0 * (1.0 + z_em)
        ranges = []
        for frame in opts.frames:
            w = _waves_nm(frame)
            lam_em = float(np.mean(w)) * (1.0 + z_em)
            v = C_KMS * np.log(lam_em / x)
            sel = ((v >= opts.v_range_kms[0]) & (v <= opts.v_range_kms[1]) & (x > lam_lya)
                   & np.isfinite(smooth))
            if sel.sum() < 10:
                continue
            low = sel & (smooth < opts.depth)
            for i0, i1 in intervals(low):
                # x increases, v decreases: i0 is the blue end (high v)
                v_hi, v_lo = float(v[i0]), float(v[i1])
                if v_hi - v_lo < opts.min_width_kms:
                    continue
                # The edges, outward while below edge_depth
                j = i0
                while j > 0 and smooth[j - 1] < opts.edge_depth and v[j - 1] - v_hi < opts.edge_max_kms:
                    j -= 1
                k = i1
                while k < len(x) - 1 and smooth[k + 1] < opts.edge_depth \
                        and v_lo - v[k + 1] < opts.edge_max_kms:
                    k += 1
                ranges.append((float(v[k]), float(v[j])))
        ranges.sort()
        merged: List[Tuple[float, float]] = []
        for lo, hi in ranges:
            if merged and lo <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(hi, merged[-1][1]))
            else:
                merged.append((lo, hi))
        ranges = merged
    return ranges, bal_regions(x, z_em, ranges, opts.ions)


def region_mask(x: np.ndarray, regions: Sequence[dict]) -> np.ndarray:
    """The pixels inside the regions (``lam_lo``, ``lam_hi`` in nm)."""
    m = np.zeros(len(x), bool)
    for r in regions:
        m |= (x >= r["lam_lo"]) & (x <= r["lam_hi"])
    return m


__all__ = ["BALOptions", "DampedOptions", "LYMAN_LINES", "bal_regions", "damped_flux", "damped_mask",
           "damped_tau", "find_bal_regions", "find_damped", "intervals", "region_mask", "trough_width"]
