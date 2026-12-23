"""Step 1 of the holistic flow, the first pass: a prototype (phase 7, PR
7e.2; ``design/whole_model.md``, sections 4.1-4.3, 5.2, 5.3, 9).

The continuum, the free lines and the telluric residuals are fitted
together, window by window, until the model explains the spectrum; the
stop of each window is decided by one of two rules, each on its own path
(``rule``):

- ``"density"``: the Laplace evidence of the lines with a Poisson prior on
  their density (section 5.3): the cost of a line is -2 ln of the expected
  number of lines within its posterior volume, the density from the
  incidences of the populations of :mod:`astrocook.fitting.evidence` at the
  position of the line (each species that can be there at its own z, the
  column converted to that of the Ly-a the free line is fitted as);
- ``"fallback"``: BIC outside the forest (3 ln N per line, N the pixels of
  the window) and SpIC_H in it (the cost of a line from its own R_a), the
  stop by the kind of window measured in 7e.0-bis (section 2).

A prototype, not a recipe: nothing of the package calls it, and no number
of the existing pipelines changes (the recipe ``absorbers.first_pass`` is
in the chain of 7e.5, section 5.7). It runs on the arrays of a spectrum
(:func:`first_pass_arrays`) or on a :class:`~astrocook.core.spectrum.Spectrum`
(:func:`first_pass`).

*The model* (section 4.1), on the pixels of a window::

    M = C(v) * LSF @ [T exp(-sum_lines tau_line)]

with C one cubic B-spline in velocity over the whole spectrum
(:class:`GlobalSpline`: knots every 2000 km/s on the red side, 4000 km/s in
the forest, 1000 km/s within ``EMISSION_HALF_KMS`` of an emission line),
whose coefficients with their peak inside the window are free and the
others frozen (the continuum is continuous across the windows by
construction); T the column ``telluric`` when the spectrum has one (layer 1
of 4.7), or with the option ``tellurics`` the template model fitted before
the windows (layer 2), fixed, times the nuisance components (layer 3,
free in the windows; :mod:`astrocook.fitting.tellurics`, PR 7e.3);
each line a Ly-a at its own z (z, log N, b free; the species assigned
later). The LSF is the exact one of #526 (:class:`PixelLSF`), with the
resolution of each pixel. Not in it (stated in section 9): the zero level Z
(with the DLAs, 7e.4), the prior on the shape of the continuum of the
forest (decision 2: only if R 8900 needs it).

*The windows* (section 5.2): 8000 km/s on the red side, 6000 km/s in the
forest and below it, with an overlap of 2000 km/s; the red side first,
from the Ly-a emission redward, then the forest from the Ly-a emission
blueward; a line belongs to the window whose core (the window less half
the overlap at each side) holds its centre and is tested there; the lines
of the overlap are free in both windows, and each window starts from the
solution of the previous one.

*The moves*, at each step of a window: a fit of everything; every line of
the core tested for its removal (taken out, its neighbours refitted on the
pixels they reach, the rest fixed; kept out if the criterion improves; the
most favourable first, none whose neighbours a kept removal moved); a fit
again; then lines added at the peaks of absorption of the residuals above
``ADD_SIGMA`` (one per step on the red side, up to five in the forest) and
the line that absorbs most at a peak of excess above ``SPLIT_SIGMA`` split
in two; no line where the model is below ``BLACK`` of the continuum; a line
whose column falls to its lower bound dropped.

*The cycle rule* (decision 9): (1) a line on a telluric pixel (1 - T >
``TELLURIC_DEPTH``) costs ``TIE`` more, and with the nuisance components
on a peak there gets a component first, each component then tested against
a free line (PR 7e.3); (2) a position
(two instrumental FWHM) where a line has been removed is closed to new
lines for the rest of the path; (3) the path ends when its criterion has
improved by less than ``TIE`` over the last ``PATIENCE`` steps; the cap of
``MAX_STEPS`` stays as a guard, reported (``cap_reached``). The window is
read at the minimum of its criterion along the path.

*The errors* (section 4.2, decision 5): s_0 from the differences of
adjacent pixels on the red side before step 1 (and at lags 2 and 3, the
correlation of the pixels), reported; s_1 after the red side from the
chi2 / N of the pixels where the model is within 1 per cent of the
continuum. If s_1 differs from 1 by more than sqrt(2 / N) + 0.05, the red
side is run again and the forest is run with dy * s_1 (``error_scale``);
the data are not changed.
"""
import dataclasses
import math
import time
from typing import TYPE_CHECKING, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.ndimage import maximum_filter1d
from scipy.optimize import least_squares
from scipy.special import ndtr

from astrocook.core.atomic_data import ATOM_DATA
from astrocook.core.line_detection import matched_filter_detection
from astrocook.fitting import evidence as ev
from astrocook.fitting.component_flags import TELLURIC_REACH, b_instrumental
from astrocook.fitting import strong_absorbers as sa
from astrocook.fitting import tellurics as tl
from astrocook.fitting.lsf import C_KMS, PixelLSF
from astrocook.fitting.voigt_fitter import voigt_optical_depth_derivatives

if TYPE_CHECKING:
    from astrocook.fitting.continuum_choice import ChoiceOptions
    from astrocook.fitting.continuum_template import TemplateOptions

LYA = ATOM_DATA["Ly_a"]
#: The rest wavelengths (nm) of the Ly-a and Ly-b emission: the zones
LYA_NM = 121.567
LYB_NM = 102.572
#: The rules of the stop
#: The rules of the stop; ``fallback`` the default, chosen by Guido at the
#: checkpoint of 7e.2 (10 December 2026, ``design/whole_model.md`` 9.6)
RULES = ("fallback", "density")

# --- The continuum (section 4.3) -----------------------------------------
#: The spacing of the knots (km/s) by zone: the forest wants a stiff
#: continuum (2000 km/s was worse there, section 1.3)
KNOTS_KMS = {"red": 2000.0, "forest": 4000.0, "lyb": 4000.0}
#: Denser knots near the emission lines (section 1.2: +0.15 per cent on the
#: NV emission with 1000 km/s against +0.53 with 2000), within this
#: distance of the line (km/s, about the FWHM of a broad emission line)
EMISSION_KNOTS_KMS = 1000.0
EMISSION_HALF_KMS = 3000.0
#: The emission lines (rest nm) where the knots are denser
EMISSION_NM = (121.567, 124.0, 140.0, 154.9, 190.9, 279.8)
#: The emission lines (rest nm) whose knots stay inside the span of a damped
#: component or a BAL region (PR 7e.4): those of ``EMISSION_NM`` and Ly-b /
#: OVI (102.57, 103.38), not among the denser ones (the fallback unchanged):
#: on the mocks at z_em 3.5 and R 8900 the wing of a DLA covered the Ly-b /
#: OVI emission and the spline went off by +-15 per cent across it
#: (``design/whole_model.md`` 13.5)
EMISSION_KEEP_NM = EMISSION_NM + (102.57, 103.38)
#: The asymmetric clipping of the starting continuum (section 1.1): the
#: pixels below -CLIP_LOW or above CLIP_HIGH sigma rejected
CLIP_LOW = 2.0
CLIP_HIGH = 3.0

# --- The windows (section 5.2) -------------------------------------------
WINDOW_KMS = {"red": 8000.0, "forest": 6000.0}
#: The overlap: one interval of the knots of the red side, more than the
#: reach of a line, +-(3 FWHM + 5 b)
OVERLAP_KMS = 2000.0
#: A window with fewer pixels than this (a gap of the arms) is skipped
MIN_PIXELS = 50

# --- The lines -----------------------------------------------------------
#: b of a free line at most 60 km/s (7e.0-bis, section 2.6 point 4): a FWHM
#: of 100 km/s, a twentieth of the knots of the red side, above 99 per cent
#: of the b of the forest and every b of the metals of the mocks; it removes
#: the broad lines that do the work of the continuum and loses no true line.
#: Broader absorption is a component of chapter 1 (a DLA, a BAL, the
#: continuum)
B_MAX = 60.0
B_MIN = 1.0
LOGN_BOUNDS = (10.0, 19.0)
#: A line whose column falls to its lower bound is dropped
LOGN_DROP = 10.05
#: The redshift of a line free within +-this of its start in a window (km/s)
Z_HALF_KMS = 50.0
#: The fine grid of the LSF resolves lines down to this b (km/s)
FINE_B_MIN = 3.0

# --- The moves (section 5.2) ---------------------------------------------
SEED_SIGMA = 3.0
ADD_SIGMA = 2.0
SPLIT_SIGMA = 4.0
#: No line where the model is below this fraction of the continuum
BLACK = 0.05
#: The halves of a split line not saturated at the start (7e.0: a comb of
#: narrow black lines otherwise)
SPLIT_TAU0 = 2.0
ADD_PER_STEP = {"red": 1, "forest": 5}
#: The cap of the steps of a path: a guard, reported (``cap_reached``)
MAX_STEPS = 40
#: The tie threshold T (decision 1 of 30 November 2026, the near-ties): a
#: gain of the criterion below T over PATIENCE steps ends a path (the cycle
#: rule), and a line on a telluric pixel costs T more
TIE = 2.0
PATIENCE = 3
#: A pixel is telluric when 1 - T exceeds this (as ``telluric_overlap``)
TELLURIC_DEPTH = 0.05
MAX_NFEV = 200
LOCAL_NFEV = 60
FTOL = 1e-5

# --- The criteria (section 5.3) ------------------------------------------
#: The weight f of SpIC_H
SPIC_F = 0.5
#: The other metals as free lines, at the incidence of the placeholder of
#: :func:`evidence.free_line` (that of the SiIV, not from the literature)
OTHER_METALS = ("NV_1238", "NV_1242", "SiII_1260", "OI_1302", "CII_1334",
                "SiII_1526", "FeII_1608", "AlII_1670", "FeII_2382", "FeII_2600",
                "MgI_2852", "SiIII_1206", "OVI_1031", "OVI_1037", "CIII_977")
#: The H I lines whose density is summed (the Lyman series down to Ly-e)
LYMAN = ("Ly_a", "Ly_b", "Ly_g", "Ly_d", "Ly_e")
#: The lower end of the columns where the slopes of f(N) were measured
#: (approximately: the H I of Hu et al. 1995 from log N 12.3, the metals of
#: Boksenberg & Sargent 2015 and Churchill et al. 2003 from about 12; to be
#: verified on the articles): with ``truncate`` the f(N) of a population is
#: flat below it, not continued (section 9.2)
LOGN_MEASURED = {"HI": 12.3, "CIV": 12.0, "SiIV": 12.0, "MgII": 12.0}
#: The unidentified lines (per unit z of the Ly-a placeholder, log N
#: uniform over 11-15, b log-uniform): a free parameter of the prototype
#: (section 5.3), not from the literature
UNIDENTIFIED_RATE = 10.0
#: The proximity zone: the H I density lowered towards z_em, linearly from
#: 1 at PROXIMITY_KMS to PROXIMITY_FLOOR at z_em. A placeholder (the order
#: of the proximity zones of the mocks, 1000-3000 km/s), not from the
#: literature
PROXIMITY_KMS = 3000.0
PROXIMITY_FLOOR = 0.3
#: The error of z_em (km/s): the edge of the absorbers at z_em smoothed
#: by it (the perturbation of the benchmark)
SIGMA_Z_EM_KMS = 500.0
#: The pixels where the model is within this of the continuum give s_1
S1_DEPTH = 0.01
#: The median of chi2 with one degree of freedom (s_1 from the median)
CHI2_1_MEDIAN = 0.454936
#: s_1 is used when it differs from 1 by more than sqrt(2 / N) + this
SCALE_MARGIN = 0.05

# --- The prior on the continuum of the forest (section 4.3, PR 7e.2-bis) --
#: The Ly-a forest pixels used by the prior: between the Ly-b emission plus
#: this and the Ly-a emission less this (km/s). The proximity zone is left
#: out (its transmission is above the mean of the forest; 3000 km/s is the
#: placeholder of the proximity zone of the density, :data:`PROXIMITY_KMS`)
#: and so is the blue end, where the Ly-b and OVI emission and the
#: absorption of the Ly-b forest begin
PRIOR_EDGE_KMS = 3000.0
#: The scatter of the mean transmission between stretches of the forest of
#: one core of a window (4000 km/s), absolute: 0.048 measured on windows of
#: 5800 km/s at z 4 of the mocks (F187). A placeholder from the mocks, not
#: from the literature: to be checked on the real spectra
PRIOR_SIGMA_STRETCH = 0.05
PRIOR_STRETCH_KMS = 4000.0
#: The uncertainty of F(z) itself, absolute (the error of the fit of Becker
#: et al. 2013 and the difference between the measures, a few per cent at
#: z 3-4: Becker 2013 and FG08 differ by 0.045 at z 4, F187)
PRIOR_SIGMA_LIT = 0.02


def mean_transmission_becker13(z) -> np.ndarray:
    """The mean transmission of the Ly-a forest of Becker, Hewett, Worseck &
    Prochaska (2013, MNRAS 430, 2067, arXiv:1208.2584), eq. 5 p. 10:
    tau_eff = 0.751 ((1 + z) / 4.5)^2.90 - 0.132, valid over 2 < z < 5,
    metals included, on the absolute scale of Faucher-Giguere et al. (2008)
    at z <= 2.5. The realistic mocks are checked against the same F(z)
    (:mod:`astrocook.mocks.igm`, which ``fitting/`` does not import): a
    measure of the prior on them is optimistic."""
    zp = 1.0 + np.asarray(z, dtype=float)
    return np.exp(-(0.751 * (zp / 4.5) ** 2.90 - 0.132))


def mean_transmission_fg08(z) -> np.ndarray:
    """The mean transmission of the Ly-a forest of Faucher-Giguere, Prochaska,
    Lidz, Hernquist & Zaldarriaga (2008, ApJ 681, 831), the power law of
    their abstract: tau_eff = 0.0018 (1 + z)^3.92 (the page of the fit in
    the body to verify: arXiv was not reachable from the session of 7e.2-bis).
    0.045 below the mocks at z 4 (F187): the measure of a prior centred off
    the truth."""
    return np.exp(-0.0018 * (1.0 + np.asarray(z, dtype=float)) ** 3.92)


#: The F(z) by name
MEAN_TRANSMISSION = {"becker13": mean_transmission_becker13, "fg08": mean_transmission_fg08}


@dataclasses.dataclass(frozen=True)
class ForestPrior:
    """The prior on the continuum of the forest of 4.3, item 2: the mean
    transmission over the whole forest, one residual

        (sum of y / sum of C T over the pixels of the forest - mean of F(z)) / sigma

    (the ratio of the sums, the mean of y / C weighted by C: the mean of y /
    C pixel by pixel was tried first and is driven by the pixels where the
    spline is low and poorly held, a gap or a trough: on the mock at z_em
    4.5 it took the forest from -6 to -10 per cent, its scatter from 5 to
    16, with the mean above the target; section 10)

    with F(z) from the literature (``transmission``: a name of
    :data:`MEAN_TRANSMISSION` or a function of the z of the Ly-a), and sigma
    (absolute) the uncertainty of F(z) and the scatter of the mean over the
    length of the forest: sqrt(sigma_lit^2 + sigma_stretch^2 / n), n the
    stretches of PRIOR_STRETCH_KMS in it; ``sigma`` forces it. ``scale``
    multiplies sigma (below 1 a stronger prior: the measure of whether the
    form, not its width, is what limits it).

    Where it acts (``where``): ``"windows"``, the fits of the windows of the
    forest; ``"polish"``, the refit of the whole spline with the lines fixed
    (Gauss-Newton, the residual linearised). The mean is over the pixels of
    the forest already fitted and those of the window, the others left out
    (the starting continuum of the forest sits at the level of the mean
    transmission, the clipping of 4.3 finding the mean flux and not the
    envelope: counted, it made the first windows compensate for the whole
    forest, +40 to +120 per cent with sigma / 4 in the first run), sigma
    from the length included: the prior on one window is the scatter of
    one stretch, and it tightens as the forest is done. The fits of the
    windows do not depend on the start (from the true continuum they end
    where they end from the clipped one, section 10), so the start is left
    as it is."""
    transmission: object = "becker13"
    sigma: Optional[float] = None
    scale: float = 1.0
    where: Tuple[str, ...] = ("windows", "polish")

    def f_of_z(self, z: np.ndarray) -> np.ndarray:
        fn = (MEAN_TRANSMISSION[self.transmission] if isinstance(self.transmission, str)
              else self.transmission)
        return np.asarray(fn(z), dtype=float)  # type: ignore[operator]  # a callable


@dataclasses.dataclass
class _PriorState:
    """The prior on the pixels of a spectrum: its pixels (a mask), F(z) on
    them, the pixels already fitted (``done``), the size of a pixel (km/s);
    the target and sigma of the whole forest."""
    prior: ForestPrior
    mask: np.ndarray
    f_pix: np.ndarray
    dv_pix: float
    target: float
    sigma: float
    done: np.ndarray = dataclasses.field(default_factory=lambda: np.zeros(0, bool))

    def sigma_of(self, n_pix: int) -> float:
        """sigma of the mean over ``n_pix`` pixels of the forest."""
        if self.prior.sigma is not None:
            return float(self.prior.sigma) * self.prior.scale
        n = max(n_pix * self.dv_pix / PRIOR_STRETCH_KMS, 1.0)
        return math.sqrt(PRIOR_SIGMA_LIT ** 2 + PRIOR_SIGMA_STRETCH ** 2 / n) * self.prior.scale

    @classmethod
    def build(cls, prior: ForestPrior, x: np.ndarray, z_em: float, good: np.ndarray
              ) -> Optional["_PriorState"]:
        lo = LYB_NM * (1 + z_em) * math.exp(PRIOR_EDGE_KMS / C_KMS)
        hi = LYA_NM * (1 + z_em) * math.exp(-PRIOR_EDGE_KMS / C_KMS)
        mask = good & (x >= lo) & (x <= hi)
        if mask.sum() < MIN_PIXELS:
            return None
        f_pix = np.zeros(x.size)
        f_pix[mask] = prior.f_of_z(x[mask] / (LYA["wave"] / 10.0) - 1.0)
        dv_pix = float(np.median(np.abs(np.diff(_dv(x[mask], x[mask][0]))))) if mask.sum() > 1 else 1.0
        out = cls(prior, mask, f_pix, dv_pix, float(np.mean(f_pix[mask])), 0.0,
                  np.zeros(x.size, bool))
        out.sigma = out.sigma_of(int(mask.sum()))
        return out

    def residual(self, y: np.ndarray, cont_t: np.ndarray) -> float:
        """The residual of the whole forest with the continuum (times T)
        ``cont_t`` on all the pixels."""
        m = self.mask
        return (float(np.sum(y[m]) / np.sum(cont_t[m])) - self.target) / self.sigma



def _dv(lam1, lam2):
    return C_KMS * np.log(np.asarray(lam1, dtype=float) / np.asarray(lam2, dtype=float))


def zone_of(x_nm: np.ndarray, z_em: float) -> np.ndarray:
    """The zone of each wavelength (nm): ``"red"`` redward of the Ly-a
    emission, ``"forest"`` between the Ly-b and the Ly-a emission,
    ``"lyb"`` blueward of the Ly-b emission."""
    rest = np.asarray(x_nm, dtype=float) / (1.0 + z_em)
    return np.where(rest >= LYA_NM, "red", np.where(rest >= LYB_NM, "forest", "lyb"))


# --- The density of the lines (section 5.3) -----------------------------

@dataclasses.dataclass(frozen=True)
class _Source:
    """A transition that a free line can be, with its population and the
    shift of log N from the Ly-a column to its own."""
    transition: str
    population: ev.Population
    dlogn: float
    is_hi: bool


def _sources() -> List[_Source]:
    lya = LYA["f"] * LYA["wave"]
    out = []

    def add(t, pop, is_hi=False):
        d = math.log10(lya / (ATOM_DATA[t]["f"] * ATOM_DATA[t]["wave"]))
        out.append(_Source(t, pop, d, is_hi))
    for t in LYMAN:
        add(t, ev.POPULATIONS["HI"], True)
    for sp in ("CIV", "SiIV", "MgII"):
        for t in (k for k in ATOM_DATA if k.startswith(sp + "_")):
            if t in ("CIV_1548", "CIV_1550", "SiIV_1393", "SiIV_1402",
                     "MgII_2796", "MgII_2803"):
                add(t, ev.POPULATIONS[sp])
    for t in OTHER_METALS:
        add(t, ev.free_line(t.split("_")[0], 2.5).population)
    return out


SOURCES = _sources()


class LineDensity:
    """The expected density of the lines at an observed wavelength, for a
    free line fitted as a Ly-a of column log N and Doppler parameter b:
    lambda(v, log N) g(b), lines per km/s per dex per km/s (section 5.3).
    The sum over the transitions that can be there, each at its own z
    (between 0 and z_em, the edge at z_em smoothed by the error of z_em),
    of its incidence times dz/dv = (1 + z) / c times its f(N) at the column
    of the transition (from the Ly-a column, N_s = N f_Lya lambda_Lya /
    (f_s lambda_s)) times its b prior; plus the unidentified lines.

    ``other_metals`` False leaves out the metals without a population of
    their own (:data:`OTHER_METALS`, at the placeholder rate of the SiIV);
    ``truncate`` keeps the f(N) of each population flat below the columns
    where it was measured (:data:`LOGN_MEASURED`). Both are the variant
    ``literature`` of section 9 (the populations of the literature within
    their range); the defaults are the form of 5.3 as written."""

    def __init__(self, z_em: float, unidentified_rate: float = UNIDENTIFIED_RATE,
                 proximity_kms: float = PROXIMITY_KMS,
                 proximity_floor: float = PROXIMITY_FLOOR,
                 sigma_z_em_kms: float = SIGMA_Z_EM_KMS, other_metals: bool = True,
                 truncate: bool = False):
        self.z_em = float(z_em)
        self.truncate = truncate
        #: The transitions summed (``other_metals`` False: the H I, CIV,
        #: SiIV and MgII only, the populations from the literature)
        self.sources = [s for s in SOURCES if other_metals or s.transition not in OTHER_METALS]
        self.unidentified = ev.unidentified(unidentified_rate)
        self.proximity = (float(proximity_kms), float(proximity_floor))
        self.sigma = float(sigma_z_em_kms)

    def __call__(self, lam_nm: float, logn: float, b: float) -> float:
        total = 0.0
        for s in self.sources:
            z = lam_nm * 10.0 / ATOM_DATA[s.transition]["wave"] - 1.0
            if z <= 0.0:
                continue
            v_em = C_KMS * math.log((1.0 + self.z_em) / (1.0 + z))  # > 0 below z_em
            edge = float(ndtr(v_em / self.sigma))
            if edge < 1e-6:
                continue
            if s.is_hi:
                length, floor = self.proximity
                if length > 0 and v_em < length:
                    edge *= floor + (1.0 - floor) * max(v_em, 0.0) / length
            pop = s.population
            logn_s = logn + s.dlogn
            if self.truncate:
                logn_s = max(logn_s, LOGN_MEASURED.get(pop.name, -np.inf))
            ln_n, _, _ = pop.logn_terms(logn_s)
            ln_b, _, _ = pop.b.terms(b)
            total += edge * math.exp(pop.log_rate(z) + ln_n + ln_b) * (1.0 + z) / C_KMS
        # The unidentified lines, at the z of the Ly-a placeholder
        z = lam_nm * 10.0 / LYA["wave"] - 1.0
        u = self.unidentified
        ln_n, _, _ = u.population.logn_terms(logn)
        ln_b, _, _ = u.population.b.terms(b)
        total += math.exp(u.log_rate + ln_n + ln_b) * (1.0 + max(z, 0.0)) / C_KMS
        return total


# --- The global spline (section 4.3) ------------------------------------

class GlobalSpline:
    """One cubic B-spline in velocity over the whole spectrum, its knots
    by zone (``KNOTS_KMS``, denser near the emission lines)."""

    def __init__(self, x_nm: np.ndarray, z_em: float,
                 exclude: Optional[Sequence[Tuple[float, float]]] = None,
                 knots_kms: Optional[Dict[str, float]] = None):
        """``exclude``: intervals of velocity (km/s from the first pixel)
        with no knot inside (the core of a damped component, a BAL region:
        PR 7e.4, the spline interpolates across them), but within
        ``EMISSION_HALF_KMS`` of an emission line; ``knots_kms``: the
        spacing of the knots by zone, in place of ``KNOTS_KMS``."""
        self.x = np.asarray(x_nm, dtype=float)
        self.v = _dv(self.x, self.x[0])
        v_end = float(self.v[-1])
        em_v = [float(_dv(lam * (1 + z_em), self.x[0])) for lam in EMISSION_NM]
        spacing = KNOTS_KMS if knots_kms is None else knots_kms
        knots = [0.0]
        while knots[-1] < v_end:
            v = knots[-1]
            lam = self.x[0] * math.exp(v / C_KMS)
            step = spacing[str(zone_of(np.array([lam]), z_em)[0])]
            if any(abs(v - e) < EMISSION_HALF_KMS for e in em_v):
                step = min(step, EMISSION_KNOTS_KMS)
            knots.append(v + step)
        knots[-1] = v_end
        if len(knots) > 2 and knots[-1] - knots[-2] < 0.3 * (knots[-2] - knots[-3]):
            del knots[-2]
        if exclude:
            # The knots near the emission lines stay: no wing or trough
            # constrains the shape of an emission line
            keep_v = [float(_dv(lam * (1 + z_em), self.x[0])) for lam in EMISSION_KEEP_NM]
            inner = [k for k in knots[1:-1]
                     if any(abs(k - e) < EMISSION_HALF_KMS for e in keep_v)
                     or not any(lo < k < hi for lo, hi in exclude)]
            knots = [knots[0], *inner, knots[-1]]
        self.inner = np.array(knots)
        self.t = np.concatenate([[0.0] * 3, self.inner, [v_end] * 3])
        self.basis = BSpline.design_matrix(np.clip(self.v, 0.0, v_end), self.t, 3).tocsc()
        self.n = self.basis.shape[1]
        #: The peak of each basis function (km/s)
        self.peak = np.array([float(np.mean(self.t[j + 1:j + 4])) for j in range(self.n)])
        self.c = np.zeros(self.n)
        #: The coefficients j (1 <= j <= n - 2) whose second difference the
        #: stiffness of the forest penalises: those with their peak in the
        #: forest or in the Ly-b region (PR 7e.2-ter, section 11)
        lam_peak = self.x[0] * np.exp(self.peak / C_KMS)
        self.stiff_rows = np.array(
            [j for j in range(1, self.n - 1) if zone_of(lam_peak[j], z_em) != "red"], dtype=int)
        #: The second differences of the coefficients (the smoothing that
        #: holds the intervals without pixels)
        self.d2 = sparse.diags([1.0, -2.0, 1.0], [0, 1, 2], shape=(max(self.n - 2, 1), self.n))

    # What the continuum on a template adds (PR 7e.4-bis,
    # :class:`~astrocook.fitting.continuum_template.TemplateSpline`); nothing
    # here

    #: The priors on the coefficients, residuals prior_a c - prior_r0
    prior_a: Optional[sparse.csr_matrix] = None
    prior_r0: np.ndarray = np.zeros(0)

    #: The envelope of the forest (PR 7e.4-bis, :meth:`use_envelope`): the
    #: velocity of the Ly-a emission (None: off), the pixels that carry the
    #: envelope and its values there; ``pending`` until the forest is fitted
    envelope_below: Optional[float] = None
    envelope_at: np.ndarray = np.zeros(0, int)
    envelope_y: np.ndarray = np.zeros(0)
    pending: bool = False

    def use_envelope(self, v_lya: float) -> None:
        """Below ``v_lya`` the starting continuum follows the upper envelope
        of the flux, not its pixels, and so does the polish until the
        windows of the forest are fitted."""
        self.envelope_below = float(v_lya)
        self.pending = True

    def _find_envelope(self, y: np.ndarray, dy: np.ndarray, good: np.ndarray) -> None:
        assert self.envelope_below is not None
        at, val = [], []
        blue = np.flatnonzero(good & (self.v < self.envelope_below))
        cell = np.floor(self.v[blue] / ENVELOPE_BIN_KMS).astype(int)
        chunk = np.floor(self.v[blue] / ENVELOPE_KMS).astype(int)
        for k in np.unique(chunk):
            sel = blue[chunk == k]
            _, inv = np.unique(cell[chunk == k], return_inverse=True)
            wt = 1.0 / dy[sel] ** 2
            sw = np.bincount(inv, wt)
            if len(sw) < 5:
                continue
            means = np.bincount(inv, wt * y[sel]) / sw
            i = int(np.argsort(means)[int(ENVELOPE_QUANTILE * (len(means) - 1))])
            if means[i] <= 0:
                continue
            pix = sel[inv == i]
            at.append(int(pix[len(pix) // 2]))
            val.append(float(means[i]))
        self.envelope_at = np.array(at, dtype=int)
        self.envelope_y = np.array(val)

    def with_envelope(self, w: np.ndarray, rhs: np.ndarray, use: Optional[np.ndarray] = None):
        """The weights and the weighted data with the envelope in place of
        the pixels of the forest (``use``: the points of it to use)."""
        if not self.pending:
            return w, rhs
        blue = self.v < self.envelope_below
        w, rhs = np.where(blue, 0.0, w), np.where(blue, 0.0, rhs)
        i, e = self.envelope_at, self.envelope_y
        if use is not None:
            i, e = i[use], e[use]
        w[i] = 1.0 / (ENVELOPE_SIGMA * e) ** 2
        rhs[i] = w[i] * e
        return w, rhs

    def smoothing(self, a: np.ndarray, factor: float) -> np.ndarray:
        """The smoothing of the second differences of the coefficients, a
        ``factor`` of the median diagonal of the normal equations ``a``. On
        the envelope the two sides have their own median: the weights of
        the pixels of the red side, thousands of times those of the points
        of the envelope, would make a straight line of the forest."""
        diag = np.diag(a)
        d2 = self.d2.tocsr()
        some = diag > 0
        if not self.pending or self.envelope_below is None:
            lam = factor * float(np.median(diag[some])) if np.any(some) else 1.0
            return lam * (d2.T @ d2).toarray()
        blue = self.peak < self.envelope_below
        out = np.zeros_like(a)
        # The row i holds the coefficients i, i + 1, i + 2
        n = d2.shape[0]
        for side in (blue, ~blue):
            rows = d2[np.flatnonzero(side[1:n + 1])]
            use = some & side
            if rows.shape[0]:
                lam = factor * float(np.median(diag[use])) if np.any(use) else 1.0
                out += lam * (rows.T @ rows).toarray()
        return out

    def set_level(self, y: np.ndarray, good: np.ndarray) -> None:
        """The level of the continuum, the scale of the priors."""

    def add_prior(self, a: np.ndarray, rhs: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """The normal equations ``a c = rhs`` with the priors on the
        coefficients."""
        if self.prior_a is None:
            return a, rhs
        pa = self.prior_a
        return a + (pa.T @ pa).toarray(), rhs + np.asarray(pa.T @ self.prior_r0).ravel()

    def recentre(self) -> float:
        """The emission lines moved to their fitted shifts; the largest move
        (km/s)."""
        return 0.0

    def search_shifts(self, w: np.ndarray, rhs_pix: np.ndarray, sweeps: int = 2) -> None:
        """The shifts of the emission lines searched on a grid."""

    def record(self) -> Optional[dict]:
        """What the template adds to the result."""
        return None

    def freed_by(self, kind: str) -> np.ndarray:
        """The coefficients that a window of this kind can free."""
        return np.ones(self.n, bool)

    def stiffness_terms(self, c: np.ndarray, s: float, rows: Optional[np.ndarray] = None):
        """The residuals of the stiffness (c[j-1] - 2 c[j] + c[j+1]) / (s
        c[j]) for the coefficients ``rows`` (default: all those of the
        forest and of the Ly-b region), and their derivatives by the
        coefficients, a sparse matrix (n_rows, n)."""
        j = self.stiff_rows if rows is None else rows
        cj = np.where(np.abs(c[j]) > 1e-30, c[j], 1e-30)
        d = c[j - 1] - 2.0 * c[j] + c[j + 1]
        r = d / (s * cj)
        k = np.arange(len(j))
        vals = np.concatenate([1.0 / (s * cj), -2.0 / (s * cj) - d / (s * cj ** 2), 1.0 / (s * cj)])
        jac = sparse.csr_matrix((vals, (np.tile(k, 3), np.concatenate([j - 1, j, j + 1]))),
                                shape=(len(j), self.n))
        return r, jac

    def __call__(self, rows=None) -> np.ndarray:
        b = self.basis if rows is None else self.basis[rows]
        return np.asarray(b @ self.c).ravel()

    def start(self, y: np.ndarray, dy: np.ndarray, good: np.ndarray,
              telluric: Optional[np.ndarray] = None) -> None:
        """The starting continuum (section 4.3): the spline fitted to the
        flux (over the telluric transmission, where it is above 1/2) with an
        asymmetric clipping (below CLIP_LOW and above CLIP_HIGH sigma
        rejected), with a smoothing of the second differences of the
        coefficients that holds the intervals without pixels (a gap, a
        clipped trough)."""
        if telluric is not None:
            t = np.clip(telluric, 1e-3, 1.0)
            good = good & (t > 0.5)
            y, dy = y / t, dy / t
        self.set_level(y, good)
        keep = good.copy()
        use: Optional[np.ndarray] = None
        if self.pending:
            self._find_envelope(y, dy, good)
            use = np.ones(len(self.envelope_at), bool)
        for i in range(10):
            w = np.where(keep, 1.0 / dy ** 2, 0.0)
            wy = w * np.where(keep, y, 0.0)
            w, wy = self.with_envelope(w, wy, use)
            if i == 2:
                # The first clipping done: the emission lines located
                self.search_shifts(w, wy)
            a = (self.basis.T @ sparse.diags(w) @ self.basis).toarray()
            a = a + self.smoothing(a, 1e-2)
            rhs = self.basis.T @ wy
            a, rhs = self.add_prior(a, rhs)
            try:
                self.c = np.linalg.solve(a, rhs)
            except np.linalg.LinAlgError:
                self.c = np.full(self.n, float(np.nanmedian(np.where(good, y, np.nan))))
            self.recentre()
            cont = self(None)
            r = (y - cont) / dy
            new = good & (r > -CLIP_LOW) & (r < CLIP_HIGH)
            same = np.array_equal(new, keep)
            if use is not None:
                # The points of the envelope well below the others (a
                # trough as wide as the interval) left out
                new_use = self.envelope_y > (1.0 - ENVELOPE_LOW) * cont[self.envelope_at]
                same = np.array_equal(new[self.v >= self.envelope_below],
                                      keep[self.v >= self.envelope_below]) \
                    and np.array_equal(new_use, use)
                use = new_use
            if same or new.sum() < self.n + 5:
                break
            keep = new
        if use is not None:
            self.envelope_at, self.envelope_y = self.envelope_at[use], self.envelope_y[use]


# --- The model of a window ------------------------------------------------

class WindowModel:
    """The pixels of a window and the model on them: the free lines, the
    free coefficients of the spline, the fixed part (the other lines, the
    tellurics, the frozen coefficients)."""

    def __init__(self, sp: "_State", rows: np.ndarray, kind: str, core: Tuple[float, float],
                 free_cols: np.ndarray, fixed_lines: np.ndarray,
                 fixed_nuisance: Optional[np.ndarray] = None, skip_damped: Optional[int] = None):
        self.kind = kind
        self.rows = rows
        self.core = core
        self._spline = sp.spline
        self.x = sp.x[rows]
        self.y = sp.y[rows]
        self.dy = sp.dy[rows] * sp.scale
        self.v = sp.v[rows]
        resol = sp.resol[rows]
        self.resol = float(np.median(resol))
        lsf = PixelLSF(sp.xmin[rows] * 10.0, sp.xmax[rows] * 10.0, r_min=float(np.min(resol)),
                       r_max=float(np.max(resol)), b_min=FINE_B_MIN, cache=True)
        self.lmat = lsf.matrix(resol if np.ptp(resol) > 0 else self.resol, key="w")
        self.lam_fine = lsf.x_fine
        self.free_cols = free_cols
        basis = sp.spline.basis[rows]
        self.basis = basis[:, free_cols].toarray()
        fixed_c = sp.spline.c.copy()
        fixed_c[free_cols] = 0.0
        self.s_fixed = np.asarray(basis @ fixed_c).ravel()
        tau = np.zeros(len(self.lam_fine))
        if len(fixed_lines):
            out = _tau(self.lam_fine, fixed_lines)
            if out is not None:
                tau += out[0]
        # The damped components found first (PR 7e.4), fixed, their whole
        # Lyman series; ``skip_damped`` the one being refitted
        damped = [c for k, c in enumerate(sp.damped) if k != skip_damped]
        if damped:
            tau += sa.damped_tau(self.lam_fine, damped)
        self.tau_bg = tau
        #: The telluric transmission of the pixels (the column, already at
        #: the resolution of the spectrum: applied after the LSF)
        self.tell = (np.clip(sp.telluric[rows], 0.0, 1.0) if sp.telluric is not None
                     else np.ones(len(rows)))
        #: The transmission of layers 1-2 alone (the telluric pixels of the
        #: rules); ``tell`` holds also the nuisance components fixed here
        #: (those of the neighbours, PR 7e.3)
        self.tell_base = self.tell.copy()
        if fixed_nuisance is not None and len(fixed_nuisance):
            self.tell = self.tell * np.exp(-tl.nuisance_tau(self.v, fixed_nuisance))
        #: The sigma of the prior on the optical depth of each free nuisance
        #: component (set by the path before each fit)
        self.nu_sigma = np.zeros(0)
        self.n_c = len(free_cols)
        # The prior on the mean transmission of the forest (PR 7e.2-bis): the
        # pixels of the window in it free, the others fixed at the current
        # continuum
        self.prior = None
        pr = sp.prior
        if (pr is not None and kind != "red" and "windows" in pr.prior.where
                and self.n_c and np.any(pr.mask[rows])):
            inw = pr.mask[rows]
            outside = pr.mask & pr.done
            outside[rows] = False
            cont_all = sp.spline() * (np.clip(sp.telluric, 1e-3, 1.0) if sp.telluric is not None
                                      else 1.0)
            other = (float(np.sum(sp.y[outside])), float(np.sum(cont_all[outside])))
            n_tot = int(outside.sum() + inw.sum())
            target = (float(np.sum(pr.f_pix[outside])) + float(np.sum(pr.f_pix[rows][inw]))) / n_tot
            self.prior = (np.flatnonzero(inw), other, target, pr.sigma_of(n_tot))
        # The stiffness of the continuum of the forest (PR 7e.2-ter): the
        # rows of the second differences that touch a free coefficient, the
        # others constant (the frozen coefficients at their value)
        self.stiff = None
        if sp.stiffness is not None and kind != "red" and self.n_c:
            sps = sp.spline
            touched = np.zeros(sps.n, bool)
            for d in (-1, 0, 1):
                touched[np.clip(free_cols + d, 0, sps.n - 1)] = True
            jr = sps.stiff_rows[touched[sps.stiff_rows]]
            if sp.stiffness_fitted_only and len(jr):
                ok = np.zeros(sps.n, bool)
                ok[free_cols] = True
                ok |= sp.coef_done
                jr = jr[ok[jr - 1] & ok[jr] & ok[jr + 1]]
            if len(jr):
                self.stiff = (jr, sps.c.copy(), float(sp.stiffness))
        # The priors on the coefficients of the continuum on a template (PR
        # 7e.4-bis): the rows that touch a free coefficient
        self.cprior = None
        pa = sp.spline.prior_a
        if pa is not None and self.n_c:
            sub = pa[:, free_cols].toarray()
            jr = np.flatnonzero(np.any(sub != 0.0, axis=1))
            if len(jr):
                self.cprior = (sub[jr], np.asarray(pa[jr] @ fixed_c).ravel()
                               - sp.spline.prior_r0[jr])

    def continuum_prior(self, c: np.ndarray) -> np.ndarray:
        """The residuals of the priors on the coefficients of the continuum
        (PR 7e.4-bis)."""
        if self.cprior is None:
            return np.zeros(0)
        sub, const = self.cprior
        return const + sub @ c[:self.n_c]

    def stiff_term(self, c: np.ndarray):
        """The residuals of the stiffness and their derivatives by the free
        coefficients (rows, n_c), or None."""
        if self.stiff is None:
            return None
        jr, c_all, s = self.stiff
        c_all = c_all.copy()
        c_all[self.free_cols] = c[:self.n_c]
        sps_rows = jr
        r, jac = self._spline.stiffness_terms(c_all, s, sps_rows)
        j = jac[:, self.free_cols].toarray()
        return r, np.hstack([j, np.zeros((len(r), len(c) - self.n_c))])

    def prior_term(self, c: np.ndarray):
        """The residual of the prior on the forest and its derivatives by
        the free coefficients, or None."""
        if self.prior is None:
            return None
        idx, (y_other, c_other), target, sigma = self.prior
        c_sum = c_other + float(np.sum(self.continuum(c)[idx]))
        ratio = (y_other + float(np.sum(self.y[idx]))) / c_sum
        r = (ratio - target) / sigma
        d = -(ratio / c_sum) * (self.tell[idx] @ self.basis[idx]) / sigma
        return r, np.concatenate([d, np.zeros(len(c) - self.n_c)])

    @property
    def n(self) -> int:
        return len(self.rows)

    def continuum(self, c: np.ndarray) -> np.ndarray:
        """The continuum times the telluric transmission of the pixels;
        ``c`` the free coefficients, then the parameters of the free
        nuisance components (v0, a, sigma each; PR 7e.3)."""
        out = (self.s_fixed + self.basis @ c[:self.n_c]) * self.tell
        if len(c) > self.n_c:
            out = out * np.exp(-tl.nuisance_tau(self.v, c[self.n_c:]))
        return out

    def split(self, p: np.ndarray, n_lines: int):
        return p[:3 * n_lines].reshape(n_lines, 3), p[3 * n_lines:]

    def evaluate(self, p: np.ndarray, n_lines: int, jac: bool = True):
        lines, c = self.split(p, n_lines)
        n_fine = len(self.lam_fine)
        tau = self.tau_bg.copy()
        out = _tau(self.lam_fine, lines) if n_lines else None
        if out is not None:
            tau += out[0]
        trans = np.exp(-tau)
        flux = self.lmat @ trans
        s = self.continuum(c)
        model = s * flux
        if not jac:
            return model, None
        cols = []
        if n_lines:
            if out is not None:
                _, idx, line, d_z, d_logn, d_b = out
                rr = np.tile(idx, 3)
                cc = np.concatenate([3 * line, 3 * line + 1, 3 * line + 2])
                g = sparse.csr_matrix((-trans[rr] * np.concatenate([d_z, d_logn, d_b]), (rr, cc)),
                                      shape=(n_fine, 3 * n_lines))
                cols.append((self.lmat @ g).toarray() * s[:, None])
            else:
                cols.append(np.zeros((self.n, 3 * n_lines)))
        nu = c[self.n_c:]
        nf = np.exp(-tl.nuisance_tau(self.v, nu)) if len(nu) else 1.0
        if self.n_c:
            cols.append(self.basis * (flux * self.tell * nf)[:, None])
        if len(nu):
            cols.append(-model[:, None] * tl.nuisance_derivatives(self.v, nu))
        return model, (np.hstack(cols) if cols else np.zeros((self.n, 0)))

    def residuals_and_jac(self, p: np.ndarray, n_lines: int):
        model, jm = self.evaluate(p, n_lines)
        assert jm is not None
        res, jac = (self.y - model) / self.dy, -jm / self.dy[:, None]
        term = self.prior_term(p[3 * n_lines:])
        if term is not None:
            row = np.zeros((1, jac.shape[1]))
            row[0, 3 * n_lines:] = term[1]
            res, jac = np.append(res, term[0]), np.vstack([jac, row])
        st = self.stiff_term(p[3 * n_lines:])
        if st is not None:
            block = np.zeros((len(st[0]), jac.shape[1]))
            block[:, 3 * n_lines:] = st[1]
            res, jac = np.append(res, st[0]), np.vstack([jac, block])
        if self.cprior is not None:
            block = np.zeros((len(self.cprior[1]), jac.shape[1]))
            block[:, 3 * n_lines:3 * n_lines + self.n_c] = self.cprior[0]
            res = np.append(res, self.continuum_prior(p[3 * n_lines:]))
            jac = np.vstack([jac, block])
        nu_r = self.nuisance_prior(p[3 * n_lines + self.n_c:])
        if len(nu_r):
            k = len(nu_r)
            block = np.zeros((k, jac.shape[1]))
            block[np.arange(k), 3 * n_lines + self.n_c + 3 * np.arange(k) + 1] = 1.0 / self.nu_sigma
            res, jac = np.append(res, nu_r), np.vstack([jac, block])
        return res, jac

    def nuisance_prior(self, nu: np.ndarray) -> np.ndarray:
        """The residuals of the prior on the optical depth of the free
        nuisance components (a / sigma, PR 7e.3)."""
        a = np.asarray(nu, dtype=float).reshape(-1, 3)[:, 1]
        return a / self.nu_sigma if len(a) else np.zeros(0)

    def nuisance_r(self, c: np.ndarray, k: int) -> float:
        """R of the SpIC of the free nuisance component ``k`` (as
        :meth:`line_r`: the sum over the pixels of its absorption, or
        excess, over the error of the normalised flux)."""
        comp = c[self.n_c + 3 * k:self.n_c + 3 * k + 3]
        g = tl.nuisance_tau(self.v, comp)
        return float(np.sum(np.abs(1.0 - np.exp(-g)) * self.continuum(c[:self.n_c]) / self.dy))

    def line_r(self, p: np.ndarray, n_lines: int) -> np.ndarray:
        """R_a of the SpIC of each line (as 7e.0-bis): sum over the pixels
        of (1 - I_a) / sigma of the normalised flux, the line alone."""
        if not n_lines:
            return np.zeros(0)
        lines, c = self.split(p, n_lines)
        w = self.lmat.T @ (self.continuum(c) / self.dy)
        out = _tau(self.lam_fine, lines)
        if out is None:
            return np.zeros(n_lines)
        _, idx, line, _, d_logn, _ = out
        tau_s = d_logn / np.log(10.0)
        return np.bincount(line, weights=w[idx] * (1.0 - np.exp(-tau_s)), minlength=n_lines)


def _tau(lam_fine_ang: np.ndarray, lines) -> Optional[tuple]:
    arr = np.asarray(lines, dtype=float).reshape(-1, 3)
    n = len(arr)
    if not n:
        return None
    return voigt_optical_depth_derivatives(
        lam_fine_ang, np.full(n, LYA["wave"]), np.full(n, LYA["f"]), np.full(n, LYA["gamma"]),
        arr[:, 0], 10 ** arr[:, 1], arr[:, 2])


def _lam_nm(z) -> np.ndarray:
    return LYA["wave"] / 10.0 * (1.0 + np.asarray(z, dtype=float))


def _line_bounds(z: float) -> Tuple[List[float], List[float]]:
    dz = Z_HALF_KMS / C_KMS * (1.0 + z)
    return [z - dz, LOGN_BOUNDS[0], B_MIN], [z + dz, LOGN_BOUNDS[1], B_MAX]


def _fit(model: WindowModel, p: np.ndarray, lb: Sequence, n_lines: int,
         c_lo: np.ndarray, c_hi: np.ndarray):
    lo = np.concatenate([np.ravel([b[0] for b in lb]) if lb else np.zeros(0), c_lo])
    hi = np.concatenate([np.ravel([b[1] for b in lb]) if lb else np.zeros(0), c_hi])
    p = np.clip(p, lo, hi)
    cache: Dict[bytes, tuple] = {}

    def both(q):
        key = q.tobytes()
        if key not in cache:
            cache.clear()
            cache[key] = model.residuals_and_jac(q, n_lines)
        return cache[key]
    if not len(p):
        r, j = both(p)
        return p, j
    res = least_squares(lambda q: both(q)[0], p, jac=lambda q: both(q)[1], bounds=(lo, hi),
                        x_scale="jac", max_nfev=MAX_NFEV, method="trf", ftol=FTOL)
    return res.x, res.jac


def _peaks(model: WindowModel, flux_norm: np.ndarray, err_norm: np.ndarray, sigma: float):
    """The peaks of the matched filters (no multiplet) above ``sigma`` in
    the window, the strongest first (as 7e.0). In the whole window, not only
    in its core: an absorption of the overlap left without a line would be
    taken by the continuum and by broad lines (it was, in the first runs of
    this prototype); the lines of the overlap are tested for their removal
    in the window whose core holds them."""
    det = matched_filter_detection(model.x, flux_norm, err_norm, model.resol, multiplets=(),
                                   line_sigma=sigma)
    best = det.max_significance
    best = np.where(np.isfinite(best), best, -np.inf)
    sig = np.where(np.isfinite(det.significance), det.significance, -np.inf)
    which = np.argmax(sig, axis=0)
    dvpix = float(np.median(np.abs(np.diff(model.v)))) if model.n > 1 else 1.0
    fwhm_pix = max(1, int(round(C_KMS / model.resol / dvpix)))
    is_peak = (best == maximum_filter1d(best, 2 * fwhm_pix + 1)) & (best > sigma)
    idx = np.flatnonzero(is_peak)
    idx = idx[np.argsort(-best[idx])]
    return [dict(i=int(i), lam=float(model.x[i]), sig=float(best[i]),
                 b=float(det.b_kms[which[i]]),
                 depth=float(np.clip(np.nan_to_num(1 - flux_norm[i], nan=0.95), 0.02, 0.95)))
            for i in idx]


def _seed(pk: dict, resol: float) -> List[float]:
    """z, log N, b of a Ly-a seeded at a peak (as 7e.0): the central optical
    depth from the depth, the instrumental dilution undone."""
    b = min(pk["b"], B_MAX)
    sig_inst = C_KMS / resol / 2.3548
    sig_tot = math.sqrt(b ** 2 / 2 + sig_inst ** 2)
    tau0 = -math.log(1 - pk["depth"]) * math.sqrt(2) * sig_tot / b
    n_col = tau0 * b / (1.4974e-15 * LYA["f"] * LYA["wave"])
    z = pk["lam"] * 10.0 / LYA["wave"] - 1
    return [z, float(np.clip(np.log10(n_col), 11.0, 18.0)), float(np.clip(b, 2.0, B_MAX))]


def _split(line: Sequence[float], resol: float) -> List[List[float]]:
    """A line split in two at -+ 0.8 b, half its column each and 0.6 its
    b, not narrower than the instrumental profile and not saturated at the
    start (as 7e.0)."""
    z, logn, b = line
    dz = 0.8 * b / C_KMS * (1 + z)
    b_new = max(0.6 * b, C_KMS / resol / 1.665, B_MIN + 1.0)
    n_max = SPLIT_TAU0 * b_new / (1.4974e-15 * LYA["f"] * LYA["wave"])
    logn_new = min(logn - 0.3, math.log10(n_max))
    return [[z - dz, logn_new, b_new], [z + dz, logn_new, b_new]]


def _strongest(lines: Sequence, lam_nm: float) -> Optional[int]:
    if not len(lines):
        return None
    out = _tau(np.array([lam_nm * 10.0]), lines)
    if out is None:
        return None
    _, _, line, _, d_logn, _ = out
    return int(line[np.argmax(d_logn)])


# --- The state of the whole spectrum -------------------------------------

@dataclasses.dataclass
class _State:
    x: np.ndarray
    xmin: np.ndarray
    xmax: np.ndarray
    y: np.ndarray
    dy: np.ndarray
    resol: np.ndarray
    telluric: Optional[np.ndarray]
    v: np.ndarray
    spline: GlobalSpline
    z_em: float
    scale: float = 1.0
    prior: Optional[_PriorState] = None
    stiffness: Optional[float] = None
    #: Only the rows whose coefficients are all free or already fitted (the
    #: diagnostic of section 11.2); the coefficients already fitted
    stiffness_fitted_only: bool = False
    coef_done: np.ndarray = dataclasses.field(default_factory=lambda: np.zeros(0, bool))
    lines: List[List[float]] = dataclasses.field(default_factory=list)
    origin: List[int] = dataclasses.field(default_factory=list)
    errors: List[List[float]] = dataclasses.field(default_factory=list)
    #: Layer 3 (PR 7e.3): the places of the nuisance components (None:
    #: off), the components (v0 km/s, a, sigma km/s) and the place of each
    places: Optional["_Places"] = None
    nuis: List[List[float]] = dataclasses.field(default_factory=list)
    nuis_where: List[int] = dataclasses.field(default_factory=list)
    #: The damped components found first (PR 7e.4: z, log N, b each, their
    #: whole Lyman series in the model of every window), and their errors
    damped: List[List[float]] = dataclasses.field(default_factory=list)
    damped_errors: List[List[float]] = dataclasses.field(default_factory=list)
    #: The continuum on a template (PR 7e.4-bis; None: the plain spline)
    template: Optional["TemplateOptions"] = None
    #: The forest started on the envelope of the flux (PR 7e.4-bis)
    envelope: bool = False
    #: The intervals without knots, and those of them without data (km/s
    #: from the first pixel): for a second spline (PR 7e.4-quater)
    exclude: List[Tuple[float, float]] = dataclasses.field(default_factory=list)
    masked: List[Tuple[float, float]] = dataclasses.field(default_factory=list)


def _make_spline(x: np.ndarray, z_em: float, template: Optional["TemplateOptions"],
                 exclude: Optional[Sequence[Tuple[float, float]]] = None,
                 masked: Optional[Sequence[Tuple[float, float]]] = None,
                 envelope: bool = False) -> GlobalSpline:
    """The spline of the continuum: the plain one, or on the template.
    ``exclude`` the intervals without knots (km/s from the first pixel),
    ``masked`` those of them without data (the BAL regions)."""
    spline: GlobalSpline
    if template is None:
        spline = GlobalSpline(x, z_em, exclude=exclude)
    else:
        from astrocook.fitting.continuum_template import TemplateSpline
        spline = TemplateSpline(x, z_em, template, exclude=exclude, masked=masked)
    if envelope:
        spline.use_envelope(float(_dv(LYA_NM * (1 + z_em), x[0])))
    return spline


@dataclasses.dataclass
class FirstPassResult:
    """The result of the first pass: the continuum and the model on the
    pixels, the free
    lines (as Ly-a: z, log N, b and their errors, the window and where each
    came from: 0 a seed, s the step that added it), the scale of the errors
    and the record of each window."""
    rule: str
    cont: np.ndarray
    model: np.ndarray
    lines: np.ndarray
    errors: np.ndarray
    origin: np.ndarray
    error_scale: dict
    windows: List[dict]
    seconds: float
    #: The prior on the forest when on: its target (the mean of F(z)), sigma,
    #: the pixels, the ratio sum y / sum C T at the end and the residual
    forest_prior: Optional[dict] = None
    #: The stiffness s of the continuum of the forest when on (None: off)
    forest_stiffness: Optional[float] = None
    #: The tellurics (PR 7e.3) when ``tellurics`` is on: the layer of T (1
    #: the column, 2 the template model), the record of the fit of the
    #: template, the places and the nuisance components (wavelength nm, a,
    #: sigma km/s); None: off
    tellurics: Optional[dict] = None
    #: The telluric transmission of the model on the pixels (layers 1-2 and
    #: the nuisance components; None without tellurics)
    telluric: Optional[np.ndarray] = None
    #: Each line on a telluric absorption, by the criterion of the flag
    #: ``telluric_overlap`` (1 - T above 0.05 within +-2 max(b, b_inst))
    on_telluric: Optional[np.ndarray] = None
    #: The strong absorbers found first (PR 7e.4) when ``damped`` or ``bal``
    #: is on: the record of the search of each (the seeds of the damped
    #: components, the troughs of the BALs), the refit; None: off
    strong: Optional[dict] = None
    #: The damped components at the end (z, log N, b; errors in
    #: ``damped_errors``), empty without them
    damped: np.ndarray = dataclasses.field(default_factory=lambda: np.zeros((0, 3)))
    damped_errors: np.ndarray = dataclasses.field(default_factory=lambda: np.zeros((0, 3)))
    #: The regions of the model (``kind`` ``"dla"`` or ``"bal"``, ``lam_lo``,
    #: ``lam_hi`` in nm): the spans of the damped components and the BAL
    #: regions (masked)
    regions: List[dict] = dataclasses.field(default_factory=list)
    #: The continuum on a template (PR 7e.4-bis) when ``template`` is on: its
    #: options, the knots, the amplitude (over that of the composite) and the
    #: shift (km/s) of each emission line of the hybrid; None: off
    template: Optional[dict] = None
    #: The choice of the continuum (PR 7e.4-quater) when ``choice`` is on: the
    #: continuum taken, the BIC of each and its terms, the results of the
    #: two (``candidates``); None: off
    choice: Optional[dict] = None

    @property
    def n_at_cap(self) -> int:
        """The free lines at the cap of their column (log N within 0.05 of
        ``LOGN_BOUNDS[1]``): a damped component not found first (4.5)."""
        return int(np.sum(self.lines[:, 1] >= LOGN_BOUNDS[1] - 0.05)) if len(self.lines) else 0

    @property
    def lam_nm(self) -> np.ndarray:
        """The observed wavelength (nm) of each line."""
        return _lam_nm(self.lines[:, 0]) if len(self.lines) else np.zeros(0)

    @property
    def cap_reached(self) -> int:
        return sum(1 for w in self.windows if w["cap_reached"])


# --- Layer 3: the nuisance components (PR 7e.3) ----------------------------

#: The largest optical depth of a nuisance component (an absorption the
#: template does not have at all is a free line)
NUISANCE_A_MAX = 5.0


@dataclasses.dataclass
class _Places:
    """The lines of the template that can hold a nuisance component, in
    km/s from the first pixel: the range of the centre, the optical depth at
    the resolution (the scale of the prior), the width bounds."""
    v_lo: np.ndarray
    v_hi: np.ndarray
    v_mid: np.ndarray
    tau: np.ndarray
    sigma_min: np.ndarray
    sigma_max: np.ndarray
    frac: float

    @classmethod
    def build(cls, lines: tl.TemplateLines, x0: float, frac: float) -> "_Places":
        return cls(v_lo=_dv(lines.lo_nm, x0), v_hi=_dv(lines.hi_nm, x0),
                   v_mid=0.5 * (_dv(lines.lo_nm, x0) + _dv(lines.hi_nm, x0)), tau=lines.tau,
                   sigma_min=lines.sigma_min, sigma_max=lines.sigma_max, frac=float(frac))

    def __len__(self) -> int:
        return len(self.v_lo)


class _NuisanceSet:
    """The free nuisance components of a window: their parameters (v0 km/s
    from the first pixel, a, sigma km/s) and the place (the template line)
    of each; the places taken by the components of the other windows."""

    def __init__(self, places: _Places, comps, where, taken):
        self.places = places
        self.comps = [list(map(float, c)) for c in comps]
        self.where = [int(w) for w in where]
        self.taken = set(taken)

    def __len__(self) -> int:
        return len(self.comps)

    def copy(self) -> "_NuisanceSet":
        return _NuisanceSet(self.places, self.comps, self.where, self.taken)

    def flat(self) -> np.ndarray:
        return np.ravel(self.comps) if self.comps else np.zeros(0)

    def set_flat(self, q: np.ndarray) -> None:
        self.comps = [list(map(float, c)) for c in np.asarray(q, dtype=float).reshape(-1, 3)]

    def bounds(self):
        pl = self.places
        lo, hi = [], []
        for w in self.where:
            lo += [pl.v_lo[w], -min(float(pl.tau[w]), NUISANCE_A_MAX), pl.sigma_min[w]]
            hi += [pl.v_hi[w], NUISANCE_A_MAX, pl.sigma_max[w]]
        return np.array(lo, dtype=float), np.array(hi, dtype=float)

    def sigma(self) -> np.ndarray:
        return np.array([tl.depth_prior_sigma(self.places.tau[w], self.places.frac)
                         for w in self.where], dtype=float)

    def remove(self, k: int) -> None:
        del self.comps[k]
        del self.where[k]

    def add_at(self, pk: dict, what: str, m: "WindowModel", step: int) -> bool:
        """A nuisance component at the peak ``pk`` (an absorption, ``add``,
        or an excess, ``split``) when it is on a telluric pixel and a place
        of the template within reach is free; False otherwise."""
        t = float(np.interp(pk["lam"], m.x, m.tell_base))
        if 1.0 - t <= TELLURIC_DEPTH:
            return False
        v = float(_dv(pk["lam"], m.x[0])) + float(m.v[0])
        pl = self.places
        cand = [int(w) for w in np.flatnonzero((pl.v_lo <= v) & (pl.v_hi >= v))
                if int(w) not in self.taken and int(w) not in self.where]
        if not cand:
            return False
        w = min(cand, key=lambda k: abs(pl.v_mid[k] - v))
        depth = float(pk["depth"])
        a0 = -math.log(1.0 - depth) if what == "add" else -math.log1p(depth)
        a0 = float(np.clip(a0, -min(float(pl.tau[w]), NUISANCE_A_MAX) * 0.9, NUISANCE_A_MAX))
        s0 = float(np.clip(1.2 * pl.sigma_min[w], pl.sigma_min[w], pl.sigma_max[w]))
        self.comps.append([float(np.clip(v, pl.v_lo[w], pl.v_hi[w])), a0, s0])
        self.where.append(w)
        return True


class _Path:
    """The path of one window under one rule."""

    def __init__(self, model: WindowModel, rule: str, density: Optional[LineDensity],
                 lines: List[List[float]], origin: List[int], c0: np.ndarray,
                 nuisance: Optional["_NuisanceSet"] = None):
        self.m = model
        #: The nuisance components free in this window (PR 7e.3): their
        #: parameters (v0 km/s from the first pixel, a, sigma km/s), the
        #: template line of each, and the places (None: layer 3 off)
        self.nus = nuisance
        self.rule = rule
        self.density = density
        self.lines = [list(map(float, ln)) for ln in lines]
        self.origin = list(origin)
        #: The lines born on this path (seeds, added, split): tested for
        #: their removal wherever they are, also in the overlap with a
        #: window already done, whose own path cannot test them any more
        self.new = [False] * len(self.lines)
        self.lb = [_line_bounds(ln[0]) for ln in self.lines]
        self.c = c0.copy()
        self.c_lo = np.full(model.n_c, -np.inf)
        self.c_hi = np.full(model.n_c, np.inf)
        self.fwhm = C_KMS / model.resol

    def _in_core(self, z: float) -> bool:
        v = float(_dv(_lam_nm(z), self.m.x[0])) + float(self.m.v[0])
        return self.m.core[0] <= v < self.m.core[1]

    @property
    def cq(self) -> np.ndarray:
        """The free coefficients and the parameters of the free nuisance
        components, the second part of the parameters of the model."""
        return self.c if self.nus is None else np.concatenate([self.c, self.nus.flat()])

    def _bounds_c(self):
        if self.nus is None:
            return self.c_lo, self.c_hi
        lo, hi = self.nus.bounds()
        return np.concatenate([self.c_lo, lo]), np.concatenate([self.c_hi, hi])

    def _take_cq(self, cq: np.ndarray) -> np.ndarray:
        """The free coefficients of ``cq``; the nuisance components
        updated from the rest."""
        if self.nus is not None:
            self.nus.set_flat(cq[self.m.n_c:])
        return cq[:self.m.n_c]

    def fit(self):
        n = len(self.lines)
        if self.nus is not None:
            self.m.nu_sigma = self.nus.sigma()
        p = np.concatenate([np.ravel(self.lines) if n else np.zeros(0), self.cq])
        c_lo, c_hi = self._bounds_c()
        p, jac = _fit(self.m, p, self.lb, n, c_lo, c_hi)
        lines, c = self.m.split(p, n)
        drop = lines[:, 1] <= LOGN_DROP if n else np.zeros(0, bool)
        if np.any(drop):
            keep = ~drop
            self.lines = [list(v) for v in lines[keep]]
            self.lb = [b for b, k in zip(self.lb, keep, strict=True) if k]
            self.origin = [o for o, k in zip(self.origin, keep, strict=True) if k]
            self.new = [o for o, k in zip(self.new, keep, strict=True) if k]
            n = len(self.lines)
            p = np.concatenate([np.ravel(self.lines) if n else np.zeros(0), c])
            p, jac = _fit(self.m, p, self.lb, n, c_lo, c_hi)
            lines, c = self.m.split(p, n)
        self.lines = [list(v) for v in lines]
        self.c = self._take_cq(c)
        self.p = p
        self.jac = jac
        model_flux, _ = self.m.evaluate(p, n, jac=False)
        self.model_flux = model_flux
        self.chi2 = float(np.sum(((self.m.y - model_flux) / self.m.dy) ** 2))
        self.costs, self.errors = self._costs()
        core = np.array([self._in_core(ln[0]) for ln in self.lines], dtype=bool)
        self.core = core
        term = self.m.prior_term(self.cq)
        #: The square of the residual of the prior on the forest, in the
        #: criterion of the path (0 without it)
        self.prior2 = 0.0 if term is None else term[0] ** 2
        # The stiffness enters the criterion of the path the same way
        stiff = self.m.stiff_term(self.cq)
        if stiff is not None:
            self.prior2 += float(np.sum(stiff[0] ** 2))
        self.prior2 += float(np.sum(self.m.continuum_prior(self.cq) ** 2))
        # The nuisance components (PR 7e.3): the prior on their optical
        # depth, and the cost of each as that of a free line in the window
        # (BIC on the red side, SpIC_H in the forest), without the
        # surcharge of a free line on a telluric pixel
        self.nu_costs = self._nuisance_costs()
        if self.nus is not None and len(self.nus):
            self.prior2 += float(np.sum(self.m.nuisance_prior(self.nus.flat()) ** 2))
        self.value = (self.chi2 + float(np.sum(self.costs)) + float(np.sum(self.nu_costs))
                      + self.prior2)

    def _nuisance_costs(self) -> np.ndarray:
        if self.nus is None or not len(self.nus):
            return np.zeros(0)
        k = len(self.nus)
        if self.m.kind == "red":
            return np.full(k, 3.0 * math.log(self.m.n))
        r = np.maximum([self.m.nuisance_r(self.cq, i) for i in range(k)], 5.0)
        return 2 * SPIC_F * 3 * r / (r - 4) + (1 - SPIC_F) * 3 * np.log(r)

    def _covariance(self) -> np.ndarray:
        """The posterior covariance of the free parameters, the positions
        of the lines in km/s, with the weak curvature of
        :data:`evidence.WEAK_WIDTHS` on the lines (a degenerate blend has a
        finite volume)."""
        n = len(self.lines)
        j = np.array(self.jac, dtype=float, copy=True)
        for i, ln in enumerate(self.lines):
            j[:, 3 * i] *= (1.0 + ln[0]) / C_KMS
        h = j.T @ j
        weak = np.zeros(h.shape[0])
        for i in range(n):
            weak[3 * i:3 * i + 3] = 1.0 / np.asarray(ev.WEAK_WIDTHS) ** 2
        h[np.diag_indices_from(h)] += weak + 1e-12
        try:
            return np.linalg.inv(h)
        except np.linalg.LinAlgError:
            return np.linalg.pinv(h)

    def _costs(self):
        """The cost of each line in the criterion of the path, and the
        errors of its z, log N, b."""
        n = len(self.lines)
        if not n:
            return np.zeros(0), []
        cov = self._covariance()
        errs = []
        for i, ln in enumerate(self.lines):
            d = np.sqrt(np.clip(np.diag(cov)[3 * i:3 * i + 3], 0.0, None))
            errs.append([float(d[0] * (1.0 + ln[0]) / C_KMS), float(d[1]), float(d[2])])
        if self.rule == "fallback":
            if self.m.kind == "red":
                costs = np.full(n, 3.0 * math.log(self.m.n))
            else:
                r = np.maximum(self.m.line_r(self.p, n), 5.0)
                costs = 2 * SPIC_F * 3 * r / (r - 4) + (1 - SPIC_F) * 3 * np.log(r)
        else:
            assert self.density is not None
            costs = np.empty(n)
            for i, ln in enumerate(self.lines):
                block = cov[3 * i:3 * i + 3, 3 * i:3 * i + 3]
                sign, logdet = np.linalg.slogdet(2 * math.pi * block)
                lam = self.density(float(_lam_nm(ln[0])), ln[1], ln[2])
                # mu: the expected number of lines within the posterior volume;
                # the cost -2 ln(1 - exp(-mu)), -2 ln mu for a small mu (the
                # form of 5.3), 0 when a line there is certain
                ln_mu = math.log(max(lam, 1e-300)) + (0.5 * logdet if sign > 0 else -50.0)
                mu = math.exp(min(ln_mu, 50.0))
                costs[i] = (-2.0 * ln_mu if mu < 1e-6 else -2.0 * math.log(-math.expm1(-mu)))
        tell = np.interp(_lam_nm([ln[0] for ln in self.lines]), self.m.x, self.m.tell_base)
        costs = costs + TIE * ((1.0 - tell) > TELLURIC_DEPTH)
        return costs, errs

    def removal(self) -> List[float]:
        """The removal move (as 7e.0-bis): each line of the core, and each
        line born on this path, taken out,
        its neighbours refitted on the pixels they reach, the rest fixed;
        the removals that improve the criterion kept, the most favourable
        first, none whose neighbours a kept removal moved. Returns the
        wavelengths (nm) of the lines removed (the neighbours updated in
        place)."""
        m = self.m
        n = len(self.lines)
        if not n:
            return []
        lines = np.asarray(self.lines)
        s = m.continuum(self.cq)
        out = _tau(m.lam_fine, lines)
        if out is None:
            return []
        tau_lines, idx, line, _, d_logn, _ = out
        tau_each = d_logn / np.log(10.0)
        tau_all = m.tau_bg + tau_lines
        chi2_pix = ((m.y - self.model_flux) / m.dy) ** 2
        v_line = _dv(_lam_nm(lines[:, 0]), m.x[0]) + m.v[0]
        reach = 3 * lines[:, 2] + self.fwhm
        n_fine = len(m.lam_fine)
        tests: List[tuple] = []
        for j in range(n):
            if not (self.core[j] or self.new[j]):
                continue
            free = [i for i in range(n) if i != j
                    and abs(v_line[i] - v_line[j]) <= reach[i] + reach[j]]
            group = [*free, j]
            lo_v = min(v_line[i] - reach[i] for i in group)
            hi_v = max(v_line[i] + reach[i] for i in group)
            rows = np.flatnonzero((m.v >= lo_v) & (m.v <= hi_v))
            if not rows.size:
                tests.append((-self.costs[j], j, [], np.zeros((0, 3))))
                continue
            lmat = m.lmat[rows]
            cols = np.unique(lmat.indices)
            lmat = lmat[:, cols]
            lam_loc = m.lam_fine[cols]
            mask = np.isin(line, group)
            tau_g = np.bincount(idx[mask], weights=tau_each[mask], minlength=n_fine)
            bg = (tau_all - tau_g)[cols]
            y, dy, s_loc = m.y[rows], m.dy[rows], s[rows]
            chi2_cur = float(np.sum(chi2_pix[rows]))
            if not free:
                mm = s_loc * (lmat @ np.exp(-bg))
                tests.append((float(np.sum(((y - mm) / dy) ** 2)) - chi2_cur - self.costs[j],
                              j, [], np.zeros((0, 3))))
                continue
            nf = len(free)

            def resid(q, nf=nf, lam_loc=lam_loc, bg=bg, lmat=lmat, y=y, dy=dy, s_loc=s_loc):
                o = _tau(lam_loc, q.reshape(nf, 3))
                tau = bg + (o[0] if o is not None else 0.0)
                trans = np.exp(-tau)
                r = (y - s_loc * (lmat @ trans)) / dy
                if o is None:
                    return r, np.zeros((len(y), 3 * nf))
                _, ii, ll, dz_, dn_, db_ = o
                rr = np.tile(ii, 3)
                cc = np.concatenate([3 * ll, 3 * ll + 1, 3 * ll + 2])
                g = sparse.csr_matrix((-trans[rr] * np.concatenate([dz_, dn_, db_]), (rr, cc)),
                                      shape=(len(lam_loc), 3 * nf))
                return r, -((lmat @ g).toarray() * s_loc[:, None]) / dy[:, None]

            lo = np.ravel([self.lb[i][0] for i in free])
            hi = np.ravel([self.lb[i][1] for i in free])
            q0 = np.clip(lines[free].ravel(), lo, hi)
            cache: Dict[bytes, tuple] = {}

            def both(q, cache=cache, resid=resid):
                key = q.tobytes()
                if key not in cache:
                    cache.clear()
                    cache[key] = resid(q)
                return cache[key]
            res = least_squares(lambda q, both=both: both(q)[0], q0,
                                jac=lambda q, both=both: both(q)[1], bounds=(lo, hi),
                                x_scale="jac", max_nfev=LOCAL_NFEV, method="trf", ftol=FTOL)
            tests.append((float(np.sum(res.fun ** 2)) - chi2_cur - self.costs[j], j, free,
                          res.x.reshape(nf, 3)))
        tests.sort(key=lambda t: t[0])
        touched: set = set()
        gone: List[int] = []
        new_par: Dict[int, List[float]] = {}
        for d, j, free, q in tests:
            if d >= 0:
                break
            if j in touched or any(i in touched for i in free):
                continue
            gone.append(j)
            touched.update([j, *free])
            for i, qi in zip(free, q, strict=True):
                new_par[i] = list(qi)
        if gone:
            keep = [i for i in range(n) if i not in set(gone)]
            self.lines = [new_par.get(i, self.lines[i]) for i in keep]
            self.lb = [self.lb[i] for i in keep]
            self.origin = [self.origin[i] for i in keep]
            self.new = [self.new[i] for i in keep]
        return [float(_lam_nm(lines[j, 0])) for j in gone]

    def additions(self, step: int, tabu_nm: List[float]) -> int:
        """Lines added at the peaks of absorption, lines split at the peaks
        of excess (as 7e.0), not where a line was removed."""
        m = self.m
        s_c = m.continuum(self.cq)
        res_c = (m.y - self.model_flux) / s_c
        err_c = m.dy / s_c
        lit = self.model_flux > BLACK * s_c
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            depth = np.where(lit, 1 - m.y / self.model_flux, 0.95)
        min_sep = 2 * self.fwhm

        def open_(pk):
            return all(abs(float(_dv(pk["lam"], t))) > min_sep for t in tabu_nm)
        moves = [("add", dict(pk, depth=float(np.clip(depth[pk["i"]], 0.02, 0.95))))
                 for pk in _peaks(m, np.where(lit, 1.0 + res_c, np.nan), err_c, ADD_SIGMA)
                 if open_(pk)]
        moves += [("split", pk) for pk in _peaks(m, 1.0 - res_c, err_c, SPLIT_SIGMA)]
        moves.sort(key=lambda mv: -mv[1]["sig"])
        added: List[float] = []
        split: set = set()
        for what, pk in moves:
            if len(added) >= ADD_PER_STEP["red" if m.kind == "red" else "forest"]:
                break
            if not all(abs(float(_dv(pk["lam"], a))) > min_sep for a in added):
                continue
            # Layer 3 (the cycle rule, part 1): on a telluric pixel, a
            # nuisance component at a free line of the template first
            if self.nus is not None and self.nus.add_at(pk, what, m, step):
                added.append(pk["lam"])
                continue
            if what == "add":
                new = [_seed(pk, m.resol)]
            else:
                j = _strongest(self.lines, pk["lam"])
                if j is None or j in split:
                    continue
                split.add(j)
                new = _split(self.lines[j], m.resol)
                self.lines[j] = new.pop(0)
                self.lb[j] = _line_bounds(self.lines[j][0])
                self.origin[j] = step + 1
                self.new[j] = True
            added.append(pk["lam"])
            for ln in new:
                self.lines.append(ln)
                self.lb.append(_line_bounds(ln[0]))
                self.origin.append(step + 1)
                self.new.append(True)
        return len(added)

    def removal_nuisance(self) -> int:
        """Each free nuisance component taken out, the rest fixed; those
        whose removal improves the criterion removed, the most favourable
        first (one per step: they are few). Returns the number removed."""
        if self.nus is None or not len(self.nus):
            return 0
        m = self.m
        best = (0.0, -1)
        prior = m.nuisance_prior(self.nus.flat())
        for k in range(len(self.nus)):
            g = tl.nuisance_tau(m.v, self.nus.comps[k])
            mm = self.model_flux * np.exp(g)
            d = (float(np.sum(((m.y - mm) / m.dy) ** 2)) - self.chi2 - float(self.nu_costs[k])
                 - float(prior[k] ** 2))
            if d < best[0]:
                best = (d, k)
        if best[1] < 0:
            return 0
        self.nus.remove(best[1])
        return 1

    def swap_nuisance(self, step: int) -> int:
        """The evidence between the two explanations of a telluric pixel
        (4.7): each nuisance component that absorbs (a > 0) replaced by a
        free line at its place (seeded from it, fitted on the pixels it
        reaches, the rest fixed); the swap kept when the line beats the
        component by more than T (the line pays the surcharge of a telluric
        pixel, the component its prior; their costs are the same), the most
        favourable first, one per step. Without it the components, tried
        first, took the true metal lines on the telluric pixels (section
        12). Returns 1 if a component was swapped."""
        if self.nus is None or not len(self.nus):
            return 0
        m = self.m
        lines = np.asarray(self.lines, dtype=float).reshape(-1, 3)
        tau_all = m.tau_bg.copy()
        out = _tau(m.lam_fine, lines)
        if out is not None:
            tau_all = tau_all + out[0]
        chi2_pix = ((m.y - self.model_flux) / m.dy) ** 2
        prior = m.nuisance_prior(self.nus.flat())
        best: Tuple[float, int, Optional[np.ndarray]] = (0.0, -1, None)
        for k, (v0, a, sg) in enumerate(self.nus.comps):
            if a <= 0:
                continue
            others = [c for i, c in enumerate(self.nus.comps) if i != k]
            s_loc_all = (m.s_fixed + m.basis @ self.c) * m.tell
            if others:
                s_loc_all = s_loc_all * np.exp(-tl.nuisance_tau(m.v, np.ravel(others)))
            rows = np.flatnonzero(np.abs(m.v - v0) <= 4.0 * sg + 2.0 * self.fwhm)
            if rows.size < 5:
                continue
            lmat = m.lmat[rows]
            cols = np.unique(lmat.indices)
            lmat = lmat[:, cols]
            lam_loc = m.lam_fine[cols]
            bg = tau_all[cols]
            y, dy, s_loc = m.y[rows], m.dy[rows], s_loc_all[rows]
            lam0 = float(m.x[0] * math.exp((v0 - float(m.v[0])) / C_KMS))
            pk = dict(lam=lam0, b=float(min(max(sg * math.sqrt(2.0), 2.0), B_MAX)),
                      depth=float(np.clip(1.0 - math.exp(-a), 0.02, 0.95)))
            q0 = np.array(_seed(pk, m.resol))
            lo, hi = _line_bounds(q0[0])
            q0 = np.clip(q0, lo, hi)

            def resid(q, lam_loc=lam_loc, bg=bg, lmat=lmat, y=y, dy=dy, s_loc=s_loc):
                o = _tau(lam_loc, q.reshape(1, 3))
                tau = bg + (o[0] if o is not None else 0.0)
                return (y - s_loc * (lmat @ np.exp(-tau))) / dy
            res = least_squares(resid, q0, bounds=(lo, hi), x_scale="jac", max_nfev=LOCAL_NFEV,
                                method="trf", ftol=FTOL)
            d = (float(np.sum(res.fun ** 2)) - float(np.sum(chi2_pix[rows])) + TIE
                 - float(prior[k] ** 2))
            if d < best[0]:
                best = (d, k, res.x)
        if best[1] < 0 or best[2] is None:
            return 0
        self.nus.remove(best[1])
        line = [float(v) for v in best[2]]
        self.lines.append(line)
        self.lb.append(_line_bounds(line[0]))
        self.origin.append(step + 1)
        self.new.append(True)
        return 1

    def snapshot(self) -> dict:
        return dict(lines=[list(v) for v in self.lines], origin=list(self.origin),
                    errors=[list(e) for e in self.errors], c=self.c.copy(), chi2=self.chi2,
                    value=self.value, n_lines=len(self.lines),
                    n_core=int(np.sum(self.core)), costs=[float(c) for c in self.costs],
                    nuisance=None if self.nus is None else self.nus.copy())


#: A coefficient of the spline is fitted only where the transmission of the
#: damped components over its basis function, weighted by it, is above this
#: (PR 7e.4): one under a black core is not constrained by the data (at the
#: blue edge of the mock ``base_z4.5``, the first coefficient under the core
#: of a DLA went to 13 times the true continuum, section 13)
DAMPED_MIN_WEIGHT = 0.2


def _has_data(st: _State, rows: np.ndarray) -> np.ndarray:
    """The coefficients of the spline with data on the pixels ``rows``:
    those whose basis function reaches them and, with damped components,
    whose basis function is not mostly under their black cores."""
    b = abs(st.spline.basis[rows])
    w = np.asarray(b.sum(axis=0)).ravel()
    if not st.damped:
        return w > 0
    t = np.exp(-sa.damped_tau(st.x[rows] * 10.0, st.damped))
    wt = np.asarray(b.multiply(t[:, None]).sum(axis=0)).ravel()
    return (w > 0) & (wt > DAMPED_MIN_WEIGHT * w)


def _run_window(st: _State, kind: str, v_lo: float, v_hi: float, core: Tuple[float, float],
                rule: str, density: Optional[LineDensity], settle: bool = False
                ) -> Optional[dict]:
    """The path of one window; the global state updated with its best
    model (the minimum of its criterion along the path)."""
    t0 = time.process_time()
    rows = np.flatnonzero((st.v >= v_lo) & (st.v < v_hi) & np.isfinite(st.y)
                          & np.isfinite(st.dy) & (st.dy > 0))
    if rows.size < MIN_PIXELS:
        return None
    sp = st.spline
    has_data = _has_data(st, rows)
    free_cols = np.flatnonzero((sp.peak >= v_lo) & (sp.peak < v_hi) & has_data
                               & sp.freed_by(kind))
    # The lines of the window: free those with the centre inside it, fixed
    # the others within reach of its pixels
    all_lines = np.asarray(st.lines, dtype=float).reshape(-1, 3)
    v_all = (_dv(_lam_nm(all_lines[:, 0]), st.x[0]) if len(all_lines) else np.zeros(0))
    inside = (v_all >= v_lo) & (v_all < v_hi)
    reach = 3 * all_lines[:, 2] + 5 * C_KMS / float(np.median(st.resol[rows])) + 200.0
    near = (~inside) & (v_all + reach >= v_lo) & (v_all - reach < v_hi)
    # The nuisance components (PR 7e.3): free those with the centre inside
    # the window, fixed those of the neighbours within reach
    nus = None
    fixed_nu = None
    nu_in = np.zeros(0, bool)
    if st.places is not None:
        comps = np.asarray(st.nuis, dtype=float).reshape(-1, 3)
        nu_in = (comps[:, 0] >= v_lo) & (comps[:, 0] < v_hi)
        nu_near = (~nu_in) & (comps[:, 0] + 5 * comps[:, 2] >= v_lo) & \
            (comps[:, 0] - 5 * comps[:, 2] < v_hi)
        fixed_nu = comps[nu_near]
        nus = _NuisanceSet(st.places, comps[nu_in], [st.nuis_where[i] for i in np.flatnonzero(nu_in)],
                           [st.nuis_where[i] for i in np.flatnonzero(~nu_in)])
    model = WindowModel(st, rows, kind, core, free_cols, all_lines[near], fixed_nu)
    idx_in = np.flatnonzero(inside)
    path = _Path(model, rule, density, [st.lines[i] for i in idx_in],
                 [st.origin[i] for i in idx_in], sp.c[free_cols], nus)
    path.fit()

    def write_nuisance(ns):
        if st.places is None or ns is None:
            return
        out = [i for i in range(len(st.nuis)) if not nu_in[i]]
        st.nuis = [st.nuis[i] for i in out] + [list(c) for c in ns.comps]
        st.nuis_where = [st.nuis_where[i] for i in out] + list(ns.where)
    if settle:
        # The settling sweep: one fit of the window with its neighbours in
        # place, no move
        keep = [i for i in range(len(st.lines)) if not inside[i]]
        st.lines = [st.lines[i] for i in keep] + [list(v) for v in path.lines]
        st.origin = [st.origin[i] for i in keep] + list(path.origin)
        st.errors = [st.errors[i] for i in keep] + [list(e) for e in path.errors]
        sp.c[free_cols] = path.c
        st.coef_done[free_cols] = True
        write_nuisance(path.nus)
        return None
    # Seeds on the flux normalised by the starting model (with the lines
    # already there)
    with np.errstate(divide="ignore", invalid="ignore"):
        s0 = model.continuum(path.c)
        ok = path.model_flux > BLACK * s0
        seeds = [_seed(pk, model.resol) for pk in
                 _peaks(model, np.where(ok, model.y / path.model_flux, np.nan),
                        np.where(ok, model.dy / path.model_flux, np.nan), SEED_SIGMA)]
    for s in seeds:
        path.lines.append(s)
        path.lb.append(_line_bounds(s[0]))
        path.origin.append(0)
        path.new.append(True)
    tabu: List[float] = []
    history: List[float] = []
    best: Optional[dict] = None
    moves = dict(add=0, remove=0)
    cap = False
    for step in range(MAX_STEPS + 1):
        path.fit()
        gone = path.removal()
        if gone:
            tabu.extend(gone)
            moves["remove"] += len(gone)
            path.fit()
        if path.removal_nuisance():
            moves["remove_nuisance"] = moves.get("remove_nuisance", 0) + 1
            path.fit()
        if path.swap_nuisance(step):
            moves["swap_nuisance"] = moves.get("swap_nuisance", 0) + 1
            path.fit()
        snap = path.snapshot()
        history.append(path.value)
        if best is None or path.value < best["value"]:
            best = snap
        if len(history) > PATIENCE and history[-PATIENCE - 1] - min(history[-PATIENCE:]) < TIE:
            break
        if step == MAX_STEPS:
            cap = True
            break
        n_add = path.additions(step, tabu)
        moves["add"] += n_add
        if not n_add:
            break
    assert best is not None
    # Write back: the lines of the window replaced by the best state
    keep = [i for i in range(len(st.lines)) if not inside[i]]
    st.lines = [st.lines[i] for i in keep] + best["lines"]
    st.origin = [st.origin[i] for i in keep] + best["origin"]
    st.errors = [st.errors[i] for i in keep] + best["errors"]
    sp.c[free_cols] = best["c"]
    st.coef_done[free_cols] = True
    write_nuisance(best["nuisance"])
    if st.prior is not None:
        st.prior.done[rows] = True
    n_nu = 0 if best["nuisance"] is None else len(best["nuisance"])
    k = 3 * best["n_lines"] + model.n_c + 3 * n_nu
    return dict(kind=kind, v_lo=float(v_lo), v_hi=float(v_hi), core=core,
                lam_lo=float(st.x[rows[0]]), lam_hi=float(st.x[rows[-1]]),
                n_pix=int(rows.size), n_steps=len(history), cap_reached=cap,
                n_seeds=len(seeds), n_lines=best["n_lines"], n_core=best["n_core"],
                chi2=best["chi2"], nu=int(rows.size - k),
                chi2_nu=best["chi2"] / max(rows.size - k, 1), value=best["value"],
                path=[float(h) for h in history], moves=moves, n_nuisance=n_nu,
                seconds=time.process_time() - t0)


def error_scale_s0(x: np.ndarray, y: np.ndarray, dy: np.ndarray, cont: np.ndarray,
                   good: np.ndarray, lags: Sequence[int] = (1, 2, 3)) -> dict:
    """s_0 (section 4.2): the robust scatter of the differences of pixels
    ``lag`` apart over their errors, MAD / 0.6745, on the pixels ``good``
    where the starting continuum ``cont`` sees no absorption (above -3
    sigma); at lag 1 the scale, at lags 2 and 3 the correlation of the
    pixels (a rebinned spectrum gives a lag-1 value below the others)."""
    ok = good & ((y - cont) / dy > -3.0)
    out: Dict[int, Optional[float]] = {}
    for lag in lags:
        pair = ok[:-lag] & ok[lag:] & (np.abs(_dv(x[lag:], x[:-lag])) < 10 * lag * np.median(
            np.abs(_dv(x[1:], x[:-1]))))
        d = (y[lag:] - y[:-lag])[pair] / np.hypot(dy[lag:], dy[:-lag])[pair]
        if d.size < 20:
            out[lag] = None
            continue
        out[lag] = float(np.median(np.abs(d - np.median(d))) / 0.6745)
    return dict(s0=out.get(1), by_lag=out, n=int(ok.sum()))


@dataclasses.dataclass
class _Run:
    """A first pass between its stages (:func:`prepare`, :func:`red_side`,
    :func:`forest_side`, :func:`finish`): the state and what the stages pass
    on. It can be pickled between two of them: the red side fitted once
    serves more than one forest (PR 7e.4-quater), and a long fit is resumed
    from its last stage."""
    st: _State
    rule: str
    density: Optional[LineDensity]
    settle: bool
    polish: bool
    damped: Optional[sa.DampedOptions]
    #: The scale of the errors forced (None: s_1 decides)
    error_scale: Optional[float]
    #: The pixels of the red side without tellurics
    clean: np.ndarray
    s0: dict
    #: The windows of the red side and of the forest
    red: list
    blue: list
    strong: Optional[dict]
    regions: List[dict]
    tellurics: Optional[dict]
    #: The CPU time so far
    seconds: float
    records: List[dict] = dataclasses.field(default_factory=list)
    #: s_1, its pixels, the scale used and whether the red side was run again
    scale_rec: dict = dataclasses.field(default_factory=dict)

    def windows(self, kind: str) -> List[dict]:
        """The windows of one side (``red`` or ``forest``), and their record."""
        st, density = self.st, self.density
        windows = self.red if kind == "red" else self.blue
        out = []
        for lo, hi, core in windows:
            rec = _run_window(st, kind, lo, hi, core, self.rule, density)
            if rec is not None:
                out.append(rec)
        if self.settle:
            # Each window fitted again, without moves, now that its
            # neighbours are modelled: a window frees the coefficients with
            # their peak inside it and the lines of its overlap, which reach
            # the core of the window before; that core ended with a chi2 / N
            # of 4-20 under the final model while each window had stopped
            # at 0.5, in the first runs of the prototype (section 9)
            for lo, hi, core in windows:
                _run_window(st, kind, lo, hi, core, self.rule, density, settle=True)
        return out


def prepare(x: np.ndarray, xmin: np.ndarray, xmax: np.ndarray, y: np.ndarray,
            dy: np.ndarray, resol, z_em: float, rule: str = "fallback",
            telluric: Optional[np.ndarray] = None,
            density: Optional[LineDensity] = None,
            error_scale: Optional[float] = None,
            polish: bool = True, settle: bool = True,
            forest_prior: Optional[ForestPrior] = None,
            forest_stiffness: Optional[float] = None,
            stiffness_fitted_only: bool = False,
            tellurics: Optional[tl.TelluricOptions] = None,
            damped: Optional[sa.DampedOptions] = None,
            bal: Optional[sa.BALOptions] = None,
            template: Optional["TemplateOptions"] = None,
            envelope: bool = False,
            choice: Optional["ChoiceOptions"] = None) -> _Run:
    """The first pass until its windows (the arguments of
    :func:`first_pass_arrays`): the starting continuum, the tellurics, the
    strong absorbers, s_0 and the tiling."""
    if template is not None and forest_stiffness is not None:
        raise ValueError("first_pass: forest_stiffness is not combined with template "
                         "(its prior on the curvature takes its place)")
    if choice is not None and (template is not None or envelope or forest_prior is not None
                               or forest_stiffness is not None):
        raise ValueError("first_pass: choice sets template and envelope itself, and is not "
                         "combined with forest_prior or forest_stiffness")
    if rule not in RULES:
        raise ValueError(f"first_pass: unknown rule {rule!r}, one of {RULES}")
    t0 = time.process_time()
    x = np.asarray(x, dtype=float)
    resol_arr = np.broadcast_to(np.asarray(resol, dtype=float), x.shape).astype(float)
    good = np.isfinite(y) & np.isfinite(dy) & (dy > 0)
    st = _State(x=x, xmin=np.asarray(xmin, float), xmax=np.asarray(xmax, float),
                y=np.where(good, y, np.nan), dy=np.where(good, dy, np.inf),
                resol=resol_arr, telluric=None if telluric is None else np.asarray(telluric, float),
                v=_dv(x, x[0]), spline=_make_spline(x, float(z_em), template,
                                          envelope=envelope or choice is not None),
                z_em=float(z_em), template=template, envelope=envelope or choice is not None)
    st.coef_done = np.zeros(st.spline.n, bool)
    st.spline.start(np.where(good, y, 0.0), np.where(good, dy, 1.0), good, st.telluric)
    tell_rec = _tellurics_start(st, good, tellurics) if tellurics is not None else None
    strong_rec, regions = None, []
    prior_good = good
    if damped is not None or bal is not None:
        strong_rec, regions, good = _strong_start(st, good, damped, bal)
        # The mean of the forest with the strong H I divided out (10.5 item
        # 2): the pixels of the prior outside the spans and the regions
        prior_good = good & ~sa.region_mask(x, regions)
    if forest_prior is not None:
        st.prior = _PriorState.build(forest_prior, x, z_em, prior_good)
    if forest_stiffness is not None:
        if not forest_stiffness > 0:
            raise ValueError("first_pass: forest_stiffness must be positive (or None)")
        st.stiffness = float(forest_stiffness)
        st.stiffness_fitted_only = stiffness_fitted_only
    if density is None and rule == "density":
        density = LineDensity(z_em)
    zone = zone_of(x, z_em)
    clean = good & (zone == "red")
    if st.telluric is not None:
        clean &= (1.0 - st.telluric) <= TELLURIC_DEPTH
    s0 = error_scale_s0(x, np.where(good, y, 0.0), np.where(good, dy, 1.0), st.spline(), clean)
    red, blue = _tiling(st.v, z_em, x[0])
    run = _Run(st=st, rule=rule, density=density, settle=settle, polish=polish, damped=damped,
               error_scale=error_scale, clean=clean, s0=s0, red=red, blue=blue,
               strong=strong_rec, regions=regions, tellurics=tell_rec,
               seconds=time.process_time() - t0)
    return run


def red_side(run: _Run) -> None:
    """The windows of the red side, the polish and the scale of the errors."""
    t0 = time.process_time()
    st = run.st
    records = run.windows("red")
    model_flux = _polish(st) if run.polish else _model_flux(st)
    # s_1 on the red side (section 4.2): robust, from the median of the
    # squared residuals (a window of the model that does not fit, the peak
    # of an emission line, would otherwise drive the mean)
    cont = st.spline()
    with np.errstate(divide="ignore", invalid="ignore"):
        flat = run.clean & (model_flux > (1.0 - S1_DEPTH) * cont)
    n1 = int(flat.sum())
    r2 = ((st.y - model_flux) / st.dy) ** 2
    # By core of the red windows, then the median of the cores: one window
    # that does not fit (the peak of an emission line, where the
    # unabsorbed pixels of a small spectrum crowd) does not drive it
    per_core = []
    for _lo, _hi, (c_lo, c_hi) in run.red:
        m = flat & (st.v >= c_lo) & (st.v < c_hi)
        if m.sum() >= MIN_PIXELS:
            per_core.append(float(np.median(r2[m]) / CHI2_1_MEDIAN))
    s1 = float(np.sqrt(np.median(per_core))) if per_core else None
    if run.error_scale is not None:
        used = float(run.error_scale)
    elif s1 is not None and abs(s1 - 1.0) > math.sqrt(2.0 / n1) + SCALE_MARGIN:
        used = s1
    else:
        used = 1.0
    rerun = False
    if used != 1.0:
        # The red side again with the scaled errors, from its own solution
        st.scale = used
        records = run.windows("red")
        if run.polish:
            _polish(st)
        rerun = True
    run.records = records
    run.scale_rec = dict(s1=s1, n1=n1, used=used, red_rerun=rerun)
    run.seconds += time.process_time() - t0


def forest_side(run: _Run) -> None:
    """The windows of the forest and the refit of the damped components."""
    t0 = time.process_time()
    st = run.st
    # From here the continuum of the forest is fitted to its pixels
    st.spline.pending = False
    run.records = run.records + run.windows("forest")
    if run.settle and run.red:
        # The red windows next to the Ly-a emission share the coefficients
        # of its peak with the forest: settled again once the forest is done
        for lo, hi, core in run.red[:2]:
            _run_window(st, "red", lo, hi, core, run.rule, run.density, settle=True)
    if st.damped and run.damped is not None and run.damped.refit:
        assert run.strong is not None
        run.strong["refit"] = _refit_damped(st, run.damped)
        run.regions = [r for r in run.regions if r["kind"] != "dla"] + _damped_regions(st, run.damped)
        if run.settle:
            # The windows over the spans, without moves, with the new wings
            for lo, hi, core in run.blue:
                if any(r["kind"] == "dla" and _dv(r["lam_lo"], st.x[0]) < hi
                       and _dv(r["lam_hi"], st.x[0]) > lo for r in run.regions):
                    _run_window(st, "forest", lo, hi, core, run.rule, run.density, settle=True)
    run.seconds += time.process_time() - t0


def finish(run: _Run) -> FirstPassResult:
    """The final polish and the result."""
    t0 = time.process_time()
    st = run.st
    # The final model, and the chi2 of each core with it (the chi2 of a
    # window at its own stop holds the lines of its overlap that the next
    # window adds)
    model_flux = _polish(st) if run.polish else _model_flux(st)
    r2 = ((st.y - model_flux) / (st.dy * st.scale)) ** 2
    for rec in run.records:
        lo, hi = rec["core"]
        core = (st.v >= lo) & (st.v < hi) & np.isfinite(r2)
        rec["n_pix_core"] = int(core.sum())
        rec["chi2_n_core"] = float(np.mean(r2[core])) if core.any() else None
    lines = np.asarray(st.lines, dtype=float).reshape(-1, 3)
    order = np.argsort(lines[:, 0]) if len(lines) else np.zeros(0, int)
    t_final, on_tell = None, None
    if st.telluric is not None:
        t_final = np.clip(st.telluric, 0.0, 1.0)
        if st.nuis:
            t_final = t_final * np.exp(-tl.nuisance_tau(st.v, st.nuis))
        on_tell = on_telluric(st.x, t_final, lines[order], st.resol)
    if run.tellurics is not None:
        run.tellurics["n_nuisance"] = len(st.nuis)
        run.tellurics["nuisance"] = [[float(st.x[0] * math.exp(c[0] / C_KMS)), float(c[1]), float(c[2])]
                                for c in sorted(st.nuis)]
    return FirstPassResult(
        rule=run.rule, cont=st.spline(), model=model_flux, lines=lines[order],
        errors=np.asarray(st.errors, dtype=float).reshape(-1, 3)[order],
        origin=np.asarray(st.origin, dtype=int)[order],
        error_scale=dict(s0=run.s0["s0"], s0_by_lag=run.s0["by_lag"], n0=run.s0["n"],
                         **run.scale_rec),
        windows=run.records, seconds=run.seconds + time.process_time() - t0,
        forest_stiffness=st.stiffness, tellurics=run.tellurics, telluric=t_final,
        on_telluric=on_tell, strong=run.strong,
        damped=np.asarray(st.damped, dtype=float).reshape(-1, 3),
        damped_errors=np.asarray(st.damped_errors, dtype=float).reshape(-1, 3),
        regions=run.regions, template=st.spline.record(),
        forest_prior=None if st.prior is None else dict(
            target=st.prior.target, sigma=st.prior.sigma, n_pix=int(st.prior.mask.sum()),
            mean=st.prior.target + st.prior.sigma * st.prior.residual(st.y, _cont_t(st)),
            residual=st.prior.residual(st.y, _cont_t(st))))


def first_pass_arrays(x: np.ndarray, xmin: np.ndarray, xmax: np.ndarray, y: np.ndarray,
                      dy: np.ndarray, resol, z_em: float, rule: str = "fallback",
                      telluric: Optional[np.ndarray] = None,
                      density: Optional[LineDensity] = None,
                      error_scale: Optional[float] = None,
                      polish: bool = True, settle: bool = True,
                      forest_prior: Optional[ForestPrior] = None,
                      forest_stiffness: Optional[float] = None,
                      stiffness_fitted_only: bool = False,
                      tellurics: Optional[tl.TelluricOptions] = None,
                      damped: Optional[sa.DampedOptions] = None,
                      bal: Optional[sa.BALOptions] = None,
                      template: Optional["TemplateOptions"] = None,
                      envelope: bool = False,
                      choice: Optional["ChoiceOptions"] = None) -> FirstPassResult:
    """The first pass on the arrays of a spectrum (wavelengths in nm,
    increasing; ``resol`` scalar or per pixel; ``telluric`` the
    transmission, or None). ``error_scale`` forces the scale of the errors
    (None: s_1 decides, section 4.2). ``polish`` refits the whole spline
    with the lines fixed after the red side and after the forest
    (:func:`_polish`); ``settle`` fits each window again, without moves,
    after its zone. ``forest_prior`` (a :class:`ForestPrior`, None: off, the
    default) adds the prior on the mean transmission of the forest (section
    4.3, item 2; PR 7e.2-bis). ``forest_stiffness`` (None: off, the default)
    is the fractional curvature s allowed per knot to the continuum of the
    forest and of the Ly-b region: a penalty on the second differences of
    the coefficients of the spline with their peak there, (c[j-1] - 2 c[j] +
    c[j+1]) / (s c[j]), in the fits of the windows and in the polish (PR
    7e.2-ter, section 11). ``tellurics`` (a
    :class:`~astrocook.fitting.tellurics.TelluricOptions`, None: off, the
    default, only the column ``telluric`` when there is one) adds the layers
    2 and 3 of 4.7 (PR 7e.3, section 12): without the column, the template
    model fitted on the red side with the starting continuum and then fixed
    as the column; with ``nuisance``, the nuisance components on top of the
    column or of the template. ``damped`` (a
    :class:`~astrocook.fitting.strong_absorbers.DampedOptions`, None: off,
    the default) finds the damped H I components first and holds them in
    the model, with no knot in their span, refitted after the forest; ``bal``
    (a :class:`~astrocook.fitting.strong_absorbers.BALOptions`, None: off,
    the default) finds the BAL troughs and masks them as regions (PR 7e.4,
    sections 4.5, 4.6 and 13). ``template`` (a
    :class:`~astrocook.fitting.continuum_template.TemplateOptions`, None: off,
    the default) puts the continuum on the quasar composite: the spline on
    the ratio to it, or its emission lines free on a smooth continuum (PR
    7e.4-bis, section 15). ``envelope`` (off by default) starts the
    continuum of the forest on the upper envelope of the flux, and holds it
    there until the windows of the forest are fitted (same section).
    ``choice`` (a :class:`~astrocook.fitting.continuum_choice.ChoiceOptions`,
    None: off, the default) fits the red side once, with the plain spline, then
    the forest with the plain spline and with the one on the template, both
    started on the envelope, and takes the lower BIC (PR 7e.4-quater,
    section 16).
    Returns a :class:`FirstPassResult`."""
    run = prepare(x, xmin, xmax, y, dy, resol, z_em, rule=rule, telluric=telluric,
                  density=density, error_scale=error_scale, polish=polish, settle=settle,
                  forest_prior=forest_prior, forest_stiffness=forest_stiffness,
                  stiffness_fitted_only=stiffness_fitted_only, tellurics=tellurics,
                  damped=damped, bal=bal, template=template, envelope=envelope, choice=choice)
    red_side(run)
    if choice is not None:
        from astrocook.fitting.continuum_choice import choose_forest
        return choose_forest(run, choice)
    forest_side(run)
    return finish(run)


#: The passes of the template model and the starting continuum (each
#: fitted with the other fixed)
TELLURIC_PASSES = 2


def _tellurics_start(st: _State, good: np.ndarray, opts: tl.TelluricOptions) -> dict:
    """The layers 2 and 3 of 4.7 before the windows (PR 7e.3): without a
    column, the template model fitted on the red side with the starting
    continuum, which is fitted again with it (``TELLURIC_PASSES``), and then
    fixed as the column; with ``nuisance``, the places of the nuisance
    components from the transmission. Returns the record."""
    rec: dict = dict(layer=1 if st.telluric is not None else 0, fit=None, n_places=0)
    shifts = np.asarray(opts.shifts_kms if opts.shifts_kms else (0.0,), dtype=float)
    if st.telluric is None and opts.template:
        tm = tl.TelluricTemplate(st.x, st.xmin, st.xmax, st.resol, opts)
        red = good & (zone_of(st.x, st.z_em) == "red")
        # The starting continuum first with the template at its nominal
        # depths: fitted to the flux alone, it follows the bands down (the A
        # band is 7000 km/s wide, the knots 2000), and the template fitted
        # on it then finds no O2 (seen on the first run, section 12)
        st.spline.start(np.where(good, st.y, 0.0), np.where(good, st.dy, 1.0), good,
                        1.0 - tm.nominal_depth())
        fit = None
        for _ in range(TELLURIC_PASSES):
            fit = tm.fit(st.y, st.dy, st.spline(), red)
            st.spline.start(np.where(good, st.y, 0.0), np.where(good, st.dy, 1.0), good,
                            fit.transmission)
        assert fit is not None
        st.telluric = fit.transmission
        shifts = fit.shifts_kms + fit.shift_kms
        rec.update(layer=2, fit=fit.record())
    if opts.nuisance and st.telluric is not None:
        lines = tl.template_lines(st.x, st.telluric, st.resol, shifts)
        st.places = _Places.build(lines, float(st.x[0]), opts.nuisance_prior)
        rec["n_places"] = len(lines)
    return rec


def _damped_regions(st: _State, opts: sa.DampedOptions) -> List[dict]:
    """The regions ``dla`` of the damped components: the runs of the
    pixels where they absorb more than ``span_depth``."""
    out = []
    mask = sa.damped_mask(st.x, st.damped, opts.span_depth)
    for i0, i1 in sa.intervals(mask):
        out.append(dict(kind="dla", lam_lo=float(st.x[i0]), lam_hi=float(st.x[i1])))
    return out


def _strong_start(st: _State, good: np.ndarray, damped: Optional[sa.DampedOptions],
                  bal: Optional[sa.BALOptions]):
    """The strong absorbers found first (PR 7e.4, sections 4.5 and 4.6):
    the BAL regions masked (their pixels out of every fit), the damped
    components found on the starting continuum; the spline built again with
    no knot inside the regions and the spans, and its start fitted again
    with the damped transmission divided out. Returns the record, the
    regions and the pixels left."""
    rec: dict = {}
    regions: List[dict] = []
    exclude: List[Tuple[float, float]] = []
    masked: List[Tuple[float, float]] = []
    x = st.x
    tell = np.clip(st.telluric, 1e-3, 1.0) if st.telluric is not None else None
    y0 = np.where(good, st.y, 0.0)
    dy0 = np.where(good, st.dy, 1.0)
    if bal is not None:
        det = None
        if bal.known is None:
            # The stiff continuum of the search: a trough of a few thousand
            # km/s is not followed by knots every 8000 km/s, and the pixels
            # below it are rejected by the clipping of the start
            stiff = {k: bal.knots_kms for k in KNOTS_KMS}
            ds = GlobalSpline(x, st.z_em, knots_kms=stiff)
            ds.start(y0, dy0, good, st.telluric)
            det = ds() * (tell if tell is not None else 1.0)
        ranges, bal_regions = sa.find_bal_regions(x, y0, dy0, st.z_em, good, bal, det)
        dropped: List[Tuple[float, float]] = []
        if bal.recheck and bal.known is None and ranges:
            ranges, dropped = _recheck_bal(st, y0, dy0, good, bal, ranges, bal_regions)
            bal_regions = sa.bal_regions(x, st.z_em, ranges, bal.ions)
        mask = sa.region_mask(x, bal_regions)
        good = good & ~mask
        st.y = np.where(mask, np.nan, st.y)
        st.dy = np.where(mask, np.inf, st.dy)
        for r in bal_regions:
            regions.append(dict(kind="bal", **r))
            masked.append((float(_dv(r["lam_lo"], x[0])), float(_dv(r["lam_hi"], x[0]))))
        exclude.extend(masked)
        rec["bal"] = dict(ranges=[list(r) for r in ranges], n_pix=int(mask.sum()))
        if bal.recheck:
            rec["bal"]["dropped"] = [list(r) for r in dropped]
    if damped is not None:
        cont = st.spline() * (tell if tell is not None else 1.0)
        comps, seeds = sa.find_damped(x, st.xmin, st.xmax, np.where(good, st.y, 0.0),
                                      np.where(good, st.dy, 1.0), st.resol, st.z_em, cont, good,
                                      damped)
        st.damped = comps
        st.damped_errors = [[float("nan")] * 3 for _ in comps]
        rec["damped"] = dict(found=[list(c) for c in comps], seeds=seeds)
        regions.extend(_damped_regions(st, damped))
        for i0, i1 in sa.intervals(sa.damped_mask(x, st.damped, damped.knots_depth)):
            exclude.append((float(_dv(x[i0], x[0])), float(_dv(x[i1], x[0]))))
    st.exclude, st.masked = exclude, masked
    if exclude:
        st.spline = _make_spline(x, st.z_em, st.template, exclude, masked, st.envelope)
        st.coef_done = np.zeros(st.spline.n, bool)
        t = tell
        if st.damped:
            fd = sa.damped_flux(x, st.xmin, st.xmax, st.resol, st.damped)
            t = fd if t is None else t * fd
        st.spline.start(np.where(good, st.y, 0.0), np.where(good, st.dy, 1.0), good, t)
        rec["n_knots"] = int(len(st.spline.inner))
    return rec, regions, good


def _recheck_bal(st: _State, y: np.ndarray, dy: np.ndarray, good: np.ndarray,
                 opts: sa.BALOptions, ranges, regions: Sequence[dict]):
    """The BAL ranges kept and dropped (PR 7e.4-quater, section 16.2): each
    trough measured again on the continuum on the quasar composite, fitted
    with the regions masked and interpolated across them. The stiff
    continuum of the search does not know the emission lines, and beside one
    it can pass over the flux by more than the depth of the criterion."""
    from astrocook.fitting.continuum_template import TemplateOptions, TemplateSpline
    x = st.x
    left = good & ~sa.region_mask(x, regions)
    exclude = [(float(_dv(r["lam_lo"], x[0])), float(_dv(r["lam_hi"], x[0]))) for r in regions]
    sp = TemplateSpline(x, st.z_em, TemplateOptions("divide"), exclude=exclude, masked=exclude)
    sp.start(np.where(left, y, 0.0), np.where(left, dy, 1.0), left, st.telluric)
    cont = sp()
    if st.telluric is not None:
        cont = cont * np.clip(st.telluric, 1e-3, 1.0)
    kept = [r for r in ranges if sa.trough_width(x, y, st.z_em, good, opts, cont, r)
            >= opts.recheck_width_kms]
    return kept, [r for r in ranges if r not in kept]


#: The refit of a damped component: its z within this (km/s), its column
#: and b within these
DAMPED_Z_KMS = 100.0
DAMPED_LOGN = (18.5, 22.5)
DAMPED_B = (5.0, 60.0)
#: The pixels of the refit: the span of the Ly-a, at least this half-width
DAMPED_REFIT_KMS = 3000.0


def _refit_damped(st: _State, opts: sa.DampedOptions) -> List[dict]:
    """Each damped component refitted after the forest (4.5): its z, log
    N and b with the coefficients of the spline that peak in its span free,
    the free lines and the other damped components fixed, on the pixels of
    the span of its Ly-a. Returns the record of each."""
    out: List[dict] = []
    sp = st.spline
    lines = np.asarray(st.lines, dtype=float).reshape(-1, 3)
    v_lines = _dv(_lam_nm(lines[:, 0]), st.x[0]) if len(lines) else np.zeros(0)
    for k in range(len(st.damped)):
        z, logn, b = st.damped[k]
        v0 = float(_dv(_lam_nm(z), st.x[0]))
        lya = sa.damped_mask(st.x, [[z, logn, b]], opts.span_depth)
        half = DAMPED_REFIT_KMS
        for i0, i1 in sa.intervals(lya):
            if st.v[i0] <= v0 <= st.v[i1]:
                half = max(half, v0 - float(st.v[i0]), float(st.v[i1]) - v0)
        rows = np.flatnonzero((np.abs(st.v - v0) <= half) & np.isfinite(st.y)
                              & np.isfinite(st.dy) & (st.dy > 0))
        if rows.size < MIN_PIXELS:
            out.append(dict(z=z, logN=logn, b=b, skipped=True))
            continue
        has_data = _has_data(st, rows)
        lo_v, hi_v = float(st.v[rows[0]]), float(st.v[rows[-1]])
        # Free only the coefficients with their peak among the pixels: those
        # at the edges, reached by the tail of their basis function only,
        # wandered off with the wings (the continuum twice the true one
        # beyond the span on the mock ``dla``, section 13)
        free_cols = np.flatnonzero(has_data & (sp.peak >= lo_v) & (sp.peak <= hi_v)
                                   & sp.freed_by("forest"))
        reach = 3 * lines[:, 2] + 5 * C_KMS / float(np.median(st.resol[rows])) + 200.0
        near = (v_lines + reach >= lo_v) & (v_lines - reach <= hi_v)
        model = WindowModel(st, rows, "forest", (lo_v, hi_v), free_cols, lines[near],
                            skip_damped=k)
        dz = DAMPED_Z_KMS / C_KMS * (1.0 + z)
        lb = [[z - dz, DAMPED_LOGN[0], DAMPED_B[0]], [z + dz, DAMPED_LOGN[1], DAMPED_B[1]]]
        p0 = np.concatenate([[z, logn, b], sp.c[free_cols]])
        p, jac = _fit(model, p0, [lb], 1, np.full(len(free_cols), -np.inf),
                      np.full(len(free_cols), np.inf))
        try:
            cov = np.linalg.pinv(jac.T @ jac)
            err = np.sqrt(np.clip(np.diag(cov)[:3], 0.0, None))
        except np.linalg.LinAlgError:
            err = np.full(3, np.nan)
        st.damped[k] = [float(p[0]), float(p[1]), float(p[2])]
        st.damped_errors[k] = [float(e) for e in err]
        sp.c[free_cols] = p[3:]
        res, _ = model.residuals_and_jac(p, 1)
        out.append(dict(z0=z, logN0=logn, b0=b, z=float(p[0]), logN=float(p[1]), b=float(p[2]),
                        errors=[float(e) for e in err], n_pix=int(rows.size),
                        chi2_n=float(np.sum(res ** 2) / rows.size)))
    return out


def on_telluric(x: np.ndarray, telluric: np.ndarray, lines: np.ndarray, resol) -> np.ndarray:
    """Whether each line (z, log N, b as Ly-a) falls on a telluric
    absorption: 1 - T above ``TELLURIC_DEPTH`` within +-2 max(b, b_inst) of
    its centre (the criterion of the flag ``telluric_overlap``, 7d.2)."""
    out = np.zeros(len(lines), bool)
    resol = np.broadcast_to(np.asarray(resol, dtype=float), np.shape(x))
    deep = (1.0 - telluric) > TELLURIC_DEPTH
    for i, (z, _logn, b) in enumerate(np.asarray(lines, dtype=float).reshape(-1, 3)):
        lam = float(_lam_nm(z))
        k = min(int(np.searchsorted(x, lam)), len(x) - 1)
        half = TELLURIC_REACH * max(b, b_instrumental(float(resol[k])))
        lo = np.searchsorted(x, lam * math.exp(-half / C_KMS))
        hi = np.searchsorted(x, lam * math.exp(half / C_KMS), side="right")
        out[i] = bool(np.any(deep[lo:hi]))
    return out


def _tiling(v: np.ndarray, z_em: float, x0: float):
    """The windows (lo, hi, core) in km/s from the first pixel: the cores
    tile the spectrum from the Ly-a emission, WINDOW_KMS - OVERLAP_KMS
    wide, redward on the red side and blueward in the forest (the
    outermost core open), each window its core with half the overlap on
    each side."""
    v_lya = float(_dv(LYA_NM * (1 + z_em), x0))
    v_end = float(v[-1])
    half = OVERLAP_KMS / 2
    red, blue = [], []
    step = WINDOW_KMS["red"] - OVERLAP_KMS
    k = max(0, int(math.floor(-v_lya / step))) if v_lya < 0 else 0
    while v_lya + k * step <= v_end:
        lo = v_lya + k * step
        hi = lo + step if lo + step <= v_end else np.inf
        red.append((lo - half, hi + half, (lo, hi)))
        k += 1
    step = WINDOW_KMS["forest"] - OVERLAP_KMS
    k = max(0, int(math.floor((v_lya - v_end) / step))) if v_lya > v_end else 0
    while v_lya - k * step > 0.0:
        hi = v_lya - k * step
        lo = hi - step if hi - step > 0.0 else -np.inf
        blue.append((lo - half, hi + half, (lo, hi)))
        k += 1
    return red, blue


#: The envelope of the forest (PR 7e.4-bis, section 15.3): in each interval
#: of ENVELOPE_KMS the ENVELOPE_QUANTILE of the flux averaged on
#: ENVELOPE_BIN_KMS (the averages keep the noise out of the quantile), with
#: this fractional sigma; the points below the others by more than
#: ENVELOPE_LOW left out. First values, not tuned
ENVELOPE_KMS = 1500.0
ENVELOPE_BIN_KMS = 50.0
ENVELOPE_QUANTILE = 0.95
ENVELOPE_SIGMA = 0.05
ENVELOPE_LOW = 0.10

#: The polish is repeated while an emission line moves by more than this
#: (km/s), at most RECENTRE_REPEAT times (the hybrid, PR 7e.4-bis)
RECENTRE_KMS = 10.0
RECENTRE_REPEAT = 5


def _polish(st: _State, repeat: int = RECENTRE_REPEAT,
            hold: Optional[np.ndarray] = None) -> np.ndarray:
    """The whole spline refitted with the lines fixed (a linear least
    squares: the model is C times F, F = T LSF @ exp(-tau) fixed), with the
    smoothing of the starting continuum for the intervals without pixels.
    A window frees the coefficients with their peak inside it, but their
    support (four knot intervals, 16000 km/s in the forest) reaches the
    cores of the windows already done, which the window does not see: in the
    first runs of the prototype the cores of the forest ended with a chi2 /
    N of 4-20 under the final model while each window had stopped at 0.5
    (section 9). ``hold``: the coefficients kept at their values (None: all
    refitted). Returns the model on the pixels."""
    sp = st.spline
    model = _model_flux(st)
    cont = sp()
    with np.errstate(divide="ignore", invalid="ignore"):
        f = np.where(cont > 0, model / cont, np.nan)
    good = np.isfinite(f) & np.isfinite(st.y) & np.isfinite(st.dy)
    w = np.where(good, (f / (st.dy * st.scale)) ** 2, 0.0)
    wy = np.where(good, f * st.y / (st.dy * st.scale) ** 2, 0.0)
    w, wy = sp.with_envelope(w, wy)
    a = (sp.basis.T @ sparse.diags(w) @ sp.basis).toarray()
    diag = np.diag(a)
    if not np.any(diag > 0):
        return model
    a = a + sp.smoothing(a, 1e-4)
    rhs = sp.basis.T @ wy
    a, rhs = sp.add_prior(a, rhs)
    try:
        if hold is None:
            sp.c = np.linalg.solve(a, rhs)
        else:
            c = sp.c.copy()
            c[~hold] = np.linalg.solve(a[np.ix_(~hold, ~hold)],
                                       rhs[~hold] - a[np.ix_(~hold, hold)] @ c[hold])
            sp.c = c
    except np.linalg.LinAlgError:
        return model
    if repeat and sp.recentre() > RECENTRE_KMS:
        # The emission lines of the hybrid moved: solved again on them
        return _polish(st, repeat - 1, hold)
    if st.prior is not None and "polish" in st.prior.prior.where:
        _prior_solve(st, a, rhs)
    if st.stiffness is not None:
        _stiffness_solve(st, a, rhs)
    return np.where(np.isfinite(f), sp() * f, np.nan)


def _cont_t(st: _State) -> np.ndarray:
    """The continuum times the telluric transmission on all the pixels."""
    cont = st.spline()
    if st.telluric is not None:
        cont = cont * np.clip(st.telluric, 1e-3, 1.0)
    return cont


def _prior_solve(st: _State, a: np.ndarray, rhs: np.ndarray, iterations: int = 5) -> None:
    """The whole spline refitted with the prior on the forest added to the
    quadratic problem ``a c = rhs`` (the starting continuum, or the polish):
    Gauss-Newton, the residual of the prior linearised at each iteration."""
    pr = st.prior
    assert pr is not None
    sp = st.spline
    m = pr.mask & pr.done
    if m.sum() < MIN_PIXELS:
        return
    target = float(np.mean(pr.f_pix[m]))
    sigma = pr.sigma_of(int(m.sum()))
    tell = np.clip(st.telluric, 1e-3, 1.0)[m] if st.telluric is not None else 1.0
    bm = sp.basis[m]
    y_sum = float(np.sum(st.y[m]))
    tb = np.asarray(bm.T @ (np.ones(int(m.sum())) * tell)).ravel()
    for _ in range(iterations):
        c_sum = float(tb @ sp.c)
        if c_sum <= 0:
            return
        ratio = y_sum / c_sum
        g = (ratio - target) / sigma
        j = -(ratio / c_sum) * tb / sigma
        try:
            c_new = np.linalg.solve(a + np.outer(j, j), rhs + j * (j @ sp.c - g))
        except np.linalg.LinAlgError:
            return
        if float(tb @ c_new) <= 0:
            return
        done = np.max(np.abs(c_new - sp.c)) < 1e-6 * max(float(np.max(np.abs(sp.c))), 1e-30)
        sp.c = c_new
        if done:
            return


def _stiffness_solve(st: _State, a: np.ndarray, rhs: np.ndarray, iterations: int = 5) -> None:
    """The whole spline refitted with the stiffness of the forest added to
    the quadratic problem ``a c = rhs``: Gauss-Newton, the residuals of the
    second differences linearised at each iteration (they are relative to
    c[j]). Starts from the spline as it is (after the prior, if on)."""
    sp = st.spline
    assert st.stiffness is not None
    if not len(sp.stiff_rows):
        return
    c = sp.c.copy()
    for _ in range(iterations):
        r, jac = sp.stiffness_terms(c, st.stiffness)
        jd = jac.toarray()
        try:
            c_new = np.linalg.solve(a + jd.T @ jd, rhs + jd.T @ (jd @ c - r))
        except np.linalg.LinAlgError:
            return
        done = np.max(np.abs(c_new - c)) < 1e-6 * max(float(np.max(np.abs(c))), 1e-30)
        c = c_new
        if done:
            break
    sp.c = c


def _model_flux(st: _State) -> np.ndarray:
    """The model on all the pixels (by blocks of the size of a red
    window), with the lines and the continuum of the state."""
    out = np.full(len(st.x), np.nan)
    lines = np.asarray(st.lines, dtype=float).reshape(-1, 3)
    v_lines = _dv(_lam_nm(lines[:, 0]), st.x[0]) if len(lines) else np.zeros(0)
    cont = st.spline()
    step = WINDOW_KMS["red"]
    lo = 0.0
    while lo <= st.v[-1]:
        rows = np.flatnonzero((st.v >= lo) & (st.v < lo + step) & np.isfinite(st.y))
        lo += step
        if not rows.size:
            continue
        resol = st.resol[rows]
        lsf = PixelLSF(st.xmin[rows] * 10.0, st.xmax[rows] * 10.0, r_min=float(np.min(resol)),
                       r_max=float(np.max(resol)), b_min=FINE_B_MIN, cache=True)
        sel = (v_lines > st.v[rows[0]] - 1000.0) & (v_lines < st.v[rows[-1]] + 1000.0)
        tau = np.zeros(len(lsf.x_fine))
        o = _tau(lsf.x_fine, lines[sel])
        if o is not None:
            tau += o[0]
        if st.damped:
            tau += sa.damped_tau(lsf.x_fine, st.damped)
        flux = lsf.apply(np.exp(-tau), resol if np.ptp(resol) > 0 else float(resol[0]))
        if st.telluric is not None:
            flux = flux * np.clip(st.telluric[rows], 0.0, 1.0)
        if st.nuis:
            flux = flux * np.exp(-tl.nuisance_tau(st.v[rows], st.nuis))
        out[rows] = cont[rows] * flux
    return out


def literature_density(z_em: float) -> LineDensity:
    """The density of the variant ``literature`` (section 9): the H I, CIV,
    SiIV and MgII only, their f(N) not continued below the measured
    columns."""
    return LineDensity(z_em, other_metals=False, truncate=True)


def first_pass(spec, rule: str = "fallback", **kwargs) -> FirstPassResult:
    """The first pass on a :class:`~astrocook.core.spectrum.Spectrum`: its
    ``x``, ``xmin``, ``xmax``, ``y``, ``dy``, the column ``resol`` (or the
    keyword ``resol``), the column ``telluric`` when there is one, and its
    ``z_em`` (see :func:`first_pass_arrays`)."""
    data = spec._data
    resol = kwargs.pop("resol", None)
    if resol is None:
        col = data.aux_cols.get("resol")
        if col is None:
            raise ValueError("first_pass: the spectrum has no column 'resol'")
        resol = np.asarray(col.values, dtype=float)
    tell = data.aux_cols.get("telluric")
    return first_pass_arrays(
        spec.x.to("nm").value, spec.xmin.to("nm").value, spec.xmax.to("nm").value,
        spec.y.value, spec.dy.value, resol, float(spec._data.z_em), rule=rule,
        telluric=None if tell is None else np.asarray(tell.values, dtype=float), **kwargs)


__all__ = ["FirstPassResult", "ForestPrior", "GlobalSpline", "MEAN_TRANSMISSION", "LineDensity", "RULES", "error_scale_s0",
           "finish", "first_pass", "first_pass_arrays", "forest_side", "literature_density", "mean_transmission_becker13",
           "mean_transmission_fg08", "prepare", "red_side", "zone_of"]
