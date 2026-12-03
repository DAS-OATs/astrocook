"""The experiment on step 1 of the holistic flow (phase 7, PR 7e.0).

Step 1 of the holistic flow of block 7e (``ROADMAP.md``, phase 7, "The
holistic flow"): a joint fit of a continuum and free lines, with a minimal
telluric model, until the model explains the spectrum. Before any design
(7e.1), this script measures whether it holds, on two windows of the mocks
of the grid ``robustness`` (z_em 4.5, case ``telluric``): the forest at
high z, 610-622 nm (Ly-a at z 4.02-4.12), and a window of 8000 km/s on the
red side touching a telluric band. Nothing of the package changes: the
model is built here from its pieces (the analytic derivatives of the
optical depth of PR 7c.4d-bis, ``voigt_optical_depth_derivatives``, the
exact LSF of #526, ``PixelLSF``, the matched filters of PR 7c.4b).

The model of a window, on its pixels::

    M = S(v) * LSF @ exp(-sum_lines tau_line - tau_telluric)

with S a cubic B-spline in velocity (knots every 2000 km/s on the red
side, 4000 km/s in the forest), each line a Ly-a at its own z (z, log N,
b free; the species assigned later, step 2), the telluric optical depth
that of the template of the mocks split into O2 and H2O, each scaled by a
free depth, both shifted by a free velocity (3 parameters: exact for these
mocks, an optimistic test). Every fit is of all the parameters together,
with the analytic Jacobian (the columns of the spline are linear).

The models (row 7e.0 of the plan):

- ``A``: the true continuum fixed, free lines, the telluric model (the
  ceiling);
- ``B``: the continuum of ``estimate_auto`` fixed (today), free lines, the
  telluric model;
- ``C``: step 1, the spline, free lines, the telluric model;
- ``D`` (forest): C with a prior on the continuum, the mean transmission
  of the window, mean(y / S), drawn from FG08 with the scatter between
  windows measured on the truth of the mocks;
- ``E`` (red side): C without the telluric model (the tellurics fitted as
  free lines, F172).

The procedure: the starting continuum (the spline fitted to the flux with
an asymmetric clipping, or the fixed one) and the starting telluric depths
(fitted with the continuum, the absorption below 3 sigma clipped); the
lines seeded by the matched filters on the flux normalised by both (no
multiplet: no species assumed); then, step by step, a fit of everything
and the moves from the residuals over the continuum, the most significant
first (one per step on the red side, up to five in the forest): a line
added at a peak of absorption (not where the model is black), or the line
that absorbs most at a peak of excess (the data above the model, above 4
sigma) split in two (the halves not saturated at the start). Without the
splits a wide line on a blend kept the model too deep between two lines
for many steps, and the halves of a saturated line split again and again
made a comb of narrow black lines; both were found on the forest of the
first runs. A line whose column falls to its lower bound is dropped. The
path is run past the stop (until the reduced chi2 is below 0.9, every stop
rule has been passed by a few steps, or a cap of steps; when no peak of
absorption is left above 2 sigma, the path goes on with those above 1)
and recorded; the stop rules are applied on it afterwards: SpIC_H (Webb et
al. 2021; its minimum along the path), the reduced chi2 (the first model
with chi2_nu <= 1 + 2 sqrt(2/nu)), the same on chi2 / N (every free
parameter counted in nu is too many where the lines are blended or
saturated), AIC and BIC; on S/N 100 the same path with the errors scaled
by 0.8 and 1.25 (F29).

The metrics at each step: the bias of the continuum against the true one
(median per pixel, in % and in sigma of the pixel, the 300 km/s at each
edge of the window left out), the fitted lines against the true ones
(within ``MATCH_KMS``, 20 km/s: the completeness of the detectable lines,
the spurious lines and their classes: seeds, broad, narrow, on a telluric
line), the doublets found by the ratio of the fitted
wavelengths (CIV, SiIV, MgII, within 3 sigma of the fitted z), the time.

7e.0-bis (``--experiment 7e.0-bis``, the default; ``--experiment 7e.0``
runs the forward path of 7e.0 as it was): the two moves that 7e.0 lacked,
in a forward-backward path (``run_window_bis``). After the fit of each
step every line, the seeds included, is tested for removal: taken out, its
neighbours refitted on the pixels they reach, the removal kept if the
criterion of the path (SpIC_H or BIC) improves; then the moves of 7e.0,
not where a line was removed. b is bounded at 60 km/s (``B_MAX_BIS``). The
path ends when its criterion has not improved for a few steps. Every model
with the removal under SpIC_H, C also under BIC and with the bound of b of
7e.0; on the red side at S/N 100 C with the errors scaled, each scale its
own path (F29). The report is section 2 of ``design/whole_model.md``.

Usage::

    python benchmarks/holistic_step1.py [--quick] [--workers 4]
        [--experiment 7e.0-bis] [--output benchmarks/results/holistic_step1_bis.json]
        [--figures design/whole_model]

The aggregate JSON holds the summary by model and window kind and the
path of every run (no per-pixel data). About an hour of CPU in all; the
mocks and the continuum of ``estimate_auto`` are cached in ``--cache``
(a scratch directory, by default in the temporary directory of the system).
"""
import argparse
import dataclasses
import json
import os
import sys
import tempfile
import time
from multiprocessing import Pool
from pathlib import Path

# One core per process: the times are those of one core
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402
from scipy import sparse  # noqa: E402
from scipy.interpolate import BSpline  # noqa: E402
from scipy.ndimage import maximum_filter1d  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
for _p in (ROOT, ROOT / "benchmarks"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import validate_mocks as vm  # noqa: E402
from astrocook.core.atomic_data import ATOM_DATA, STANDARD_MULTIPLETS  # noqa: E402
from astrocook.core.line_detection import matched_filter_detection  # noqa: E402
from astrocook.fitting.lsf import PixelLSF  # noqa: E402
from astrocook.fitting.model_evaluation import VelocityComponent, spic  # noqa: E402
from astrocook.fitting.voigt_fitter import voigt_optical_depth_derivatives  # noqa: E402
from astrocook.mocks import generate, mean_transmission_fg08  # noqa: E402
from astrocook.mocks.generate import normalized_flux  # noqa: E402
from astrocook.mocks.physics import C_KMS, transitions  # noqa: E402
from astrocook.mocks.telluric import is_o2, telluric_optical_depth, template  # noqa: E402

# --- The plan of the experiment (row 7e.0, 3 December 2026) --------------

Z_EM = 4.5
CASE = "telluric"
#: The core of the measure and the look at the low resolution
CORE = [(snr, 45000.0, seed) for snr in (30.0, 100.0) for seed in (0, 1, 2)]
LOOK = [(30.0, 8900.0, seed) for seed in (0, 1, 2)]
#: The point where the knots are also taken at half and double the spacing
KNOT_POINT = (30.0, 45000.0)
#: The forest window (nm): Ly-a at z 4.02-4.12, about 5800 km/s, away from
#: the Ly-b/OVI emission and from the O2 gamma band
FOREST_NM = (610.0, 622.0)
#: The width of the red window (km/s) and the telluric bands it must touch
#: (nm): O2 B, O2 A, H2O
RED_WIDTH_KMS = 8000.0
TELLURIC_BANDS_NM = ((686.0, 697.0), (759.0, 772.0), (715.0, 735.0), (810.0, 835.0))
#: The step of the candidate red windows (km/s), and the margin within which
#: a line counts as inside a window (km/s)
RED_STEP_KMS = 250.0
INSIDE_MARGIN_KMS = 100.0
#: The knot spacing of the spline (km/s)
KNOTS_KMS = {"red": 2000.0, "forest": 4000.0}
#: The pixels at each edge of a window left out of the continuum metrics
#: (km/s): the spline of a lone window is free there (the windows of 7e
#: will overlap)
EDGE_KMS = 300.0
#: Lines added per step from the residuals
ADD_PER_STEP = {"red": 1, "forest": 5}
#: The cap of the steps, and the steps run past the last stop
MAX_STEPS = {"red": 40, "forest": 40}
PAST_STOP = {"red": 6, "forest": 4}
#: The path ends below this reduced chi2
CHI2_FLOOR = 0.9
#: The bounds of a line: z within Z_HALF_KMS of its seed, log N, b
Z_HALF_KMS = 50.0
LOGN_BOUNDS = (10.0, 19.0)
B_BOUNDS = (1.0, 100.0)
#: A line whose log N falls to this is dropped
LOGN_DROP = 10.05
#: The smallest b for the fine grid of the LSF (km/s): a step of 1 km/s,
#: the sub-pixel of the mocks
FINE_B_MIN = 3.0
#: Lines are seeded and added at peaks of the matched filters above these
SEED_SIGMA = 3.0
ADD_SIGMA = 2.0
#: When no peak is above ADD_SIGMA (a fit of the forest leaves none, with
#: its reduced chi2 still above 1), the path goes on with peaks above this
ADD_SIGMA_LOW = 1.0
#: A line is split at a peak of excess (the data above the model) above
#: this: an over-wide line on a blend (the model too deep between two
#: lines), a local minimum that the lines added at the absorption do not
#: leave for many steps
SPLIT_SIGMA = 4.0
#: The largest central optical depth of the halves of a split line
SPLIT_TAU0 = 2.0
#: The model below this fraction of the continuum is black: no lines are
#: added from the residuals there
BLACK = 0.05
#: Evaluations of a fit per step, and its tolerance on the relative change
#: of the chi2 (1e-5: 0.03 on a chi2 of 3000)
MAX_NFEV = 200
FTOL = 1e-5
#: The error scales of F29 (on S/N 100)
ERROR_SCALES = (0.8, 1.25)
#: Matching tolerance (km/s), as the benchmark
MATCH_KMS = vm.MATCH_KMS
#: A true line counts as detectable above this significance of its
#: equivalent width, and as present (for the spurious lines) above 1
DETECT_SIGMA = 3.0
PRESENT_SIGMA = 1.0
#: Telluric transmission below which a fitted line is on a telluric line
TELLURIC_T = vm.TELLURIC_T
#: The classes of the spurious lines: broad (b at or near its upper bound:
#: a line that does the work of the continuum) and narrow (b at or near its
#: lower bound: a single pixel, or a black telluric line)
BROAD_B = 80.0
NARROW_B = 2.0
#: Log N of the forest lines that must be found
FOREST_LOGN = 13.0
#: The doublets of the ratio test, and the significance of the test
DOUBLETS = ("CIV", "SiIV", "MgII")
DOUBLET_SIGMA = 3.0
#: Thresholds of success (row 7e.0)
THRESHOLDS = dict(
    red_bias_sigma=0.02, red_bias_vs_B=1 / 3, forest_bias_pct=3.0,
    forest_scatter_pct=3.0, red_completeness=0.9, red_spurious=0.05,
    forest_logN13=0.9, spic_window_fraction=0.8, doublets=0.9,
    red_time_s=30.0, forest_time_s=180.0, spectrum_time_s=3600.0)

#: 7e.0-bis: the upper bound of b (km/s), well below the knot spacing: a
#: FWHM of 100 km/s, a twentieth of the knots of the red side; above 99 per
#: cent of the b of the forest of the mocks (log-normal, median 25 km/s,
#: 0.15 dex) and all those of their metals (at most 35 km/s)
B_MAX_BIS = 60.0
#: The weight f of the SpIC_H (as ``criteria``)
SPIC_F = 0.5
#: Evaluations of the local refit of the removal test
LOCAL_NFEV = 60
#: The forward-backward path ends when its criterion has not improved by
#: more than CRIT_TOL for this many steps
PATIENCE = {"red": 3, "forest": 2}
CRIT_TOL = 0.1

LYA = ATOM_DATA["Ly_a"]


def _dv_kms(lam1, lam2):
    return C_KMS * np.log(np.asarray(lam1) / np.asarray(lam2))


# --- The mocks ----------------------------------------------------------

def mock_data(snr, resol, seed, cache_dir):
    """The mock of a point (whole spectrum), its true continuum, the
    continuum of ``estimate_auto`` (as the benchmark: the perturbed z_em),
    cached as npz."""
    truth, systems, _ = vm.make_robust_truth(snr, resol, Z_EM, seed, CASE)
    path = Path(cache_dir) / f"mock_{int(snr)}_{int(resol)}_{seed}.npz"
    if path.exists():
        with np.load(path) as d:
            arrays = {k: d[k] for k in d.files}
    else:
        spec = generate(truth)
        from astrocook.session import Session
        z_used, _ = vm.z_em_perturbed(snr, resol, Z_EM, seed)
        obs = generate(truth, truth_columns=False).with_properties(z_em=z_used)
        session = Session("mock", None, spec=obs)
        cont_auto = session.continuum.estimate_auto().spec.cont.value
        arrays = dict(x=spec.x.value, xmin=spec.xmin.value, xmax=spec.xmax.value,
                      y=spec.y.value, dy=spec.dy.value, cont=spec.cont.value,
                      cont_auto=np.asarray(cont_auto, dtype=float))
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(path, **arrays)
    return truth, systems, arrays


def equivalent_width_sigma(transition, comp, truth):
    """The significance of the equivalent width of one line of a
    component: sigma_EW = dlambda_pix sqrt(N_pix) / snr over N_pix = 2 FWHM
    / dv, with FWHM the instrumental and the thermal one combined (as
    ``validate_mocks.is_detectable``, for one line)."""
    ew = vm.equivalent_width_ang(transition, comp.z, comp.logN, comp.b)
    fwhm = np.hypot(C_KMS / truth.resol, 1.665 * comp.b)
    lam = ATOM_DATA[transition]["wave"] * (1 + comp.z)
    dlam_pix = lam * truth.dv_kms / C_KMS
    n_pix = max(1.0, 2 * fwhm / truth.dv_kms)
    return ew / (dlam_pix * np.sqrt(n_pix) / truth.snr)


def true_lines(truth, lo_nm, hi_nm):
    """The lines of the true components with their centre in [lo, hi] (nm):
    their observed wavelength, transition, species, component, z, log N,
    b and the significance of their equivalent width."""
    out = []
    for i, comp in enumerate(truth.components):
        for t in transitions(comp.series):
            lam = ATOM_DATA[t]["wave"] / 10.0 * (1 + comp.z)
            if lo_nm <= lam <= hi_nm:
                out.append(dict(lam=lam, transition=t, species=t.split("_")[0],
                                comp=i, z=comp.z, logN=comp.logN, b=comp.b,
                                sigma=float(equivalent_width_sigma(t, comp, truth))))
    return out


def red_window(truth, x_nm):
    """The red window of a mock, by a rule on the truth: among the windows
    of RED_WIDTH_KMS between the Ly-a emission (+1 nm rest) and the end of
    the spectrum that touch a telluric band, the one with most whole
    doublets (metal components with both lines inside it, by system first,
    then by component), the bluest on a tie. The choice is made from the
    truth: the identification is not measured here."""
    lo = (vm.LYA_NM + 1.0) * (1 + Z_EM)
    hi = float(x_nm[-1])
    width = np.exp(RED_WIDTH_KMS / C_KMS)
    margin = np.exp(INSIDE_MARGIN_KMS / C_KMS)
    starts = lo * np.exp(np.arange(0, C_KMS * np.log(hi / lo / width), RED_STEP_KMS) / C_KMS)
    metal = [(c, transitions(c.series)) for c in truth.components
             if c.series in DOUBLETS]
    best = None
    for start in starts:
        end = start * width
        if not any(start < b_hi and end > b_lo for b_lo, b_hi in TELLURIC_BANDS_NM):
            continue
        whole = {}
        for c, ts in metal:
            lams = [ATOM_DATA[t]["wave"] / 10.0 * (1 + c.z) for t in ts]
            whole.setdefault((c.series, round(c.z, 2)), []).append(
                all(start * margin <= lam <= end / margin for lam in lams))
        n_sys = sum(all(v) for v in whole.values())
        n_comp = sum(sum(v) for v in whole.values())
        key = (n_sys, n_comp, -start)
        if best is None or key > best[0]:
            best = (key, start, end)
    assert best is not None
    return float(best[1]), float(best[2]), dict(n_systems=best[0][0], n_components=best[0][1])


# --- The model of a window ----------------------------------------------

@dataclasses.dataclass
class Window:
    """The pixels of a window and what the model needs of them."""
    kind: str
    x: np.ndarray
    y: np.ndarray
    dy: np.ndarray
    cont_true: np.ndarray
    cont_auto: np.ndarray
    resol: float
    lsf: PixelLSF
    lmat: sparse.csr_matrix
    lam_fine: np.ndarray
    tell_true: np.ndarray
    inner: np.ndarray

    @classmethod
    def cut(cls, kind, arrays, lo_nm, hi_nm, truth):
        sel = (arrays["x"] >= lo_nm) & (arrays["x"] <= hi_nm)
        xmin, xmax = arrays["xmin"][sel], arrays["xmax"][sel]
        lsf = PixelLSF(xmin * 10.0, xmax * 10.0, r_min=truth.resol, r_max=truth.resol,
                       b_min=FINE_B_MIN, cache=True)
        x = arrays["x"][sel]
        v = _dv_kms(x, x[0])
        inner = (v > EDGE_KMS) & (v < v[-1] - EDGE_KMS)
        tell = np.exp(-telluric_optical_depth(x, truth.telluric))
        return cls(kind, x, arrays["y"][sel], arrays["dy"][sel], arrays["cont"][sel],
                   arrays["cont_auto"][sel], float(truth.resol), lsf,
                   lsf.matrix(float(truth.resol)), lsf.x_fine, tell, inner)

    @property
    def n(self):
        return len(self.x)


def spline_basis(x_nm, spacing_kms):
    """The cubic B-spline basis on the pixels, uniform in velocity, the
    spacing rounded to fit the window."""
    v = _dv_kms(x_nm, x_nm[0])
    n_int = max(1, int(round(v[-1] / spacing_kms)))
    inner = np.linspace(0.0, v[-1], n_int + 1)
    knots = np.concatenate([[inner[0]] * 3, inner, [inner[-1]] * 3])
    return BSpline.design_matrix(np.clip(v, 0.0, v[-1]), knots, 3).toarray()


class TelluricTemplate:
    """The optical depth of the template on the fine grid, split into O2
    and H2O, as a function of the shift (and its derivative)."""

    def __init__(self, lam_fine_ang):
        self.lam = lam_fine_ang / 10.0
        self._lam_t, self._tau_t, _ = template()

    def parts(self, shift_kms):
        lam_rest = self.lam / (1.0 + shift_kms / C_KMS)
        tau = np.interp(lam_rest, self._lam_t, self._tau_t, left=0.0, right=0.0)
        o2 = is_o2(lam_rest)
        # The template is at airmass 1.1 and PWV 2.5 mm: depth 1 is the template
        return np.where(o2, tau, 0.0), np.where(o2, 0.0, tau)

    def parts_and_derivatives(self, shift_kms, h=0.05):
        o2, h2o = self.parts(shift_kms)
        o2p, h2op = self.parts(shift_kms + h)
        o2m, h2om = self.parts(shift_kms - h)
        return o2, h2o, (o2p - o2m) / (2 * h), (h2op - h2om) / (2 * h)

    def present(self):
        o2, h2o = self.parts(0.0)
        return bool(o2.max() > 1e-3), bool(h2o.max() > 1e-3)


class JointModel:
    """The model of a window: the continuum (fixed, or a spline), the lines
    (Ly-a, z log N b each), the telluric depths and shift, and the prior on
    the mean transmission (forest, model D)."""

    def __init__(self, win, cont="spline", knots_kms=None, telluric=True, prior=None):
        self.win = win
        self.cont_mode = cont
        if cont == "spline":
            self.basis = spline_basis(win.x, knots_kms)
            self.n_c = self.basis.shape[1]
        else:
            self.fixed = win.cont_true if cont == "true" else win.cont_auto
            self.n_c = 0
        self.tpl = TelluricTemplate(win.lam_fine)
        self.has_o2, self.has_h2o = self.tpl.present()
        self.telluric = telluric and (self.has_o2 or self.has_h2o)
        self.n_t = 3 if self.telluric else 0
        self.prior = prior  # (Fbar, sigma) or None
        self.lam0 = np.array([LYA["wave"]])
        self.f = np.array([LYA["f"]])
        self.gamma = np.array([LYA["gamma"]])

    # parameters: [z, logN, b] * n_lines + spline + [a_O2, a_H2O, shift]
    def split(self, p, n_lines):
        lines = p[:3 * n_lines].reshape(n_lines, 3)
        c = p[3 * n_lines:3 * n_lines + self.n_c]
        t = p[3 * n_lines + self.n_c:]
        return lines, c, t

    def continuum(self, c):
        return self.basis @ c if self.cont_mode == "spline" else self.fixed

    def tau_tell(self, t):
        if not self.telluric:
            return np.zeros_like(self.win.lam_fine), None
        o2, h2o, do2, dh2o = self.tpl.parts_and_derivatives(t[2])
        tau = t[0] * o2 + t[1] * h2o
        return tau, (o2, h2o, t[0] * do2 + t[1] * dh2o)

    def evaluate(self, p, n_lines, jac=True):
        """The model on the pixels, and its Jacobian (pixels x parameters)."""
        win = self.win
        lines, c, t = self.split(p, n_lines)
        n_fine = len(win.lam_fine)
        tau = np.zeros(n_fine)
        out = None
        if n_lines:
            out = voigt_optical_depth_derivatives(
                win.lam_fine, np.repeat(self.lam0, n_lines), np.repeat(self.f, n_lines),
                np.repeat(self.gamma, n_lines), lines[:, 0], 10 ** lines[:, 1], lines[:, 2])
            if out is not None:
                tau += out[0]
        tt, dtt = self.tau_tell(t)
        tau += tt
        trans = np.exp(-tau)
        flux = win.lmat @ trans
        s = self.continuum(c)
        model = s * flux
        if not jac:
            return model, None
        cols = []
        if n_lines:
            if out is not None:
                _, idx, line, d_z, d_logn, d_b = out
                rows = np.tile(idx, 3)
                cidx = np.concatenate([3 * line, 3 * line + 1, 3 * line + 2])
                vals = -trans[rows] * np.concatenate([d_z, d_logn, d_b])
                g = sparse.csr_matrix((vals, (rows, cidx)), shape=(n_fine, 3 * n_lines))
                cols.append((win.lmat @ g).toarray() * s[:, None])
            else:
                cols.append(np.zeros((win.n, 3 * n_lines)))
        if self.n_c:
            cols.append(self.basis * flux[:, None])
        if self.telluric:
            o2, h2o, dshift = dtt
            dt = np.column_stack([win.lmat @ (-trans * o2), win.lmat @ (-trans * h2o),
                                  win.lmat @ (-trans * dshift)])
            cols.append(dt * s[:, None])
        return model, np.hstack(cols) if cols else np.zeros((win.n, 0))

    def residuals_and_jac(self, p, n_lines, scale=1.0):
        model, jm = self.evaluate(p, n_lines)
        r = (self.win.y - model) / (self.win.dy * scale)
        j = -jm / (self.win.dy * scale)[:, None]
        if self.prior is not None and self.n_c:
            fbar, sig = self.prior
            _, c, _ = self.split(p, n_lines)
            s = self.continuum(c)
            ratio = self.win.y / s
            rp = (np.mean(ratio) - fbar) / sig
            jp = np.zeros(len(p))
            jp[3 * n_lines:3 * n_lines + self.n_c] = (
                np.mean((-self.win.y / s ** 2)[:, None] * self.basis, axis=0) / sig)
            r = np.append(r, rp)
            j = np.vstack([j, jp])
        return r, j

    def line_r(self, p, n_lines, scale=1.0):
        """R_a of the SpIC of each line: sum_i (1 - I_a,i) / sigma_i over
        the pixels, I_a the normalised profile of the line alone (the LSF
        conserves the sum, so it is taken on the fine grid with the weights
        of the LSF), sigma the error of the normalised flux."""
        win = self.win
        lines, c, _ = self.split(p, n_lines)
        if not n_lines:
            return np.zeros(0)
        s = self.continuum(c)
        w = win.lmat.T @ (s / (win.dy * scale))
        out = voigt_optical_depth_derivatives(
            win.lam_fine, np.repeat(self.lam0, n_lines), np.repeat(self.f, n_lines),
            np.repeat(self.gamma, n_lines), lines[:, 0], 10 ** lines[:, 1], lines[:, 2])
        if out is None:
            return np.zeros(n_lines)
        _, idx, line, d_z, d_logn, _ = out
        tau_s = d_logn / np.log(10.0)
        return np.bincount(line, weights=w[idx] * (1.0 - np.exp(-tau_s)), minlength=n_lines)


# --- The procedure ------------------------------------------------------

def peaks(win, flux_norm, err_norm, sigma, exclude_nm=()):
    """The peaks of the matched filters (no multiplet) above ``sigma``:
    wavelength, significance, b of the best filter, depth; strongest
    first."""
    det = matched_filter_detection(win.x, flux_norm, err_norm, win.resol, multiplets=(),
                                   line_sigma=sigma)
    best = det.max_significance
    best = np.where(np.isfinite(best), best, -np.inf)
    which = np.argmax(np.where(np.isfinite(det.significance), det.significance, -np.inf), axis=0)
    fwhm_pix = max(1, int(round(C_KMS / win.resol / np.median(np.abs(np.diff(_dv_kms(win.x, win.x[0])))))))
    is_peak = (best == maximum_filter1d(best, 2 * fwhm_pix + 1)) & (best > sigma)
    idx = np.flatnonzero(is_peak)
    idx = idx[np.argsort(-best[idx])]
    return [dict(i=int(i), lam=float(win.x[i]), sig=float(best[i]), b=float(det.b_kms[which[i]]),
                 depth=float(np.clip(np.nan_to_num(1 - flux_norm[i], nan=0.95), 0.02, 0.95)))
            for i in idx]


def seed_line(pk, resol, b_max=None):
    """z, log N, b of a Ly-a seeded at a peak: the central optical depth
    from the depth, undoing the dilution of the instrumental profile for a
    thin Gaussian line (b not above b_max, 7e.0-bis)."""
    b = min(pk["b"], b_max) if b_max is not None else pk["b"]
    sig_inst = C_KMS / resol / 2.3548
    sig_tot = np.sqrt(b ** 2 / 2 + sig_inst ** 2)
    tau0 = -np.log(1 - pk["depth"]) * np.sqrt(2) * sig_tot / b
    n_col = tau0 * b / (1.4974e-15 * LYA["f"] * LYA["wave"])
    z = pk["lam"] * 10.0 / LYA["wave"] - 1
    return [z, float(np.clip(np.log10(n_col), 11.0, 18.0)), float(np.clip(b, 2.0, 80.0))]


def strongest_line(model, lines, lam_nm):
    """The index of the line with the largest optical depth at ``lam_nm``."""
    if not lines:
        return None
    arr = np.asarray(lines)
    out = voigt_optical_depth_derivatives(
        np.array([lam_nm * 10.0]), np.repeat(model.lam0, len(arr)),
        np.repeat(model.f, len(arr)), np.repeat(model.gamma, len(arr)),
        arr[:, 0], 10 ** arr[:, 1], arr[:, 2])
    if out is None:
        return None
    _, _, line, _, d_logn, _ = out
    return int(line[np.argmax(d_logn)])


def split_line(line, resol):
    """A line split in two: at -+ 0.8 b from its centre, each with half its
    column and 0.6 its b (two lines whose sum has about its width), but not
    narrower than the instrumental profile and not saturated at the start
    (a central optical depth of at most SPLIT_TAU0: a saturated line split
    in two saturated halves, again and again, made a comb of narrow black
    lines that kept black a trough with 10 per cent transmission); the fit
    raises the columns where the data want them."""
    z, logn, b = line
    dz = 0.8 * b / C_KMS * (1 + z)
    b_inst = C_KMS / resol / 1.665
    b_new = max(0.6 * b, b_inst, B_BOUNDS[0] + 1.0)
    n_max = SPLIT_TAU0 * b_new / (1.4974e-15 * LYA["f"] * LYA["wave"])
    logn_new = min(logn - 0.3, float(np.log10(n_max)))
    return [[z - dz, logn_new, b_new], [z + dz, logn_new, b_new]]


def start_continuum(model, win):
    """The starting continuum: the spline fitted to the flux with an
    asymmetric clipping (below 2 sigma and above 3 sigma rejected), or the
    fixed one."""
    if model.cont_mode != "spline":
        return np.zeros(0)
    keep = np.isfinite(win.y)
    c = np.linalg.lstsq(model.basis[keep], win.y[keep], rcond=None)[0]
    for _ in range(10):
        s = model.basis @ c
        r = (win.y - s) / win.dy
        new = (r > -2.0) & (r < 3.0)
        if np.array_equal(new, keep) or new.sum() < model.n_c + 5:
            break
        keep = new
        c = np.linalg.lstsq(model.basis[keep], win.y[keep], rcond=None)[0]
    return c


def start_telluric(model, win, c0):
    """The starting continuum and telluric depths, fitted together without
    lines, the absorption below 3 sigma clipped (three passes)."""
    if not model.telluric:
        return c0, np.zeros(0)
    p = np.concatenate([c0, [1.0, 1.0, 0.0]])
    lo = np.concatenate([np.full(model.n_c, -np.inf), [0.0, 0.0, -10.0]])
    hi = np.concatenate([np.full(model.n_c, np.inf), [20.0, 20.0, 10.0]])
    keep = np.ones(win.n, dtype=bool)
    for _ in range(3):
        def fun(q, keep=keep):
            r, j = model.residuals_and_jac(q, 0)
            return r[:win.n][keep]

        def jac(q, keep=keep):
            r, j = model.residuals_and_jac(q, 0)
            return j[:win.n][keep]
        p = least_squares(fun, p, jac=jac, bounds=(lo, hi), x_scale="jac", max_nfev=40).x
        r, _ = model.residuals_and_jac(p, 0)
        keep = r[:win.n] > -3.0
    return p[:model.n_c], p[model.n_c:]


def bounds_for(model, lines_bounds):
    lo = [b[0] for b in lines_bounds]
    hi = [b[1] for b in lines_bounds]
    lo = np.concatenate([np.ravel(lo) if lo else [], np.full(model.n_c, -np.inf),
                         [0.0, 0.0, -10.0][:model.n_t]])
    hi = np.concatenate([np.ravel(hi) if hi else [], np.full(model.n_c, np.inf),
                         [20.0, 20.0, 10.0][:model.n_t]])
    return lo, hi


def line_bounds(z_seed, b_max=None):
    dz = Z_HALF_KMS / C_KMS * (1 + z_seed)
    b_hi = B_BOUNDS[1] if b_max is None else b_max
    return ([z_seed - dz, LOGN_BOUNDS[0], B_BOUNDS[0]], [z_seed + dz, LOGN_BOUNDS[1], b_hi])


def fit_step(model, p, lb, n_lines):
    lo, hi = bounds_for(model, lb)
    p = np.clip(p, lo, hi)
    cache = {}

    def both(q):
        key = q.tobytes()
        if key not in cache:
            cache.clear()
            cache[key] = model.residuals_and_jac(q, n_lines)
        return cache[key]
    res = least_squares(lambda q: both(q)[0], p, jac=lambda q: both(q)[1],
                        bounds=(lo, hi), x_scale="jac", max_nfev=MAX_NFEV, method="trf",
                        ftol=FTOL)
    return res.x, res.jac, int(res.nfev)


def run_window(win, model, truth, prior_lines, record_errors):
    """The path of one model on one window: the steps with their numbers
    and the state (lines, continuum) at each step."""
    t0 = time.process_time()
    kind = win.kind
    c0 = start_continuum(model, win)
    c0, t_par = start_telluric(model, win, c0)
    p_tail = np.concatenate([c0, t_par])
    # Seeds on the flux normalised by the starting model without lines
    m0, _ = model.evaluate(np.concatenate([[], p_tail]), 0, jac=False)
    with np.errstate(divide="ignore", invalid="ignore"):
        ok = m0 > BLACK * model.continuum(c0)
        seeds = [seed_line(pk, win.resol) for pk in
                 peaks(win, np.where(ok, win.y / m0, np.nan),
                       np.where(ok, win.dy / m0, np.nan), SEED_SIGMA)]
    lines = list(seeds)
    # Where each line comes from: the seeds (0) or the step that added it
    origin = [0] * len(seeds)
    lb = [line_bounds(s[0]) for s in lines]
    steps = []
    n_pix = win.n
    n_moves = {"add": 0, "split": 0}
    for step in range(MAX_STEPS[kind] + 1):
        n_lines = len(lines)
        p = np.concatenate([np.ravel(lines) if lines else [], p_tail])
        p, jac, nfev = fit_step(model, p, lb, n_lines)
        lp, c, t = model.split(p, n_lines)
        # Drop the lines whose column fell to the lower bound, and refit
        drop = lp[:, 1] <= LOGN_DROP if n_lines else np.zeros(0, bool)
        if np.any(drop):
            keep = ~drop
            lines = [list(v) for v in lp[keep]]
            lb = [b for b, k in zip(lb, keep, strict=True) if k]
            origin = [o for o, k in zip(origin, keep, strict=True) if k]
            n_lines = len(lines)
            p = np.concatenate([np.ravel(lines) if lines else [], c, t])
            p, jac, nfev2 = fit_step(model, p, lb, n_lines)
            nfev += nfev2
            lp, c, t = model.split(p, n_lines)
        lines = [list(v) for v in lp]
        p_tail = np.concatenate([c, t])
        model_flux, _ = model.evaluate(p, n_lines, jac=False)
        resid = (win.y - model_flux) / win.dy
        chi2 = float(np.sum(resid ** 2))
        k = 3 * n_lines + model.n_c + model.n_t
        # z errors of the lines (for the doublets), from the Jacobian
        jj = jac[:n_pix]
        try:
            cov = np.linalg.pinv(jj.T @ jj)
            z_err = np.sqrt(np.clip(np.diag(cov)[0:3 * n_lines:3], 0, None))
        except np.linalg.LinAlgError:
            z_err = np.full(n_lines, np.nan)
        rec = dict(step=step, n_lines=n_lines, k=k, chi2=chi2, nu=n_pix - k,
                   time=time.process_time() - t0,
                   nfev=nfev, n_dropped=int(np.sum(drop)), origin=list(origin),
                   moves=dict(n_moves),
                   lines=lp.tolist(), z_err=z_err.tolist(),
                   cont=model.continuum(c), tell=t.tolist(),
                   r_lines={1.0: model.line_r(p, n_lines).tolist()})
        for s in (ERROR_SCALES if record_errors else ()):
            rec["r_lines"][s] = model.line_r(p, n_lines, scale=s).tolist()
        steps.append(rec)
        if chi2 / max(n_pix - k, 1) < CHI2_FLOOR:
            break
        if _stops_passed(steps, model, n_pix, record_errors, PAST_STOP[kind]):
            break
        if step == MAX_STEPS[kind]:
            break
        # Lines from the residuals: the peaks of absorption on the data over
        # the model (a new line there) and the peaks of excess (the data above
        # the model: the line that absorbs most there is split in two), the
        # most significant first (the pixels where the model is nearly black
        # carry no information)
        # Matched filters on the residuals over the continuum (also where
        # the model is black); the depth of a new line over the model
        s_c = model.continuum(c)
        res_c = (win.y - model_flux) / s_c
        err_c = win.dy / s_c
        # (no line is added where the model is black: it cannot go deeper)
        lit = model_flux > BLACK * s_c
        with np.errstate(divide="ignore", invalid="ignore"):
            depth = np.where(lit, 1 - win.y / model_flux, 0.95)
        add_pks = peaks(win, np.where(lit, 1.0 + res_c, np.nan), err_c, ADD_SIGMA)
        if not add_pks:
            # Past the stop: the path goes on with the lesser peaks
            add_pks = peaks(win, np.where(lit, 1.0 + res_c, np.nan), err_c, ADD_SIGMA_LOW)
        moves = [("add", dict(pk, depth=float(np.clip(depth[pk["i"]], 0.02, 0.95))))
                 for pk in add_pks]
        moves += [("split", pk) for pk in peaks(win, 1.0 - res_c, err_c, SPLIT_SIGMA)]
        moves.sort(key=lambda m: -m[1]["sig"])
        added = []
        split = set()
        min_sep = 2 * C_KMS / win.resol
        for what, pk in moves:
            if len(added) >= ADD_PER_STEP[kind]:
                break
            if not all(abs(_dv_kms(pk["lam"], a)) > min_sep for a in added):
                continue
            if what == "add":
                new_lines = [seed_line(pk, win.resol)]
            else:
                j = strongest_line(model, lines, pk["lam"])
                if j is None or j in split:
                    continue
                split.add(j)
                new_lines = split_line(lines[j], win.resol)
                lines[j] = new_lines.pop(0)
                lb[j] = line_bounds(lines[j][0])
                origin[j] = step + 1
            added.append(pk["lam"])
            for new in new_lines:
                lines.append(new)
                lb.append(line_bounds(new[0]))
                origin.append(step + 1)
            n_moves[what] += 1
        if not added:
            break
    return steps, len(seeds)


# --- 7e.0-bis: the forward-backward path ---------------------------------
#
# The two moves that 7e.0 lacked (row 7e.0-bis, Guido, 3 December 2026):
# a move that removes lines, at each step after the fit, under the
# criterion of the path (SpIC_H or BIC), the seeds included; and b bounded
# well below the knot spacing. The path of 7e.0 (``run_window``) is kept as
# it was, for its numbers in section 1 of ``design/whole_model.md``.

def line_penalty(crit, r_lines, n_pix):
    """What one line (3 free parameters) costs in the criterion: SpIC_H
    (f = 1/2, R_a of the line bounded below by k + 2, as ``spic``) or BIC
    (3 ln N). The chi2 of the window must fall by more than this for the
    line to stay."""
    k = 3
    if crit == "bic":
        return np.full(len(r_lines), k * np.log(n_pix))
    r = np.maximum(np.asarray(r_lines, dtype=float), k + 2.0)
    return 2 * SPIC_F * k * r / (r - k - 1) + (1 - SPIC_F) * k * np.log(r)


def _line_tau(model, lam_fine, lines):
    if not len(lines):
        return None
    arr = np.asarray(lines)
    n = len(arr)
    return voigt_optical_depth_derivatives(
        lam_fine, np.repeat(model.lam0, n), np.repeat(model.f, n), np.repeat(model.gamma, n),
        arr[:, 0], 10 ** arr[:, 1], arr[:, 2])


def removal_tests(model, p, n_lines, lb, crit):
    """Each line tested for removal: the line taken out and its neighbours
    (the lines whose profiles overlap its own) refitted on the pixels they
    reach, the rest of the model (the other lines, the continuum, the
    tellurics) fixed; the change of the criterion is the change of the chi2
    on those pixels less the cost of the line (``line_penalty``). Returns,
    for each line, (delta criterion, the line, its neighbours, their
    refitted parameters), the most favourable first. The local refit is an
    upper bound of the chi2 of the full refit (which also moves the
    continuum and the far lines), so a removal it accepts is accepted by
    the full fit too, within the tolerance of the fits."""
    win = model.win
    lines, c, t = model.split(p, n_lines)
    if not n_lines:
        return []
    s = model.continuum(c)
    out = _line_tau(model, win.lam_fine, lines)
    tt, _ = model.tau_tell(t)
    if out is None:
        return []
    tau_lines, idx, line, _, d_logn, _ = out
    tau_each = d_logn / np.log(10.0)
    tau_all = tau_lines + tt
    model_flux = s * (win.lmat @ np.exp(-tau_all))
    chi2_pix = ((win.y - model_flux) / win.dy) ** 2
    pen = line_penalty(crit, model.line_r(p, n_lines), win.n)
    v_pix = _dv_kms(win.x, win.x[0])
    v_line = _dv_kms(LYA["wave"] / 10.0 * (1 + lines[:, 0]), win.x[0])
    fwhm = C_KMS / win.resol
    reach = 3 * lines[:, 2] + fwhm
    n_fine = len(win.lam_fine)
    tests = []
    for j in range(n_lines):
        free = [i for i in range(n_lines) if i != j
                and abs(v_line[i] - v_line[j]) <= reach[i] + reach[j]]
        group = [*free, j]
        lo_v = min(v_line[i] - reach[i] for i in group)
        hi_v = max(v_line[i] + reach[i] for i in group)
        rows = np.flatnonzero((v_pix >= lo_v) & (v_pix <= hi_v))
        if not rows.size:
            tests.append((-pen[j], j, [], np.zeros((0, 3))))
            continue
        lmat = win.lmat[rows]
        cols = np.unique(lmat.indices)
        lmat = lmat[:, cols]
        lam_loc = win.lam_fine[cols]
        mask = np.isin(line, group)
        tau_g = np.bincount(idx[mask], weights=tau_each[mask], minlength=n_fine)
        bg = (tau_all - tau_g)[cols]
        y, dy, s_loc = win.y[rows], win.dy[rows], s[rows]
        chi2_cur = float(np.sum(chi2_pix[rows]))
        if not free:
            m = s_loc * (lmat @ np.exp(-bg))
            tests.append((float(np.sum(((y - m) / dy) ** 2)) - chi2_cur - pen[j], j, [],
                          np.zeros((0, 3))))
            continue
        nf = len(free)

        def resid(q, nf=nf, lam_loc=lam_loc, bg=bg, lmat=lmat, y=y, dy=dy, s_loc=s_loc):
            o = _line_tau(model, lam_loc, q.reshape(nf, 3))
            tau = bg + (o[0] if o is not None else 0.0)
            trans = np.exp(-tau)
            m = s_loc * (lmat @ trans)
            r = (y - m) / dy
            if o is None:
                return r, np.zeros((len(y), 3 * nf))
            _, ii, ll, dz_, dn_, db_ = o
            rr = np.tile(ii, 3)
            cc = np.concatenate([3 * ll, 3 * ll + 1, 3 * ll + 2])
            g = sparse.csr_matrix((-trans[rr] * np.concatenate([dz_, dn_, db_]), (rr, cc)),
                                  shape=(len(lam_loc), 3 * nf))
            jm = (lmat @ g).toarray() * s_loc[:, None]
            return r, -jm / dy[:, None]

        q0 = lines[free].ravel()
        lo = np.ravel([lb[i][0] for i in free])
        hi = np.ravel([lb[i][1] for i in free])
        q0 = np.clip(q0, lo, hi)
        cache = {}

        def both(q, cache=cache, resid=resid):
            key = q.tobytes()
            if key not in cache:
                cache.clear()
                cache[key] = resid(q)
            return cache[key]
        res = least_squares(lambda q, both=both: both(q)[0], q0,
                            jac=lambda q, both=both: both(q)[1], bounds=(lo, hi),
                            x_scale="jac", max_nfev=LOCAL_NFEV, method="trf", ftol=FTOL)
        chi2_new = float(np.sum(res.fun ** 2))
        tests.append((chi2_new - chi2_cur - pen[j], j, free, res.x.reshape(nf, 3)))
    tests.sort(key=lambda x: x[0])
    return tests


def run_window_bis(win, model, crit, b_max):
    """The forward-backward path of one model on one window (7e.0-bis): at
    each step a fit of everything (recorded), the removal move (each line
    tested, the removals that improve the criterion ``crit`` kept, the most
    favourable first and none whose neighbours a kept removal has moved; a
    fit of everything again, recorded), then the moves of 7e.0 from the
    residuals (lines added, lines split), not where a line was removed
    before. The path ends when the criterion has not improved for PATIENCE
    steps, when nothing is left to add, or at the cap of the steps."""
    t0 = time.process_time()
    kind = win.kind
    c0 = start_continuum(model, win)
    c0, t_par = start_telluric(model, win, c0)
    p_tail = np.concatenate([c0, t_par])
    m0, _ = model.evaluate(np.concatenate([[], p_tail]), 0, jac=False)
    with np.errstate(divide="ignore", invalid="ignore"):
        ok = m0 > BLACK * model.continuum(c0)
        seeds = [seed_line(pk, win.resol, b_max) for pk in
                 peaks(win, np.where(ok, win.y / m0, np.nan),
                       np.where(ok, win.dy / m0, np.nan), SEED_SIGMA)]
    lines = list(seeds)
    origin = [0] * len(seeds)
    lb = [line_bounds(s[0], b_max) for s in lines]
    steps = []
    n_pix = win.n
    n_moves = {"add": 0, "split": 0, "remove": 0, "remove_seed": 0}
    removed_at = []  # wavelengths (nm) of the removed lines: not added again
    min_sep = 2 * C_KMS / win.resol
    best, stale = np.inf, 0

    def fit_and_record(lines, lb, origin, phase, step):
        n_lines = len(lines)
        p = np.concatenate([np.ravel(lines) if lines else [], p_tail])
        p, jac, nfev = fit_step(model, p, lb, n_lines)
        lp, c, t = model.split(p, n_lines)
        drop = lp[:, 1] <= LOGN_DROP if n_lines else np.zeros(0, bool)
        if np.any(drop):
            keep = ~drop
            lb = [b for b, k in zip(lb, keep, strict=True) if k]
            origin = [o for o, k in zip(origin, keep, strict=True) if k]
            n_lines = int(keep.sum())
            p = np.concatenate([lp[keep].ravel(), c, t])
            p, jac, nfev2 = fit_step(model, p, lb, n_lines)
            nfev += nfev2
            lp, c, t = model.split(p, n_lines)
        model_flux, _ = model.evaluate(p, n_lines, jac=False)
        chi2 = float(np.sum(((win.y - model_flux) / win.dy) ** 2))
        k = 3 * n_lines + model.n_c + model.n_t
        try:
            cov = np.linalg.pinv(jac[:n_pix].T @ jac[:n_pix])
            z_err = np.sqrt(np.clip(np.diag(cov)[0:3 * n_lines:3], 0, None))
        except np.linalg.LinAlgError:
            z_err = np.full(n_lines, np.nan)
        rec = dict(step=step, phase=phase, n_lines=n_lines, k=k, chi2=chi2, nu=n_pix - k,
                   time=time.process_time() - t0, nfev=nfev, n_dropped=int(np.sum(drop)),
                   origin=list(origin), moves=dict(n_moves), lines=lp.tolist(),
                   z_err=z_err.tolist(), cont=model.continuum(c), tell=t.tolist(),
                   r_lines={1.0: model.line_r(p, n_lines).tolist()})
        steps.append(rec)
        return [list(v) for v in lp], lb, origin, p, np.concatenate([c, t]), model_flux

    for step in range(MAX_STEPS[kind] + 1):
        lines, lb, origin, p, p_tail, model_flux = fit_and_record(lines, lb, origin, "add", step)
        # The removal move
        tests = removal_tests(model, p, len(lines), lb, crit)
        touched, gone, new_par = set(), [], {}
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
            for j in gone:
                removed_at.append(LYA["wave"] / 10.0 * (1 + lines[j][0]))
                n_moves["remove"] += 1
                n_moves["remove_seed"] += origin[j] == 0
            keep = [i for i in range(len(lines)) if i not in set(gone)]
            lines = [new_par.get(i, lines[i]) for i in keep]
            lb = [lb[i] for i in keep]
            origin = [origin[i] for i in keep]
            lines, lb, origin, p, p_tail, model_flux = fit_and_record(
                lines, lb, origin, "remove", step)
        value = criteria(steps[-1], model, n_pix)[crit]
        if value < best - CRIT_TOL:
            best, stale = value, 0
        else:
            stale += 1
        if stale >= PATIENCE[kind] or step == MAX_STEPS[kind]:
            break
        # The moves of 7e.0 from the residuals, not where a line was removed
        c = p_tail[:model.n_c]
        s_c = model.continuum(c)
        res_c = (win.y - model_flux) / s_c
        err_c = win.dy / s_c
        lit = model_flux > BLACK * s_c
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            depth = np.where(lit, 1 - win.y / model_flux, 0.95)

        def free_of_removed(pk):
            return all(abs(_dv_kms(pk["lam"], r)) > min_sep for r in removed_at)
        add_pks = [pk for pk in peaks(win, np.where(lit, 1.0 + res_c, np.nan), err_c, ADD_SIGMA)
                   if free_of_removed(pk)]
        if not add_pks:
            add_pks = [pk for pk in peaks(win, np.where(lit, 1.0 + res_c, np.nan), err_c,
                                          ADD_SIGMA_LOW) if free_of_removed(pk)]
        moves = [("add", dict(pk, depth=float(np.clip(depth[pk["i"]], 0.02, 0.95))))
                 for pk in add_pks]
        moves += [("split", pk) for pk in peaks(win, 1.0 - res_c, err_c, SPLIT_SIGMA)]
        moves.sort(key=lambda m: -m[1]["sig"])
        added, split = [], set()
        for what, pk in moves:
            if len(added) >= ADD_PER_STEP[kind]:
                break
            if not all(abs(_dv_kms(pk["lam"], a)) > min_sep for a in added):
                continue
            if what == "add":
                new_lines = [seed_line(pk, win.resol, b_max)]
            else:
                j = strongest_line(model, lines, pk["lam"])
                if j is None or j in split:
                    continue
                split.add(j)
                new_lines = split_line(lines[j], win.resol)
                lines[j] = new_lines.pop(0)
                lb[j] = line_bounds(lines[j][0], b_max)
                origin[j] = step + 1
            added.append(pk["lam"])
            for new in new_lines:
                lines.append(new)
                lb.append(line_bounds(new[0], b_max))
                origin.append(step + 1)
            n_moves[what] += 1
        if not added:
            break
    return steps, len(seeds)


# --- The criteria and the stop rules ------------------------------------

def criteria(rec, model, n_pix, scale=1.0):
    """chi2, SpIC_H, AIC, BIC of a step, with the errors scaled by
    ``scale``. The spline and the telluric depths are one velocity
    component of the SpIC with R the number of pixels (the same at every
    step: they do not move the minimum)."""
    chi2 = rec["chi2"] / scale ** 2
    r = rec["r_lines"][scale]
    terms = [VelocityComponent([str(i)], 3, ri / 1.0) for i, ri in enumerate(r)]
    k_other = model.n_c + model.n_t
    if k_other:
        terms.append(VelocityComponent(["continuum"], k_other, float(n_pix)))
    k = rec["k"]
    nu = max(n_pix - k, 1)
    return dict(chi2=chi2, chi2_nu=chi2 / nu, nu=nu, chi2_n=chi2 / n_pix,
                spic=spic(chi2, terms, 0.5),
                aic=chi2 + 2 * k, bic=chi2 + k * np.log(n_pix))


def stop_indices(steps, model, n_pix, scale=1.0):
    """The step chosen by each stop rule (None if not reached)."""
    cr = [criteria(r, model, n_pix, scale) for r in steps]
    out = {name: int(np.argmin([c[name] for c in cr])) for name in ("spic", "aic", "bic")}
    chi_ok = [i for i, c in enumerate(cr) if c["chi2_nu"] <= 1 + 2 * np.sqrt(2 / c["nu"])]
    out["chi2"] = chi_ok[0] if chi_ok else None
    # The same on chi2 / N: every free parameter counted in nu is too many
    # where the lines are blended or saturated (the forest)
    n_ok = [i for i, c in enumerate(cr) if c["chi2_n"] <= 1 + 2 * np.sqrt(2 / n_pix)]
    out["chi2_n"] = n_ok[0] if n_ok else None
    return out, cr


def _stops_passed(steps, model, n_pix, record_errors, past):
    scales = (1.0, *ERROR_SCALES) if record_errors else (1.0,)
    last = len(steps) - 1
    for s in scales:
        idx, _ = stop_indices(steps, model, n_pix, s)
        for i in idx.values():
            if i is None or last - i < past:
                return False
    return True


# --- The metrics --------------------------------------------------------

def continuum_bias(win, cont):
    """The median per pixel of the continuum against the true one, in %
    and in sigma of the pixel, on the inner pixels."""
    m = win.inner
    return dict(pct=float(np.median((cont[m] / win.cont_true[m] - 1) * 100)),
                sigma=float(np.median((cont[m] - win.cont_true[m]) / win.dy[m])))


def line_metrics(win, rec, truth_lines):
    """The fitted lines against the true ones (MATCH_KMS)."""
    lam_fit = np.array([LYA["wave"] / 10.0 * (1 + ln[0]) for ln in rec["lines"]])
    tl = [t for t in truth_lines
          if win.x[0] * np.exp(INSIDE_MARGIN_KMS / C_KMS) <= t["lam"]
          <= win.x[-1] * np.exp(-INSIDE_MARGIN_KMS / C_KMS)]
    lam_true = np.array([t["lam"] for t in truth_lines if t["sigma"] >= PRESENT_SIGMA])

    def near(lam, arr):
        return arr.size > 0 and np.min(np.abs(_dv_kms(arr, lam))) <= MATCH_KMS

    det = [t for t in tl if t["sigma"] >= DETECT_SIGMA]
    found = [near(t["lam"], lam_fit) for t in det]
    inside = (lam_fit >= win.x[0]) & (lam_fit <= win.x[-1])
    tell_at = np.interp(lam_fit, win.x, win.tell_true)
    matched = np.array([near(lam, lam_true) for lam in lam_fit], dtype=bool)
    on_tell = (~matched) & (tell_at < TELLURIC_T) & inside
    spurious = (~matched) & inside
    orig = np.asarray(rec["origin"], dtype=int)
    b_fit = np.array([ln[2] for ln in rec["lines"]])
    broad = b_fit >= BROAD_B
    narrow = b_fit <= NARROW_B
    out = dict(n_fit=int(inside.sum()), n_true_det=len(det),
               n_spurious_seed=int(np.sum(spurious & (orig == 0))),
               n_spurious_broad=int(np.sum(spurious & broad)),
               n_spurious_narrow=int(np.sum(spurious & narrow & ~broad)),
               n_spurious_tell=int(np.sum(on_tell)),
               n_found=int(np.sum(found)), n_spurious=int(spurious.sum()),
               n_on_telluric=int(on_tell.sum()))
    out["completeness"] = out["n_found"] / len(det) if det else None
    out["spurious_frac"] = out["n_spurious"] / out["n_fit"] if out["n_fit"] else 0.0
    strong = [t for t in tl if t["logN"] >= FOREST_LOGN and t["species"] == "Ly"]
    if strong:
        out["n_logN13"] = len(strong)
        out["found_logN13"] = float(np.mean([near(t["lam"], lam_fit) for t in strong]))
    return out


def doublet_metrics(rec, truth, truth_lines, win):
    """The doublets from the fitted wavelengths: a pair of fitted lines
    whose wavelengths have the ratio of a doublet, the redshifts of its two
    lines within DOUBLET_SIGMA of their errors. Against the truth: the true
    doublets (components with both lines inside and both matched by a
    fitted line) found as a pair, and the false pairs (no true component of
    the species within MATCH_KMS)."""
    lam_fit = np.array([LYA["wave"] * (1 + ln[0]) for ln in rec["lines"]])  # Angstrom
    err_v = np.array(rec["z_err"]) / (1 + np.array([ln[0] for ln in rec["lines"]])) * C_KMS
    pairs = []
    for sp in DOUBLETS:
        t1, t2 = STANDARD_MULTIPLETS[sp]
        w1, w2 = ATOM_DATA[t1]["wave"], ATOM_DATA[t2]["wave"]
        for i in range(len(lam_fit)):
            for j in range(len(lam_fit)):
                if i == j:
                    continue
                dv = _dv_kms(lam_fit[j] / w2, lam_fit[i] / w1)
                sig = np.hypot(err_v[i], err_v[j])
                if np.isfinite(sig) and abs(dv) <= DOUBLET_SIGMA * max(sig, 1e-3):
                    pairs.append((sp, i, j, lam_fit[i] / w1 - 1))
    comps = truth.components
    false = 0
    for sp, _, _, z in pairs:
        if not any(c.series == sp and abs(z - c.z) / (1 + c.z) * C_KMS <= MATCH_KMS
                   for c in comps):
            false += 1
    # True doublets with both lines fitted
    lo = win.x[0] * np.exp(INSIDE_MARGIN_KMS / C_KMS) * 10
    hi = win.x[-1] * np.exp(-INSIDE_MARGIN_KMS / C_KMS) * 10
    both, found = 0, 0
    for ci, c in enumerate(comps):
        if c.series not in DOUBLETS:
            continue
        t1, t2 = STANDARD_MULTIPLETS[c.series]
        l1, l2 = ATOM_DATA[t1]["wave"] * (1 + c.z), ATOM_DATA[t2]["wave"] * (1 + c.z)
        if not (lo <= l1 <= hi and lo <= l2 <= hi) or not len(lam_fit):
            continue
        d1 = np.abs(_dv_kms(lam_fit, l1))
        d2 = np.abs(_dv_kms(lam_fit, l2))
        if d1.min() > MATCH_KMS or d2.min() > MATCH_KMS:
            continue
        both += 1
        found += any(sp == c.series and abs(z - c.z) / (1 + c.z) * C_KMS <= MATCH_KMS
                     for sp, _, _, z in pairs)
        del ci
    return dict(n_both_fitted=both, n_found=found, n_pairs=len(pairs), n_false=false)


def step_metrics(win, rec, truth, truth_lines):
    out = dict(continuum=continuum_bias(win, rec["cont"]),
               lines=line_metrics(win, rec, truth_lines))
    if win.kind == "red":
        out["doublets"] = doublet_metrics(rec, truth, truth_lines, win)
    return out


# --- The prior of the forest (model D) ----------------------------------

def forest_prior(n_seeds=10):
    """FG08 at the window, and the scatter of the true mean transmission of
    the window between mocks (the truths of the points of the grid
    robustness at z_em 4.5, case telluric, seeds 0 to n_seeds - 1), with
    the mean offset of the mocks from FG08."""
    means = []
    for snr in (10.0, 30.0, 100.0):
        for resol in (8900.0, 45000.0):
            for seed in range(n_seeds):
                truth, _, _ = vm.make_robust_truth(snr, resol, Z_EM, seed, CASE)
                small = dataclasses.replace(truth, lam_min_nm=FOREST_NM[0],
                                            lam_max_nm=FOREST_NM[1], telluric=None)
                x, f = normalized_flux(small)
                means.append(float(np.mean(f)))
    x = np.linspace(*FOREST_NM, 200)
    fbar = float(np.mean([mean_transmission_fg08(lam / vm.LYA_NM - 1) for lam in x]))
    means = np.array(means)
    return dict(fbar_fg08=fbar, scatter=float(np.std(means, ddof=1)),
                mean_mocks=float(np.mean(means)), n=len(means))


# --- The runs -----------------------------------------------------------

def plan_runs(quick=False):
    """(snr, resol, seed, window kind, model, knot factor) of every run."""
    points = CORE[:1] if quick else CORE + LOOK
    runs = []
    for snr, resol, seed in points:
        for kind, models in (("red", "ABCE"), ("forest", "ABCD")):
            for m in models:
                runs.append((snr, resol, seed, kind, m, 1.0, None, None, 1.0))
            if (snr, resol) == KNOT_POINT and not quick:
                m = "C" if kind == "red" else "D"
                runs += [(snr, resol, seed, kind, m, 0.5, None, None, 1.0),
                         (snr, resol, seed, kind, m, 2.0, None, None, 1.0)]
    return runs


def variant_name(model, crit, b_max, escale=1.0):
    """The name of a run of 7e.0-bis: the model, the criterion of the
    removal, the upper bound of b, the scale of the errors (F29)."""
    b = int(b_max if b_max is not None else B_BOUNDS[1])
    name = f"{model}/{crit}/b{b}"
    return name if escale == 1.0 else f"{name}/x{escale}"


def plan_runs_bis(quick=False):
    """The runs of 7e.0-bis: every model of 7e.0 with the removal under
    SpIC_H and b bounded (B_MAX_BIS); C with the removal under BIC; C with
    the removal and the bound of b of 7e.0 (the two moves apart); on the
    red side at S/N 100 C with the errors scaled (F29), each scale its own
    path (the removal depends on the errors)."""
    points = CORE[:1] if quick else CORE + LOOK
    runs = []
    for snr, resol, seed in points:
        for kind, models in (("red", "ABCE"), ("forest", "ABCD")):
            for m in models:
                runs.append((snr, resol, seed, kind, m, 1.0, "spic", B_MAX_BIS, 1.0))
            runs.append((snr, resol, seed, kind, "C", 1.0, "bic", B_MAX_BIS, 1.0))
            runs.append((snr, resol, seed, kind, "C", 1.0, "spic", None, 1.0))
        if snr == 100.0 and resol == 45000.0:
            for crit in ("spic", "bic"):
                for sc in ERROR_SCALES:
                    runs.append((snr, resol, seed, "red", "C", 1.0, crit, B_MAX_BIS, sc))
    return runs


def build_model(win, name, knot_factor, prior):
    knots = KNOTS_KMS[win.kind] * knot_factor
    if name == "A":
        return JointModel(win, cont="true")
    if name == "B":
        return JointModel(win, cont="auto")
    if name == "C":
        return JointModel(win, cont="spline", knots_kms=knots)
    if name == "D":
        return JointModel(win, cont="spline", knots_kms=knots,
                          prior=(prior["fbar_fg08"], prior["scatter"]))
    if name == "E":
        return JointModel(win, cont="spline", knots_kms=knots, telluric=False)
    raise ValueError(name)


def run_point(args):
    """All the runs of one mock (one process)."""
    (snr, resol, seed), runs, prior, cache_dir, keep_states = args
    truth, systems, arrays = mock_data(snr, resol, seed, cache_dir)
    lo_r, hi_r, red_info = red_window(truth, arrays["x"])
    windows = {"red": (lo_r, hi_r), "forest": FOREST_NM}
    results = []
    for (_, _, _, kind, name, kf, crit, b_max, escale) in runs:
        lo, hi = windows[kind]
        win = Window.cut(kind, arrays, lo, hi, truth)
        if escale != 1.0:
            win = dataclasses.replace(win, dy=win.dy * escale)
        model = build_model(win, name, kf, prior)
        tl = true_lines(truth, lo - 1.0, hi + 1.0)
        record_errors = snr == 100.0 and crit is None
        if crit is None:
            steps, n_seeds = run_window(win, model, truth, None, record_errors)
        else:
            steps, n_seeds = run_window_bis(win, model, crit, b_max)
        variant = name if crit is None else variant_name(name, crit, b_max, escale)
        for rec in steps:
            rec["metrics"] = step_metrics(win, rec, truth, tl)
        stops = {}
        for s in ((1.0, *ERROR_SCALES) if record_errors else (1.0,)):
            idx, cr = stop_indices(steps, model, win.n, s)
            stops[str(s)] = dict(index=idx, criteria=cr)
        path = []
        for rec in steps:
            path.append(dict(step=rec["step"], n_lines=rec["n_lines"], k=rec["k"],
                             chi2=rec["chi2"], nu=rec["nu"], time=rec["time"],
                             nfev=rec["nfev"], n_dropped=rec["n_dropped"],
                             moves=rec["moves"], phase=rec.get("phase"),
                             tell=rec["tell"], metrics=rec["metrics"]))
        entry = dict(snr=snr, resol=resol, seed=seed, kind=kind, model=name,
                     knot_factor=kf, crit=crit, b_max=b_max, error_scale=escale,
                     variant=variant, window_nm=[lo, hi], n_pix=win.n, n_seeds=n_seeds,
                     n_cont=model.n_c, telluric=model.telluric,
                     n_true_lines=len(tl), red_window=red_info if kind == "red" else None,
                     true_telluric=dataclasses.asdict(truth.telluric),
                     stops=stops, path=path)
        if keep_states:
            entry["_states"] = dict(x=win.x, y=win.y, dy=win.dy, cont_true=win.cont_true,
                                    tell=win.tell_true, steps=steps, model=model,
                                    truth_lines=tl)
        results.append(entry)
        print(f"  {snr:.0f} {resol:.0f} s{seed} {kind:6s} {variant} x{kf}: "
              f"{len(steps)} steps, {steps[-1]['n_lines']} lines, "
              f"{steps[-1]['time']:.0f} s", flush=True)
    return results


# --- The summary --------------------------------------------------------

def at_stop(entry, rule="spic", scale="1.0"):
    i = entry["stops"][scale]["index"][rule]
    return None if i is None else entry["path"][i]


def _med(values):
    v = [x for x in values if x is not None]
    return float(np.median(v)) if v else None


def summarize(entries, prior):
    """The numbers of the checkpoint, by window kind, model and point."""
    out = dict(prior=prior, thresholds=THRESHOLDS, groups={})
    keyf = lambda e: (e["kind"], e.get("variant", e["model"]), e["resol"], e["snr"],  # noqa: E731
                      e["knot_factor"])
    groups = {}
    for e in entries:
        groups.setdefault(keyf(e), []).append(e)
    for (kind, model, resol, snr, kf), es in sorted(groups.items()):
        g = dict(kind=kind, model=model, resol=resol, snr=snr, knot_factor=kf, n=len(es),
                 rules={})
        for rule in ("spic", "chi2", "chi2_n", "aic", "bic"):
            recs = [(e, at_stop(e, rule)) for e in es]
            recs = [(e, r) for e, r in recs if r is not None]
            if not recs:
                g["rules"][rule] = None
                continue
            m = [r["metrics"] for _, r in recs]
            gr = dict(
                n=len(recs),
                bias_pct=[x["continuum"]["pct"] for x in m],
                bias_sigma=[x["continuum"]["sigma"] for x in m],
                n_lines=[r["n_lines"] for _, r in recs],
                completeness=_med([x["lines"]["completeness"] for x in m]),
                spurious_frac=_med([x["lines"]["spurious_frac"] for x in m]),
                n_spurious=int(sum(x["lines"]["n_spurious"] for x in m)),
                n_fit=int(sum(x["lines"]["n_fit"] for x in m)),
                n_true_det=int(sum(x["lines"]["n_true_det"] for x in m)),
                n_found=int(sum(x["lines"]["n_found"] for x in m)),
                n_on_telluric=int(sum(x["lines"]["n_on_telluric"] for x in m)),
                time_to_stop=[r["time"] for _, r in recs],
                chi2_nu=[r["chi2"] / r["nu"] for _, r in recs])
            if kind == "forest":
                vals = [x["lines"].get("found_logN13") for x in m]
                gr["found_logN13"] = _med(vals)
            if kind == "red":
                d = [x["doublets"] for x in m]
                gr["doublets_both"] = int(sum(x["n_both_fitted"] for x in d))
                gr["doublets_found"] = int(sum(x["n_found"] for x in d))
                gr["doublets_false"] = int(sum(x["n_false"] for x in d))
            g["rules"][rule] = gr
        g["time_total"] = [e["path"][-1]["time"] for e in es]
        # SpIC within chi2_nu 1 +- 3 sqrt(2/nu)
        within = []
        for e in es:
            i = e["stops"]["1.0"]["index"]["spic"]
            c = e["stops"]["1.0"]["criteria"][i]
            within.append(abs(c["chi2_nu"] - 1) <= 3 * np.sqrt(2 / c["nu"]))
        g["spic_within"] = float(np.mean(within))
        g["spic_at_path_end"] = int(sum(e["stops"]["1.0"]["index"]["spic"] == len(e["path"]) - 1
                                        for e in es))
        if snr == 100.0 and str(ERROR_SCALES[0]) in es[0]["stops"]:
            shift = {}
            for s in ERROR_SCALES:
                d = []
                for e in es:
                    i0 = e["stops"]["1.0"]["index"]["spic"]
                    i1 = e["stops"][str(s)]["index"]["spic"]
                    d.append(e["path"][i1]["n_lines"] - e["path"][i0]["n_lines"])
                shift[str(s)] = d
            g["spic_shift_lines"] = shift
        out["groups"][f"{kind}/{model}/R{int(resol)}/SN{int(snr)}/k{kf}"] = g
    return out


# --- The figures --------------------------------------------------------

def figure(entry, path, title, rule="spic"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    st = entry["_states"]
    i = entry["stops"]["1.0"]["index"][rule]
    rec = st["steps"][i]
    model = st["model"]
    p = np.concatenate([np.ravel(rec["lines"]) if rec["lines"] else [],
                        np.zeros(0)])
    n_lines = rec["n_lines"]
    # Rebuild the parameters of the step for the model curve
    if model.cont_mode == "spline":
        c = np.linalg.lstsq(model.basis, rec["cont"], rcond=None)[0]
    else:
        c = np.zeros(0)
    p = np.concatenate([p, c, np.asarray(rec["tell"])])
    mflux, _ = model.evaluate(p, n_lines, jac=False)
    x = st["x"]
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(10, 5.2), sharex=True,
                                  gridspec_kw=dict(height_ratios=[3, 1]))
    ax.step(x, st["y"], where="mid", lw=0.5, color="0.35", label="flux")
    ax.plot(x, mflux, lw=0.8, color="tab:blue", label="model")
    ax.plot(x, st["cont_true"], lw=1.2, color="tab:green", label="true continuum")
    ax.plot(x, rec["cont"], lw=1.2, ls="--", color="tab:red", label="fitted continuum")
    ymax = 1.25 * np.nanpercentile(st["cont_true"], 99)
    for t in st["truth_lines"]:
        if t["sigma"] >= DETECT_SIGMA:
            ax.plot([t["lam"]] * 2, [ymax * 0.93, ymax * 0.98], color="tab:green", lw=0.6)
    for ln in rec["lines"]:
        lam = LYA["wave"] / 10.0 * (1 + ln[0])
        ax.plot([lam] * 2, [ymax * 0.86, ymax * 0.91], color="tab:blue", lw=0.6)
    tell = st["tell"]
    if np.any(tell < 0.99):
        ax.fill_between(x, 0, ymax * 0.06 * (1 - tell) / max(1e-3, (1 - tell).max()),
                        color="tab:orange", alpha=0.5, lw=0, label="true telluric depth")
    ax.set_ylim(-0.05 * ymax, ymax)
    ax.set_ylabel("flux")
    ax.set_title(title, fontsize=9)
    ax.legend(fontsize=7, ncol=5, loc="lower left")
    axr.step(x, (st["y"] - mflux) / st["dy"], where="mid", lw=0.5, color="0.3")
    axr.axhline(0, color="tab:blue", lw=0.6)
    axr.set_ylim(-5, 5)
    axr.set_ylabel("resid. / sigma")
    axr.set_xlabel("wavelength (nm)")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


FIGURES = [  # (snr, resol, seed, kind, model): what the report shows
    (30.0, 45000.0, 0, "red", "C"),
    (30.0, 45000.0, 0, "forest", "C"),
    (30.0, 45000.0, 0, "forest", "D"),
    (100.0, 45000.0, 1, "red", "E"),
]
FIGURES_BIS = [  # (snr, resol, seed, kind, variant): what section 2 shows
    (30.0, 45000.0, 0, "red", "C/spic/b60"),
    (100.0, 45000.0, 2, "red", "C/spic/b60"),
    (30.0, 45000.0, 0, "forest", "C/spic/b60"),
]


# --- The report (the tables of design/whole_model.md) -------------------

def _pooled(recs, num, den, part="lines"):
    n = sum(r["metrics"][part][num] for r in recs)
    d = sum(r["metrics"][part][den] for r in recs)
    return f"{n}/{d} = {n / d:.2f}" if d else "-"


def _red_row(label, recs, es):
    bp = [r["metrics"]["continuum"]["pct"] for r in recs]
    bs = [r["metrics"]["continuum"]["sigma"] for r in recs]
    sp = sum(r["metrics"]["lines"]["n_spurious"] for r in recs)
    nf = sum(r["metrics"]["lines"]["n_fit"] for r in recs)
    cls = ", ".join(str(sum(r["metrics"]["lines"][k] for r in recs))
                    for k in ("n_spurious_seed", "n_spurious_broad",
                              "n_spurious_narrow", "n_spurious_tell"))
    dbl = _pooled(recs, "n_found", "n_both_fitted", "doublets")
    fp = ", ".join(str(r["metrics"]["doublets"]["n_false"]) for r in recs)
    rm = sum(r["moves"].get("remove", 0) for r in recs)
    rms = sum(r["moves"].get("remove_seed", 0) for r in recs)
    return (f"| {label} | {np.median(bp):+.2f} ({', '.join(f'{x:+.2f}' for x in bp)}) | "
            f"{np.median(bs):+.3f} ({', '.join(f'{x:+.3f}' for x in bs)}) | "
            f"{_pooled(recs, 'n_found', 'n_true_det')} | {sp}/{nf} = {sp / max(nf, 1):.2f}: "
            f"{cls} | {rm} ({rms}) | {dbl} | {fp} | "
            f"{np.median([r['time'] for r in recs]):.0f} / "
            f"{np.median([e['path'][-1]['time'] for e in es]):.0f} |")


def report_bis(path):
    """The tables of section 2 of the report (7e.0-bis), from the JSON of
    a run: each run at the stop of its own criterion (the minimum of the
    criterion of its removal along its path)."""
    with open(path) as f:
        data = json.load(f)
    runs = data["runs"]

    def select(kind, variant, resol, snr):
        return [e for e in runs if e["kind"] == kind and e["variant"] == variant
                and e["resol"] == resol and e["snr"] == snr]

    def own(e, rule=None):
        return at_stop(e, rule or e["crit"])

    points = [(45000.0, 30.0), (45000.0, 100.0), (8900.0, 30.0)]
    b = int(B_MAX_BIS)
    red_v = [f"{m}/spic/b{b}" for m in "ABCE"] + [f"C/bic/b{b}", "C/spic/b100"]
    for_v = [f"{m}/spic/b{b}" for m in "ABCD"] + [f"C/bic/b{b}", "C/spic/b100"]
    print("Red side, at the stop of the criterion of the removal\n")
    print("| R, S/N, run | bias % (median; per mock) | bias sigma | completeness | "
          "spurious: seeds, broad, narrow, on tellurics | removed (seeds) | doublets | "
          "false pairs | time to stop / total (s) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for resol, snr in points:
        for v in red_v:
            es = select("red", v, resol, snr)
            if es:
                print(_red_row(f"{int(resol)}, {int(snr)}, {v}", [own(e) for e in es], es))
    print("\nForest, at the stop of the criterion of the removal\n")
    print("| R, S/N, run | bias % (median; per mock) | scatter % | N_fit / N_true det. | "
          "logN >= 13 found | spurious | removed (seeds) | time to stop / total (s) |")
    print("|---|---|---|---|---|---|---|---|")
    for resol, snr in points:
        for v in for_v:
            es = select("forest", v, resol, snr)
            if not es:
                continue
            recs = [own(e) for e in es]
            bp = [r["metrics"]["continuum"]["pct"] for r in recs]
            nf = sum(r["metrics"]["lines"]["n_fit"] for r in recs)
            nt = sum(r["metrics"]["lines"]["n_true_det"] for r in recs)
            f13 = [r["metrics"]["lines"].get("found_logN13") for r in recs]
            sp = sum(r["metrics"]["lines"]["n_spurious"] for r in recs)
            rm = sum(r["moves"].get("remove", 0) for r in recs)
            rms = sum(r["moves"].get("remove_seed", 0) for r in recs)
            print(f"| {int(resol)}, {int(snr)}, {v} | {np.median(bp):+.2f} "
                  f"({', '.join(f'{x:+.1f}' for x in bp)}) | {np.std(bp, ddof=1):.2f} | "
                  f"{nf}/{nt} = {nf / max(nt, 1):.2f} | "
                  f"{np.median([x for x in f13 if x is not None]):.2f} | "
                  f"{sp}/{nf} = {sp / max(nf, 1):.3f} | {rm} ({rms}) | "
                  f"{np.median([r['time'] for r in recs]):.0f} / "
                  f"{np.median([e['path'][-1]['time'] for e in es]):.0f} |")
    print("\nThe stop rules on the two paths (C, b bounded)\n")
    print("| window, R, S/N | path | rule | lines (per mock) | chi2_nu | completeness | "
          "spurious | bias % |")
    print("|---|---|---|---|---|---|---|---|")
    for kind in ("red", "forest"):
        for resol, snr in points:
            for crit in ("spic", "bic"):
                es = select(kind, f"C/{crit}/b{b}", resol, snr)
                for rule in ("spic", "bic", "chi2", "chi2_n", "aic"):
                    recs = [at_stop(e, rule) for e in es]
                    miss = sum(r is None for r in recs)
                    recs = [r for r in recs if r is not None]
                    tag = f"{kind}, {int(resol)}, {int(snr)} | {crit} | {rule}"
                    if not recs:
                        print(f"| {tag} | not reached | | | | |")
                        continue
                    sp = sum(r["metrics"]["lines"]["n_spurious"] for r in recs)
                    nf = sum(r["metrics"]["lines"]["n_fit"] for r in recs)
                    lines = ", ".join(str(r["n_lines"]) for r in recs)
                    chi = ", ".join(f"{r['chi2'] / r['nu']:.3f}" for r in recs)
                    bias = ", ".join(f"{r['metrics']['continuum']['pct']:+.2f}" for r in recs)
                    note = f" (not reached in {miss})" if miss else ""
                    print(f"| {tag} | {lines}{note} | {chi} | "
                          f"{_pooled(recs, 'n_found', 'n_true_det')} | {sp}/{nf} | {bias} |")
    print("\nThe own stop within chi2_nu 1 +- 3 sqrt(2/nu), and at the end of the path\n")
    for kind, vs in (("red", red_v), ("forest", for_v)):
        for v in vs:
            es = [e for e in runs if e["kind"] == kind and e["variant"] == v]
            w, end = [], 0
            for e in es:
                i = e["stops"]["1.0"]["index"][e["crit"]]
                c = e["stops"]["1.0"]["criteria"][i]
                w.append(abs(c["chi2_nu"] - 1) <= 3 * np.sqrt(2 / c["nu"]))
                end += i == len(e["path"]) - 1
            if es:
                print(f"- {kind} {v}: {sum(w)}/{len(w)} within; {end} at the end of the path; "
                      f"path lengths {', '.join(str(len(e['path'])) for e in es)}")
    print("\nF29: the red side at S/N 100, R 45000, each scale of the errors its own path: "
          "lines at the stop, per mock (and the change from the true errors); spurious\n")
    for crit in ("spic", "bic"):
        base = select("red", f"C/{crit}/b{b}", 45000.0, 100.0)
        n0 = [own(e)["n_lines"] for e in base]
        parts = [f"x1.0: {', '.join(map(str, n0))}, spurious "
                 f"{sum(own(e)['metrics']['lines']['n_spurious'] for e in base)}"]
        for sc in ERROR_SCALES:
            es = select("red", f"C/{crit}/b{b}/x{sc}", 45000.0, 100.0)
            es = sorted(es, key=lambda e: e["seed"])
            n = [own(e)["n_lines"] for e in es]
            sp = sum(own(e)["metrics"]["lines"]["n_spurious"] for e in es)
            cp = _pooled([own(e) for e in es], "n_found", "n_true_det")
            parts.append(f"x{sc}: {', '.join(f'{a} ({a - c:+d})' for a, c in zip(n, n0, strict=True))}"
                         f", spurious {sp}, completeness {cp}")
        print(f"- {crit}: " + "; ".join(parts))


def report(path):
    """The tables of the report, in Markdown, from the JSON of a run."""
    with open(path) as f:
        data = json.load(f)
    runs = data["runs"]
    prior = data["summary"]["prior"]
    print(f"Prior: FG08 {prior['fbar_fg08']:.3f}, mean of the mocks {prior['mean_mocks']:.3f}, "
          f"scatter {prior['scatter']:.3f} ({prior['n']} windows)\n")

    def select(kind, model, resol, snr, kf=1.0):
        return [e for e in runs if e["kind"] == kind and e["model"] == model
                and e["resol"] == resol and e["snr"] == snr and e["knot_factor"] == kf]

    points = [(45000.0, 30.0), (45000.0, 100.0), (8900.0, 30.0)]
    print("Red side, at the SpIC_H stop\n")
    print("| R, S/N | model | bias % (median; per mock) | bias sigma | completeness | "
          "spurious: seeds, broad, narrow, on tellurics | doublets found | false pairs | "
          "time to stop / total (s) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for resol, snr in points:
        for m in "ABCE":
            es = select("red", m, resol, snr)
            if not es:
                continue
            recs = [at_stop(e) for e in es]
            bp = [r["metrics"]["continuum"]["pct"] for r in recs]
            bs = [r["metrics"]["continuum"]["sigma"] for r in recs]
            sp = sum(r["metrics"]["lines"]["n_spurious"] for r in recs)
            nf = sum(r["metrics"]["lines"]["n_fit"] for r in recs)
            cls = ", ".join(str(sum(r["metrics"]["lines"][k] for r in recs))
                            for k in ("n_spurious_seed", "n_spurious_broad",
                                      "n_spurious_narrow", "n_spurious_tell"))
            dbl = _pooled(recs, "n_found", "n_both_fitted", "doublets")
            fp = ", ".join(str(r["metrics"]["doublets"]["n_false"]) for r in recs)
            print(f"| {int(resol)}, {int(snr)} | {m} | {np.median(bp):+.3f} "
                  f"({', '.join(f'{x:+.2f}' for x in bp)}) | {np.median(bs):+.3f} "
                  f"({', '.join(f'{x:+.3f}' for x in bs)}) | "
                  f"{_pooled(recs, 'n_found', 'n_true_det')} | {sp}/{nf} = {sp / max(nf, 1):.2f}: "
                  f"{cls} | {dbl} | {fp} | "
                  f"{np.median([r['time'] for r in recs]):.0f} / "
                  f"{np.median([e['path'][-1]['time'] for e in es]):.0f} |")
    print("\nForest, at the SpIC_H stop\n")
    print("| R, S/N | model | bias % (median; per mock) | scatter % | N_fit / N_true det. | "
          "logN >= 13 found | spurious | time to stop / total (s) |")
    print("|---|---|---|---|---|---|---|---|")
    for resol, snr in points:
        for m in "ABCD":
            es = select("forest", m, resol, snr)
            if not es:
                continue
            recs = [at_stop(e) for e in es]
            bp = [r["metrics"]["continuum"]["pct"] for r in recs]
            nf = sum(r["metrics"]["lines"]["n_fit"] for r in recs)
            nt = sum(r["metrics"]["lines"]["n_true_det"] for r in recs)
            f13 = [r["metrics"]["lines"].get("found_logN13") for r in recs]
            sp = sum(r["metrics"]["lines"]["n_spurious"] for r in recs)
            print(f"| {int(resol)}, {int(snr)} | {m} | {np.median(bp):+.2f} "
                  f"({', '.join(f'{x:+.1f}' for x in bp)}) | {np.std(bp, ddof=1):.2f} | "
                  f"{nf}/{nt} = {nf / max(nt, 1):.2f} | {np.median([x for x in f13 if x is not None]):.2f} | "
                  f"{sp}/{nf} | {np.median([r['time'] for r in recs]):.0f} / "
                  f"{np.median([e['path'][-1]['time'] for e in es]):.0f} |")
    print("\nThe stop rules (red: C; forest: D), R 45000\n")
    print("| window, S/N | rule | lines (per mock) | chi2_nu | completeness | spurious | "
          "bias % |")
    print("|---|---|---|---|---|---|---|")
    for kind, m in (("red", "C"), ("forest", "D")):
        for snr in (30.0, 100.0):
            es = select(kind, m, 45000.0, snr)
            for rule in ("spic", "chi2", "chi2_n", "aic", "bic"):
                recs = [at_stop(e, rule) for e in es]
                if any(r is None for r in recs):
                    print(f"| {kind}, {int(snr)} | {rule} | not reached in "
                          f"{sum(r is None for r in recs)} | | | | |")
                    recs = [r for r in recs if r is not None]
                    if not recs:
                        continue
                sp = sum(r["metrics"]["lines"]["n_spurious"] for r in recs)
                nf = sum(r["metrics"]["lines"]["n_fit"] for r in recs)
                lines = ", ".join(str(r["n_lines"]) for r in recs)
                chi = ", ".join(f"{r['chi2'] / r['nu']:.3f}" for r in recs)
                bias = ", ".join(f"{r['metrics']['continuum']['pct']:+.2f}" for r in recs)
                print(f"| {kind}, {int(snr)} | {rule} | {lines} | {chi} | "
                      f"{_pooled(recs, 'n_found', 'n_true_det')} | {sp}/{nf} | {bias} |")
    print("\nThe SpIC_H stop within chi2_nu 1 +- 3 sqrt(2/nu), by window and model "
          "(all points), and at the end of the path\n")
    for kind, models in (("red", "ABCE"), ("forest", "ABCD")):
        for m in models:
            es = [e for e in runs if e["kind"] == kind and e["model"] == m and e["knot_factor"] == 1.0]
            w, end = [], 0
            for e in es:
                i = e["stops"]["1.0"]["index"]["spic"]
                c = e["stops"]["1.0"]["criteria"][i]
                w.append(abs(c["chi2_nu"] - 1) <= 3 * np.sqrt(2 / c["nu"]))
                end += i == len(e["path"]) - 1
            print(f"- {kind} {m}: {sum(w)}/{len(w)} within; {end} at the end of the path")
    print("\nF29: the SpIC_H stop with the errors scaled (S/N 100, R 45000): lines more (+) or "
          "fewer (-) than with the true errors, per mock\n")
    for kind, models in (("red", "ABCE"), ("forest", "ABCD")):
        for m in models:
            es = select(kind, m, 45000.0, 100.0)
            parts = []
            for sc in ERROR_SCALES:
                d = []
                for e in es:
                    i0 = e["stops"]["1.0"]["index"]["spic"]
                    i1 = e["stops"][str(sc)]["index"]["spic"]
                    end = " (end)" if i1 == len(e["path"]) - 1 else ""
                    d.append(f"{e['path'][i1]['n_lines'] - e['path'][i0]['n_lines']:+d}{end}")
                parts.append(f"x{sc}: {', '.join(d)}")
            print(f"- {kind} {m}: " + "; ".join(parts))
    print("\nThe knots (R 45000, S/N 30): bias % at the SpIC_H stop, per mock\n")
    for kind, m in (("red", "C"), ("forest", "D")):
        for kf in (0.5, 1.0, 2.0):
            es = select(kind, m, 45000.0, 30.0, kf)
            recs = [at_stop(e) for e in es]
            print(f"- {kind} {m}, spacing x{kf} ({KNOTS_KMS[kind] * kf:.0f} km/s, "
                  f"{es[0]['n_cont'] if es else '-'} coefficients): "
                  + ", ".join(f"{r['metrics']['continuum']['pct']:+.2f}" for r in recs)
                  + "; completeness " + _pooled(recs, "n_found", "n_true_det"))
    print("\nRed windows (nm) and the true tellurics\n")
    for e in runs:
        if e["kind"] == "red" and e["model"] == "C" and e["knot_factor"] == 1.0:
            t = e["true_telluric"]
            print(f"- R {int(e['resol'])}, S/N {int(e['snr'])}, seed {e['seed']}: "
                  f"{e['window_nm'][0]:.1f}-{e['window_nm'][1]:.1f}, {e['red_window']}, "
                  f"airmass {t['airmass']:.2f}, PWV {t['pwv_mm']:.1f}, shift {t['shift_kms']:+.2f}; "
                  f"fitted depths/shift {[round(x, 2) for x in at_stop(e)['tell']]} "
                  f"(true {t['airmass'] / 1.1:.2f}, {t['airmass'] / 1.1 * t['pwv_mm'] / 2.5:.2f}, "
                  f"{t['shift_kms']:+.2f})")


def _rounded(obj, digits=5):
    """The floats of a JSON object rounded to ``digits`` significant digits
    (the aggregate stays small)."""
    if isinstance(obj, float):
        return float(f"{obj:.{digits}g}")
    if isinstance(obj, (np.floating, np.integer)):
        return _rounded(obj.item(), digits)
    if isinstance(obj, dict):
        return {k: _rounded(v, digits) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_rounded(v, digits) for v in obj]
    return obj


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--quick", action="store_true", help="one mock only")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--output", default=None,
                    help="the aggregate JSON (benchmarks/results/holistic_step1.json, "
                         "or holistic_step1_bis.json for 7e.0-bis)")
    ap.add_argument("--figures", default=str(ROOT / "design/whole_model"))
    ap.add_argument("--cache", default=str(Path(tempfile.gettempdir()) / "astrocook_holistic"))
    ap.add_argument("--prior-seeds", type=int, default=10)
    ap.add_argument("--report", metavar="JSON", help="print the tables of a run and exit")
    ap.add_argument("--experiment", choices=("7e.0", "7e.0-bis"), default="7e.0-bis",
                    help="the forward path of 7e.0, or the forward-backward path of "
                         "7e.0-bis (the default)")
    args = ap.parse_args()
    bis = args.experiment == "7e.0-bis"
    if args.output is None:
        args.output = str(ROOT / "benchmarks/results" /
                          ("holistic_step1_bis.json" if bis else "holistic_step1.json"))
    if args.report:
        with open(args.report) as f:
            is_bis = "7e.0-bis" in json.load(f).get("description", "")
        (report_bis if is_bis else report)(args.report)
        return

    t0 = time.time()
    prior = forest_prior(args.prior_seeds)
    print(f"prior: FG08 {prior['fbar_fg08']:.3f}, mocks {prior['mean_mocks']:.3f}, "
          f"scatter {prior['scatter']:.3f} (n={prior['n']})", flush=True)
    runs = plan_runs_bis(args.quick) if bis else plan_runs(args.quick)
    figures = FIGURES_BIS if bis else FIGURES
    by_point = {}
    for r in runs:
        by_point.setdefault(r[:3], []).append(r)
    fig_points = {f[:3] for f in figures}
    tasks = [(pt, rs, prior, args.cache, pt in fig_points) for pt, rs in by_point.items()]
    if args.workers > 1:
        with Pool(args.workers) as pool:
            chunks = pool.map(run_point, tasks, chunksize=1)
    else:
        chunks = [run_point(t) for t in tasks]
    entries = [e for ch in chunks for e in ch]
    figdir = Path(args.figures)
    figdir.mkdir(parents=True, exist_ok=True)
    for e in entries:
        key = (e["snr"], e["resol"], e["seed"], e["kind"], e["variant"])
        if "_states" in e and key in figures and e["knot_factor"] == 1.0:
            rule = e["crit"] or "spic"
            tag = e["variant"].replace("/", "_")
            name = (f"bis_{e['kind']}_{tag}_sn{int(e['snr'])}_s{e['seed']}.png" if bis
                    else f"{e['kind']}_{e['model']}_sn{int(e['snr'])}_s{e['seed']}.png")
            i = e["stops"]["1.0"]["index"][rule]
            what = (f"{e['variant']} (the removal under {rule}, b <= "
                    f"{int(e['b_max'] or B_BOUNDS[1])} km/s)" if bis else e["model"])
            title = (f"model {what}, {e['kind']} window, R {int(e['resol'])}, "
                     f"S/N {int(e['snr'])}, seed {e['seed']}: the {rule} stop "
                     f"(step {i}, {e['path'][i]['n_lines']} lines)")
            figure(e, figdir / name, title, rule)
        e.pop("_states", None)
    summary = summarize(entries, prior)
    out = dict(description=(("PR 7e.0-bis: the experiment on step 1 of the holistic flow with "
                            "the removal of lines and b bounded") if bis else
                            "PR 7e.0: the experiment on step 1 of the holistic flow") +
               " (benchmarks/holistic_step1.py)",
               plan=dict(z_em=Z_EM, case=CASE, forest_nm=FOREST_NM,
                         red_width_kms=RED_WIDTH_KMS, knots_kms=KNOTS_KMS,
                         add_per_step=ADD_PER_STEP, match_kms=MATCH_KMS,
                         edge_kms=EDGE_KMS,
                         **(dict(b_max=B_MAX_BIS, patience=PATIENCE, crit_tol=CRIT_TOL,
                                 local_nfev=LOCAL_NFEV) if bis else {})),
               wall_time_s=time.time() - t0, summary=summary, runs=entries)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w") as f:
        json.dump(_rounded(out), f, separators=(",", ":"), default=float)
    print(f"done in {time.time() - t0:.0f} s -> {args.output}")


if __name__ == "__main__":
    main()
