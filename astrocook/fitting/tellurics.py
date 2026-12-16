"""The tellurics as parts of the model: a prototype (phase 7, PR 7e.3;
``design/whole_model.md``, section 4.7 and section 12).

Three layers, each used when the data allow it (decision 4 of 7.1):

1. the column ``telluric`` when the spectrum has one (a correction made
   before the combination, phase 7-ter): the transmission T is that column;
2. *the template model* (this module, :class:`TelluricTemplate`): the
   transmission of the SkyCalc template per molecule
   (:func:`astrocook.core.telluric.telluric_template`, its optical depth
   split into O2 and H2O by wavelength), for a combined spectrum the sum
   over the exposures of the template shifted by the barycentric correction
   of each, with the weights of the combination, at the resolution of the
   spectrum; only the depths free (one per molecule, or one per molecule and
   exposure), and a small common shift. Fitted once on the whole red side,
   on the pixels without astrophysical absorption (an iterative rejection),
   with the starting continuum (:func:`fit_tellurics`); then fixed, and used
   by the first pass as the column of layer 1;
3. *telluric nuisance components* (:class:`NuisanceLines`, used by
   :mod:`astrocook.fitting.first_pass`): on top of 1 or 2, Gaussians in
   optical depth on the pixels (after the LSF: the transmission of layers
   1 and 2 is the observed one), of width not below the instrumental one,
   allowed only at the lines of the template within the range of the
   barycentric shifts of the exposures (plus the instrumental FWHM), their
   optical depth signed (the residual of layer 2 is deeper or shallower than
   the model) and tied loosely to that of the template line by a Gaussian
   prior. They take the telluric residuals that layer 2 leaves (the
   clipping of the combination, the depths of the single exposures).

*The clipping of the combination* (``clip_sigma``; block 7e, "Tellurics in
a combined spectrum", Cristiani): where the exposures disagree, a combination
with a clipping rejects the exposures far from their median, so the combined
absorption is not the weighted mean of the exposures. With ``clip_sigma`` the
model emulates it: each exposure weighs ``w_e Phi(clip_sigma - |d_e|)``, d_e
the distance of its flux C T_e from the median of the exposures in units of
its error (that of the combined pixel times sqrt(sum w / w_e)): the
probability that it is kept, ignoring the noise of the median. A usable
model, not a physical one (Guido); the weights of the combination by the
inverse variance of a flux-dependent noise are not emulated.

A prototype: nothing of the package calls it but the first pass, with its
option ``tellurics`` (None: off, the default; no number changes without it).
"""
import dataclasses
from typing import List, Optional, Tuple

import numpy as np
from scipy.ndimage import binary_dilation, maximum_filter1d
from scipy.optimize import least_squares
from scipy.special import ndtr

from astrocook.core.telluric import MOLECULES, is_o2, telluric_template
from astrocook.fitting.lsf import C_KMS, PixelLSF

#: The pixels of a block of the convolution (the LSF of each block built on
#: its own pixels, as ``first_pass._model_flux``)
BLOCK_PIXELS = 3000
#: The fine grid of the LSF resolves lines down to this b (km/s); the lines
#: of the template are narrower than the instrumental profile, and its own
#: grid is 0.005 nm (2 km/s at 750 nm)
FINE_B_MIN = 2.0
#: The pixels of the global fit: those where the template at its nominal
#: depth absorbs by more than this (the others hold no information on the
#: depths)
FIT_MIN_DEPTH = 0.002
#: The iterative rejection of the global fit: the pixels below -REJECT_SIGMA
#: (an astrophysical line, deeper than the tellurics) rejected, with
#: REJECT_GROW_KMS on each side (its wings)
REJECT_SIGMA = 3.0
REJECT_GROW_KMS = 15.0
REJECT_ITERATIONS = 4
#: The width of the log-normal prior that ties the depth of each exposure
#: to the depth of its molecule (ln units): the airmass of the exposures of
#: one night differs by tens of per cent, the PWV by more. A placeholder
DEPTH_PRIOR_SIGMA = 0.5
DEPTH_EPS = 1e-3
#: The first fit with a robust loss
ROBUST_FIRST = True
#: The scale (in sigma) of the robust loss of the first fit, before any
#: rejection
ROBUST_SCALE = 2.0
#: The bounds of the depths (relative to the template: 1 is airmass 1.1 and
#: PWV 2.5 mm for H2O) and of the common shift (km/s): with the shifts of the
#: exposures given, a residual of the wavelength calibration; without them,
#: the shift of a single exposure
DEPTH_BOUNDS = (0.0, 20.0)
SHIFT_KNOWN_KMS = 5.0
SHIFT_FREE_KMS = 40.0
#: The step of the numerical derivative by the shift (km/s)
SHIFT_STEP_KMS = 0.1
#: The outer iterations of the emulation of the clipping (the weights of the
#: exposures fixed in each fit, then computed again)
CLIP_ITERATIONS = 3

# --- Layer 3: the nuisance components --------------------------------------
#: A line of the template is a place for a nuisance component when its
#: optical depth at the resolution of the spectrum, at the fitted depths,
#: exceeds this
NUISANCE_MIN_TAU = 0.02
#: The prior on the optical depth a of a nuisance component: Gaussian, of
#: zero mean and sigma NUISANCE_PRIOR_FRAC times the optical depth of the
#: template line at the resolution (at least NUISANCE_PRIOR_FLOOR): a
#: correction of up to about half the line is cheap, more is not. A
#: placeholder, to be set on the measure (section 12)
NUISANCE_PRIOR_FRAC = 0.5
NUISANCE_PRIOR_FLOOR = 0.05
#: The width of a nuisance component (sigma, km/s): from the instrumental
#: one to NUISANCE_WIDTH_MAX times it plus half the spread of the shifts
NUISANCE_WIDTH_MAX = 2.0


@dataclasses.dataclass(frozen=True)
class TelluricOptions:
    """The options of the tellurics of the first pass (layers 2 and 3).

    ``template``: layer 2 when the spectrum has no column ``telluric``
    (with the column, layer 1 holds and the template is not fitted).
    ``nuisance``: layer 3, on top of 1 or 2. ``shifts_kms`` the barycentric
    shifts of the exposures in the frame of the spectrum (the tellurics of
    exposure e at lambda_template (1 + s_e / c)), from the headers when they
    are there (None: one exposure, its shift free); ``weights`` their
    weights in the combination (None: equal); ``per_exposure`` a depth per
    molecule and exposure (with the shifts), else one per molecule;
    ``clip_sigma`` the emulation of the clipping of the combination (None:
    off); ``nuisance_prior`` the sigma of the prior on the optical depth of
    a nuisance component, relative to that of its template line."""
    template: bool = True
    nuisance: bool = False
    shifts_kms: Optional[Tuple[float, ...]] = None
    weights: Optional[Tuple[float, ...]] = None
    per_exposure: bool = True
    clip_sigma: Optional[float] = None
    nuisance_prior: float = NUISANCE_PRIOR_FRAC

    def exposures(self) -> Tuple[np.ndarray, np.ndarray]:
        """The shifts (km/s) and the normalised weights of the exposures."""
        s = np.array(self.shifts_kms if self.shifts_kms else (0.0,), dtype=float)
        w = np.array(self.weights if self.weights else (1.0,) * len(s), dtype=float)
        if len(w) != len(s):
            raise ValueError("tellurics: one weight per exposure")
        return s, w / w.sum()


@dataclasses.dataclass
class TelluricFit:
    """The result of the global fit of layer 2: the depths (molecule,
    exposure) and their errors, the common shift (km/s) and its error, the
    transmission on all the pixels (1 where the template has none), the
    exposures (shifts, weights), the chi2 and the pixels of the fit, the
    pixels rejected as astrophysical."""
    depths: np.ndarray
    depth_errors: np.ndarray
    shift_kms: float
    shift_error: float
    transmission: np.ndarray
    shifts_kms: np.ndarray
    weights: np.ndarray
    chi2: float
    n_pix: int
    n_rejected: int

    def record(self) -> dict:
        return dict(depths={m: [float(v) for v in self.depths[i]] for i, m in enumerate(MOLECULES)},
                    depth_errors={m: [float(v) for v in self.depth_errors[i]]
                                  for i, m in enumerate(MOLECULES)},
                    shift_kms=self.shift_kms, shift_error=self.shift_error,
                    shifts_kms=[float(v) for v in self.shifts_kms],
                    chi2=self.chi2, n_pix=self.n_pix,
                    chi2_n=self.chi2 / max(self.n_pix, 1), n_rejected=self.n_rejected)


class TelluricTemplate:
    """The telluric transmission of layer 2 on the pixels of a spectrum
    (wavelengths in nm; ``resol`` per pixel), for the exposures of
    ``options``. The pixels where the template (shifted by the exposures)
    has no absorption are left at 1."""

    def __init__(self, x: np.ndarray, xmin: np.ndarray, xmax: np.ndarray, resol: np.ndarray,
                 options: TelluricOptions):
        self.x = np.asarray(x, dtype=float)
        self.shifts, self.weights = options.exposures()
        self.n_e = len(self.shifts)
        self.per_exposure = bool(options.per_exposure and self.n_e > 1)
        self.shift_bound = SHIFT_KNOWN_KMS if options.shifts_kms else SHIFT_FREE_KMS
        self.clip_sigma = options.clip_sigma if self.n_e > 2 else None
        lam_t, tau_t, _ = telluric_template()
        self._lam_t, self._tau_t = lam_t, tau_t
        margin = 1.0 + (float(np.max(np.abs(self.shifts))) + self.shift_bound + 50.0) / C_KMS
        lo, hi = lam_t[0] / margin, lam_t[-1] * margin
        self.rows = np.flatnonzero((self.x >= lo) & (self.x <= hi))
        resol = np.broadcast_to(np.asarray(resol, dtype=float), self.x.shape)
        self.blocks = []
        for k in range(0, len(self.rows), BLOCK_PIXELS):
            rows = self.rows[k:k + BLOCK_PIXELS]
            r = resol[rows]
            lsf = PixelLSF(np.asarray(xmin)[rows] * 10.0, np.asarray(xmax)[rows] * 10.0,
                           r_min=float(np.min(r)), r_max=float(np.max(r)), b_min=FINE_B_MIN)
            lmat = lsf.matrix(r if np.ptp(r) > 0 else float(r[0]))
            self.blocks.append((rows, lsf.x_fine / 10.0, lmat))
        self._parts_cache: dict = {}

    # The parameters: the depths (n_mol x n_e, or n_mol), then the shift
    @property
    def n_depths(self) -> int:
        return len(MOLECULES) * (self.n_e if self.per_exposure else 1)

    def depths_of(self, theta: np.ndarray) -> np.ndarray:
        """The depths (molecule, exposure) of the parameters."""
        d = np.asarray(theta[:self.n_depths], dtype=float)
        if self.per_exposure:
            return d.reshape(len(MOLECULES), self.n_e)
        return np.repeat(d.reshape(len(MOLECULES), 1), self.n_e, axis=1)

    def _parts(self, shift: float):
        """The optical depth of each molecule and exposure on the fine grid
        of each block, for the common shift ``shift`` (cached by it)."""
        key = round(float(shift), 9)
        if key not in self._parts_cache:
            if len(self._parts_cache) > 4:
                self._parts_cache.clear()
            out = []
            for _rows, lam_f, _lmat in self.blocks:
                per_e = np.zeros((len(MOLECULES), self.n_e, len(lam_f)))
                for e, s in enumerate(self.shifts):
                    lam_rest = lam_f / (1.0 + (s + shift) / C_KMS)
                    tau = np.interp(lam_rest, self._lam_t, self._tau_t, left=0.0, right=0.0)
                    o2 = is_o2(lam_rest)
                    per_e[0, e] = np.where(o2, tau, 0.0)
                    per_e[1, e] = np.where(o2, 0.0, tau)
                out.append(per_e)
            self._parts_cache[key] = out
        return self._parts_cache[key]

    def exposure_transmissions(self, theta: np.ndarray, jac: bool = False):
        """The transmission of each exposure on the pixels of the template
        (n_e, rows), and with ``jac`` its derivatives by the depths of its
        exposure (n_mol, n_e, rows)."""
        depths = self.depths_of(theta)
        shift = float(theta[self.n_depths])
        parts = self._parts(shift)
        t_e = np.ones((self.n_e, len(self.rows)))
        d_e = np.zeros((len(MOLECULES), self.n_e, len(self.rows))) if jac else None
        k = 0
        for (rows, _lam, lmat), per_e in zip(self.blocks, parts, strict=True):
            sl = slice(k, k + len(rows))
            k += len(rows)
            for e in range(self.n_e):
                tau = np.einsum("m,mf->f", depths[:, e], per_e[:, e])
                trans = np.exp(-tau)
                t_e[e, sl] = lmat @ trans
                if d_e is not None:
                    for m in range(len(MOLECULES)):
                        d_e[m, e, sl] = lmat @ (-per_e[m, e] * trans)
        return t_e, d_e

    def exposure_weights(self, t_e: np.ndarray, cont: Optional[np.ndarray],
                         dy: Optional[np.ndarray]) -> np.ndarray:
        """The weight of each exposure in each pixel (n_e, rows): the
        weights of the combination, times the probability that the clipping
        keeps it (``clip_sigma``; module docstring)."""
        q = np.repeat(self.weights[:, None], t_e.shape[1], axis=1)
        if self.clip_sigma is None or cont is None or dy is None:
            return q
        c, s = cont[self.rows], dy[self.rows]
        sigma_e = s[None, :] * np.sqrt(1.0 / self.weights)[:, None]
        with np.errstate(invalid="ignore", divide="ignore"):
            d = np.abs(c[None, :] * (t_e - np.median(t_e, axis=0)[None, :])) / sigma_e
        keep = ndtr(self.clip_sigma - np.nan_to_num(d, nan=0.0, posinf=1e3))
        return q * np.maximum(keep, 1e-6)

    def transmission(self, theta: np.ndarray, q: Optional[np.ndarray] = None,
                     jac: bool = False):
        """The combined transmission on the pixels of the template, with the
        weights ``q`` of the exposures per pixel (None: those of the
        combination), and with ``jac`` its derivatives by the parameters
        (rows, n_par; the shift numerical, the weights fixed)."""
        t_e, d_e = self.exposure_transmissions(theta, jac=jac)
        if q is None:
            q = np.repeat(self.weights[:, None], t_e.shape[1], axis=1)
        qs = q / q.sum(axis=0)[None, :]
        t = np.sum(qs * t_e, axis=0)
        if not jac:
            return t, None
        assert d_e is not None
        cols = []
        if self.per_exposure:
            for m in range(len(MOLECULES)):
                for e in range(self.n_e):
                    cols.append(qs[e] * d_e[m, e])
        else:
            for m in range(len(MOLECULES)):
                cols.append(np.sum(qs * d_e[m], axis=0))
        th2 = np.array(theta, dtype=float, copy=True)
        th2[self.n_depths] += SHIFT_STEP_KMS
        t2_e, _ = self.exposure_transmissions(th2)
        cols.append((np.sum(qs * t2_e, axis=0) - t) / SHIFT_STEP_KMS)
        return t, np.column_stack(cols)

    def full(self, t_rows: np.ndarray) -> np.ndarray:
        """A transmission on the pixels of the template spread on all the
        pixels (1 elsewhere)."""
        out = np.ones(len(self.x))
        out[self.rows] = t_rows
        return out

    def nominal_depth(self) -> np.ndarray:
        """1 - T at the depths of the template (all 1) on all the pixels."""
        theta = np.concatenate([np.ones(self.n_depths), [0.0]])
        t, _ = self.transmission(theta)
        return 1.0 - self.full(t)

    def fit(self, y: np.ndarray, dy: np.ndarray, cont: np.ndarray, mask: np.ndarray
            ) -> TelluricFit:
        """The depths and the shift fitted to ``y`` with the continuum
        ``cont`` fixed, on the pixels ``mask`` where the template absorbs,
        with the iterative rejection of the astrophysical absorption (module
        docstring); with ``clip_sigma`` the weights of the exposures computed
        again after each fit. With a depth per exposure, first one depth per
        molecule (the exposures whose shifts are closer than the
        instrumental profile are degenerate), then the depths of the
        exposures from it, each tied to it by a log-normal prior of width
        :data:`DEPTH_PRIOR_SIGMA`."""
        sel = mask[self.rows] & (self.nominal_depth()[self.rows] > FIT_MIN_DEPTH)
        yr, sr, cr = y[self.rows], dy[self.rows], cont[self.rows]
        sel &= np.isfinite(yr) & np.isfinite(sr) & (sr > 0) & np.isfinite(cr)
        dvpix = float(np.median(np.abs(np.diff(C_KMS * np.log(self.x[self.rows])))))
        self._grow = max(1, int(round(REJECT_GROW_KMS / max(dvpix, 1e-3))))
        per_exposure = self.per_exposure
        self.per_exposure = False
        try:
            theta, keep, q = self._fit_stage(np.array([1.0, 1.0, 0.0]), sel, yr, sr, cr, cont, dy,
                                             None)
        finally:
            self.per_exposure = per_exposure
        if per_exposure:
            common = theta[:len(MOLECULES)]
            theta0 = np.concatenate([np.repeat(common, self.n_e), theta[-1:]])
            theta, keep, q = self._fit_stage(theta0, sel, yr, sr, cr, cont, dy, common)
        nd = self.n_depths
        t, jm = self.transmission(theta, q, jac=True)
        assert jm is not None
        idx = np.flatnonzero(keep)
        r = (yr[idx] - cr[idx] * t[idx]) / sr[idx]
        j = -(cr[idx, None] * jm[idx]) / sr[idx, None]
        try:
            cov = np.linalg.pinv(j.T @ j)
            err = np.sqrt(np.clip(np.diag(cov), 0.0, None))
        except np.linalg.LinAlgError:
            err = np.full(len(theta), np.nan)
        self.q = q
        return TelluricFit(depths=self.depths_of(theta),
                           depth_errors=self.depths_of(np.concatenate([err[:nd], [0.0]])),
                           shift_kms=float(theta[nd]), shift_error=float(err[nd]),
                           transmission=self.full(t), shifts_kms=self.shifts,
                           weights=self.weights, chi2=float(np.sum(r ** 2)),
                           n_pix=int(idx.size), n_rejected=int((sel & ~keep).sum()))

    def _fit_stage(self, theta, sel, yr, sr, cr, cont, dy, common):
        """One stage of :meth:`fit`: the fit with the rejection and the
        weights of the clipping; ``common`` the depths per molecule the
        depths of the exposures are tied to (None: no prior)."""
        nd = self.n_depths
        lo = np.concatenate([np.full(nd, DEPTH_BOUNDS[0]), [-self.shift_bound]])
        hi = np.concatenate([np.full(nd, DEPTH_BOUNDS[1]), [self.shift_bound]])
        ln_ref = None if common is None else np.log(np.repeat(np.maximum(common, 1e-3), self.n_e))
        keep = sel.copy()
        q = None
        n_outer = CLIP_ITERATIONS if self.clip_sigma is not None else 1
        for it in range(REJECT_ITERATIONS):
            for _o in range(n_outer):
                idx = np.flatnonzero(keep)
                if idx.size < 10:
                    break

                def fun(th, idx=idx, q=q):
                    t, _ = self.transmission(th, q)
                    r = (yr[idx] - cr[idx] * t[idx]) / sr[idx]
                    if ln_ref is None:
                        return r
                    return np.concatenate([r, (np.log(th[:nd] + DEPTH_EPS) - ln_ref)
                                           / DEPTH_PRIOR_SIGMA])

                def jac(th, idx=idx, q=q):
                    _, j = self.transmission(th, q, jac=True)
                    assert j is not None
                    jj = -(cr[idx, None] * j[idx]) / sr[idx, None]
                    if ln_ref is None:
                        return jj
                    jp = np.zeros((nd, len(th)))
                    jp[np.arange(nd), np.arange(nd)] = 1.0 / ((th[:nd] + DEPTH_EPS)
                                                              * DEPTH_PRIOR_SIGMA)
                    return np.vstack([jj, jp])
                # The first fits robust (the astrophysical lines not yet
                # rejected would pull the depths up, and then the deep
                # telluric pixels of the start would be rejected with them)
                res = least_squares(fun, np.clip(theta, lo, hi), jac=jac, bounds=(lo, hi),
                                    method="trf", x_scale="jac", max_nfev=50,
                                    loss="soft_l1" if it == 0 and ROBUST_FIRST else "linear",
                                    f_scale=ROBUST_SCALE)
                theta = res.x
                if self.clip_sigma is not None:
                    t_e, _ = self.exposure_transmissions(theta)
                    q = self.exposure_weights(t_e, cont, dy)
            t, _ = self.transmission(theta, q)
            r = (yr - cr * t) / sr
            bad = sel & (r < -REJECT_SIGMA)
            new = sel & ~binary_dilation(bad, structure=np.ones(2 * self._grow + 1, bool))
            if np.array_equal(new, keep):
                break
            keep = new
        return theta, keep, q

    # --- Layer 3: the places of the nuisance components -----------------
    def lines(self, fit: TelluricFit, resol: np.ndarray, min_tau: float = NUISANCE_MIN_TAU
              ) -> "TemplateLines":
        """The lines of the template where a nuisance component may be
        placed (:class:`TemplateLines`): the local maxima of the optical
        depth of the template whose optical depth at the resolution of the
        spectrum, in the fitted combined model, exceeds ``min_tau``."""
        return template_lines(self.x, fit.transmission, resol, self.shifts + fit.shift_kms,
                              min_tau=min_tau)


@dataclasses.dataclass
class TemplateLines:
    """The lines of the template that can hold a nuisance component: their
    wavelength (nm, in the frame of the template), the range of their
    centre in the spectrum (nm; the shifts of the exposures plus the
    instrumental FWHM), their optical depth at the resolution in the model
    of layers 1-2 (``tau``, the scale of the prior), and the width bounds of
    a component there (sigma, km/s)."""
    lam_nm: np.ndarray
    lo_nm: np.ndarray
    hi_nm: np.ndarray
    tau: np.ndarray
    sigma_min: np.ndarray
    sigma_max: np.ndarray

    def __len__(self) -> int:
        return len(self.lam_nm)

    def near(self, lam_nm: float) -> List[int]:
        """The lines whose range holds ``lam_nm``."""
        return [int(i) for i in np.flatnonzero((self.lo_nm <= lam_nm) & (self.hi_nm >= lam_nm))]


def template_lines(x: np.ndarray, transmission: np.ndarray, resol: np.ndarray,
                   shifts_kms, min_tau: float = NUISANCE_MIN_TAU
                   ) -> TemplateLines:
    """The lines of the template (the local maxima of its optical depth
    over +-1 km/s) within the pixels ``x`` whose optical depth at the
    resolution, -ln of ``transmission`` (layer 1 or 2) at the line shifted by
    the mean of the shifts, exceeds ``min_tau``."""
    x = np.asarray(x, dtype=float)
    resol = np.broadcast_to(np.asarray(resol, dtype=float), x.shape)
    lam_t, tau_t, _ = telluric_template()
    step_kms = float((lam_t[1] - lam_t[0]) / lam_t[len(lam_t) // 2] * C_KMS)
    w = max(1, int(round(1.0 / step_kms)))
    peak = (tau_t == maximum_filter1d(tau_t, 2 * w + 1)) & (tau_t > 1e-4)
    s = np.asarray(shifts_kms, dtype=float)
    s_lo, s_hi, s_mid = float(s.min()), float(s.max()), float(np.mean(s))
    lam = lam_t[peak]
    at = lam * (1.0 + s_mid / C_KMS)
    inside = (at >= x[0]) & (at <= x[-1])
    lam, at = lam[inside], at[inside]
    with np.errstate(divide="ignore"):
        tau_pix = -np.log(np.clip(transmission, 1e-6, 1.0))
    i = np.clip(np.searchsorted(x, at), 0, len(x) - 1)
    # the deepest pixel within the range of the shifts
    tau_at = np.array([float(np.max(tau_pix[max(0, k - 3):k + 4])) for k in i])
    ok = tau_at > min_tau
    lam, tau_at, i = lam[ok], tau_at[ok], i[ok]
    fwhm = C_KMS / resol[i]
    sig_inst = fwhm / 2.3548
    lo = lam * (1.0 + (s_lo - fwhm) / C_KMS)
    hi = lam * (1.0 + (s_hi + fwhm) / C_KMS)
    sig_max = NUISANCE_WIDTH_MAX * sig_inst + 0.5 * (s_hi - s_lo)
    # one place per resolution element: of the lines closer than the
    # instrumental sigma, the deepest
    order = np.argsort(-tau_at)
    taken = np.zeros(len(lam), bool)
    chosen = []
    for k in order:
        if taken[k]:
            continue
        chosen.append(k)
        taken |= np.abs(C_KMS * np.log(lam / lam[k])) < sig_inst[k]
    keep = np.sort(np.array(chosen, dtype=int))
    return TemplateLines(lam_nm=lam[keep], lo_nm=lo[keep], hi_nm=hi[keep], tau=tau_at[keep],
                         sigma_min=sig_inst[keep], sigma_max=sig_max[keep])


def fit_tellurics(x: np.ndarray, xmin: np.ndarray, xmax: np.ndarray, y: np.ndarray,
                  dy: np.ndarray, resol, cont: np.ndarray, mask: np.ndarray,
                  options: TelluricOptions,
                  template: Optional[TelluricTemplate] = None
                  ) -> Tuple[TelluricFit, TelluricTemplate]:
    """Layer 2: the template model fitted to the flux ``y`` with the
    continuum ``cont`` on the pixels ``mask`` (the red side, in the first
    pass). Returns the fit and the model (to fit again or to place the
    nuisance components)."""
    tm = template if template is not None else TelluricTemplate(x, xmin, xmax, resol, options)
    return tm.fit(y, dy, cont, mask), tm


def nuisance_tau(v: np.ndarray, comps) -> np.ndarray:
    """The optical depth of the nuisance components ``comps`` (rows: v0
    km/s, a, sigma km/s) at the velocities ``v`` (km/s)."""
    out = np.zeros(len(v))
    for v0, a, s in np.asarray(comps, dtype=float).reshape(-1, 3):
        out += a * np.exp(-0.5 * ((v - v0) / s) ** 2)
    return out


def nuisance_derivatives(v: np.ndarray, comps) -> np.ndarray:
    """The derivatives of the optical depth of the nuisance components by
    their parameters (v0, a, sigma), (n_pix, 3 n)."""
    comps = np.asarray(comps, dtype=float).reshape(-1, 3)
    out = np.zeros((len(v), 3 * len(comps)))
    for k, (v0, a, s) in enumerate(comps):
        u = (v - v0) / s
        g = np.exp(-0.5 * u ** 2)
        out[:, 3 * k] = a * g * u / s
        out[:, 3 * k + 1] = g
        out[:, 3 * k + 2] = a * g * u ** 2 / s
    return out


def depth_prior_sigma(tau_line: float, frac: float = NUISANCE_PRIOR_FRAC) -> float:
    """The sigma of the prior on the optical depth of a nuisance component
    at a template line of optical depth ``tau_line``."""
    return frac * max(float(tau_line), NUISANCE_PRIOR_FLOOR)


def doublet_allowed(on_telluric_1: bool, on_telluric_2: bool, gain: Optional[float] = None,
                    tie: float = 2.0) -> bool:
    """The rule of 4.7 on the doublets (F54, F172): a doublet whose two
    lines are both on telluric pixels (the criterion of ``telluric_overlap``)
    is not a candidate unless it beats the telluric explanation (the
    nuisance components) by more than the tie threshold T; one line on a
    telluric is allowed (the other anchors it). ``gain`` the criterion of
    the telluric explanation less that of the doublet (None: not measured,
    the doublet not allowed). Step 1 does not compare the two hypotheses:
    the test of the doublets from the fitted lines (7e.5) gives ``gain``."""
    if not (on_telluric_1 and on_telluric_2):
        return True
    return gain is not None and gain > tie


__all__ = ["NUISANCE_PRIOR_FRAC", "TelluricFit", "TelluricOptions", "TelluricTemplate",
           "TemplateLines", "depth_prior_sigma", "doublet_allowed", "fit_tellurics", "nuisance_derivatives",
           "nuisance_tau", "template_lines"]
