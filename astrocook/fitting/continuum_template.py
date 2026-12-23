"""The continuum of step 1 on a quasar template (phase 7, PR 7e.4-bis;
``design/whole_model.md``, sections 14 and 15): two variants of the global
spline of :mod:`astrocook.fitting.first_pass`, options of the prototype, off
by default.

- ``mode="divide"`` (variant a)::

      C(v) = T(v) S(v)

  T the quasar composite (:func:`astrocook.core.templates.qso_composite`) at
  z_em, S a cubic B-spline whose knots are placed strategically: on the peak
  and the sides of each emission line, sparse elsewhere;
- ``mode="hybrid"`` (variant b)::

      C(v) = T_c(v) S(v) + sum_k a_k P_k(v - s_k)

  the composite split into a smooth continuum T_c and the profiles P_k of
  its emission lines (:func:`split_composite`), each with its amplitude a_k
  and its velocity shift s_k free.

Both are *linear* in their coefficients, so the windows, the polish and the
refit of the damped components of the first pass use them as they use the
plain spline: the basis functions are multiplied by the template, and each
emission line of the hybrid adds two columns, P_k and its derivative in the
shift (the shift linearised, and the profile moved to it after each solution
of the whole spectrum: :meth:`TemplateSpline.recentre`).

*The priors* (Gaussian, on the coefficients; ``TemplateOptions``): the
curvature of the ratio S from knot to knot, and in the hybrid the amplitude
of each line around that of the composite and its shift around z_em. They
are wide against the data where there are data, and hold the continuum where
there are none (a BAL region, a knot-free stretch under a damped component:
F207).
"""
import dataclasses
import functools
import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline, PchipInterpolator
from scipy.ndimage import gaussian_filter1d

from astrocook.core.templates import qso_composite
from astrocook.fitting.first_pass import GlobalSpline
from astrocook.fitting.lsf import C_KMS

MODES = ("divide", "hybrid")

#: The emission lines whose knots are placed (rest nm): the peaks of the
#: composite; Ly-b and OVI one blend, as in it
LINE_NM: Dict[str, float] = {
    "OVI": 103.2, "Ly_a": 121.567, "NV": 124.0, "SiIV": 139.8, "CIV": 154.9,
    "CIII]": 190.8, "MgII": 279.9}
#: The range of the composite (rest nm) that each profile of the hybrid
#: covers, between two points of the smooth continuum (``ANCHORS_NM``). The
#: minor lines (OI 1305, CII 1335, HeII 1640, FeII, ...) stay in T_c
PROFILE_NM: Dict[str, Tuple[float, float]] = {
    "OVI": (100.0, 110.0), "Ly_a": (114.5, 128.7), "SiIV": (135.5, 146.0),
    "CIV": (146.0, 161.0), "CIII]": (183.0, 199.0), "MgII": (266.0, 302.0)}
#: The points of the smooth continuum on the composite (rest nm): the ends of
#: the profiles; T_c is the composite itself outside them, and between the
#: two ends of a profile a power law
ANCHOR_HALF_NM = 0.3
#: NV on the red wing of Ly-a: the wing is interpolated (the logarithm of
#: the profile linear in wavelength) between these two (rest nm), NV what is
#: above it
NV_NM = (122.7, 126.8)


@dataclasses.dataclass(frozen=True)
class TemplateOptions:
    """The options of the continuum on the template."""
    mode: str = "divide"
    #: The spacing of the knots (km/s) away from the emission lines, by zone
    knots_kms: Tuple[Tuple[str, float], ...] = (("red", 2000.0), ("forest", 4000.0),
                                                ("lyb", 4000.0))
    #: The knots of each emission line, from its peak (km/s); empty: none
    line_knots_kms: Tuple[float, ...] = (-3000.0, -1500.0, 0.0, 1500.0, 3000.0)
    #: The prior on the curvature of the ratio: the sigma of the deviation of
    #: a coefficient from the line between its neighbours, in units of the
    #: level of the ratio (None: off)
    curvature: Optional[float] = 0.1
    #: The knots of the emission lines kept inside the span of a damped
    #: component (its wing leaves some light); never in a BAL region (masked,
    #: no data)
    keep_line_knots: bool = False
    #: The hybrid: the sigma of the amplitude of a line over that of the
    #: composite (the equivalent widths vary by about a factor 2 from quasar
    #: to quasar), and of its shift (km/s: the error of z_em and the
    #: blueshifts)
    amplitude_sigma: float = 0.5
    shift_sigma_kms: float = 500.0
    #: The sigma of the shift of the lines of high ionisation, SiIV and CIV,
    #: blueshifted by up to a few thousand km/s
    shift_sigma_high_kms: float = 1500.0

    def __post_init__(self):
        if self.mode not in MODES:
            raise ValueError(f"TemplateOptions: unknown mode {self.mode!r}, one of {MODES}")


#: The smoothing of the composite below 1200 A (the sigma of a Gaussian, km/s, small
#: against the emission lines, FWHM 3000 and more) and the step of its grid
SMOOTH_KMS = 400.0
STEP_KMS = 50.0


@functools.cache
def _log_composite() -> PchipInterpolator:
    """The logarithm of the composite against the logarithm of the rest
    wavelength (nm). Below about 1200 A the file holds the bins of its source
    (3-5 A, 1000-1500 km/s) as steps on a finer grid: a run of equal values
    is one point at its centre here, or the steps, of several per cent on the
    OVI emission, would enter the continuum."""
    x, y = qso_composite()
    start = np.flatnonzero(np.concatenate([[True], np.diff(y) != 0]))
    stop = np.append(start[1:], len(y))
    xc = np.array([math.sqrt(x[i] * x[j - 1]) for i, j in zip(start, stop, strict=True)])
    f = PchipInterpolator(np.log(xc / 10.0), np.log(y[start]), extrapolate=False)
    # Where two pieces overlap (1130-1200 A) the steps are left as teeth of
    # 1-2 per cent every 1400 km/s: smoothed below 1200 A, and not redward
    # (the peak of the Ly-a is narrow), the two joined over 1190-1200 A
    u = np.arange(f.x[0], f.x[-1], STEP_KMS / C_KMS)
    y0 = f(u)
    smooth = gaussian_filter1d(y0, SMOOTH_KMS / STEP_KMS, mode="nearest")
    w = np.clip((np.exp(u) - 119.0) / 1.0, 0.0, 1.0)
    return PchipInterpolator(u, w * y0 + (1.0 - w) * smooth, extrapolate=False)


def composite(rest_nm) -> np.ndarray:
    """The composite at the rest wavelengths ``rest_nm`` (nm), without the
    steps of its bins; constant beyond its ends."""
    f = _log_composite()
    u = np.clip(np.log(np.asarray(rest_nm, dtype=float)), f.x[0], f.x[-1])
    return np.exp(f(u))


def _level(nm: float) -> float:
    """The composite around ``nm`` (the mean over +-ANCHOR_HALF_NM)."""
    return float(np.mean(composite(np.linspace(nm - ANCHOR_HALF_NM, nm + ANCHOR_HALF_NM, 13))))


def smooth_continuum(rest_nm) -> np.ndarray:
    """T_c: the composite with a power law in place of each profile."""
    lam = np.asarray(rest_nm, dtype=float)
    out = composite(lam)
    for lo, hi in PROFILE_NM.values():
        y0, y1 = _level(lo), _level(hi)
        m = (lam > lo) & (lam < hi)
        law = y0 * (lam / lo) ** (math.log(y1 / y0) / math.log(hi / lo))
        out = np.where(m, np.minimum(law, out), out)
    return out


@functools.cache
def split_composite() -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """The profiles of the emission lines of the composite: name ->
    (velocity from the peak in km/s, profile in the units of the
    composite), zero at the ends."""
    out: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    for name, (lo, hi) in PROFILE_NM.items():
        lam = np.exp(np.arange(math.log(lo), math.log(hi), 50.0 / C_KMS))
        p = np.clip(composite(lam) - smooth_continuum(lam), 0.0, None)
        if name == "Ly_a":
            inside = (lam > NV_NM[0]) & (lam < NV_NM[1])
            wing = p.copy()
            lp = np.log(np.interp(NV_NM, lam, p))
            wing[inside] = np.minimum(
                p[inside], np.exp(np.interp(lam[inside], NV_NM, lp)))
            out["NV"] = (C_KMS * np.log(lam / LINE_NM["NV"]), p - wing)
            p = wing
        out[name] = (C_KMS * np.log(lam / LINE_NM[name]), p)
    return out


def _profile(name: str, v: np.ndarray) -> np.ndarray:
    vp, p = split_composite()[name]
    return np.interp(v, vp, p, left=0.0, right=0.0)


class TemplateSpline(GlobalSpline):
    """The continuum on the template, in place of the plain spline: ``basis``
    (the pixels by the coefficients) holds the template. The coefficients of the spline come first, then two per
    emission line (hybrid): the amplitude, in units of that of the composite
    at the level ``ref``, and the amplitude times the shift from the present
    one (in 1000 km/s)."""

    #: The unit of the shift columns (km/s)
    SHIFT_UNIT = 1000.0

    def __init__(self, x_nm: np.ndarray, z_em: float, opts: TemplateOptions,
                 exclude: Optional[Sequence[Tuple[float, float]]] = None,
                 masked: Optional[Sequence[Tuple[float, float]]] = None):
        """``exclude``: intervals of velocity (km/s from the first pixel)
        with no knot inside; ``masked``: those of them without data."""
        self.x = np.asarray(x_nm, dtype=float)
        self.opts = opts
        self.z_em = float(z_em)
        self.v = C_KMS * np.log(self.x / self.x[0])
        v_end = float(self.v[-1])
        rest = self.x / (1.0 + self.z_em)
        full = composite(rest)
        #: The template is normalised to a median of 1 over the pixels
        self.norm = float(np.median(full))
        self.full = full / self.norm
        self.template = (self.full if opts.mode == "divide"
                         else smooth_continuum(rest) / self.norm)
        self.line_v = {k: C_KMS * math.log(lam * (1.0 + self.z_em) / self.x[0])
                       for k, lam in LINE_NM.items()}
        self.inner = self._knots(v_end, exclude or (), masked or ())
        self.t = np.concatenate([[0.0] * 3, self.inner, [v_end] * 3])
        spline = BSpline.design_matrix(np.clip(self.v, 0.0, v_end), self.t, 3)
        self.spline_basis = (sparse.diags(self.template) @ spline).tocsc()
        self.n_spline = self.spline_basis.shape[1]
        peak = np.array([float(np.mean(self.t[j + 1:j + 4])) for j in range(self.n_spline)])
        #: The emission lines of the hybrid that reach the pixels, and their
        #: shifts (km/s, positive to the red)
        self.lines: List[str] = []
        if opts.mode == "hybrid":
            for k, (vp, p) in split_composite().items():
                reach = vp[p > 0.05 * p.max()]
                if np.any((self.v > self.line_v[k] + reach[0]) & (self.v < self.line_v[k] + reach[-1])):
                    self.lines.append(k)
        self.shifts = np.zeros(len(self.lines))
        self.n = self.n_spline + 2 * len(self.lines)
        #: The window of a line is the one that holds its peak (at z_em)
        self.peak = np.concatenate([peak, np.repeat([self.line_v[k] for k in self.lines], 2)])
        #: The kind of window that frees a coefficient: any for the spline;
        #: the red side for the lines from Ly-a redward (the forest does not
        #: hold their amplitude), the forest for the others
        self.kind = np.array([""] * self.n_spline + [
            "red" if LINE_NM[k] >= LINE_NM["Ly_a"] else "forest"
            for k in self.lines for _ in range(2)], dtype=object)
        self.c = np.zeros(self.n)
        self.basis = self._full_basis()
        # The stiffness of the forest is not combined with the template
        self.stiff_rows = np.zeros(0, int)
        self.d2 = self._second_differences(peak)
        #: The level of the ratio (set by :meth:`set_level`): the scale of
        #: the priors
        self.ref = 1.0
        self._set_prior()

    def _shift_sigma(self, i: int) -> float:
        return (self.opts.shift_sigma_high_kms if self.lines[i] in ("SiIV", "CIV")
                else self.opts.shift_sigma_kms)

    def _knots(self, v_end: float, exclude, masked) -> np.ndarray:
        spacing = dict(self.opts.knots_kms)
        fixed = sorted(self.line_v[k] + d for k in LINE_NM for d in self.opts.line_knots_kms
                       if 0.0 < self.line_v[k] + d < v_end)
        merged: List[float] = [0.0]
        for k in fixed:
            if k - merged[-1] >= 1000.0:
                merged.append(k)
        if len(merged) > 1 and v_end - merged[-1] < 1000.0:
            merged.pop()
        bounds = [C_KMS * math.log(lam * (1.0 + self.z_em) / self.x[0])
                  for lam in (102.572, LINE_NM["Ly_a"])]
        if not self.opts.line_knots_kms:
            # Without knots on the lines a zone still begins with its own
            merged += [b for b in bounds if 1000.0 < b < v_end - 1000.0]
        merged.append(v_end)
        out = [0.0]
        for a, b in zip(merged[:-1], merged[1:], strict=True):
            mid = 0.5 * (a + b)
            zone = "lyb" if mid < bounds[0] else "forest" if mid < bounds[1] else "red"
            n = max(1, int(round((b - a) / spacing[zone])))
            out.extend(a + (b - a) * (i + 1) / n for i in range(n))
        out[-1] = v_end
        keep = fixed if self.opts.keep_line_knots else []

        def dropped(k: float) -> bool:
            where = masked if any(abs(k - f) < 1e-6 for f in keep) else [*exclude, *masked]
            return any(lo < k < hi for lo, hi in where)
        out = [out[0], *[k for k in out[1:-1] if not dropped(k)], out[-1]]
        return np.array(out)

    @staticmethod
    def _diff_rows(peak: np.ndarray):
        """The rows c[j] - (the line between c[j-1] and c[j+1] at the peak
        j), 1 <= j <= n - 2: the peaks are not evenly spaced."""
        n = len(peak)
        j = np.arange(1, n - 1)
        w = (peak[j] - peak[j - 1]) / (peak[j + 1] - peak[j - 1])
        rows = np.tile(j - 1, 3)
        return sparse.csr_matrix(
            (np.concatenate([-(1.0 - w), np.ones(n - 2), -w]),
             (rows, np.concatenate([j - 1, j, j + 1]))), shape=(n - 2, n))

    def _second_differences(self, peak: np.ndarray):
        # Twice the rows: [-1, 2, -1] on even knots, as the plain spline
        d = 2.0 * self._diff_rows(peak)
        return sparse.hstack([d, sparse.csr_matrix((d.shape[0], self.n - self.n_spline))]).tocsr()

    def _line_columns(self) -> np.ndarray:
        cols = np.zeros((len(self.x), 2 * len(self.lines)))
        h = 100.0
        for i, k in enumerate(self.lines):
            v = self.v - self.line_v[k] - self.shifts[i]
            cols[:, 2 * i] = _profile(k, v) / self.norm
            cols[:, 2 * i + 1] = ((_profile(k, v - h) - _profile(k, v + h))
                                  / (2 * h) * self.SHIFT_UNIT / self.norm)
        return cols

    def _full_basis(self):
        if not self.lines:
            return self.spline_basis
        return sparse.hstack([self.spline_basis, sparse.csc_matrix(self._line_columns())]).tocsc()

    def freed_by(self, kind: str) -> np.ndarray:
        return np.array([k in ("", kind) for k in self.kind], dtype=bool)

    # --- The priors --------------------------------------------------------

    def set_level(self, y: np.ndarray, good: np.ndarray) -> None:
        """The level of the ratio, the scale of the priors: the median of
        the flux over the whole composite on the red side (without one, the
        80th percentile, above the forest)."""
        red = good & (self.v >= self.line_v["Ly_a"])
        if red.sum() >= 50:
            ref = float(np.median(y[red] / self.full[red]))
        else:
            ref = float(np.percentile((y / self.full)[good], 80)) if good.any() else 1.0
        if np.isfinite(ref) and ref > 0:
            self.ref = ref
            self._set_prior()

    def _set_prior(self) -> None:
        """The priors as residuals A c - r0."""
        rows, r0 = [], []
        o = self.opts
        if o.curvature is not None and self.n_spline > 2:
            rows.append(0.5 * self.d2 / (o.curvature * self.ref))
            r0.append(np.zeros(self.n_spline - 2))
        for i in range(len(self.lines)):
            ja, js = self.n_spline + 2 * i, self.n_spline + 2 * i + 1
            sa, ss = o.amplitude_sigma * self.ref, self._shift_sigma(i) * self.ref
            rows.append(sparse.csr_matrix(
                ([1.0 / sa, self.shifts[i] / ss, self.SHIFT_UNIT / ss],
                 ([0, 1, 1], [ja, ja, js])), shape=(2, self.n)))
            r0.append(np.array([self.ref / sa, 0.0]))
        self.prior_a = (sparse.vstack(rows).tocsr() if rows
                        else sparse.csr_matrix((0, self.n)))
        self.prior_r0 = np.concatenate(r0) if r0 else np.zeros(0)

    def recentre(self) -> float:
        """The profiles moved to the shifts of the solution (the shift was
        linear), within three sigma of the prior; the largest move (km/s)."""
        if not self.lines:
            return 0.0
        moved = 0.0
        for i in range(len(self.lines)):
            cap = 3.0 * self._shift_sigma(i)
            ja = self.n_spline + 2 * i
            amp = self.c[ja]
            if amp <= 0.05 * self.ref:
                step = 0.0
            else:
                # At most 1000 km/s at once: the linear form does not hold
                # beyond a fraction of the width
                step = float(np.clip(self.c[ja + 1] / amp * self.SHIFT_UNIT, -1000.0, 1000.0))
            new = float(np.clip(self.shifts[i] + step, -cap, cap))
            moved = max(moved, abs(new - self.shifts[i]))
            self.shifts[i] = new
            self.c[ja + 1] = 0.0
        self.basis = self._full_basis()
        self._set_prior()
        return moved

    def search_shifts(self, w: np.ndarray, rhs_pix: np.ndarray, sweeps: int = 2) -> None:
        """The shifts found on a grid, before the linear steps of
        :meth:`recentre` (a blueshift of the size of the width is out of
        their reach): for each line in turn, over +-2 sigma of its prior, the
        solution of the whole continuum with every shift fixed that has the
        smallest chi2 (the priors included). ``w`` the weights of the pixels,
        ``rhs_pix`` the weights times the data."""
        if not self.lines:
            return
        js = self.n_spline + 2 * np.arange(len(self.lines)) + 1
        free = np.setdiff1d(np.arange(self.n), js)
        use = np.flatnonzero(w > 0)
        sb = self.spline_basis[use].tocsr()
        ns = self.n_spline
        ww, rp = w[use], rhs_pix[use]
        a_ss = (sb.T @ sb.multiply(ww[:, None])).toarray()
        r_s = np.asarray(sb.T @ rp).ravel()
        lam = 1e-4 * float(np.median(np.diag(a_ss)[np.diag(a_ss) > 0]))
        a_ss += lam * (self.d2.T @ self.d2).toarray()[:ns, :ns]

        def value(cols: np.ndarray) -> float:
            """-2 ln of the likelihood and the priors, up to a constant."""
            k = len(self.lines)
            a = np.zeros((ns + k, ns + k))
            a[:ns, :ns] = a_ss
            wc = cols * ww[:, None]
            a[:ns, ns:] = np.asarray(sb.T @ wc)
            a[ns:, :ns] = a[:ns, ns:].T
            a[ns:, ns:] = cols.T @ wc
            rhs = np.concatenate([r_s, cols.T @ rp])
            self._set_prior()
            assert self.prior_a is not None
            pa = self.prior_a[:, free].toarray()
            # The shift itself at its place on the grid: its prior in full
            sig = np.array([self._shift_sigma(i) for i in range(k)])
            keep = np.ones(len(self.prior_r0), bool)
            keep[len(keep) - 2 * k + 1::2] = False
            a += pa[keep].T @ pa[keep]
            rhs = rhs + pa[keep].T @ self.prior_r0[keep]
            c = np.linalg.solve(a, rhs)
            return float(-rhs @ c + np.sum((self.shifts / sig) ** 2))

        def column(i: int) -> np.ndarray:
            k = self.lines[i]
            return _profile(k, self.v[use] - self.line_v[k] - self.shifts[i]) / self.norm
        cols = np.column_stack([column(i) for i in range(len(self.lines))])
        for _ in range(sweeps):
            for i in range(len(self.lines)):
                best = None
                for s in np.linspace(-2.0, 2.0, 9) * self._shift_sigma(i):
                    self.shifts[i] = s
                    cols[:, i] = column(i)
                    val = value(cols)
                    if best is None or val < best[0]:
                        best = (val, float(s))
                assert best is not None
                self.shifts[i] = best[1]
                cols[:, i] = column(i)
        self.basis = self._full_basis()
        self._set_prior()

    def record(self) -> Optional[dict]:
        """The options, the knots and the emission lines at the end."""
        j = self.n_spline
        return dict(options=dataclasses.asdict(self.opts), n_knots=int(len(self.inner)),
                    level=self.ref,
                    lines={k: dict(amplitude=float(self.c[j + 2 * i] / self.ref),
                                   shift_kms=float(self.shifts[i]))
                           for i, k in enumerate(self.lines)})


__all__ = ["LINE_NM", "MODES", "TemplateOptions", "TemplateSpline", "composite",
           "smooth_continuum", "split_composite"]
