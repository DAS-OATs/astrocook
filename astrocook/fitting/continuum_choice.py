"""The choice of the continuum of the forest by the data (phase 7, PR
7e.4-quater; ``design/whole_model.md``, section 16): an option of the
prototype of step 1 (:mod:`astrocook.fitting.first_pass`), off by default.

No form of the continuum is the best on every spectrum: on the mocks the
spline on the quasar composite (:mod:`astrocook.fitting.continuum_template`,
``divide``), on most of the twins of real quasars the plain spline. The two,
both started on the envelope of the forest, are fitted and compared:

1. *The red side is fitted once*, with the plain spline (the spline on the
   composite adds weak spurious lines there): its lines, the scale of the
   errors, the strong absorbers and the pixels are common to the two.
2. *The forest is fitted twice*, from the same state: with the plain spline,
   and with the one on the composite, each started again on the envelope and
   refitted on the red side with the lines fixed (:func:`fork`).
3. *The lower BIC* over the pixels of the forest wins (:func:`bic`).
4. When the composite wins, the continuum and the lines of the red side stay
   those of the plain spline, joined just redward of the peak of the Ly-a
   emission (:func:`splice`).
"""
import copy
import dataclasses
import math
from typing import Dict, List, Optional, Tuple

import numpy as np

from astrocook.fitting import first_pass as fp
from astrocook.fitting import strong_absorbers as sa
from astrocook.fitting.continuum_template import TemplateOptions
from astrocook.fitting.lsf import C_KMS

#: The two continua compared
CANDIDATES = ("plain", "template")


@dataclasses.dataclass(frozen=True)
class ChoiceOptions:
    """The options of the choice."""
    template: TemplateOptions = TemplateOptions("divide")
    #: The zones (:func:`astrocook.fitting.first_pass.zone_of`) whose pixels
    #: and lines enter the BIC
    zones: Tuple[str, ...] = ("forest",)
    #: The residuals are clipped at this many sigma: a few pixels that
    #: neither model fits do not decide
    clip_sigma: float = 6.0
    #: The parameters of a line
    per_line: int = 3
    #: The red side when the composite wins: ``"plain"``, that of the plain
    #: spline, or ``"template"``, the red lines refitted under the composite
    red: str = "plain"
    #: The two continua are joined over this interval redward of the Ly-a
    #: emission (km/s)
    join_kms: float = 2000.0

    def __post_init__(self):
        if self.red not in CANDIDATES:
            raise ValueError(f"ChoiceOptions: unknown red {self.red!r}, one of {CANDIDATES}")


def fork(run: "fp._Run", template: Optional[TemplateOptions]) -> "fp._Run":
    """A copy of ``run`` after its red side, with the continuum on the
    template (None: the plain spline): started again on the pixels and on
    the envelope of the forest, then refitted on the red side with its lines
    fixed. The forest is held at its start: in the refit of the whole spline
    the few points of the envelope next to the Ly-a emission did not hold it,
    and in 2 of the first 7 cases it swung to several times the continuum,
    down to negative values (section 16.3; F212). Its time counts from here."""
    new = copy.deepcopy(run)
    new.seconds = 0.0
    st = new.st
    st.template = template
    st.spline = fp._make_spline(st.x, st.z_em, template, st.exclude, st.masked, st.envelope)
    st.coef_done = np.zeros(st.spline.n, bool)
    good = np.isfinite(st.y) & np.isfinite(st.dy)
    t = np.clip(st.telluric, 1e-3, 1.0) if st.telluric is not None else None
    if st.damped:
        fd = sa.damped_flux(st.x, st.xmin, st.xmax, st.resol, st.damped)
        t = fd if t is None else t * fd
    st.spline.start(np.where(good, st.y, 0.0), np.where(good, st.dy, 1.0), good, t)
    v_lya = C_KMS * math.log(fp.LYA_NM * (1.0 + st.z_em) / st.x[0])
    fp._polish(st, hold=st.spline.peak < v_lya)
    return new


def bic(x: np.ndarray, y: np.ndarray, dy: np.ndarray, z_em: float,
        results: Dict[str, fp.FirstPassResult], opts: ChoiceOptions,
        zones: Optional[Tuple[str, ...]] = None) -> Dict[str, dict]:
    """The BIC of each result on the same pixels: those of ``zones``
    (default ``opts.zones``) with data where *every* model is valid (a BAL
    region is masked: no data, no model)."""
    where = opts.zones if zones is None else zones
    ok = np.isin(fp.zone_of(x, z_em), where) & np.isfinite(y) & np.isfinite(dy) & (dy > 0)
    for r in results.values():
        ok &= np.isfinite(r.model)
    n = int(ok.sum())
    out = {}
    for name, r in results.items():
        chi2 = float(np.sum(np.minimum(((y - r.model)[ok] / dy[ok]) ** 2, opts.clip_sigma ** 2)))
        lines = int(np.isin(fp.zone_of(r.lam_nm, z_em), where).sum()) if len(r.lines) else 0
        out[name] = dict(n_pix=n, n_lines=lines, chi2=chi2,
                         bic=chi2 + opts.per_line * lines * math.log(max(n, 1)))
    return out


def splice(x: np.ndarray, z_em: float, plain: fp.FirstPassResult, template: fp.FirstPassResult,
           join_kms: float) -> fp.FirstPassResult:
    """The result on the template blueward of the Ly-a emission, the plain
    one redward: the continuum passes from one to the other linearly over
    ``join_kms`` from the emission, the lines and the absorption at the
    middle of the interval."""
    v = C_KMS * np.log(x / (fp.LYA_NM * (1.0 + z_em)))
    w = np.clip(v / join_kms, 0.0, 1.0) if join_kms > 0 else (v > 0).astype(float)
    cont = w * plain.cont + (1.0 - w) * template.cont
    mid = 0.5 * join_kms
    with np.errstate(divide="ignore", invalid="ignore"):
        flux = np.where(v > mid, plain.model / plain.cont, template.model / template.cont)
    lines: Dict[str, List[np.ndarray]] = {k: [] for k in ("lines", "errors", "origin", "on")}
    for r, red in ((template, False), (plain, True)):
        vl = C_KMS * np.log(r.lam_nm / (fp.LYA_NM * (1.0 + z_em)))
        sel = (vl > mid) == red
        for k, a in (("lines", r.lines), ("errors", r.errors), ("origin", r.origin),
                     ("on", r.on_telluric)):
            if a is not None:
                lines[k].append(a[sel])
    return dataclasses.replace(
        template, cont=cont, model=cont * flux, lines=np.concatenate(lines["lines"]),
        errors=np.concatenate(lines["errors"]), origin=np.concatenate(lines["origin"]),
        on_telluric=np.concatenate(lines["on"]) if lines["on"] else None,
        telluric=(None if plain.telluric is None or template.telluric is None
                  else np.where(v > mid, plain.telluric, template.telluric)),
        tellurics=plain.tellurics,
        windows=[r for r in plain.windows if r["kind"] == "red"]
        + [r for r in template.windows if r["kind"] != "red"])


def choose(x: np.ndarray, y: np.ndarray, dy: np.ndarray, z_em: float,
           results: Dict[str, fp.FirstPassResult], opts: ChoiceOptions,
           red_seconds: float = 0.0) -> fp.FirstPassResult:
    """The result with the lower BIC (the plain one at a tie, or without a
    forest); ``dy`` the errors as scaled in the fits. The two results stay in
    ``choice["candidates"]``; ``red_seconds`` the time of the red side, common
    to the two."""
    b = bic(x, y, dy, z_em, results, opts)
    taken = "template" if b["template"]["bic"] < b["plain"]["bic"] else "plain"
    out = results[taken]
    if taken == "template" and opts.red == "plain":
        out = splice(x, z_em, results["plain"], results["template"], opts.join_kms)
    return dataclasses.replace(
        out, seconds=red_seconds + sum(r.seconds for r in results.values()),
        choice=dict(taken=taken, bic=b, delta=b["template"]["bic"] - b["plain"]["bic"],
                    red=opts.red, candidates=dict(results)))


def choose_forest(run: "fp._Run", opts: ChoiceOptions) -> fp.FirstPassResult:
    """The two forests from a run after its red side, and the choice."""
    st = run.st
    y, dy, x, z_em = st.y, st.dy * st.scale, st.x, st.z_em
    runs = {"plain": fork(run, None), "template": fork(run, opts.template)}
    results = {}
    for name, r in runs.items():
        fp.forest_side(r)
        results[name] = fp.finish(r)
    return choose(x, y, dy, z_em, results, opts, run.seconds)


__all__ = ["CANDIDATES", "ChoiceOptions", "bic", "choose", "choose_forest", "fork", "splice"]
