"""The measure of the prototype of step 1 (phase 7, PR 7e.2): the first
pass of :mod:`astrocook.fitting.first_pass` under its two rules of the stop
(``density``, the Laplace evidence with a Poisson prior on the density of
the lines; ``fallback``, BIC outside the forest and SpIC_H in it), each on
its own path, on two sets:

- ``windows``: the nine windows of 7e.0 and 7e.0-bis (``holistic_step1.py``:
  grid ``robustness``, z_em 4.5, case ``telluric``; R 45000 at S/N 30 and
  100 and R 8900 at S/N 30, seeds 0-2; the forest 610-622 nm and a red
  window of 8000 km/s on a telluric band), the first pass run on the pixels
  of the window alone, the telluric transmission of the mock given as the
  column ``telluric`` (layer 1 of 4.7, exact: the analogue of the exact
  template of 7e.0); on S/N 100 also with the errors scaled by 0.8 and
  1.25 (F29: the scale s_1 of 4.2 should find and undo them). The metrics
  are those of 7e.0-bis (``holistic_step1.continuum_bias``, ``line_metrics``,
  ``doublet_metrics``), for the comparison with section 2 of
  ``design/whole_model.md``;
- ``dev``: the development set of 7a.1-ter (16 realistic mocks,
  ``realistic_benchmark.DEV_SET``), the whole spectrum, the z_em perturbed
  as the benchmark; per zone the metrics of step 1 (``zone_metrics``): the
  continuum against the true one, the lines against the true ones (the
  completeness of the detectable metal lines and the spurious lines on the
  red side, the H I of log N >= 13 found in the forest), the chi2 / N of
  the cores, the scale of the errors found against the injected one, the
  windows at the cap, the time.

Usage::

    python benchmarks/first_pass_step1.py --set windows|dev [--workers 4]
        [--rules density fallback] [--names ...] [--output FILE]
    python benchmarks/first_pass_step1.py --report FILE

The aggregate JSON (no per-pixel data) goes to
``benchmarks/results/first_pass_step1.json`` by default; ``--report``
prints the tables of section 9 of ``design/whole_model.md``. The mocks are
cached as by their own scripts (``--cache``).
"""
import argparse
import json
import os
import sys
import tempfile
import time
from multiprocessing import Pool
from pathlib import Path

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
for _p in (ROOT, ROOT / "benchmarks"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import holistic_step1 as h  # noqa: E402
import realistic_benchmark as rb  # noqa: E402
import validate_mocks as vm  # noqa: E402
from astrocook.core.atomic_data import ATOM_DATA  # noqa: E402
from astrocook.fitting import first_pass as fp  # noqa: E402
from astrocook.fitting.lsf import PixelLSF  # noqa: E402
from astrocook.mocks.physics import C_KMS, transitions  # noqa: E402
from astrocook.mocks.telluric import telluric_optical_depth  # noqa: E402

RESULT = ROOT / "benchmarks" / "results" / "first_pass_step1.json"
#: The variants run: the two rules of the plan, and the density rule with
#: the populations of the literature only (section 9.2); the fallback with
#: the prior on the mean transmission of the forest (PR 7e.2-bis, section
#: 10): F(z) of Becker et al. 2013 (the F(z) the realistic mocks are checked
#: against: optimistic), of FG08 (0.045 below the mocks at z 4, F187: a
#: prior off the truth), and Becker et al. with sigma a quarter (is the
#: width what limits it?)
PRIOR_VARIANTS = {
    "prior": fp.ForestPrior(),
    "prior_fg08": fp.ForestPrior(transmission="fg08"),
    "prior_x4": fp.ForestPrior(scale=0.25),
}
#: The prior centred on the true mean transmission of the mock over the
#: pixels of the prior (the truth map, every category: the forest, the
#: strong H I, the metals), a constant: the best F(z) possible, the measure
#: of the strength of the form apart from the F(z) (the dev set only; the
#: realistic mocks are 2-15 per cent below Becker et al. 2013 there,
#: section 10); with sigma as the default and a quarter of it
ORACLE_SCALES = {"prior_true": 1.0, "prior_true_x4": 0.25}
#: The stiffness of the continuum of the forest (PR 7e.2-ter, section 11):
#: the fallback with the penalty on the second differences of the
#: coefficients, s the fractional curvature allowed per knot; the grid run
#: first (any other s by the name, ``fallback_stiff_<s>``)
STIFF_GRID = ("0.05", "0.02", "0.01", "0.005")
#: The tellurics (PR 7e.3, section 12), the fallback with: ``tell2`` the
#: template model (layer 2) with the barycentric shifts of the exposures
#: (from the truth, as from the headers), a depth per molecule and exposure
#: and the emulation of the clipping at 3 sigma; ``tell2_noclip`` without
#: the emulation; ``tell2_noshift`` one exposure with its shift free (no
#: headers); ``tell23`` layer 2 and the nuisance components (layer 3);
#: ``tell3`` the nuisance components alone, on top of the column (layer 1:
#: the mocks with the column; without it, as the fallback)
TELL_VARIANTS = ("tell2", "tell2_noclip", "tell2_noshift", "tell23", "tell3")
#: The strong absorbers found first (PR 7e.4, section 13), the fallback
#: with: ``dla`` the damped components found and held in the model (no knot
#: in their span, refitted after the forest); ``dla_true`` the same with
#: the true components of log N >= 19 given (the treatment apart from the
#: search); ``dla_norefit`` without the refit; ``bal`` the BAL troughs found
#: and masked as regions; ``bal_true`` the true troughs given; ``strong``
#: both searches
STRONG_VARIANTS = ("dla", "dla_true", "dla_norefit", "bal", "bal_true", "strong")
VARIANTS = ("fallback", "density", "density_lit",
            *(f"fallback_{k}" for k in [*PRIOR_VARIANTS, *ORACLE_SCALES]),
            *(f"fallback_stiff_{s}" for s in STIFF_GRID),
            *(f"fallback_{k}" for k in TELL_VARIANTS),
            *(f"fallback_{k}" for k in STRONG_VARIANTS))


def telluric_options(variant, truth):
    """The options of the tellurics of a variant ``fallback_tell*`` for
    a mock (its exposures: the shifts from the truth, equal weights)."""
    from astrocook.fitting.tellurics import TelluricOptions
    key = variant[len("fallback_"):]
    te = truth.telluric_exposures
    shifts = tuple(float(e.shift_kms) for e in te.exposures) if te is not None else None
    clip = None if te is None else te.clip_sigma
    return {
        "tell2": TelluricOptions(shifts_kms=shifts, clip_sigma=clip),
        "tell2_noclip": TelluricOptions(shifts_kms=shifts),
        "tell2_noshift": TelluricOptions(),
        "tell23": TelluricOptions(shifts_kms=shifts, clip_sigma=clip, nuisance=True),
        "tell3": TelluricOptions(shifts_kms=shifts, clip_sigma=clip, nuisance=True,
                                 template=False),
    }[key]


def template_options(name):
    """The options of the continuum on the template (PR 7e.4-bis, section
    15) from the second part of a variant ``<variant>+<name>``: ``divide`` or
    ``hybrid``, then any of ``_f<km/s>`` (the knots of the forest and of the
    Ly-b region), ``_r<km/s>`` (of the red side), ``_c<sigma>`` (the prior on
    the curvature; ``_c0``: off), ``_k`` or ``_n`` (the knots of the emission
    lines kept, or not, in the span of a damped component), ``_e`` (the
    start of the forest on the envelope, read by :func:`_rule_args`)."""
    from astrocook.fitting.continuum_template import TemplateOptions
    mode, *rest = name.split("_")
    opts = TemplateOptions(mode)
    knots = dict(opts.knots_kms)
    curvature, keep = opts.curvature, opts.keep_line_knots
    for part in rest:
        if part == "e":
            continue
        if part in ("k", "n"):
            keep = part == "k"
            continue
        value = float(part[1:])
        if part[0] == "f":
            knots.update(forest=value, lyb=value)
        elif part[0] == "r":
            knots["red"] = value
        elif part[0] == "c":
            curvature = value or None
        else:
            raise ValueError(f"unknown option {part!r} of the template")
    return TemplateOptions(mode, knots_kms=tuple(knots.items()), curvature=curvature,
                           keep_line_knots=keep)


def _variant(name):
    """A variant of the list, ``fallback_stiff_<s>`` for any s, or a
    variant and the template (``fallback_dla+hybrid``) or the start of the
    forest on the envelope (``fallback_dla+env``)."""
    if "+" in name:
        base, tpl = name.split("+", 1)
        try:
            if tpl != "env":
                template_options(tpl)
        except ValueError as exc:
            raise argparse.ArgumentTypeError(str(exc)) from exc
        _variant(base)
        return name
    if name in VARIANTS:
        return name
    for pre in ("fallback_stiffdone_", "fallback_stiff_"):
        if name.startswith(pre):
            try:
                float(name[len(pre):])
                return name
            except ValueError:
                pass
    raise argparse.ArgumentTypeError(f"unknown variant {name!r}")


def strong_options(variant, truth, z_em):
    """The options ``damped`` and ``bal`` of a variant of the strong
    absorbers for a mock (the oracles from its truth: the damped components
    of log N >= 19, the BAL troughs in the frame of the z_em given)."""
    from astrocook.fitting.strong_absorbers import BALOptions, DampedOptions
    key = variant[len("fallback_"):]
    out = {}
    if key in ("dla", "strong"):
        out["damped"] = DampedOptions()
    if key == "dla_norefit":
        out["damped"] = DampedOptions(refit=False)
    if key == "dla_true":
        out["damped"] = DampedOptions(known=tuple(
            (c.z, c.logN, c.b) for c in truth.components
            if c.series.startswith("Ly") and c.logN >= 19.0))
    if key in ("bal", "strong"):
        out["bal"] = BALOptions()
    if key == "bal_true":
        # The velocities of the truth are from the true z_em; the regions
        # are marked from the z_em given
        dv = C_KMS * np.log((1 + z_em) / (1 + truth.z_em))
        out["bal"] = BALOptions(known=tuple((b.v_min_kms + dv, b.v_max_kms + dv)
                                            for b in truth.bal_troughs))
    return out


def _rule_args(variant, z_em, true_transmission=None, truth=None):
    if "+" in variant:
        base, tpl = variant.split("+", 1)
        out = _rule_args(base, z_em, true_transmission, truth)
        if tpl == "env":
            return dict(out, envelope=True)
        return dict(out, template=template_options(tpl), envelope="e" in tpl.split("_"))
    if variant[len("fallback_"):] in STRONG_VARIANTS:
        if truth is None:
            raise ValueError(f"{variant}: the dev set only")
        return dict(rule="fallback", **strong_options(variant, truth, z_em))
    if variant[len("fallback_"):] in TELL_VARIANTS:
        if truth is None:
            raise ValueError(f"{variant}: the dev set only")
        return dict(rule="fallback", tellurics=telluric_options(variant, truth))
    if variant == "density_lit":
        return dict(rule="density", density=fp.literature_density(z_em))
    if variant.startswith("fallback_stiffdone_"):
        return dict(rule="fallback", forest_stiffness=float(variant[len("fallback_stiffdone_"):]),
                    stiffness_fitted_only=True)
    if variant.startswith("fallback_stiff_"):
        return dict(rule="fallback", forest_stiffness=float(variant[len("fallback_stiff_"):]))
    if variant.startswith("fallback_"):
        key = variant[len("fallback_"):]
        if key in ORACLE_SCALES:
            if true_transmission is None:
                raise ValueError(f"{variant}: the dev set only")
            t = float(true_transmission)
            return dict(rule="fallback", forest_prior=fp.ForestPrior(
                transmission=lambda z: np.full(np.shape(z), t), scale=ORACLE_SCALES[key]))
        return dict(rule="fallback", forest_prior=PRIOR_VARIANTS[key])
    return dict(rule=variant)


def true_prior_transmission(spec, tmap, z_em):
    """The true mean transmission of a realistic mock over the pixels of
    the prior on the forest (every category of the truth map)."""
    x = spec.x.value
    good = np.isfinite(spec.y.value) & np.isfinite(spec.dy.value) & (spec.dy.value > 0)
    st = fp._PriorState.build(fp.ForestPrior(), x, z_em, good)
    if st is None:
        return None
    t = np.interp(x, tmap.x_nm, 1.0 - rb._total_depth(tmap))
    return float(np.mean(t[st.mask]))
MATCH_KMS = vm.MATCH_KMS
DETECT_SIGMA = 3.0
PRESENT_SIGMA = 1.0
METALS = ("CIV", "SiIV", "MgII")
#: The edges of the spectrum left out of the continuum metrics (km/s)
EDGE_KMS = 300.0


# --- The windows of 7e.0 -------------------------------------------------

def window_points(rules, kinds=("red", "forest")):
    pts = []
    for snr, resol, seed in [*h.CORE, *h.LOOK]:
        for kind in kinds:
            for rule in rules:
                pts.append(dict(set="windows", snr=snr, resol=resol, seed=seed, kind=kind,
                                rule=rule, escale=1.0))
                if snr == 100.0:
                    for es in h.ERROR_SCALES:
                        pts.append(dict(set="windows", snr=snr, resol=resol, seed=seed,
                                        kind=kind, rule=rule, escale=es))
    return pts


def run_window_point(pt, cache):
    truth, _, a = h.mock_data(pt["snr"], pt["resol"], pt["seed"], cache)
    if pt["kind"] == "red":
        lo, hi, _ = h.red_window(truth, a["x"])
    else:
        lo, hi = h.FOREST_NM
    sel = (a["x"] >= lo) & (a["x"] <= hi)
    lsf = PixelLSF(a["xmin"][sel] * 10, a["xmax"][sel] * 10, r_min=truth.resol,
                   r_max=truth.resol, b_min=1.0, cache=False)
    tell = lsf.apply(np.exp(-telluric_optical_depth(lsf.x_fine / 10, truth.telluric)),
                     truth.resol)
    t0 = time.time()
    r = fp.first_pass_arrays(a["x"][sel], a["xmin"][sel], a["xmax"][sel], a["y"][sel],
                             a["dy"][sel] * pt["escale"], truth.resol, h.Z_EM,
                             telluric=tell, **_rule_args(pt["rule"], h.Z_EM))
    wall = time.time() - t0
    win = h.Window.cut(pt["kind"], a, lo, hi, truth)
    rec = dict(lines=r.lines.tolist(), origin=r.origin.tolist(),
               z_err=r.errors[:, 0].tolist() if len(r.errors) else [], cont=r.cont)
    tl = h.true_lines(truth, lo, hi)
    out = dict(pt, seconds=r.seconds, wall=wall, error_scale=r.error_scale,
               continuum=h.continuum_bias(win, r.cont), lines=h.line_metrics(win, rec, tl),
               windows=[_window_rec(w) for w in r.windows], n_lines=len(r.lines),
               cap_reached=r.cap_reached, forest_prior=r.forest_prior,
               forest_stiffness=r.forest_stiffness,
               true_mean=float(np.mean((a["y"][sel] / (win.cont_true * tell))[win.inner])))
    if pt["kind"] == "red":
        out["doublets"] = h.doublet_metrics(rec, truth, tl, win)
    return out


def _window_rec(w):
    return {k: (list(map(float, v)) if k == "core" else v) for k, v in w.items()
            if k != "path"} | dict(path_len=len(w["path"]))


# --- The development set ---------------------------------------------------

def _cases():
    """The cases by name: the development set, and the mocks of the grid
    ``realistic`` (by name only, ``--names``: the telluric mocks of PR 7e.3)."""
    out = {c["name"]: c for c in rb.realistic_points()}
    out.update({c["name"]: c for c in rb.DEV_SET})
    return out


def dev_points(rules, names=None):
    if names is None:
        cases = list(rb.DEV_SET)
    else:
        allc = _cases()
        cases = [allc[n] for n in names]
    return [dict(set="dev", name=c["name"], rule=rule) for c in cases for rule in rules]


def true_lines_realistic(truth, x, dy_rel):
    """The lines of the true components in the spectrum: wavelength,
    transition, species, log N, b and the significance of the equivalent
    width with the local error of the normalised flux (``dy_rel``, the
    errors of the realistic mocks vary along the spectrum)."""
    out = []
    dvpix = truth.dv_kms
    for comp in truth.components:
        for t in transitions(comp.series):
            lam = ATOM_DATA[t]["wave"] / 10.0 * (1 + comp.z)
            if not x[0] <= lam <= x[-1]:
                continue
            i = min(int(np.searchsorted(x, lam)), len(x) - 1)
            if abs(x[i] - lam) / lam * C_KMS > 5 * dvpix:
                continue  # in a gap
            ew = vm.equivalent_width_ang(t, comp.z, comp.logN, comp.b)
            fwhm = np.hypot(C_KMS / truth.resol, 1.665 * comp.b)
            n_pix = max(1.0, 2 * fwhm / dvpix)
            dlam = lam * 10.0 * dvpix / C_KMS
            sig = ew / (dlam * np.sqrt(n_pix) * dy_rel[i])
            out.append(dict(lam=lam, transition=t, species=t.split("_")[0], logN=comp.logN,
                            b=comp.b, sigma=float(sig)))
    return out


def zone_metrics(x, zone, sel, cont, cont_true, dy, lam_fit, tl, tell=None):
    """The metrics of one zone (``sel`` its pixels): the continuum
    (median and scatter of est / true - 1, and the median in sigma), the
    fitted lines against the true ones."""
    out = {}
    m = sel & np.isfinite(cont) & np.isfinite(dy)
    if m.sum() < 50:
        return None
    r = cont[m] / cont_true[m] - 1.0
    p16, p84 = np.percentile(r, [16, 84])
    out["continuum"] = dict(bias=float(np.median(r)), scatter=float((p84 - p16) / 2),
                            sigma=float(np.median((cont - cont_true)[m] / dy[m])),
                            n=int(m.sum()))
    lo, hi = x[m][0], x[m][-1]
    fit_in = lam_fit[(lam_fit >= lo) & (lam_fit <= hi)]
    tl_in = [t for t in tl if lo <= t["lam"] <= hi]
    present = np.array([t["lam"] for t in tl if t["sigma"] >= PRESENT_SIGMA])

    def near(lam, arr):
        return arr.size > 0 and float(np.min(np.abs(C_KMS * np.log(arr / lam)))) <= MATCH_KMS
    matched = np.array([near(lam, present) for lam in fit_in], dtype=bool)
    n_fit = len(fit_in)
    out["n_fit"] = n_fit
    out["n_spurious"] = int((~matched).sum())
    out["spurious_frac"] = float((~matched).mean()) if n_fit else 0.0
    if tell is not None and n_fit:
        t_at = np.interp(fit_in, x, tell)
        on = (1 - t_at) > fp.TELLURIC_DEPTH
        out["n_spurious_telluric"] = int(((~matched) & on).sum())
    det_metal = [t for t in tl_in if t["species"] in METALS and t["sigma"] >= DETECT_SIGMA]
    out["n_metal_det"] = len(det_metal)
    out["metal_completeness"] = (float(np.mean([near(t["lam"], fit_in) for t in det_metal]))
                                 if det_metal else None)
    det = [t for t in tl_in if t["sigma"] >= DETECT_SIGMA]
    out["n_true_det"] = len(det)
    out["completeness"] = float(np.mean([near(t["lam"], fit_in) for t in det])) if det else None
    strong = [t for t in tl_in if t["transition"] == "Ly_a" and 13.0 <= t["logN"] < 17.2]
    if strong:
        out["n_lya_logN13"] = len(strong)
        out["found_lya_logN13"] = float(np.mean([near(t["lam"], fit_in) for t in strong]))
    return out


def run_dev_point(pt, cache):
    from astrocook.mocks import continuum
    case = _cases()[pt["name"]]
    mock, added = rb.build_mock(case)
    truth = mock.truth
    spec, tmap = rb.spectrum_and_map(truth, cache)
    z_used, _ = vm.z_em_perturbed(case["snr"], case["resol"], case["z_em"], case["seed"])
    spec = spec.with_properties(z_em=z_used)
    t_prior = true_prior_transmission(spec, tmap, z_used)
    t0 = time.time()
    r = fp.first_pass(spec, **_rule_args(pt["rule"], z_used, t_prior, truth))
    wall = time.time() - t0
    x = spec.x.value
    dy = spec.dy.value
    cont_true = continuum(truth, x)
    if pt.get("dump"):
        # The arrays of the run, to look at (``--dump``)
        Path(pt["dump"]).mkdir(parents=True, exist_ok=True)
        np.savez_compressed(Path(pt["dump"]) / f"{pt['name']}_{pt['rule']}.npz", x=x,
                            y=spec.y.value, dy=dy, cont=r.cont, model=r.model,
                            cont_true=cont_true, damped=r.damped)
    tcol = spec._data.aux_cols.get("telluric")
    tell = None if tcol is None else np.asarray(tcol.values, dtype=float)
    tl = true_lines_realistic(truth, x, dy / cont_true)
    zone = fp.zone_of(x, truth.z_em)
    v = C_KMS * np.log(x / x[0])
    inner = (v > EDGE_KMS) & (v < v[-1] - EDGE_KMS)
    lam_fit = r.lam_nm
    # The telluric pixels from the truth (the mocks without the column too)
    t_tell = np.interp(x, tmap.x_nm, 1.0 - tmap.depth["telluric"])
    tell_true = t_tell if np.any(1.0 - t_tell > fp.TELLURIC_DEPTH) else tell
    zones = {z: zone_metrics(x, zone, inner & (zone == z), r.cont, cont_true, dy, lam_fit, tl,
                             tell_true)
             for z in ("red", "forest", "lyb")}
    tellurics = telluric_metrics(r, truth, x, spec.y.value, dy, tmap, zone, inner, t_tell)
    chi2_core = [w["chi2_n_core"] for w in r.windows if w["chi2_n_core"] is not None]
    band = [abs(w["chi2_n_core"] - 1.0)
            <= 3 * np.sqrt(2.0 / max(w["n_pix_core"], 1))
            for w in r.windows if w["chi2_n_core"] is not None]
    return dict(pt, case=case["kind"], z_em=case["z_em"], resol=case["resol"], snr=case["snr"],
                error_scale_injected=added["error_scale"], error_scale=r.error_scale,
                zones=zones, n_lines=len(r.lines), cap_reached=r.cap_reached,
                n_windows=len(r.windows), chi2_n_core_median=float(np.median(chi2_core)),
                frac_in_band=float(np.mean(band)), seconds=r.seconds, wall=wall,
                forest_prior=r.forest_prior, forest_stiffness=r.forest_stiffness,
                true_prior_transmission=t_prior,
                tellurics=tellurics, template=r.template,
                strong=strong_metrics(r, truth, x, cont_true, dy, zone, inner, tmap, lam_fit, tl,
                                      z_used),
                doublets=red_doublets(r, truth, x, zone == "red", t_tell),
                windows=[_window_rec(w) for w in r.windows])


def strong_metrics(r, truth, x, cont_true, dy, zone, inner, tmap, lam_fit, tl, z_used):
    """The strong absorbers of a run (PR 7e.4): the damped components of
    the truth (log N >= 19) against those of the model (matched within 500
    km/s: the error of z and log N, the false and the missed), the record
    of the search; the continuum on the pixels where the true damped
    components absorb more than 1 per cent (forest and Ly-b region) and on
    the rest of the forest; the BAL troughs of the truth against the regions
    of the model, the continuum on the true BAL pixels by zone, the share of
    them masked; the red side without the true BAL pixels; the free lines at
    the cap of their column. None in a mock with neither."""
    from astrocook.fitting import strong_absorbers as sa
    true_d = [(c.z, c.logN, c.b) for c in truth.components
              if c.series.startswith("Ly") and c.logN >= 19.0]
    bal_px = np.interp(x, tmap.x_nm, tmap.depth["bal"]) > 0.01
    if not true_d and not bal_px.any() and not r.regions and not len(r.damped):
        return None
    out = dict(n_at_cap=r.n_at_cap, record=r.strong,
               regions=[{k: v for k, v in g.items()} for g in r.regions])

    def cont_stats(m):
        m = m & np.isfinite(r.cont)
        if m.sum() < 20:
            return None
        q = r.cont[m] / cont_true[m] - 1.0
        p16, p84 = np.percentile(q, [16, 84])
        return dict(bias=float(np.median(q)), scatter=float((p84 - p16) / 2), n=int(m.sum()))
    fit_d = np.asarray(r.damped).reshape(-1, 3)
    err_d = np.asarray(r.damped_errors).reshape(-1, 3)
    used = np.zeros(len(fit_d), bool)
    matches = []
    for z, logn, _b in true_d:
        dv = C_KMS * np.abs(fit_d[:, 0] - z) / (1 + z) if len(fit_d) else np.zeros(0)
        cand = np.flatnonzero((dv < 500.0) & ~used)
        if cand.size:
            j = int(cand[np.argmin(dv[cand])])
            used[j] = True
            matches.append(dict(z=z, logN=logn, found=True, dv=float(C_KMS * (fit_d[j, 0] - z) / (1 + z)),
                                dlogN=float(fit_d[j, 1] - logn), logN_err=float(err_d[j, 1]),
                                b=float(fit_d[j, 2])))
        else:
            matches.append(dict(z=z, logN=logn, found=False))
    out["damped"] = dict(true=matches, false=[list(map(float, c)) for c in fit_d[~used]],
                         n_true=len(true_d), n_found=sum(m["found"] for m in matches),
                         n_false=int((~used).sum()))
    span = sa.damped_mask(x, true_d, 0.01) & inner & (zone != "red")
    out["cont_damped_span"] = cont_stats(span)
    # The wings alone (the true damped absorption 1-90 per cent): the core
    # is black, its continuum unconstrained and harmless
    out["cont_damped_wings"] = cont_stats(span & ~sa.damped_mask(x, true_d, 0.9))
    out["cont_forest_outside"] = cont_stats(inner & (zone == "forest") & ~span)
    out["cont_lyb_outside"] = cont_stats(inner & (zone == "lyb") & ~span)
    if bal_px.any():
        masked = np.zeros(len(x), bool)
        for g in r.regions:
            if g["kind"] == "bal":
                masked |= (x >= g["lam_lo"]) & (x <= g["lam_hi"])
        out["bal"] = dict(
            true=[[b.v_min_kms, b.v_max_kms] for b in truth.bal_troughs],
            found=(r.strong or {}).get("bal", {}).get("ranges"),
            frac_true_masked=float(np.mean(masked[bal_px & inner])),
            n_masked_not_bal=int(np.sum(masked & ~bal_px & inner)),
            cont_red=cont_stats(bal_px & inner & (zone == "red")),
            cont_forest=cont_stats(bal_px & inner & (zone != "red")),
            # The forest and the Ly-b region outside the true troughs and
            # the regions masked (those have no data: their continuum is
            # the interpolation of the spline)
            cont_forest_outside=cont_stats(~bal_px & ~masked & inner & (zone == "forest")),
            cont_lyb_outside=cont_stats(~bal_px & ~masked & inner & (zone == "lyb")),
            red_outside=zone_metrics(x, zone, inner & (zone == "red") & ~bal_px, r.cont,
                                     cont_true, dy, lam_fit, tl))
    return out


def red_doublets(r, truth, x, red, t_tell):
    """The doublets from the fitted wavelengths on the red side (as
    ``holistic_step1.doublet_metrics``: the ratio of a doublet within
    ``DOUBLET_SIGMA`` of the errors of the positions), against the truth:
    the false pairs (no true component of the species within MATCH_KMS), and
    among them those with both lines on true telluric pixels; the true
    doublets found as a pair; and the same after the rule of 4.7 on the
    doublets (``tellurics.doublet_allowed``, both lines on telluric pixels
    by the criterion of ``telluric_overlap`` on the transmission of the model,
    without the exception of the gain, which step 1 does not measure)."""
    from astrocook.core.atomic_data import ATOM_DATA as AD
    from astrocook.core.atomic_data import STANDARD_MULTIPLETS
    from astrocook.fitting.tellurics import doublet_allowed
    lines, errs = r.lines, r.errors
    if not len(lines):
        return None
    lam = r.lam_nm
    in_red = np.interp(lam, x, red.astype(float)) > 0.5
    err_v = errs[:, 0] / (1 + lines[:, 0]) * C_KMS
    on_true = (1 - np.interp(lam, x, t_tell)) > fp.TELLURIC_DEPTH
    on_model = r.on_telluric if r.on_telluric is not None else np.zeros(len(lam), bool)
    out = dict(n_pairs=0, n_false=0, n_false_on_tell=0, n_true_found=0,
               after_rule=dict(n_pairs=0, n_false=0, n_true_found=0))
    idx = np.flatnonzero(in_red)
    for sp in h.DOUBLETS:
        t1, t2 = STANDARD_MULTIPLETS[sp]
        w1, w2 = AD[t1]["wave"] / 10.0, AD[t2]["wave"] / 10.0
        for i in idx:
            for j in idx:
                if i == j:
                    continue
                dv = C_KMS * np.log((lam[j] / w2) / (lam[i] / w1))
                sig = np.hypot(err_v[i], err_v[j])
                if not (np.isfinite(sig) and abs(dv) <= h.DOUBLET_SIGMA * max(sig, 1e-3)):
                    continue
                z = lam[i] / w1 - 1
                true = any(c.series == sp and abs(z - c.z) / (1 + c.z) * C_KMS <= MATCH_KMS
                           for c in truth.components)
                allowed = doublet_allowed(bool(on_model[i]), bool(on_model[j]))
                for d, ok in ((out, True), (out["after_rule"], allowed)):
                    if not ok:
                        continue
                    d["n_pairs"] += 1
                    d["n_false"] += int(not true)
                    d["n_true_found"] += int(true)
                if not true and on_true[i] and on_true[j]:
                    out["n_false_on_tell"] += 1
    return out


def telluric_metrics(r, truth, x, y, dy, tmap, zone, inner, t_tell):
    """The tellurics of a run (PR 7e.3): the record of the template fit
    and the true depths of the exposures (relative to the template), the
    chi2 / N of the final model on the pixels of the red side where the true
    tellurics absorb (1 - T > 0.05) and no astrophysical line does (the
    truth map), and on all of them; the nuisance components. None without
    tellurics in the mock."""
    te = truth.telluric_exposures
    if te is None:
        return None
    from astrocook.core.telluric import TEMPLATE_AIRMASS, TEMPLATE_PWV_MM
    astro = 1.0 - (1.0 - tmap.depth["forest"]) * (1.0 - tmap.depth["metal"]) * \
        (1.0 - tmap.depth["strong_hi"]) * (1.0 - tmap.depth["bal"])
    astro = np.interp(x, tmap.x_nm, astro)
    tel = inner & (zone == "red") & ((1.0 - t_tell) > fp.TELLURIC_DEPTH)
    clean = tel & (astro < 0.01)
    r2 = ((y - r.model) / (dy * r.error_scale["used"])) ** 2
    out = dict(
        true_depths=dict(O2=[e.airmass / TEMPLATE_AIRMASS for e in te.exposures],
                         H2O=[e.airmass * e.pwv_mm / (TEMPLATE_AIRMASS * TEMPLATE_PWV_MM)
                              for e in te.exposures]),
        record=r.tellurics,
        chi2_n_clean=float(np.nanmean(r2[clean])) if clean.any() else None,
        n_clean=int(clean.sum()),
        chi2_n_telluric=float(np.nanmean(r2[tel])) if tel.any() else None,
        n_telluric=int(tel.sum()))
    if r.on_telluric is not None:
        out["n_lines_on_telluric"] = int(np.sum(r.on_telluric))
    return out



def _run(args):
    pt, cache = args
    try:
        return run_window_point(pt, cache) if pt["set"] == "windows" else run_dev_point(pt, cache)
    except Exception as exc:  # a failure is a result of the prototype: recorded
        import traceback
        return dict(pt, error=f"{type(exc).__name__}: {exc}", trace=traceback.format_exc())


# --- The report --------------------------------------------------------------

def _fmt(v, digits=3):
    if v is None:
        return "-"
    if isinstance(v, float):
        return f"{v:.{digits}f}"
    return str(v)


def report(path):
    data = json.loads(Path(path).read_text())
    recs = [r for r in data["records"] if "error" not in r]
    errs = [r for r in data["records"] if "error" in r]
    for r in errs:
        print("ERROR", {k: r[k] for k in r if k not in ("trace",)})
    win = [r for r in recs if r["set"] == "windows"]
    if win:
        print("\n## The windows of 7e.0 (escale 1)\n")
        print("| window | R | S/N | rule | cont % (sigma) | lines | compl. | spurious | "
              "doublets | s1 | time s |")
        print("|---|---|---|---|---|---|---|---|---|---|---|")
        for r in sorted(win, key=lambda r: (r["kind"], -r["resol"], r["snr"], r["seed"],
                                            r["rule"])):
            if r["escale"] != 1.0:
                continue
            ln, c = r["lines"], r["continuum"]
            d = r.get("doublets")
            dd = f"{d['n_found']}/{d['n_both_fitted']} ({d['n_false']} false)" if d else "-"
            print(f"| {r['kind']} s{r['seed']} | {int(r['resol'])} | {int(r['snr'])} | "
                  f"{r['rule']} | {c['pct']:+.2f} ({c['sigma']:+.3f}) | {ln['n_fit']} | "
                  f"{_fmt(ln['completeness'], 2)} | {ln['n_spurious']} ({ln['spurious_frac']:.2f}) | "
                  f"{dd} | {_fmt(r['error_scale']['s1'])} | {r['seconds']:.0f} |")
        print("\n### Pooled by kind, R, S/N and rule\n")
        print("| window | R | S/N | rule | cont median % | scatter % | lines | spurious pooled | "
              "compl. min | logN>=13 found | cap |")
        print("|---|---|---|---|---|---|---|---|---|---|---|")
        keys = sorted({(r["kind"], r["resol"], r["snr"], r["rule"]) for r in win if r["escale"] == 1})
        for k in keys:
            g = [r for r in win if (r["kind"], r["resol"], r["snr"], r["rule"]) == k
                 and r["escale"] == 1]
            pct = [r["continuum"]["pct"] for r in g]
            nf = sum(r["lines"]["n_fit"] for r in g)
            ns = sum(r["lines"]["n_spurious"] for r in g)
            comp = [r["lines"]["completeness"] for r in g if r["lines"]["completeness"] is not None]
            f13 = [r["lines"].get("found_logN13") for r in g if r["lines"].get("found_logN13") is not None]
            print(f"| {k[0]} | {int(k[1])} | {int(k[2])} | {k[3]} | {np.median(pct):+.2f} | "
                  f"{np.std(pct):.2f} | {nf} | {ns / nf if nf else 0:.3f} | "
                  f"{_fmt(min(comp) if comp else None, 2)} | {_fmt(np.mean(f13) if f13 else None, 2)} | "
                  f"{sum(r['cap_reached'] for r in g)} |")
        print("\n### F29: the errors scaled (S/N 100)\n")
        print("| window | rule | escale | s0 | s1 | used | lines (x1) | lines | spurious | cont % |")
        print("|---|---|---|---|---|---|---|---|---|---|")
        for r in sorted(win, key=lambda r: (r["kind"], r["seed"], r["rule"], r["escale"])):
            if r["snr"] != 100.0 or r["escale"] == 1.0:
                continue
            base = next(b for b in win if b["snr"] == 100.0 and b["escale"] == 1.0 and
                        b["seed"] == r["seed"] and b["kind"] == r["kind"] and b["rule"] == r["rule"])
            es = r["error_scale"]
            print(f"| {r['kind']} s{r['seed']} | {r['rule']} | {r['escale']} | {_fmt(es['s0'])} | "
                  f"{_fmt(es['s1'])} | {_fmt(es['used'])} | {base['lines']['n_fit']} | "
                  f"{r['lines']['n_fit']} | {r['lines']['n_spurious']} | "
                  f"{r['continuum']['pct']:+.2f} |")
    dev = [r for r in recs if r["set"] == "dev"]
    if dev:
        print("\n## The development set\n")
        print("| mock | rule | red: compl. metals | red: spurious | forest: cont bias % "
              "(scatter) | forest: lines | Lya>=13 | lyb: cont % | chi2/N in band | s (inj.) "
              "| cap | time min |")
        print("|---|---|---|---|---|---|---|---|---|---|---|---|")
        dev_names = [c["name"] for c in rb.DEV_SET]
        for r in sorted(dev, key=lambda r: (dev_names.index(r["name"]) if r["name"] in dev_names
                                            else len(dev_names), r["name"],
                                            r["rule"])):
            z = r["zones"]
            red, fo, ly = z.get("red"), z.get("forest"), z.get("lyb")
            es = r["error_scale"]
            inj = r["error_scale_injected"]
            print(f"| {r['name']} | {r['rule']} | "
                  f"{_fmt(red and red['metal_completeness'], 2)} ({red and red['n_metal_det']}) | "
                  f"{red and red['n_spurious']}/{red and red['n_fit']} "
                  f"({_fmt(red and red['spurious_frac'], 2)}) | "
                  f"{_fmt(fo and 100 * fo['continuum']['bias'], 2)} "
                  f"({_fmt(fo and 100 * fo['continuum']['scatter'], 2)}) | "
                  f"{fo and fo['n_fit']} | {_fmt(fo and fo.get('found_lya_logN13'), 2)} | "
                  f"{_fmt(ly and 100 * ly['continuum']['bias'], 2)} | "
                  f"{r['frac_in_band']:.2f} | {_fmt(es['used'], 2)} ({_fmt(1 / inj, 2)}) | "
                  f"{r['cap_reached']}/{r['n_windows']} | {r['seconds'] / 60:.1f} |")
        print("\n### Pooled by rule\n")
        for rule in sorted({r["rule"] for r in dev}):
            g = [r for r in dev if r["rule"] == rule]
            red = [r["zones"]["red"] for r in g if r["zones"].get("red")]
            nf = sum(z["n_fit"] for z in red)
            ns = sum(z["n_spurious"] for z in red)
            nt = sum(z.get("n_spurious_telluric", 0) for z in red)
            comp = [z["metal_completeness"] for z in red if z["metal_completeness"] is not None]
            fo = [r["zones"]["forest"]["continuum"] for r in g if r["zones"].get("forest")]
            print(f"{rule}: red spurious {ns}/{nf} = {ns / max(nf, 1):.3f} "
                  f"({nt} on tellurics); metal completeness median {np.median(comp):.3f} "
                  f"min {min(comp):.2f}; forest bias median {100 * np.median([f['bias'] for f in fo]):+.2f}% "
                  f"scatter median {100 * np.median([f['scatter'] for f in fo]):.2f}%; "
                  f"chi2/N in band {np.mean([r['frac_in_band'] for r in g]):.2f}; "
                  f"cap {sum(r['cap_reached'] for r in g)}/{sum(r['n_windows'] for r in g)}; "
                  f"time median {np.median([r['seconds'] for r in g]) / 60:.1f} min")
    prior_report(recs)
    telluric_report(recs)
    strong_report(recs)


def strong_report(recs):
    """The strong absorbers (PR 7e.4, section 13 of design/whole_model.md):
    per mock with a damped component or a BAL trough and per variant, the
    damped components (true found, false; the error of log N and its
    estimate), the continuum on the true damped spans and on the rest of the
    forest and of the Ly-b region, the BAL troughs (share of the true pixels
    masked, the pixels masked outside, the continuum on the true pixels), the
    red side, the lines at the cap of the column, the time."""
    rs = [r for r in recs if r["set"] == "dev" and r.get("strong")]
    if not rs:
        return
    print("\n## The strong absorbers (PR 7e.4)\n")
    print("| mock | rule | damped found / true (false) | dlogN (err) | cont damped span % "
          "(scatter) | wings % (scatter) | forest outside % (scatter) | lyb outside % | red: spurious / lines | "
          "metals | lines at cap | time min |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")

    def pc(c):
        return f"{100 * c['bias']:+.2f} ({100 * c['scatter']:.2f})" if c else "-"
    for r in sorted(rs, key=lambda r: (r["name"], r["rule"])):
        s, red = r["strong"], r["zones"].get("red")
        d = s.get("damped", {})
        dl = "; ".join(f"{m['dlogN']:+.2f} ({m['logN_err']:.2f})" if m["found"] else
                       f"missed {m['logN']:.2f}" for m in d.get("true", []))
        lyb = s.get("cont_lyb_outside")
        print(f"| {r['name']} | {r['rule']} | {d.get('n_found', 0)}/{d.get('n_true', 0)} "
              f"({d.get('n_false', 0)}) | {dl or '-'} | {pc(s.get('cont_damped_span'))} | "
              f"{pc(s.get('cont_damped_wings'))} | "
              f"{pc(s.get('cont_forest_outside'))} | "
              f"{_fmt(lyb and 100 * lyb['bias'], 2)} | "
              f"{red and red['n_spurious']}/{red and red['n_fit']} | "
              f"{_fmt(red and red['metal_completeness'], 2)} | {s['n_at_cap']} | "
              f"{r['seconds'] / 60:.1f} |")
    bal = [r for r in rs if r["strong"].get("bal")]
    if bal:
        print("\n### The BAL troughs\n")
        print("| mock | rule | true (km/s) | found (km/s) | true px masked | other px masked | "
              "cont on BAL px red % | forest % | forest outside % | lyb outside % | "
              "red outside: spurious / lines | metals |")
        print("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in sorted(bal, key=lambda r: (r["name"], r["rule"])):
            b = r["strong"]["bal"]
            ro = b.get("red_outside") or {}
            fnd = b.get("found")
            print(f"| {r['name']} | {r['rule']} | "
                  f"{', '.join(f'{lo:.0f}-{hi:.0f}' for lo, hi in b['true'])} | "
                  f"{', '.join(f'{lo:.0f}-{hi:.0f}' for lo, hi in fnd) if fnd else '-'} | "
                  f"{b['frac_true_masked']:.2f} | {b['n_masked_not_bal']} | "
                  f"{pc(b.get('cont_red'))} | {pc(b.get('cont_forest'))} | "
                  f"{pc(b.get('cont_forest_outside'))} | {pc(b.get('cont_lyb_outside'))} | "
                  f"{ro.get('n_spurious')}/{ro.get('n_fit')} | "
                  f"{_fmt(ro.get('metal_completeness'), 2)} |")


def telluric_report(recs):
    """The tellurics (PR 7e.3, section 12): per mock with tellurics and per
    variant, the red side (spurious lines, those on true telluric pixels, the
    completeness of the metals), the chi2 / N of the final model on the
    telluric pixels without astrophysical absorption and on all of them, the
    nuisance components, the doublets from the fitted wavelengths (false
    pairs, those on tellurics, the true ones found; after the rule of 4.7),
    the time; pooled by variant."""
    rs = [r for r in recs if r["set"] == "dev" and r.get("tellurics")]
    if not rs:
        return
    print("\n## The tellurics (PR 7e.3)\n")
    print("| mock | rule | red: spurious (on tell.) / lines | metals | chi2/N tell. clean | "
          "chi2/N tell. | nuisance | doublets: false (on tell.) / true | after the rule | "
          "time min |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for r in sorted(rs, key=lambda r: (r["name"], r["rule"])):
        red, t, d = r["zones"].get("red"), r["tellurics"], r.get("doublets")
        rec = t.get("record") or {}
        dd = (f"{d['n_false']} ({d['n_false_on_tell']}) / {d['n_true_found']}" if d else "-")
        da = (f"{d['after_rule']['n_false']} / {d['after_rule']['n_true_found']}" if d else "-")
        print(f"| {r['name']} | {r['rule']} | {red['n_spurious']} "
              f"({red.get('n_spurious_telluric', '-')}) / {red['n_fit']} | "
              f"{_fmt(red['metal_completeness'], 2)} | {_fmt(t['chi2_n_clean'], 2)} | "
              f"{_fmt(t['chi2_n_telluric'], 2)} | {rec.get('n_nuisance', '-')} | {dd} | {da} | "
              f"{r['seconds'] / 60:.1f} |")
    print("\n### Pooled by variant\n")
    print("| rule | mocks | red: spurious / lines | on tellurics | metals (median) | "
          "chi2/N tell. clean (median) | doublets false (on tell.) | true | after the rule: "
          "false / true | time (median) |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for rule in sorted({r["rule"] for r in rs}):
        g = [r for r in rs if r["rule"] == rule]
        red = [r["zones"]["red"] for r in g]
        nf, ns = sum(z["n_fit"] for z in red), sum(z["n_spurious"] for z in red)
        nt = sum(z.get("n_spurious_telluric", 0) or 0 for z in red)
        comp = [z["metal_completeness"] for z in red if z["metal_completeness"] is not None]
        ch = [r["tellurics"]["chi2_n_clean"] for r in g if r["tellurics"]["chi2_n_clean"]]
        ds = [r["doublets"] for r in g if r.get("doublets")]
        print(f"| {rule} | {len(g)} | {ns}/{nf} = {ns / max(nf, 1):.3f} | {nt} | "
              f"{_fmt(float(np.median(comp)) if comp else None, 2)} | "
              f"{_fmt(float(np.median(ch)) if ch else None, 2)} | "
              f"{sum(d['n_false'] for d in ds)} ({sum(d['n_false_on_tell'] for d in ds)}) | "
              f"{sum(d['n_true_found'] for d in ds)} | "
              f"{sum(d['after_rule']['n_false'] for d in ds)} / "
              f"{sum(d['after_rule']['n_true_found'] for d in ds)} | "
              f"{np.median([r['seconds'] for r in g]) / 60:.1f} min |")


def prior_report(recs):
    """The prior on the forest (PR 7e.2-bis): per mock (and per window of
    7e.0) the continuum of the forest under the fallback and under each
    variant of the prior that was run on that set, the true mean
    transmission and the target of Becker et al.; pooled, each variant
    against the fallback on the same mocks."""
    for which in ("dev", "windows"):
        rs = [r for r in recs if r["set"] == which and r["rule"].startswith("fallback")
              and (which == "dev" or r["kind"] == "forest")]
        variants = sorted({r["rule"] for r in rs if r["rule"].startswith("fallback_prior")})
        if not variants:
            continue
        cols = ["fallback", *variants]
        if which == "dev":
            print("\n## The prior on the forest: the development set\n")
            print("Forest continuum bias % (scatter %); true T the true mean transmission "
                  "over the pixels of the prior, Becker its target under Becker et al.\n")
            print("| mock | " + " | ".join(cols) + " | true T | Becker |")
            print("|---|" + "---|" * (len(cols) + 2))
            for name in [c["name"] for c in rb.DEV_SET]:
                g = {r["rule"]: r for r in rs if r["name"] == name}
                if len(g) < 2:
                    continue
                cells = []
                for c in cols:
                    f = g.get(c, {}).get("zones", {}).get("forest")
                    cells.append("-" if not f else f"{100 * f['continuum']['bias']:+.1f} "
                                 f"({100 * f['continuum']['scatter']:.1f})")
                t_true = next((r["true_prior_transmission"] for r in g.values()
                               if r.get("true_prior_transmission") is not None), None)
                tgt = (g.get("fallback_prior", {}).get("forest_prior") or {}).get("target")
                print(f"| {name} | " + " | ".join(cells) + f" | {_fmt(t_true)} | {_fmt(tgt)} |")
            print("\nEach variant against the fallback on the same mocks (medians):\n")
            for c in variants:
                names = {r["name"] for r in rs if r["rule"] == c}
                g = [r for r in rs if r["rule"] == c]
                b = {r["name"]: r for r in rs if r["rule"] == "fallback" and r["name"] in names}
                fo = [r["zones"]["forest"] for r in g]
                fb = [b[r["name"]]["zones"]["forest"] for r in g]

                def med(zs, key):
                    return 100 * float(np.median([key(z) for z in zs]))
                red = [r["zones"]["red"] for r in g]
                redb = [b[r["name"]]["zones"]["red"] for r in g]
                print(f"- {c} ({len(g)} mocks): forest bias "
                      f"{med(fb, lambda z: z['continuum']['bias']):+.2f} -> "
                      f"{med(fo, lambda z: z['continuum']['bias']):+.2f}%, |bias| "
                      f"{med(fb, lambda z: abs(z['continuum']['bias'])):.2f} -> "
                      f"{med(fo, lambda z: abs(z['continuum']['bias'])):.2f}%, scatter "
                      f"{med(fb, lambda z: z['continuum']['scatter']):.2f} -> "
                      f"{med(fo, lambda z: z['continuum']['scatter']):.2f}%; Ly-a >= 13 "
                      f"{np.median([z.get('found_lya_logN13', np.nan) for z in fb]):.3f} -> "
                      f"{np.median([z.get('found_lya_logN13', np.nan) for z in fo]):.3f}; red "
                      f"spurious {sum(z['n_spurious'] for z in redb)}/"
                      f"{sum(z['n_fit'] for z in redb)} -> {sum(z['n_spurious'] for z in red)}/"
                      f"{sum(z['n_fit'] for z in red)}")
        else:
            print("\n## The prior on the forest: the windows of 7e.0\n")
            print("| R | S/N | escale | seed | " + " | ".join(cols) + " | true T |")
            print("|---|---|---|---|" + "---|" * (len(cols) + 1))
            keys = sorted({(r["resol"], r["snr"], r["escale"], r["seed"]) for r in rs})
            for k in keys:
                g = {r["rule"]: r for r in rs
                     if (r["resol"], r["snr"], r["escale"], r["seed"]) == k}
                cells = [f"{g[c]['continuum']['pct']:+.2f}" if c in g else "-" for c in cols]
                t_true = next((r["true_mean"] for r in g.values() if r.get("true_mean") is not None),
                              None)
                print(f"| {int(k[0])} | {int(k[1])} | {k[2]} | {k[3]} | " + " | ".join(cells)
                      + f" | {_fmt(t_true)} |")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--set", choices=("windows", "dev", "both"), default="both")
    ap.add_argument("--rules", nargs="*", default=list(VARIANTS[:3]), type=_variant)
    ap.add_argument("--names", nargs="*", default=None, help="only these mocks of the dev set")
    ap.add_argument("--kinds", nargs="*", default=["red", "forest"], choices=("red", "forest"),
                    help="only these windows of 7e.0 (the prior on the forest: forest)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--cache", default=str(Path(tempfile.gettempdir()) / "holistic_step1"))
    ap.add_argument("--output", default=str(RESULT))
    ap.add_argument("--report", default=None)
    ap.add_argument("--dump", default=None,
                    help="save the arrays of each run of the dev set in this folder (npz)")
    args = ap.parse_args()
    if args.report:
        report(args.report)
        return
    pts = []
    if args.set in ("windows", "both"):
        pts += window_points(args.rules, args.kinds)
    if args.set in ("dev", "both"):
        pts += [dict(p, dump=args.dump) if args.dump else p
                for p in dev_points(args.rules, args.names)]
    # The longest first (the whole spectra), so the pool ends together
    pts.sort(key=lambda p: p["set"] != "dev")
    t0 = time.time()
    # Each record is appended to a partial file as it arrives: a run cut
    # short (a restart of the container) is resumed from it
    partial = Path(args.output + ".partial.jsonl")
    done = []
    if partial.exists():
        done = [json.loads(line) for line in partial.read_text().splitlines() if line.strip()]
    # The fields of a point by set (a record of the dev set also carries
    # the snr, resol and seed of its case: a key on them never matched)
    key_names = {"dev": ("set", "name", "rule"),
                 "windows": ("set", "snr", "resol", "seed", "kind", "rule", "escale")}

    def key(p):
        return tuple(p.get(k) for k in key_names[p["set"]])
    seen = {key(r) for r in done if "error" not in r}
    done = [r for r in done if "error" not in r]
    jobs = [(p, args.cache if p["set"] == "windows" else rb.CACHE_DIR) for p in pts
            if key(p) not in seen]
    recs = list(done)
    with partial.open("a") as fh:
        if args.workers > 1:
            with Pool(args.workers) as pool:
                for rec in pool.imap_unordered(_run, jobs, chunksize=1):
                    fh.write(json.dumps(rec, default=float) + "\n")
                    fh.flush()
                    recs.append(rec)
        else:
            for job in jobs:
                rec = _run(job)
                fh.write(json.dumps(rec, default=float) + "\n")
                fh.flush()
                recs.append(rec)
    out = dict(records=recs, seconds=time.time() - t0,
               constants=dict(knots=fp.KNOTS_KMS, windows=fp.WINDOW_KMS,
                              overlap=fp.OVERLAP_KMS, b_max=fp.B_MAX, tie=fp.TIE,
                              patience=fp.PATIENCE, max_steps=fp.MAX_STEPS,
                              unidentified_rate=fp.UNIDENTIFIED_RATE))
    Path(args.output).write_text(json.dumps(out, indent=1, default=float))
    report(args.output)


if __name__ == "__main__":
    main()
