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
VARIANTS = ("fallback", "density", "density_lit",
            *(f"fallback_{k}" for k in [*PRIOR_VARIANTS, *ORACLE_SCALES]),
            *(f"fallback_stiff_{s}" for s in STIFF_GRID))


def _variant(name):
    """A variant of the list, or ``fallback_stiff_<s>`` for any s."""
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


def _rule_args(variant, z_em, true_transmission=None):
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

def dev_points(rules, names=None):
    return [dict(set="dev", name=c["name"], rule=rule) for c in rb.DEV_SET
            for rule in rules if names is None or c["name"] in names]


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
    case = next(c for c in rb.DEV_SET if c["name"] == pt["name"])
    mock, added = rb.build_mock(case)
    truth = mock.truth
    spec, tmap = rb.spectrum_and_map(truth, cache)
    z_used, _ = vm.z_em_perturbed(case["snr"], case["resol"], case["z_em"], case["seed"])
    spec = spec.with_properties(z_em=z_used)
    t_true = true_prior_transmission(spec, tmap, z_used)
    t0 = time.time()
    r = fp.first_pass(spec, **_rule_args(pt["rule"], z_used, t_true))
    wall = time.time() - t0
    x = spec.x.value
    dy = spec.dy.value
    cont_true = continuum(truth, x)
    tcol = spec._data.aux_cols.get("telluric")
    tell = None if tcol is None else np.asarray(tcol.values, dtype=float)
    tl = true_lines_realistic(truth, x, dy / cont_true)
    zone = fp.zone_of(x, truth.z_em)
    v = C_KMS * np.log(x / x[0])
    inner = (v > EDGE_KMS) & (v < v[-1] - EDGE_KMS)
    lam_fit = r.lam_nm
    zones = {z: zone_metrics(x, zone, inner & (zone == z), r.cont, cont_true, dy, lam_fit, tl, tell)
             for z in ("red", "forest", "lyb")}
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
                true_prior_transmission=t_true,
                windows=[_window_rec(w) for w in r.windows])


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
        for r in sorted(dev, key=lambda r: ([c["name"] for c in rb.DEV_SET].index(r["name"]),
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
    args = ap.parse_args()
    if args.report:
        report(args.report)
        return
    pts = []
    if args.set in ("windows", "both"):
        pts += window_points(args.rules, args.kinds)
    if args.set in ("dev", "both"):
        pts += dev_points(args.rules, args.names)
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
