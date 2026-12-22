"""The oracle of the continuum of step 1 (phase 7, PR 7e.4-bis,
``design/whole_model.md`` section 15): the continuum fitted with the true
lines given, the ceiling of any continuum fitted together with the lines.

On each mock the true transmission (the truth map: every line, the damped
components, the tellurics) is fixed and only the coefficients of the
continuum are fitted (a linear least squares, seconds), for the plain spline
of the first pass and for the two variants on the quasar template
(:mod:`astrocook.fitting.continuum_template`). The knots are those the first
pass would have with the strong absorbers known: none in the spans of the
true damped components, the true BAL regions masked. What is left is what
the form of the continuum (the knots, the template) cannot do and the noise,
not the degeneracy with the lines.

The errors by set of pixels are those of ``continuum_errors.py``.

Usage: ``python benchmarks/continuum_oracle.py [--names ...]
[--configs NAME ...] [--output FILE]`` (prints the tables).
"""
import argparse
import json
import os
import sys
from multiprocessing import Pool
from pathlib import Path

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
for _p in (ROOT, ROOT / "benchmarks"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import continuum_errors as ce  # noqa: E402
import realistic_benchmark as rb  # noqa: E402
import validate_mocks as vm  # noqa: E402
from astrocook.fitting import first_pass as fp  # noqa: E402
from astrocook.fitting import strong_absorbers as sa  # noqa: E402
from astrocook.fitting.continuum_template import TemplateOptions  # noqa: E402
from astrocook.fitting.lsf import C_KMS  # noqa: E402
from astrocook.mocks import continuum  # noqa: E402

RESULT = ROOT / "benchmarks" / "results" / "continuum_oracle.json"
#: None: the plain spline of the first pass
CONFIGS = {
    "plain": None,
    "divide": TemplateOptions("divide"),
    "hybrid": TemplateOptions("hybrid", curvature=0.03),
}


def load(name):
    """The mock as the first pass sees it, its truth, the strong absorbers
    known."""
    t = ce.truth_of(name)
    truth, x = t["truth"], t["x"]
    case = ce._case(name)
    spec, tmap = rb.spectrum_and_map(truth, rb.CACHE_DIR)
    z_used, _ = vm.z_em_perturbed(case["snr"], case["resol"], case["z_em"], case["seed"])
    y, dy = np.asarray(spec.y.value), np.asarray(spec.dy.value)
    good = np.isfinite(y) & np.isfinite(dy) & (dy > 0)
    exclude, regions = [], []
    if truth.bal_troughs:
        dv = C_KMS * np.log((1 + z_used) / (1 + truth.z_em))
        known = tuple((b.v_min_kms + dv, b.v_max_kms + dv) for b in truth.bal_troughs)
        _, regions = sa.find_bal_regions(x, np.where(good, y, 0.0), np.where(good, dy, 1.0),
                                         z_used, good, sa.BALOptions(known=known), None)
        good &= ~sa.region_mask(x, regions)
        exclude += [(r["lam_lo"], r["lam_hi"]) for r in regions]
    if t["damped"]:
        for i0, i1 in sa.intervals(sa.damped_mask(x, t["damped"], sa.DampedOptions().knots_depth)):
            exclude.append((x[i0], x[i1]))
    exclude = [tuple(C_KMS * np.log(np.array(e) / x[0])) for e in exclude]
    masked = [tuple(C_KMS * np.log(np.array([r["lam_lo"], r["lam_hi"]]) / x[0])) for r in regions]
    return dict(t, y=y, masked=masked, dy=dy, good=good, z_used=z_used, exclude=exclude,
                regions=[(r["lam_lo"], r["lam_hi"]) for r in regions],
                trans=1.0 - np.interp(x, tmap.x_nm, rb._total_depth(tmap)),
                cont_true=continuum(truth, x))


def oracle(d, opts):
    """The spline of the first pass fitted with the transmission fixed (the
    solution of ``_polish``)."""
    sp = fp._make_spline(d["x"], d["z_used"], opts, d["exclude"], d["masked"])
    good, f = d["good"], d["trans"]
    y, dy = np.where(good, d["y"], 0.0), np.where(good, d["dy"], 1.0)
    clear = good & (f > 0.5)
    sp.set_level(np.where(clear, y / np.where(clear, f, 1.0), 0.0), clear)
    w = np.where(good, (f / dy) ** 2, 0.0)
    rhs_pix = np.where(good, f * y / dy ** 2, 0.0)
    sp.search_shifts(w, rhs_pix)
    for _ in range(8):
        a = np.asarray((sp.basis.T @ sp.basis.multiply(w[:, None])).todense())
        diag = np.diag(a)
        a = a + 1e-4 * float(np.median(diag[diag > 0])) * (sp.d2.T @ sp.d2).toarray()
        a, rhs = sp.add_prior(a, sp.basis.T @ rhs_pix)
        sp.c = np.linalg.solve(a, rhs)
        if sp.recentre() < 1.0:
            break
    return sp


def run(args):
    name, configs = args
    d = load(name)
    sets = ce.pixel_sets(d, d["regions"])
    rows = []
    for key, opts in configs.items():
        sp = oracle(d, opts)
        delta = sp() / d["cont_true"] - 1.0
        rec = sp.record()
        rows.append(dict(name=name, config=key, n_coef=int(sp.n), template=rec,
                         sets={k: ce.scale_errors(d["x"], delta, m, d["truth"].dv_kms)
                               for k, m in sets.items() if m.sum() >= 20}))
    return rows


def report(rows, stat="rms"):
    """One table per set: the RMS (per cent) of each configuration."""
    configs = list(dict.fromkeys(r["config"] for r in rows))
    names = list(dict.fromkeys(r["name"] for r in rows))
    by = {(r["name"], r["config"]): r for r in rows}
    for s in list(dict.fromkeys(k for r in rows for k in r["sets"])):
        print(f"\n{s}, {stat} per cent\n| mock | " + " | ".join(configs) + " |\n|"
              + "---|" * (len(configs) + 1))
        for n in names:
            if s not in by[n, configs[0]]["sets"]:
                continue
            print(f"| {n} | " + " | ".join(
                f"{100 * by[n, c]['sets'][s][stat]:.1f}" for c in configs) + " |")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--names", nargs="*", default=[c["name"] for c in rb.DEV_SET])
    ap.add_argument("--configs", nargs="*", default=list(CONFIGS), choices=list(CONFIGS))
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--output", default=str(RESULT))
    args = ap.parse_args()
    configs = {k: CONFIGS[k] for k in args.configs}
    with Pool(args.workers) as pool:
        rows = [r for rr in pool.imap(run, [(n, configs) for n in args.names]) for r in rr]
    Path(args.output).write_text(json.dumps(dict(rows=rows), indent=1))
    report(rows)


if __name__ == "__main__":
    main()
