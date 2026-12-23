"""The search of the strong absorbers before step 1 (phase 7, PR 7e.4,
``design/whole_model.md`` section 13), alone, on the mocks of the grid
``realistic`` (or the development set): the damped components found
(:func:`astrocook.fitting.strong_absorbers.find_damped`) against the true
H I of log N >= 19, and the BAL troughs found
(:func:`~astrocook.fitting.strong_absorbers.find_bal_regions`) against the
true ones. Seconds per mock, no first pass: the measure of the search, its
completeness and its false detections, on many more mocks than the first
pass can run.

Usage::

    python benchmarks/strong_search.py [--grid realistic|dev] [--workers 4]
        [--output FILE]
    python benchmarks/strong_search.py --report FILE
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

import realistic_benchmark as rb  # noqa: E402
import validate_mocks as vm  # noqa: E402
from astrocook.fitting import first_pass as fp  # noqa: E402
from astrocook.fitting import strong_absorbers as sa  # noqa: E402
from astrocook.mocks.physics import C_KMS  # noqa: E402

RESULT = ROOT / "benchmarks" / "results" / "strong_search.json"
#: A damped component found matches a true one within this (km/s)
MATCH_KMS = 500.0


def run(case):
    mock, _ = rb.build_mock(case)
    t = mock.truth
    spec, _tmap = rb.spectrum_and_map(t, rb.CACHE_DIR)
    z_em, _ = vm.z_em_perturbed(case["snr"], case["resol"], case["z_em"], case["seed"])
    x, y, dy = spec.x.value, spec.y.value, spec.dy.value
    good = np.isfinite(y) & np.isfinite(dy) & (dy > 0)
    y0, dy0 = np.where(good, y, 0.0), np.where(good, dy, 1.0)
    tc = spec._data.aux_cols.get("telluric")
    tell = None if tc is None else np.clip(np.asarray(tc.values, float), 1e-3, 1.0)
    sp = fp.GlobalSpline(x, z_em)
    sp.start(y0, dy0, good, tell)
    cont = sp() * (tell if tell is not None else 1.0)
    found, seeds = sa.find_damped(x, spec.xmin.value, spec.xmax.value, y0, dy0, case["resol"],
                                  z_em, cont, good, sa.DampedOptions())
    true = [(c.z, c.logN) for c in t.components if c.series.startswith("Ly") and c.logN >= 19.0]
    used = [False] * len(found)
    match = []
    for z, logn in true:
        best = None
        for j, f in enumerate(found):
            dv = abs(f[0] - z) / (1 + z) * C_KMS
            if not used[j] and dv < MATCH_KMS and (best is None or dv < best[1]):
                best = (j, dv)
        if best is not None:
            used[best[0]] = True
            match.append(dict(z=z, logN=logn, dlogN=found[best[0]][1] - logn,
                              dv=(found[best[0]][0] - z) / (1 + z) * C_KMS))
        else:
            # Why it was missed: the seed nearest to it, if any
            near = [s for s in seeds if abs(s["z0"] - z) / (1 + z) * C_KMS < MATCH_KMS]
            match.append(dict(z=z, logN=logn, missed=near[0].get("reason", "-") if near
                              else "no black run"))
    stiff = {k: sa.BALOptions().knots_kms for k in fp.KNOTS_KMS}
    ds = fp.GlobalSpline(x, z_em, knots_kms=stiff)
    ds.start(y0, dy0, good, tell)
    det = ds() * (tell if tell is not None else 1.0)
    opts = sa.BALOptions(recheck=True)
    ranges, regions = sa.find_bal_regions(x, y0, dy0, z_em, good, opts, det)
    # The troughs checked again (PR 7e.4-quater, section 16.2)
    kept = []
    if ranges:
        st = fp._State(x=x, xmin=spec.xmin.value, xmax=spec.xmax.value, y=y0, dy=dy0,
                       resol=np.full(len(x), case["resol"]), telluric=tell,
                       v=C_KMS * np.log(x / x[0]), spline=sp, z_em=z_em)
        kept, _ = fp._recheck_bal(st, y0, dy0, good, opts, ranges, regions)
    dv_em = C_KMS * np.log((1 + z_em) / (1 + t.z_em))
    return dict(name=case["name"], kind=case["kind"], resol=case["resol"], z_em=case["z_em"],
                damped_true=match, damped_false=[f for f, u in zip(found, used, strict=True)
                                                 if not u],
                bal_true=[[b.v_min_kms + dv_em, b.v_max_kms + dv_em] for b in t.bal_troughs],
                bal_found=[list(r) for r in ranges], bal_kept=[list(r) for r in kept])


def _safe(case):
    try:
        return run(case)
    except Exception as exc:  # recorded
        return dict(name=case["name"], error=f"{type(exc).__name__}: {exc}")


def report(path):
    recs = [r for r in json.loads(Path(path).read_text()) if "error" not in r]
    for r in json.loads(Path(path).read_text()):
        if "error" in r:
            print("ERROR", r)
    print(f"{len(recs)} mocks\n")
    print("| class of log N | R | true | found | median dlogN | median |dv| km/s | "
          "missed: why |")
    print("|---|---|---|---|---|---|---|")
    for lo, hi, label in ((19.0, 20.3, "19-20.3"), (20.3, 23.0, ">= 20.3")):
        for resol in sorted({r["resol"] for r in recs}):
            ms = [m for r in recs if r["resol"] == resol for m in r["damped_true"]
                  if lo <= m["logN"] < hi]
            ok = [m for m in ms if "missed" not in m]
            why: dict = {}
            for m in ms:
                if "missed" in m:
                    why[m["missed"]] = why.get(m["missed"], 0) + 1
            print(f"| {label} | {int(resol)} | {len(ms)} | {len(ok)} | "
                  f"{np.median([m['dlogN'] for m in ok]) if ok else float('nan'):+.3f} | "
                  f"{np.median([abs(m['dv']) for m in ok]) if ok else float('nan'):.0f} | "
                  f"{why} |")
    nf = sum(len(r["damped_false"]) for r in recs)
    print(f"\nFalse damped components: {nf} in "
          f"{sum(1 for r in recs if r['damped_false'])} of {len(recs)} mocks; log N "
          f"{sorted(round(f[1], 2) for r in recs for f in r['damped_false'])}")
    bal = [r for r in recs if r["bal_true"]]
    hit = sum(1 for r in bal if r["bal_found"])
    print(f"\nBAL: {hit} of {len(bal)} mocks with a trough found; false troughs in "
          f"{sum(1 for r in recs if r['bal_found'] and not r['bal_true'])} of "
          f"{sum(1 for r in recs if not r['bal_true'])} mocks without one")
    if all("bal_kept" in r for r in recs):
        print(f"After the second check: {sum(1 for r in bal if r['bal_kept'])} of {len(bal)} "
              f"kept; false in {sum(1 for r in recs if r['bal_kept'] and not r['bal_true'])}")
    for r in bal:
        print(f"- {r['name']}: true {np.round(r['bal_true'], 0).tolist()} found "
              f"{np.round(r['bal_found'], 0).tolist()}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--grid", choices=("realistic", "dev"), default="realistic")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--output", default=str(RESULT))
    ap.add_argument("--report", default=None)
    args = ap.parse_args()
    if args.report:
        report(args.report)
        return
    cases = list(rb.realistic_points() if args.grid == "realistic" else rb.DEV_SET)
    with Pool(args.workers) as pool:
        recs = pool.map(_safe, cases, chunksize=1)
    Path(args.output).write_text(json.dumps(recs, indent=1, default=float))
    report(args.output)


if __name__ == "__main__":
    main()
