"""The continuum of step 1 on real spectra and on their twins (phase 7, PR
7e.4-bis, ``design/whole_model.md`` section 15).

On the development spectra of the real benchmark (``real_benchmark.py``;
the split ``test`` is never run here), between ``REST_NM`` at z_em, two
kinds of run for each variant of the continuum:

- ``twin``: the absorbers of a realistic mock (forest, LLS, metals:
  :func:`astrocook.mocks.realistic_truth` at the z_em of the object) on the
  pixels, the error and the continuum of the spectrum
  (:func:`astrocook.mocks.twins.twin_truth`; the continuum of the SQUAD
  reduction). The absorbers are not those of the object, unlike in the
  twins of 7a.3 (only its CIV, no forest): what is real is the shape of the
  continuum, the emission lines above all. *The continuum of the twin is
  its truth*.
- ``real``: the spectrum. No truth: the continuum of the SQUAD reduction is a
  reference made by eye and by polynomials, and the numbers an agreement
  with it.

The data are private (``ROADMAP.md``, phase 7, "Data and blindness"): the
results per object are written to ``--out`` (default ``<data>/results/``),
never into this repository; ``--summary`` writes the medians over the
objects, which may be published.

Usage::

    python benchmarks/first_pass_real.py --data $ASTROCOOK_DATA --dump DIR
"""
import argparse
import csv
import dataclasses
import functools
import json
import os
import pickle
import sys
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

import first_pass_step1 as f1  # noqa: E402
import real_benchmark as rbm  # noqa: E402
from astrocook.fitting import first_pass as fp  # noqa: E402
from astrocook.fitting import strong_absorbers as sa  # noqa: E402
from astrocook.mocks.physics import C_KMS  # noqa: E402

#: The range of a run (rest nm): the Ly-b region to the CIV emission
REST_NM = (98.0, 161.0)
#: The variants: the names after ``fallback_strong`` of first_pass_step1.py
VARIANTS = ("plain", "env", "divide_e", "hybrid_c0.03_e")
#: The sets of pixels (rest nm) of the errors of the continuum
SETS_NM = {"lyb": (98.0, 102.0), "ovi": (102.0, 104.5), "forest": (104.5, 118.0),
           "blue_wing": (118.0, 121.0), "lya_peak": (121.0, 122.5), "nv": (122.5, 126.0),
           "red": (126.0, 137.0), "siiv": (137.0, 142.0), "red2": (142.0, 151.0),
           "civ": (151.0, 158.0)}
SEED = 1


def options(variant):
    out = dict(rule="fallback", damped=sa.DampedOptions(), bal=sa.BALOptions())
    if variant == "env":
        out["envelope"] = True
    elif variant != "plain":
        out.update(template=f1.template_options(variant), envelope="e" in variant.split("_"))
    return out


def arrays(data, obj, kind):
    """The arrays of a run: x, xmin, xmax, y, dy, resol, the reference
    continuum and, of a twin, its truth."""
    from astrocook.mocks import continuum, generate, realistic_truth
    from astrocook.mocks.twins import twin_truth
    real = rbm.load_spectrum(data, obj["dr1"])
    z_em = float(real._data.z_em)
    lo, hi = (w * (1 + z_em) for w in REST_NM)
    truth = None
    if kind == "twin":
        x = real.x.value
        r = real.resolution()[(x > lo) & (x < hi)]
        resol = float(np.median(r[np.isfinite(r) & (r > 0)]))
        mock = realistic_truth(z_em, resol=resol, seed=SEED, rest_min_nm=REST_NM[0],
                               rest_max_nm=REST_NM[1])
        truth = twin_truth(mock.truth.components, real, window_nm=(lo, hi), resol=resol, seed=SEED)
        # The lines computed around their centres, as in the mock (a twin of
        # thousands of lines on the whole grid takes many minutes)
        truth = dataclasses.replace(truth, tau_floor=mock.truth.tau_floor, lyman_limit=True)
        s = generate(truth)
        x = s.x.value
        ref = continuum(truth, x)
        res = np.full(len(x), resol)
    else:
        s = real.split(f"(x > {lo}) & (x < {hi})")
        x = s.x.value
        ref = s.cont.value
        res = np.asarray(s.resolution(), dtype=float)
        res = np.where(np.isfinite(res) & (res > 0), res, np.nanmedian(res[res > 0]))
    keep = np.isfinite(ref) & (ref > 0)
    level = float(np.median(ref[keep]))
    return dict(x=x, xmin=s.xmin.to_value("nm"), xmax=s.xmax.to_value("nm"),
                y=s.y.value / level, dy=s.dy.value / level, resol=res,
                ref=np.where(keep, ref, np.nan) / level, z_em=z_em, truth=truth)


def keep_failed_windows(failed):
    """A fit of a window that scipy cannot do (F197, ``SVD did not converge``)
    leaves its parameters at the start, here only and not in the package;
    ``failed`` gets whether the arrays at the start were finite."""
    fit = fp._fit.__wrapped__ if hasattr(fp._fit, "__wrapped__") else fp._fit

    @functools.wraps(fit)
    def safe(model, p, lb, n_lines, c_lo, c_hi):
        try:
            return fit(model, p, lb, n_lines, c_lo, c_hi)
        except np.linalg.LinAlgError:
            lo = np.concatenate([np.ravel([b[0] for b in lb]) if lb else np.zeros(0), c_lo])
            hi = np.concatenate([np.ravel([b[1] for b in lb]) if lb else np.zeros(0), c_hi])
            q = np.clip(p, lo, hi)
            r, jac = model.residuals_and_jac(q, n_lines)
            failed.append(bool(np.isfinite(r).all() and np.isfinite(jac).all()))
            return q, jac
    fp._fit = safe


def checkpoint_windows(path, failed):
    """Save what each window changes in the state of the run, and replay the
    windows found in ``path`` instead of fitting them: a run cut short goes
    on from its last window (the code between the windows is run again, on
    the same state). Returns a list with the CPU seconds replayed."""
    fit = getattr(fp._run_window, "__wrapped__", fp._run_window)
    done, end = [], 0
    if path.exists():
        with path.open("rb") as fh:
            while True:
                try:
                    done.append(pickle.load(fh))
                    end = fh.tell()
                except (EOFError, pickle.UnpicklingError):
                    break
        os.truncate(path, end)  # a last record cut short
    replayed: list = []
    calls = iter(range(10 ** 9))

    def fields(st):
        out = {("st", k): pickle.dumps(v) for k, v in vars(st).items() if k != "spline"}
        out.update({("sp", k): pickle.dumps(v) for k, v in vars(st.spline).items()})
        return out

    @functools.wraps(fit)
    def window(st, *args, **kwargs):
        i = next(calls)
        if i < len(done):
            change, rec, bad, seconds = done[i]
            for (where, k), v in change.items():
                setattr(st if where == "st" else st.spline, k, pickle.loads(v))
            failed.extend(bad)
            replayed.append(seconds)
            return rec
        before, n_bad, t0 = fields(st), len(failed), time.process_time()
        rec = fit(st, *args, **kwargs)
        seconds = time.process_time() - t0
        change = {k: v for k, v in fields(st).items() if before.get(k) != v}
        with path.open("ab") as fh:
            pickle.dump((change, rec, failed[n_bad:], seconds), fh)
        return rec
    fp._run_window = window
    return replayed


def run(job):
    data, obj, kind, variant, dump = job
    d = arrays(Path(data), obj, kind)
    failed: list = []
    replayed: list = []
    keep_failed_windows(failed)
    if dump:
        Path(dump).mkdir(parents=True, exist_ok=True)
        saved = Path(dump) / f"{obj['dr1']}_{kind}_{variant}.windows.pkl"
        replayed = checkpoint_windows(saved, failed)
    x, y, dy, ref, z_em, truth = (d[k] for k in ("x", "y", "dy", "ref", "z_em", "truth"))
    r = fp.first_pass_arrays(x, d["xmin"], d["xmax"], y, dy, d["resol"], z_em, **options(variant))
    if dump:
        saved.unlink(missing_ok=True)
        np.savez_compressed(Path(dump) / f"{obj['dr1']}_{kind}_{variant}.npz", x=x, y=y, dy=dy,
                            cont=r.cont, model=r.model, ref=ref, damped=r.damped, z_em=z_em,
                            lam=r.lam_nm)
    v = C_KMS * np.log(x / x[0])
    ok = np.isfinite(ref) & np.isfinite(dy) & (dy > 0) & (v > 300) & (v < v[-1] - 300)
    # Outside the damped components: the true ones of a twin, those found
    # in a real spectrum
    strong = r.damped if truth is None else [
        (c.z, c.logN, c.b) for c in truth.components
        if c.series.startswith("Ly") and c.logN >= 19.0]
    if len(strong):
        ok &= ~sa.damped_mask(x, [tuple(c) for c in np.atleast_2d(strong)], 0.01)
    delta = r.cont / ref - 1.0
    rest = x / (1 + z_em)
    sets = {}
    for k, (a, b) in SETS_NM.items():
        m = ok & (rest >= a) & (rest < b)
        if m.sum() >= 50:
            sets[k] = dict(median=float(np.median(delta[m])),
                           rms=float(np.sqrt(np.mean(delta[m] ** 2))))
    zone = fp.zone_of(x, z_em)
    fo = ok & (zone == "forest")
    rec = dict(dr1=obj["dr1"], kind=kind, variant=variant, z_em=z_em, n_pixels=len(x),
               sets=sets, n_lines=len(r.lines), n_damped=len(np.atleast_1d(r.damped)),
               failed_fits=len(failed), failed_finite=sum(failed),
               seconds=r.seconds + sum(replayed), error_scale=r.error_scale, template=r.template,
               lines_by_zone={z: int((fp.zone_of(r.lam_nm, z_em) == z).sum())
                              for z in ("red", "forest", "lyb")},
               transmission=float(np.mean(y[fo]) / np.mean(r.cont[fo])),
               transmission_ref=float(np.mean(y[fo]) / np.mean(ref[fo])))
    if truth is not None:
        tl = f1.true_lines_realistic(truth, x, dy / ref)
        rec["zones"] = {z: f1.zone_metrics(x, zone, ok & (zone == z), r.cont, ref, dy, r.lam_nm, tl)
                        for z in ("red", "forest", "lyb")}
    return rec


def summary(recs):
    """The medians over the objects, nothing per object."""
    out = {}
    for kind in ("twin", "real"):
        for variant in VARIANTS:
            g = [r for r in recs if r["kind"] == kind and r["variant"] == variant]
            if not g:
                continue
            s = dict(n=len(g), sets={})
            for k in SETS_NM:
                q = [r["sets"][k] for r in g if k in r["sets"]]
                s["sets"][k] = dict(rms=float(np.median([a["rms"] for a in q])),
                                    worst=float(max(a["rms"] for a in q)),
                                    median=float(np.median([a["median"] for a in q])))
            s["lines"] = {z: sum(r["lines_by_zone"][z] for r in g) for z in ("red", "forest", "lyb")}
            s["transmission_ratio"] = float(np.median(
                [r["transmission"] / r["transmission_ref"] for r in g]))
            s["cpu_hours"] = sum(r["seconds"] for r in g) / 3600
            if kind == "twin":
                for z in ("red", "forest"):
                    s[f"spurious_{z}"] = sum(r["zones"][z]["n_spurious"] for r in g)
                    comp = [r["zones"][z]["completeness"] for r in g]
                    s[f"completeness_{z}"] = float(np.median([c for c in comp if c is not None]))
            out[f"{kind} {variant}"] = s
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", help="the folder benchmark/ of astrocook-data "
                    "(default $ASTROCOOK_DATA/benchmark)")
    ap.add_argument("--objects", nargs="*", help="only these DR1 names")
    ap.add_argument("--kinds", nargs="*", default=["twin", "real"], choices=("twin", "real"))
    ap.add_argument("--variants", nargs="*", default=list(VARIANTS))
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--dump", help="save the arrays of each run in this folder (private)")
    ap.add_argument("--out", help="the records per object (default <data>/results/, private)")
    ap.add_argument("--summary", help="the medians over the objects")
    args = ap.parse_args()
    data = rbm.data_dir(args.data)
    out = Path(args.out) if args.out else data / "results" / "first_pass_real.json"
    if ROOT in out.resolve().parents:
        sys.exit("The results per object never go into this repository: change --out")
    if args.dump and ROOT in Path(args.dump).resolve().parents:
        sys.exit("The spectra never go into this repository: change --dump")
    objs = [o for o in rbm.read_objects(data) if o["split"] == "dev"
            and (not args.objects or o["dr1"] in args.objects)]
    # The runs done are read from the partial file, and with --dump a run cut
    # short goes on from its last window
    partial = Path(str(out) + ".partial.jsonl")
    recs = ([json.loads(line) for line in partial.read_text().splitlines()]
            if partial.exists() else [])
    seen = {(r["dr1"], r["kind"], r["variant"]) for r in recs}
    jobs = [(str(data), o, k, v, args.dump) for k in args.kinds for o in objs
            for v in args.variants if (o["dr1"], k, v) not in seen]
    with partial.open("a") as fh, Pool(args.workers) as pool:
        for rec in pool.imap_unordered(run, jobs, chunksize=1):
            fh.write(json.dumps(rec, default=float) + "\n")
            fh.flush()
            recs.append(rec)
    out.write_text(json.dumps(recs, indent=1, default=float))
    s = summary(recs)
    if args.summary:
        Path(args.summary).write_text(json.dumps(s, indent=1))
    w = csv.writer(sys.stdout, delimiter="|")
    w.writerow(["run", *SETS_NM])
    for k, v in s.items():
        w.writerow([k, *(f"{100 * a['rms']:.1f}" for a in v["sets"].values())])


if __name__ == "__main__":
    main()
