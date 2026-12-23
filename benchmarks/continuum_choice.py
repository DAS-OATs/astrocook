"""The choice of the continuum of the forest by the BIC (phase 7, PR
7e.4-quater, ``design/whole_model.md`` section 16), measured where the true
continuum is known: the 16 mocks of the development set
(``realistic_benchmark.DEV_SET``) and the twins of the 7 development spectra
(``first_pass_real.py``).

The fits run by stages, each saved in ``--work`` (a private folder: it holds
the spectra) and never repeated: the red side, once per spectrum; the forest
with the plain spline; the forest with the spline on the composite. A run cut
short goes on from the stages saved. ``--minutes`` starts no new stage after
that time, so that the run ends by itself.

The rules are then compared on the saved results, without fits: ``--report``
prints the table over the cases, and writes the records of the mocks and,
of the twins, only their aggregates (``ROADMAP.md``, phase 7, "Data and
blindness"); ``--private`` writes the records of the twins too, outside this
repository.

Usage::

    python benchmarks/continuum_choice.py --work DIR [--data DIR] [--minutes 45]
    python benchmarks/continuum_choice.py --work DIR --report
"""
import argparse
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

import first_pass_real as fr  # noqa: E402
import first_pass_step1 as f1  # noqa: E402
import real_benchmark as rbm  # noqa: E402
import realistic_benchmark as rb  # noqa: E402
import validate_mocks as vm  # noqa: E402
from astrocook.fitting import continuum_choice as cc  # noqa: E402
from astrocook.fitting import first_pass as fp  # noqa: E402
from astrocook.fitting import strong_absorbers as sa  # noqa: E402
from astrocook.mocks.physics import C_KMS  # noqa: E402

RESULT = ROOT / "benchmarks" / "results" / "continuum_choice.json"
STAGES = ("red", *cc.CANDIDATES)
EDGE_KMS = 300.0


def inputs(case, data):
    """The arrays of a case (``mock:<name>`` or ``twin:<DR1 name>``)."""
    kind, name = case.split(":")
    if kind == "twin":
        obj = next(o for o in rbm.read_objects(Path(data)) if o["dr1"] == name)
        if obj["split"] != "dev":
            raise ValueError("only the development split")
        d = fr.arrays(Path(data), obj, "twin")
        return dict(x=d["x"], xmin=d["xmin"], xmax=d["xmax"], y=d["y"], dy=d["dy"],
                    resol=d["resol"], z_em=d["z_em"], telluric=None, cont_true=d["ref"],
                    truth=d["truth"])
    from astrocook.mocks import continuum
    c = f1._cases()[name]
    mock, _ = rb.build_mock(c)
    spec, _ = rb.spectrum_and_map(mock.truth, rb.CACHE_DIR)
    z, _ = vm.z_em_perturbed(c["snr"], c["resol"], c["z_em"], c["seed"])
    aux = spec._data.aux_cols
    tell = aux.get("telluric")
    return dict(x=spec.x.to("nm").value, xmin=spec.xmin.to("nm").value,
                xmax=spec.xmax.to("nm").value, y=spec.y.value, dy=spec.dy.value,
                resol=np.asarray(aux["resol"].values, float), z_em=float(z),
                telluric=None if tell is None else np.asarray(tell.values, float),
                cont_true=continuum(mock.truth, spec.x.value), truth=mock.truth)


def _save(path, obj):
    tmp = Path(f"{path}.tmp")
    tmp.write_bytes(pickle.dumps(obj))
    tmp.replace(path)


def path_of(work, case, stage):
    return Path(work) / f"{case.replace(':', '_')}_{stage}.pkl"


def run_stage(job):
    work, data, case, stage = job
    t0 = time.time()
    if stage == "red":
        d = inputs(case, data)
        _save(path_of(work, case, "in"), d)
        run = fp.prepare(*(d[k] for k in ("x", "xmin", "xmax", "y", "dy", "resol", "z_em")),
                         telluric=d["telluric"], damped=sa.DampedOptions(),
                         bal=sa.BALOptions(recheck=True), choice=cc.ChoiceOptions())
        fp.red_side(run)
        _save(path_of(work, case, "red"), run)
    else:
        run = pickle.loads(path_of(work, case, "red").read_bytes())
        run = cc.fork(run, cc.ChoiceOptions().template if stage == "template" else None)
        fp.forest_side(run)
        _save(path_of(work, case, stage), fp.finish(run))
    return case, stage, time.time() - t0


def cases_of(data, names=None):
    # The twins first: the longest fits
    out = [] if data is None else [f"twin:{o['dr1']}" for o in rbm.read_objects(Path(data))
                                   if o["split"] == "dev"]
    out += [f"mock:{c['name']}" for c in rb.DEV_SET]
    return [c for c in out if not names or c in names]


def fit(work, data, cases, workers, minutes, stages=STAGES):
    """The stages missing, the forests of a case after its red side."""
    t0 = time.time()
    with Pool(workers) as pool:
        going = {}
        while True:
            late = time.time() - t0 > 60 * minutes
            missing = [(c, s) for c in cases for s in stages
                       if not path_of(work, c, s).exists() and (c, s) not in going]
            ready = [(c, s) for c, s in missing if s == "red" or path_of(work, c, "red").exists()]
            while ready and not late and len(going) < workers:
                c, s = ready.pop(0)
                going[(c, s)] = pool.apply_async(run_stage, ((str(work), data, c, s),))
            if not going:
                break
            time.sleep(2)
            for key in [k for k, r in going.items() if r.ready()]:
                c, s, sec = going.pop(key).get()
                print(f"{c.split(':')[0]} {cases.index(c)} {s} {sec / 60:.1f} min", flush=True)
    left = sum(not path_of(work, c, s).exists() for c in cases for s in stages)
    print(f"stages left: {left}", flush=True)


#: The sets of pixels of the errors (rest nm); ``choice`` that of 15.8
SETS_NM = {"lyb": (98.0, 102.0), "ovi": (102.0, 104.5), "choice": (104.5, 120.5),
           "lya": (120.5, 122.5), "red": (122.5, 170.0)}
#: The joins of the two continua compared (km/s)
JOINS = (0.0, 1000.0, 2000.0, 4000.0)
#: The rules: the zones of the BIC
BIC_ZONES = {"forest": ("forest",), "forest+lyb": ("forest", "lyb")}

#: The numbers of forest windows, from the Ly-a emission blueward, after which
#: a choice made early is compared (the cost of the second forest saved)
FIRST_WINDOWS = (2, 4, 6)


def by_window(x, y, dy, z_em, res, opts):
    """The BIC of each core of the forest windows, blueward from the Ly-a
    emission: ``(mask, {candidate: bic})``, on the pixels of
    :func:`continuum_choice.bic`."""
    v = C_KMS * np.log(x / x[0])
    ok = (fp.zone_of(x, z_em) == "forest") & np.isfinite(y) & np.isfinite(dy) & (dy > 0)
    for r in res.values():
        ok &= np.isfinite(r.model)
    cores = sorted({tuple(w["core"]) for w in res["plain"].windows if w["kind"] == "forest"},
                   reverse=True)
    out = []
    for lo, hi in cores:
        m = ok & (v >= lo) & (v < hi)
        if m.sum() < 50:
            continue
        q = {}
        for k, r in res.items():
            vl = C_KMS * np.log(r.lam_nm / x[0])
            n = int(((vl >= lo) & (vl < hi)).sum())
            chi2 = np.sum(np.minimum(((y - r.model)[m] / dy[m]) ** 2, opts.clip_sigma ** 2))
            q[k] = float(chi2 + opts.per_line * n * np.log(m.sum()))
        out.append((m, q))
    return out


def measure(work, case):
    """The two candidates of a case and the joined ones, against the
    truth, and the BIC by set of zones."""
    d = pickle.loads(path_of(work, case, "in").read_bytes())
    run = pickle.loads(path_of(work, case, "red").read_bytes())
    res = {k: pickle.loads(path_of(work, case, k).read_bytes()) for k in cc.CANDIDATES}
    st, truth, x = run.st, d["truth"], d["x"]
    opts = cc.ChoiceOptions()
    y, dy = st.y, st.dy * st.scale
    rest = x / (1 + truth.z_em)
    v = C_KMS * np.log(x / x[0])
    inner = ((v > EDGE_KMS) & (v < v[-1] - EDGE_KMS) & np.isfinite(d["cont_true"])
             & np.isfinite(y))
    true_d = [(c.z, c.logN, c.b) for c in truth.components
              if c.series.startswith("Ly") and c.logN >= 19.0]
    clear = inner & ~sa.damped_mask(x, true_d, 0.01) if true_d else inner
    zone = fp.zone_of(x, truth.z_em)
    dy_in = np.where(np.isfinite(d["dy"]) & (d["dy"] > 0), d["dy"], np.nan)
    tl = f1.true_lines_realistic(truth, x, dy_in / d["cont_true"])
    out = dict(case=case, seconds=dict(red=run.seconds, plain=res["plain"].seconds,
                                       template=res["template"].seconds),
               n_masked=int((np.isfinite(d["y"]) & ~np.isfinite(st.y)).sum()),
               bic={k: cc.bic(x, y, dy, d["z_em"], res, opts, zones)
                    for k, zones in BIC_ZONES.items()}, runs={})
    out["bic"]["lyb"] = cc.bic(x, y, dy, d["z_em"], res, opts, ("lyb",))
    # The coefficients of the continuum with their peak in the forest
    n_c = {}
    for k in cc.CANDIDATES:
        sp = fp._make_spline(x, d["z_em"], opts.template if k == "template" else None,
                             st.exclude, st.masked)
        n_c[k] = int((fp.zone_of(x[0] * np.exp(sp.peak / C_KMS), d["z_em"]) == "forest").sum())
    b = out["bic"]["forest"]
    out["n_coef"] = n_c
    out["bic"]["forest, coefficients counted"] = {
        k: dict(b[k], bic=b[k]["bic"] + n_c[k] * np.log(b[k]["n_pix"])) for k in b}
    cores = by_window(x, y, dy, d["z_em"], res, opts)
    for n in FIRST_WINDOWS:
        out["bic"][f"first {n} windows"] = {
            k: dict(bic=sum(q[k] for _, q in cores[:n])) for k in cc.CANDIDATES}
    # Window by window: the continuum of the lower BIC in each core
    mixed = res["plain"].cont.copy()
    for m, q in cores:
        if q["template"] < q["plain"]:
            mixed[m] = res["template"].cont[m]
    in_core = np.any([m for m, _ in cores], axis=0) if cores else np.zeros(x.size, bool)
    m = clear & in_core & (rest >= SETS_NM["choice"][0]) & (rest < SETS_NM["choice"][1])
    out["window"] = {k: float(np.sqrt(np.mean((c[m] / d["cont_true"][m] - 1.0) ** 2)))
                     for k, c in (("plain", res["plain"].cont), ("template", res["template"].cont),
                                  ("mixed", mixed))}
    out["window"]["n_windows"] = len(cores)
    out["window"]["n_template"] = sum(q["template"] < q["plain"] for _, q in cores)
    runs = dict(res)
    for j in JOINS:
        runs[f"join_{j:.0f}"] = cc.splice(x, d["z_em"], res["plain"], res["template"], j)
    for k, r in runs.items():
        delta = r.cont / d["cont_true"] - 1.0
        sets = {}
        for name, (a, b) in SETS_NM.items():
            m = clear & (rest >= a) & (rest < b)
            if m.sum() >= 50:
                sets[name] = dict(rms=float(np.sqrt(np.mean(delta[m] ** 2))),
                                  median=float(np.median(delta[m])))
        zones = {z: f1.zone_metrics(x, zone, clear & (zone == z), r.cont, d["cont_true"],
                                    dy_in, r.lam_nm, tl) for z in ("red", "forest", "lyb")}
        out["runs"][k] = dict(sets=sets, zones=zones)
    return out


def _taken(rec, zones):
    b = rec["bic"][zones]
    return "template" if b["template"]["bic"] < b["plain"]["bic"] else "plain"


def rules_of(recs):
    """Each rule: the median and the worst RMS over the set ``choice``, how
    often it takes the better one."""
    def rms(r, k):
        return r["runs"][k]["sets"]["choice"]["rms"]
    rules = {"always plain": lambda r: "plain", "always template": lambda r: "template",
             **{f"BIC, {z}": (lambda r, z=z: _taken(r, z)) for z in recs[0]["bic"]},
             "the better one": lambda r: min(cc.CANDIDATES, key=lambda k: rms(r, k))}
    out = {}
    for name, f in rules.items():
        q = [rms(r, f(r)) for r in recs]
        better = sum(a <= min(rms(r, k) for k in cc.CANDIDATES)
                     for a, r in zip(q, recs, strict=True))
        lost = sorted((a - min(rms(r, k) for k in cc.CANDIDATES)
                       for a, r in zip(q, recs, strict=True)), reverse=True)
        out[name] = dict(n=len(recs), median=float(np.median(q)), worst=float(max(q)),
                         better=better, lost=[v for v in lost if v > 0])
    return out


def aggregate(recs):
    """What may be published of a group of cases: medians, worst and sums."""
    out = dict(rules=rules_of(recs), runs={})
    for k in recs[0]["runs"]:
        g = [r["runs"][k] for r in recs]
        sets = {}
        for name in SETS_NM:
            q = [a["sets"][name]["rms"] for a in g if name in a["sets"]]
            if q:
                sets[name] = dict(n=len(q), median=float(np.median(q)), worst=float(max(q)))
        out["runs"][k] = dict(sets=sets, spurious={
            z: sum(a["zones"][z]["n_spurious"] for a in g if a["zones"].get(z))
            for z in ("red", "forest", "lyb")})
    w = [dict(r["window"], one=r["window"][_taken(r, "forest")]) for r in recs]
    out["window_by_window"] = {k: dict(median=float(np.median([q[k] for q in w])),
                                       worst=float(max(q[k] for q in w)))
                               for k in ("plain", "template", "one", "mixed")}
    out["cpu_hours"] = {k: sum(r["seconds"][k] for r in recs) / 3600
                        for k in recs[0]["seconds"]}
    return out


def report(work, cases, output, private):
    done = [c for c in cases if all(path_of(work, c, s).exists() for s in STAGES)]
    with Pool(min(4, max(1, len(done)))) as pool:
        recs = pool.starmap(measure, [(work, c) for c in done])
    if private:
        Path(private).write_text(json.dumps(recs, indent=1))
    mocks = [r for r in recs if r["case"].startswith("mock:")]
    twins = [r for r in recs if r["case"].startswith("twin:")]
    out: dict = dict(n_mocks=len(mocks), n_twins=len(twins), mocks=mocks, aggregates={})
    print(f"{len(done)} of {len(cases)} cases\n")
    for name, g in (("mocks", mocks), ("twins", twins), ("all", recs)):
        if not g:
            continue
        a = out["aggregates"][name] = aggregate(g)
        print(f"## {name} ({len(g)})\n\n| rule | median RMS % | worst % | the better one | lost % |"
              "\n|---|---|---|---|---|")
        for k, q in a["rules"].items():
            print(f"| {k} | {100 * q['median']:.1f} | {100 * q['worst']:.1f} | {q['better']} of "
                  f"{q['n']} | {', '.join(f'{100 * v:.1f}' for v in q['lost'])} |")
        print("\n| run | " + " | ".join(SETS_NM) + " | spurious red / forest |\n"
              + "|---" * (len(SETS_NM) + 2) + "|")
        for k, q in a["runs"].items():
            cells = [f"{100 * q['sets'][n]['median']:.1f} ({100 * q['sets'][n]['worst']:.1f})"
                     if n in q["sets"] else "-" for n in SETS_NM]
            print(f"| {k} | " + " | ".join(cells)
                  + f" | {q['spurious']['red']} / {q['spurious']['forest']} |")
        print("The cores of the forest, median (worst) RMS %:", ", ".join(
            f"{k} {100 * q['median']:.1f} ({100 * q['worst']:.1f})"
            for k, q in a["window_by_window"].items()))
        print("CPU hours:", {k: round(v, 1) for k, v in a["cpu_hours"].items()}, "\n")
    print("| mock | plain % | template % | dBIC forest | taken |\n|---|---|---|---|---|")
    for r in mocks:
        b, c = r["bic"]["forest"], [r["runs"][k]["sets"]["choice"]["rms"] for k in cc.CANDIDATES]
        print(f"| {r['case'][5:]} | {100 * c[0]:.1f} | {100 * c[1]:.1f} | "
              f"{b['template']['bic'] - b['plain']['bic']:+.0f} | {_taken(r, 'forest')} |")
    if output:
        Path(output).write_text(json.dumps(out, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--work", required=True, help="the folder of the stages (private)")
    ap.add_argument("--data", help="the folder benchmark/ of astrocook-data (without: the "
                    "mocks only)")
    ap.add_argument("--cases", nargs="*", help="only these (mock:<name>, twin:<DR1 name>)")
    ap.add_argument("--stages", nargs="*", choices=STAGES, default=STAGES)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--minutes", type=float, default=60.0)
    ap.add_argument("--report", action="store_true", help="compare the rules, no fits")
    ap.add_argument("--output", default=str(RESULT))
    ap.add_argument("--private", help="the records of every case, twins included")
    args = ap.parse_args()
    for p in (args.work, args.private):
        if p and ROOT in Path(p).resolve().parents:
            sys.exit("The spectra and the results per object never go into this repository")
    cases = cases_of(args.data, args.cases)
    if args.report:
        report(args.work, cases, args.output, args.private)
        return
    Path(args.work).mkdir(parents=True, exist_ok=True)
    fit(args.work, args.data, cases, args.workers, args.minutes, args.stages)


if __name__ == "__main__":
    main()
