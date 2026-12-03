"""The system column at R = 8900: the cause of F59 (phase 7, PR 7d.6).

The metal systems of the grid ``full`` of ``validate_mocks.py`` (the same
draws: CIV, SiIV and MgII, 1-4 components of logN 12-14.5 and b 4-15 km/s
within +-50 km/s), each alone in a mock of its own (its lines only, the
true continuum, the S/N, R, pixel size and noise of its grid point), fitted
by ``VoigtFitter`` with the bounds of ``doublets_auto`` (b <= 50 km/s,
logN <= 19). Three fits of each system, so that the fit is measured apart
from the chain (continuum, identification, decomposition):

- ``true``: from the true decomposition (each component started 0.1 dex
  low and 20 per cent broad): the column the fit recovers when the
  components are the right ones;
- ``one``: from a single component at the column-weighted redshift (the
  total column 0.3 dex low, b = 10 km/s): the column a coarser
  decomposition recovers (the chain at low R fits fewer components than
  the truth has);
- ``noiseless``: the true decomposition, S/N = 10^5, started at the truth:
  the convolution of the fitter against that of the mocks (with the
  largest difference between the model at the true values and the
  noiseless flux, ``model_error``).

With ``--shift`` the columns of every component are lowered by the same
amounts (default 0, -0.5, -1.0, -1.5 dex), below the saturation: if the
residual at R = 8900 is the unresolved saturation it falls with them.

Each record carries the flags of 7d.2 of the fitted components, tau_0
of the weakest line of the strongest true component (the saturation of the
truth: tau_0 > 3, the threshold of the flag ``saturated``) and the apparent
columns of the two lines of the doublet (Savage & Sembach 1991, ApJ 379,
245), measured on the data: a weaker line with a larger apparent column
than the stronger one is the sign of unresolved saturation, which the
summary uses to split the components without a flag (F176). Not a test:
run it by hand (about 4 minutes on 4 cores)::

    python benchmarks/f59_resolution.py [--resol 8900 45000] [--workers 4]
        [--json summary.json] [--records records.json]

The summary of the runs of PR 7d.6 is ``results/f59_resolution.json``
(``isolated``; ``chain`` at R 8900 and ``chain_R45000``, merged by hand).
"""
import argparse
import json
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "benchmarks"))

from astrocook.core.atomic_data import ATOM_DATA, STANDARD_MULTIPLETS  # noqa: E402
from astrocook.core.structures import ComponentData, SystemListData  # noqa: E402
from astrocook.core.system_list import SystemList  # noqa: E402
from astrocook.fitting.voigt_fitter import VoigtFitter  # noqa: E402
from astrocook.mocks import MockComponent, MockTruth, generate  # noqa: E402
from astrocook.mocks.physics import C_KMS  # noqa: E402

import validate_mocks as vm  # noqa: E402

#: Margin of the window of a mock around the lines of its system (km/s)
MARGIN_KMS = 400.0
SHIFTS = (0.0, -0.5, -1.0, -1.5)
B_MAX, LOGN_MAX = 50.0, 19.0
#: Pi e^2 / (m_e c) in cm^2 s^-1, for tau_0
_PI_E2_MC = 0.026540


def tau0(series, logN, b):
    """Central optical depth of the weakest line of a series (no
    convolution)."""
    waves = [(ATOM_DATA[t]["wave"], ATOM_DATA[t]["f"]) for t in STANDARD_MULTIPLETS[series]]
    lam, f = min(waves, key=lambda w: w[0] * w[1])
    return float(_PI_E2_MC * 10**logN * f * lam * 1e-8 / (np.sqrt(np.pi) * b * 1e5))


def systems_of(grid="full", resol=(8900.0, 45000.0)):
    """The metal systems of the grid, with their grid point."""
    g = vm.GRIDS[grid]
    out = []
    for snr in g["snr"]:
        for r in resol:
            for z_em in g["z_em"]:
                for seed in g["seeds"]:
                    rng = vm._rng(snr, r, z_em, seed)
                    _, systems = vm._forest_and_metals(rng, z_em)
                    for k, s in enumerate(systems):
                        out.append(dict(snr=snr, resol=r, z_em=z_em, seed=seed, k=k,
                                        species=s["species"],
                                        comps=[(c.z, c.logN, c.b) for c in s["components"]]))
    return out


def _mock(species, comps, snr, resol, seed):
    waves = [ATOM_DATA[t]["wave"] / 10.0 for t in STANDARD_MULTIPLETS[species]]
    zs = [c[0] for c in comps]
    lam_min = min(waves) * (1 + min(zs)) * (1 - MARGIN_KMS / C_KMS)
    lam_max = max(waves) * (1 + max(zs)) * (1 + MARGIN_KMS / C_KMS)
    dv = C_KMS / resol / vm.PIXELS_PER_FWHM
    truth = MockTruth(
        components=[MockComponent(species, z, logN, b) for z, logN, b in comps],
        lam_min_nm=lam_min, lam_max_nm=lam_max, dv_kms=dv, resol=resol, snr=snr,
        seed=seed, oversample=max(1, int(np.ceil(dv / vm.MAX_SUBPIXEL_KMS))),
        noise_floor=vm.NOISE_FLOOR if snr < 1e4 else None)
    return generate(truth, truth_columns=True)


def _fit(spec, species, start):
    comps = [ComponentData(id=i + 1, z=z, dz=None, logN=logN, dlogN=None, b=b, db=None,
                           series=species) for i, (z, logN, b) in enumerate(start)]
    fitter = VoigtFitter(spec, SystemList(SystemListData(components=comps)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fitted, _, _ = fitter.fit(max_nfev=2000, z_window_kms=20.0, b_max=B_MAX,
                                  logN_max=LOGN_MAX, model=False)
    cs = fitted.components
    n = np.array([10**c.logN for c in cs])
    errs = np.array([c.dlogN if c.dlogN is not None else np.nan for c in cs], dtype=float)
    sigma = np.sqrt(np.sum((n * errs) ** 2)) / n.sum()
    flags = sorted({f for c in cs for f in (c.flags or ())})
    return dict(logN=float(np.log10(n.sum())), dlogN=float(sigma), flags=flags,
                n=len(cs), b=[float(c.b) for c in cs])


def _model_error(spec, species, comps):
    """Largest |model at the truth - noiseless flux| / continuum."""
    cs = [ComponentData(id=i + 1, z=z, dz=None, logN=logN, dlogN=None, b=b, db=None,
                        series=species) for i, (z, logN, b) in enumerate(comps)]
    fitter = VoigtFitter(spec, SystemList(SystemListData(components=cs)))
    _, model = fitter.compute_model_flux()
    true = spec.get_column("mock_flux").value
    cont = spec.get_column("cont").value
    return float(np.nanmax(np.abs(model - true) / cont))


def apparent_columns(spec, species, comps, resol):
    """The apparent column (Savage & Sembach 1991) of each line of the
    doublet over the velocity range of the system (its components +- 2
    FWHM), on the flux over the continuum of the spectrum (the true one in
    the mocks of the systems alone, that of the chain in ``--chain``): log N_a of the stronger
    and of the weaker line, and the error of their difference. A weaker
    line with a larger N_a is the sign of unresolved saturation."""
    x = spec.x.to("nm").value
    flux = spec.y.value / spec.get_column("cont").value
    err = spec.dy.value / spec.get_column("cont").value
    zs = [c[0] for c in comps]
    fwhm = C_KMS / resol
    lines = sorted(((ATOM_DATA[t]["wave"], ATOM_DATA[t]["f"]) for t in STANDARD_MULTIPLETS[species]),
                   key=lambda w: -w[0] * w[1])
    out = []
    for lam, f in (lines[0], lines[-1]):
        v = (x / (lam / 10.0 * (1 + min(zs))) - 1) * C_KMS
        v_hi = (max(zs) - min(zs)) / (1 + min(zs)) * C_KMS
        sel = (v > -2 * fwhm) & (v < v_hi + 2 * fwhm)
        fl = np.clip(flux[sel], 0.02, None)
        dv = np.gradient(v[sel])
        k = 3.768e14 / (f * lam)
        n = k * np.sum(np.log(1 / fl) * dv)
        dn = k * np.sqrt(np.sum((err[sel] / fl * dv) ** 2))
        out.append((n, dn))
    (ns, dns), (nw, dnw) = out
    if ns <= 0 or nw <= 0:
        return dict(logN_strong=None, logN_weak=None, diff=None, ddiff=None)
    return dict(logN_strong=float(np.log10(ns)), logN_weak=float(np.log10(nw)),
                diff=float(np.log10(nw / ns)),
                ddiff=float(np.hypot(dns / ns, dnw / nw) / np.log(10)))


def run_one(args):
    rec, shift = args
    species, snr, resol = rec["species"], rec["snr"], rec["resol"]
    seed = int(1000 * rec["seed"] + 10 * rec["k"] + int(snr) + int(resol) % 97)
    comps = [(z, logN + shift, b) for z, logN, b in rec["comps"]]
    n_true = np.array([10**c[1] for c in comps])
    true_logN = float(np.log10(n_true.sum()))
    z_w = float(np.sum(n_true * [c[0] for c in comps]) / n_true.sum())
    out = dict(rec, shift=shift, true_logN=true_logN,
               tau0_max=max(tau0(species, logN, b) for _, logN, b in comps),
               b_inst=C_KMS / (1.665 * resol))
    spec = _mock(species, comps, snr, resol, seed)
    out["aod"] = apparent_columns(spec, species, comps, resol)
    out["true"] = _fit(spec, species, [(z, logN - 0.1, b * 1.2) for z, logN, b in comps])
    out["one"] = _fit(spec, species, [(z_w, true_logN - 0.3, 10.0)])
    quiet = _mock(species, comps, 1e5, resol, seed)
    out["noiseless"] = _fit(quiet, species, comps)
    out["noiseless"]["model_error"] = _model_error(quiet, species, comps)
    return out


def _stats(d):
    d = np.asarray([x for x in d if np.isfinite(x)])
    if len(d) == 0:
        return dict(n=0)
    return dict(n=int(len(d)), median=float(np.median(d)),
                sigma=float(0.5 * (np.percentile(d, 84) - np.percentile(d, 16))),
                rms=float(np.sqrt(np.mean(d**2))))


#: The weaker line with an apparent column larger than the stronger by this
#: many sigma of the difference: the sign of unresolved saturation
AOD_SIGMA = 2.0


def _aod_sign(r):
    a = r["aod"]
    return a["diff"] is not None and a["diff"] > AOD_SIGMA * a["ddiff"]


def summarize(records):
    """By R and shift, for each fit: the residual of the column, its pull,
    and the same split by the flags of 7d.2 and by the true saturation."""
    out = {}
    for resol in sorted({r["resol"] for r in records}):
        for shift in sorted({r["shift"] for r in records}, reverse=True):
            rs = [r for r in records if r["resol"] == resol and r["shift"] == shift]
            key = f"R{int(resol)}_shift{shift:+.1f}"
            row = dict(n=len(rs), saturated_true=int(sum(r["tau0_max"] > 3 for r in rs)))
            for fit in ("true", "one", "noiseless"):
                d = [r[fit]["logN"] - r["true_logN"] for r in rs]
                p = [(r[fit]["logN"] - r["true_logN"]) / r[fit]["dlogN"] for r in rs
                     if r[fit]["dlogN"] > 0]
                sat = [r[fit]["logN"] - r["true_logN"] for r in rs
                       if "saturated" in r[fit]["flags"]]
                unr = [r[fit]["logN"] - r["true_logN"] for r in rs
                       if "unresolved" in r[fit]["flags"]
                       and "saturated" not in r[fit]["flags"]]
                none = [r[fit]["logN"] - r["true_logN"] for r in rs
                        if not {"saturated", "unresolved"} & set(r[fit]["flags"])]
                tsat = [r[fit]["logN"] - r["true_logN"] for r in rs if r["tau0_max"] > 3]
                tthin = [r[fit]["logN"] - r["true_logN"] for r in rs if r["tau0_max"] <= 3]
                unflagged = [r for r in rs
                             if not {"saturated", "unresolved"} & set(r[fit]["flags"])]
                hidden = [r[fit]["logN"] - r["true_logN"] for r in unflagged
                          if r["tau0_max"] > 3]
                aod = [r for r in unflagged if _aod_sign(r)]
                row[fit] = dict(all=_stats(d), pull=_stats(p), flag_saturated=_stats(sat),
                                flag_unresolved_only=_stats(unr), flag_none=_stats(none),
                                true_saturated=_stats(tsat), true_unsaturated=_stats(tthin),
                                # F176: saturated in the truth, no flag on the fit
                                flag_none_true_saturated=_stats(hidden),
                                # The unflagged split by the sign of the
                                # apparent columns (AOD_SIGMA)
                                flag_none_aod=_stats([r[fit]["logN"] - r["true_logN"]
                                                      for r in aod]),
                                flag_none_aod_true_saturated=int(sum(r["tau0_max"] > 3
                                                                     for r in aod)),
                                flag_none_no_aod=_stats([r[fit]["logN"] - r["true_logN"]
                                                         for r in unflagged if r not in aod]))
            row["model_error_max"] = float(max(r["noiseless"]["model_error"] for r in rs))
            row["by_snr"] = {str(int(s)): dict(
                true=_stats([r["true"]["logN"] - r["true_logN"] for r in rs if r["snr"] == s]),
                one=_stats([r["one"]["logN"] - r["true_logN"] for r in rs if r["snr"] == s]))
                for s in sorted({r["snr"] for r in rs})}
            out[key] = row
    return out


def run_chain_point(point):
    """The chain of ``validate_mocks.py`` on one mock of the grid: the
    system column of each metal system, the flags of its fitted components,
    the components fitted and true, the continuum of the chain over the
    true one at its lines, and the apparent columns over the velocity
    range of its fitted components (what a flag would see)."""
    import logging

    from astrocook.mocks import continuum as true_continuum
    snr, resol, z_em, seed = point
    logging.disable(logging.WARNING)
    truth, systems, _ = vm.make_truth(snr, resol, z_em, seed)
    cont, _, fit, _ = vm.run_chain(generate(truth, truth_columns=False))
    metrics = vm.fit_metrics(truth, systems, fit.systs)
    fitted = [c for c in (fit.systs.components if fit.systs else []) if c.series in vm.METALS]
    x = cont.spec.x.to("nm").value
    ratio = cont.spec.get_column("cont").value / true_continuum(truth, x)
    out = []
    for s, row in zip(systems, metrics["systems"], strict=True):
        comps = s["components"]
        zs = [c.z for c in comps]
        lo = min(zs) - vm.MATCH_KMS / C_KMS * (1 + min(zs))
        hi = max(zs) + vm.MATCH_KMS / C_KMS * (1 + max(zs))
        inside = [(f.z, f.logN, f.b) for f in fitted
                  if f.series == s["species"] and lo <= f.z <= hi]
        near = np.zeros(len(x), bool)
        for t in STANDARD_MULTIPLETS[s["species"]]:
            near |= np.abs(x / (ATOM_DATA[t]["wave"] / 10 * (1 + s["z"])) - 1) * C_KMS < 100
        row.update(snr=snr, resol=resol, z_em=z_em, seed=seed, fit_comps=inside,
                   tau0_max=max(tau0(s["species"], c.logN, c.b) for c in comps),
                   cont_ratio=float(np.median(ratio[near])),
                   aod=apparent_columns(cont.spec, s["species"], inside, resol)
                   if inside else None)
        out.append(row)
    return out


def summarize_chain(records):
    """The system column of the chain, by the flags of 7d.2, the true
    saturation, the sign of the apparent columns in the data alone, and the
    flag ``hidden_saturation`` of the fitter (7d.6: the data against the
    model of the fit). "flagged": ``saturated`` or ``unresolved``."""
    rs = [r for r in records if r["fit_logN"] is not None]
    res = {id(r): r["fit_logN"] - r["true_logN"] for r in rs}
    unflagged = [r for r in rs if not {"saturated", "unresolved"} & set(r["measurement_flags"])]
    flagged = [r for r in rs if r not in unflagged]
    aod = [r for r in unflagged if r["aod"] and _aod_sign(r)]
    hidden = [r for r in rs if "hidden_saturation" in r["measurement_flags"]]

    def col(sel):
        return _stats([res[id(r)] for r in sel])
    return dict(
        n_systems=len(records), n_with_fit=len(rs), all=col(rs),
        n_fitted_per_system=float(np.mean([r["n_fitted"] for r in rs])),
        n_true_per_system=float(np.mean([r["n_true"] for r in rs])),
        cont_ratio=_stats([r["cont_ratio"] - 1 for r in rs]),
        flagged=col(flagged),
        flagged_true_saturated=col([r for r in flagged if r["tau0_max"] > 3]),
        unflagged=col(unflagged),
        unflagged_true_saturated=col([r for r in unflagged if r["tau0_max"] > 3]),
        unflagged_true_unsaturated=col([r for r in unflagged if r["tau0_max"] <= 3]),
        unflagged_by_n_true={str(n): col([r for r in unflagged if r["n_true"] == n])
                             for n in sorted({r["n_true"] for r in unflagged})},
        unflagged_aod=col(aod),
        unflagged_aod_true_saturated=int(sum(r["tau0_max"] > 3 for r in aod)),
        unflagged_no_aod=col([r for r in unflagged if r not in aod]),
        unflagged_no_aod_true_saturated=int(sum(r["tau0_max"] > 3 for r in unflagged
                                                if r not in aod)),
        # The flag of the fitter (7d.6): the data against the model
        hidden=col(hidden),
        hidden_true_saturated=int(sum(r["tau0_max"] > 3 for r in hidden)),
        unflagged_not_hidden=col([r for r in unflagged if r not in hidden]),
        unflagged_not_hidden_true_saturated=int(sum(r["tau0_max"] > 3 for r in unflagged
                                                    if r not in hidden)),
        flagged_hidden=col([r for r in flagged if r in hidden]))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--resol", type=float, nargs="+", default=[8900.0, 45000.0])
    ap.add_argument("--shift", type=float, nargs="+", default=list(SHIFTS))
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--limit", type=int, default=None, help="systems per R (a quick run)")
    ap.add_argument("--json", default=None, help="the summary")
    ap.add_argument("--records", default=None, help="the records of each system")
    ap.add_argument("--chain", action="store_true",
                    help="the chain of validate_mocks.py on the mocks of the grid full "
                         "at the first --resol (about 10 minutes at R 8900 on 4 cores)")
    args = ap.parse_args()
    if args.chain:
        g = vm.GRIDS["full"]
        points = [(s, args.resol[0], z, sd) for s in g["snr"] for z in g["z_em"]
                  for sd in g["seeds"]]
        t0 = time.time()
        with Pool(args.workers) as pool:
            records = [r for rs in pool.map(run_chain_point, points, chunksize=1) for r in rs]
        summary = dict(chain=summarize_chain(records))
        print(json.dumps(summary, indent=1))
        print(f"{len(points)} mocks in {time.time() - t0:.0f} s", file=sys.stderr)
        if args.json:
            Path(args.json).write_text(json.dumps(summary, indent=1) + "\n")
        if args.records:
            Path(args.records).write_text(json.dumps(records))
        return
    recs = systems_of(resol=tuple(args.resol))
    if args.limit:
        recs = [r for res in args.resol
                for r in [x for x in recs if x["resol"] == res][:args.limit]]
    jobs = [(r, s) for r in recs for s in args.shift]
    t0 = time.time()
    with Pool(args.workers) as pool:
        records = pool.map(run_one, jobs, chunksize=4)
    summary = summarize(records)
    print(json.dumps(summary, indent=1))
    print(f"{len(jobs)} fits of systems in {time.time() - t0:.0f} s", file=sys.stderr)
    if args.json:
        Path(args.json).write_text(json.dumps(summary, indent=1) + "\n")
    if args.records:
        Path(args.records).write_text(json.dumps(records))


if __name__ == "__main__":
    main()
