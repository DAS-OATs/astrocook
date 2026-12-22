"""The error of the continuum by scale and its effect on the lines (phase 7,
PR 7e.4, ``design/whole_model.md`` 13.6).

The median and the 16-84 range of C / C_true - 1 say how wrong the
continuum is on average, not on which scale nor what it costs. From the
arrays saved by ``first_pass_step1.py --dump`` and the truth of the mocks,
for each run and each set of pixels:

- *By scale*: delta = C / C_true - 1 split into its slow part (the running
  mean over ``SLOW_KMS``: the level and the tilt, which move the mean
  transmission of the forest) and the rest (the scale of the knots, which
  moves the single lines); the RMS of each and the largest |delta|.
- *On the lines*: for each true line detected (``SIGMA_MIN``) and not
  saturated (central optical depth below ``TAU0_MAX``) with its centre in
  the set, the error of its column by
  the apparent optical depth that the continuum alone makes: the flux
  normalised by C instead of C_true has tau' = tau + ln(1 + delta), so
  N' / N = 1 + int ln(1 + delta) dv / int tau dv over +-2 sqrt(b^2 +
  b_inst^2). Saturated lines are left out (the apparent optical depth does
  not hold there, and their column hardly depends on the continuum). By
  class of central optical depth (``TAU0_BINS``): the median of |dlog N|
  and the share above 0.1 dex (a line lost, N' <= 0, counts above).

The sets of pixels: the wings of the true damped components (absorption 1-90
per cent), the forest and the Ly-b region outside their 1 per cent spans and
the BAL troughs, the true BAL pixels of the red side, the red side outside
them; since PR 7e.4-bis, the pixels within ``LINE_HALF_KMS`` of the peak of
each emission line (at the true z_em).

Usage: ``python benchmarks/continuum_errors.py --dumps fallback=DIR
fallback_dla=DIR ...`` (the files ``<mock>_<rule>.npz`` in each DIR); writes
``benchmarks/results/continuum_errors.json`` and prints the tables.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import uniform_filter1d

ROOT = Path(__file__).resolve().parent.parent
for _p in (ROOT, ROOT / "benchmarks"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import realistic_benchmark as rb  # noqa: E402
import validate_mocks as vm  # noqa: E402
from astrocook.core.atomic_data import ATOM_DATA  # noqa: E402
from astrocook.fitting import first_pass as fp  # noqa: E402
from astrocook.fitting import strong_absorbers as sa  # noqa: E402
from astrocook.mocks.physics import C_KMS, transitions  # noqa: E402

RESULT = ROOT / "benchmarks" / "results" / "continuum_errors.json"
#: The scale of the slow part of the error (km/s): two knots of the forest
SLOW_KMS = 8000.0
#: The lines kept: central optical depth below this (not saturated)
TAU0_MAX = 3.0
#: The classes of the lines by central optical depth (the weak lines are
#: the most sensitive to the continuum: a depth of a few per cent)
TAU0_BINS = ((0.0, 0.3), (0.3, 1.0), (1.0, 3.0))
#: The lines kept: detected, their equivalent width at least this many
#: sigma (as ``true_lines_realistic`` of first_pass_step1.py)
SIGMA_MIN = 3.0
#: The edges of the spectrum left out (km/s), as in first_pass_step1.py
EDGE_KMS = 300.0
#: The emission lines (rest nm) and half the width of their set (km/s)
EMISSION_NM = {"OVI": 103.2, "Ly_a": 121.567, "NV": 124.0, "SiIV": 139.8, "CIV": 154.9}
LINE_HALF_KMS = 3000.0
NAMES = ("dla", "r8900", "crowded_r8900", "subdla_lls", "base_z4.5", "bal")


def _case(name):
    cases = {c["name"]: c for c in rb.realistic_points()}
    cases.update({c["name"]: c for c in rb.DEV_SET})
    return cases[name]


def truth_of(name):
    """The truth of a mock, its zones, the true damped components and the
    true BAL pixels on the pixels of the spectrum."""
    case = _case(name)
    mock, _ = rb.build_mock(case)
    truth = mock.truth
    spec, tmap = rb.spectrum_and_map(truth, rb.CACHE_DIR)
    x = spec.x.value
    damped = [(c.z, c.logN, c.b) for c in truth.components
              if c.series.startswith("Ly") and c.logN >= 19.0]
    bal_px = np.interp(x, tmap.x_nm, tmap.depth["bal"]) > 0.01
    return dict(truth=truth, x=x, zone=fp.zone_of(x, truth.z_em), damped=damped, bal_px=bal_px)


def pixel_sets(t, regions):
    x, zone = t["x"], t["zone"]
    v = C_KMS * np.log(x / x[0])
    inner = (v > EDGE_KMS) & (v < v[-1] - EDGE_KMS)
    span = sa.damped_mask(x, t["damped"], 0.01)
    core = sa.damped_mask(x, t["damped"], 0.9)
    masked = np.zeros(len(x), bool)
    for g in regions:
        masked |= (x >= g[0]) & (x <= g[1])
    bal = t["bal_px"]
    out = {"wings": inner & span & ~core & (zone != "red"),
           "forest": inner & (zone == "forest") & ~span & ~bal & ~masked,
           "lyb": inner & (zone == "lyb") & ~span & ~bal & ~masked,
           "red": inner & (zone == "red") & ~bal}
    if bal.any():
        out["bal_red"] = inner & bal & (zone == "red")
        out["bal_forest"] = inner & bal & (zone != "red")
    for k, lam in EMISSION_NM.items():
        v0 = C_KMS * np.log(lam * (1 + t["truth"].z_em) / x[0])
        out[f"line {k}"] = inner & (np.abs(v - v0) < LINE_HALF_KMS)
    return out


def scale_errors(x, delta, sel, dv):
    n = max(3, int(round(SLOW_KMS / dv)))
    # The running mean over the pixels of the set only (a set is not
    # contiguous: the cores and the other zones would leak into it)
    w = sel.astype(float)
    num = uniform_filter1d(np.where(sel, delta, 0.0), n, mode="constant")
    den = uniform_filter1d(w, n, mode="constant")
    slow = np.where(den > 0, num / np.where(den > 0, den, 1.0), 0.0)
    fast = delta - slow
    return dict(n=int(sel.sum()), median=float(np.median(delta[sel])),
                rms=float(np.sqrt(np.mean(delta[sel] ** 2))),
                rms_slow=float(np.sqrt(np.mean(slow[sel] ** 2))),
                rms_fast=float(np.sqrt(np.mean(fast[sel] ** 2))),
                max_abs=float(np.max(np.abs(delta[sel]))))


def line_errors(t, x, delta, sel, dy_rel):
    truth = t["truth"]
    b_inst = C_KMS / truth.resol / (2 * np.sqrt(np.log(2)))
    v = C_KMS * np.log(x)
    out = []
    for comp in truth.components:
        for tr in transitions(comp.series):
            d = ATOM_DATA[tr]
            lam = d["wave"] / 10.0 * (1 + comp.z)
            if not x[0] <= lam <= x[-1]:
                continue
            i = min(int(np.searchsorted(x, lam)), len(x) - 1)
            if not sel[i] or abs(x[i] - lam) / lam * C_KMS > 5 * truth.dv_kms:
                continue
            tau0 = 1.4974e-15 * 10 ** comp.logN * d["f"] * d["wave"] / comp.b
            if tau0 >= TAU0_MAX:
                continue
            ew = vm.equivalent_width_ang(tr, comp.z, comp.logN, comp.b)
            fwhm = np.hypot(C_KMS / truth.resol, 1.665 * comp.b)
            dlam = lam * 10.0 * truth.dv_kms / C_KMS
            if ew / (dlam * np.sqrt(max(1.0, 2 * fwhm / truth.dv_kms)) * dy_rel[i]) < SIGMA_MIN:
                continue
            half = 2.0 * np.hypot(comp.b, b_inst)
            m = np.abs(v - C_KMS * np.log(lam)) <= half
            if m.sum() < 2:
                continue
            dv = np.gradient(v)[m]
            num = float(np.sum(np.log1p(np.clip(delta[m], -0.999, None)) * dv))
            den = np.sqrt(np.pi) * comp.b * tau0
            r = 1.0 + num / den
            out.append((tau0, np.inf if r <= 0 else abs(np.log10(r))))
    if not out:
        return None
    a = np.array(out)
    res = {}
    for lo, hi in TAU0_BINS:
        g = a[(a[:, 0] >= lo) & (a[:, 0] < hi), 1]
        fin = g[np.isfinite(g)]
        res[f"{lo}-{hi}"] = dict(n=int(len(g)),
                                 median=float(np.median(fin)) if len(fin) else None,
                                 frac_01=float(np.mean(g > 0.1)) if len(g) else None)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dumps", nargs="+", required=True, help="rule=DIR")
    ap.add_argument("--names", nargs="*", default=list(NAMES))
    ap.add_argument("--records", default=str(ROOT / "benchmarks" / "results"
                                              / "first_pass_step1_strong.json"), nargs="+",
                    help="the records of the runs (the BAL regions of each)")
    ap.add_argument("--output", default=str(RESULT))
    args = ap.parse_args()
    dirs = dict(d.split("=", 1) for d in args.dumps)
    files = [args.records] if isinstance(args.records, str) else args.records
    recs = {(r["name"], r["rule"]): r for f in files
            for r in json.loads(Path(f).read_text())["records"]}
    rows = []
    for name in args.names:
        t = truth_of(name)
        for rule, ddir in dirs.items():
            f = Path(ddir) / f"{name}_{rule}.npz"
            if not f.exists():
                continue
            d = np.load(f)
            x = d["x"]
            delta = d["cont"] / d["cont_true"] - 1.0
            r = recs.get((name, rule), {})
            regions = [(g["lam_lo"], g["lam_hi"]) for g in
                       ((r.get("strong") or {}).get("regions") or []) if g["kind"] == "bal"]
            for key, sel in pixel_sets(t, regions).items():
                if sel.sum() < 20:
                    continue
                rows.append(dict(name=name, rule=rule, set=key,
                                 scales=scale_errors(x, delta, sel, t["truth"].dv_kms),
                                 lines=line_errors(t, x, delta, sel,
                                                   d["dy"] / d["cont_true"])))
    Path(args.output).write_text(json.dumps(dict(slow_kms=SLOW_KMS, tau0_max=TAU0_MAX, sigma_min=SIGMA_MIN, tau0_bins=TAU0_BINS,
                                                 rows=rows), indent=1))
    report(rows)


def report(rows):
    bins = [f"{lo}-{hi}" for lo, hi in TAU0_BINS]
    print("| mock | set | rule | median % | RMS % | slow % | fast % | max % | "
          + " | ".join(f"tau0 {b}: n, med |dlogN|, >0.1" for b in bins) + " |")
    print("|---|---|---|---|---|---|---|---|" + "---|" * len(bins))
    for r in rows:
        s, ln = r["scales"], r["lines"] or {}
        cells = []
        for b in bins:
            c = ln.get(b)
            cells.append("-" if not c or not c["n"] else
                         f"{c['n']}, {'-' if c['median'] is None else format(c['median'], '.3f')}, "
                         f"{c['frac_01']:.2f}")
        print(f"| {r['name']} | {r['set']} | {r['rule']} | {100 * s['median']:+.1f} | "
              f"{100 * s['rms']:.1f} | {100 * s['rms_slow']:.1f} | {100 * s['rms_fast']:.1f} | "
              f"{100 * s['max_abs']:.0f} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()
