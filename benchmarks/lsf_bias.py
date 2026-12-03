"""The bias of a Gaussian LSF on a non-Gaussian one (phase 7, PR 7d.8).

Mocks of one C IV doublet made with the ESPRESSO-like LSF of the mocks
(:func:`astrocook.mocks.espresso_like_lsf`: a top hat convolved with a
Gaussian, a shoulder to the red, its width 15% larger at the red end; R =
140000 at the centre by its FWHM), each fitted twice from the same start:
with the Gaussian of the ``resol`` column (R = 140000, the table removed)
and with the table the spectrum carries. For each b and log N, over the
seeds: the median of the error on b, log N and the velocity of the
component, and the width of the pulls (the error over the error of the
fit; 1.48 MAD).

Not a test: run it by hand. Usage::

    python benchmarks/lsf_bias.py [--seeds N] [--snr S] [--json out.json]
"""
import argparse
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from astrocook.core.structures import ComponentData, SystemListData  # noqa: E402
from astrocook.core.system_list import SystemList  # noqa: E402
from astrocook.fitting.voigt_fitter import VoigtFitter  # noqa: E402
from astrocook.mocks import MockComponent, MockTruth, espresso_like_lsf, generate  # noqa: E402

C_KMS = 299792.458
Z = 2.97
LAM = (612.0, 618.0)
B_VALUES = (1.5, 3.0, 6.0, 12.0)
LOGN_VALUES = (12.8, 13.8)
RESOL = 140000.0
DV_KMS = 0.5


def _fit(args):
    b, logN, seed, snr = args
    lsf = espresso_like_lsf(*LAM, resol=RESOL)
    truth = MockTruth(components=[MockComponent("CIV", Z, logN, b)],
                      lam_min_nm=LAM[0], lam_max_nm=LAM[1], dv_kms=DV_KMS, resol=RESOL,
                      snr=snr, z_em=3.1, seed=seed, oversample=10, lsf=lsf)
    spec = generate(truth, truth_columns=True)
    out = {}
    for name, s in (("gaussian", spec.with_lsf_table(None)), ("table", spec)):
        guess = ComponentData(id=1, z=Z + 1e-5, dz=None, logN=logN - 0.15, dlogN=None,
                              b=b * 1.3 + 0.5, db=None, series="CIV")
        fitted, _, _ = VoigtFitter(s, SystemList(SystemListData(components=[guess]))).fit(
            z_window_kms=30.0, model=False)
        c = fitted.components[0]
        out[name] = [(c.z - Z) / (1 + Z) * C_KMS, (c.dz or np.nan) / (1 + Z) * C_KMS,
                     c.logN - logN, c.dlogN or np.nan, c.b - b, c.db or np.nan]
    return b, logN, out


def _summary(rows):
    a = np.array(rows, dtype=float)
    res = {}
    for k, (name, err) in enumerate((("dv", 1), ("dlogN", 3), ("db", 5))):
        d = a[:, 2 * k]
        pull = d / a[:, err]
        mad = np.nanmedian(np.abs(pull - np.nanmedian(pull)))
        res[name] = {"median": float(np.nanmedian(d)),
                     "error_of_median": float(1.2533 * np.nanstd(d) / np.sqrt(len(d))),
                     "pull_median": float(np.nanmedian(pull)), "pull_width": float(1.4826 * mad)}
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--snr", type=float, default=50.0)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--json", default=None)
    args = ap.parse_args()
    jobs = [(b, n, s, args.snr) for b in B_VALUES for n in LOGN_VALUES for s in range(args.seeds)]
    t0 = time.time()
    with Pool(args.workers) as pool:
        results = pool.map(_fit, jobs)
    table = {}
    for b, n, out in results:
        for name, row in out.items():
            table.setdefault((b, n, name), []).append(row)
    report = []
    print(f"{len(jobs)} mocks, S/N {args.snr:g}, {time.time() - t0:.0f} s")
    print(f"{'b':>5} {'logN':>5} {'LSF':>8} | {'db':>14} {'pull':>5} | {'dlogN':>15} {'pull':>5}"
          f" | {'dv':>14} {'pull':>5}")
    for b in B_VALUES:
        for n in LOGN_VALUES:
            for name in ("gaussian", "table"):
                s = _summary(table[(b, n, name)])
                report.append({"b": b, "logN": n, "lsf": name, **s})
                print(f"{b:5.1f} {n:5.1f} {name:>8} | "
                      f"{s['db']['median']:+6.2f}±{s['db']['error_of_median']:.2f} "
                      f"{s['db']['pull_width']:5.2f} | "
                      f"{s['dlogN']['median']:+7.3f}±{s['dlogN']['error_of_median']:.3f} "
                      f"{s['dlogN']['pull_width']:5.2f} | "
                      f"{s['dv']['median']:+6.2f}±{s['dv']['error_of_median']:.2f} "
                      f"{s['dv']['pull_width']:5.2f}")
    if args.json:
        with open(args.json, "w") as f:
            json.dump({"seeds": args.seeds, "snr": args.snr, "rows": report}, f, indent=1)


if __name__ == "__main__":
    main()
