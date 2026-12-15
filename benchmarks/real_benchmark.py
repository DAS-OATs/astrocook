"""The benchmark on the real spectra (phase 7, PR 7a.4).

The chain of the mock benchmark (``validate_mocks.run_chain``: continuum,
identification, doublet fit, with the GUI defaults) on the SQUAD DR1
spectra of the sample of D'Odorico et al. (2010), compared with the
published analysis of the CIV and with the DLAs of the SQUAD catalogue.
The published analysis is a reference, not a truth: the numbers are an
agreement with it.

The data are private (``ROADMAP.md``, phase 7, "Data and blindness"): they
are read from ``--data``, default ``$ASTROCOOK_DATA/benchmark``, the folder
``benchmark/`` of ``astrocook-data``: ``objects.csv`` (list, DR1 name,
split, instrument, the z range of the damped systems of a HIRES list),
``dodorico/<list>_civ.list``, ``squad/<DR1>/<DR1>/<DR1>.fits`` and
``squad/DR1_quasars_master.csv``. The results (per object and summary) are
written to ``--out``, default ``<data>/results/``: never into this
repository.

What is measured, per object and summed over a split:

* CIV components (match within ``MATCH_KMS``, one to one, the closest
  first): completeness of the published components by log N, purity of the
  fitted ones by log N, the differences of log N and b of the matched
  pairs. The published components whose two lines do not both fall on
  valid pixels of the SQUAD spectrum are counted apart ("uncovered"): the
  first effect of the difference between the reductions.
* Absorbers: published and fitted components grouped together (friends of
  friends, ``ABSORBER_KMS``), the total column of each side, so that a
  different decomposition is not counted as a miss.
* The CIV mass density on the redshift path (``civ_path``) of the
  published and of the fitted components, on the same path, in the same
  range of log N.
* The second effect of the reductions: the chi2 per pixel of the SQUAD flux
  against the noiseless model of the list, on the pixels where it absorbs
  (the check of ``make_twins.py``), and the S/N of the red side.
* With ``--twins``: the same chain on the twin of each spectrum (the
  published components on the pixels, error and continuum of the SQUAD
  spectrum, ``astrocook.mocks.twins``), where the list *is* the truth: the
  difference between the real and the twin is what the reference and the
  data add to the errors of the chain.
* The chi2 and BIC per absorber (PR 7a.7): on the same pixels and with
  the continuum of the chain, the chi2 of the two CIV-only models (the
  published components and the fitted ones, not refitted), the pixels that
  neither explains kept apart, the BIC with 3 parameters per component
  and which decomposition it prefers, and the fitted components at the
  bounds of b or log N (F196). A measure, not a change of the chain.
* DLAs of the SQUAD catalogue (``DLAzabs``, ``DLAlogNHI``) whose Ly-a falls
  in the window: the nearest Lyman candidate of the identification and the
  components fitted within ``DLA_KMS``. The chain does not model damped
  systems yet (7e): this records what it does with them.

Blindness: the split ``test`` runs only with ``--frozen`` (the version of
the paper frozen, ``ROADMAP.md`` section 6); ``dev`` (with its twins) and
``free`` (the SQUAD spectra outside the paper: the DLAs, no list) are open.

Usage::

    python benchmarks/real_benchmark.py --split dev --twins --workers 4
"""
import argparse
import csv
import datetime
import json
import logging
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

C_KMS = 299792.458
LYA_NM = 121.567
CIV_NM = 154.8204
#: Rest-frame window of the chain (nm): that of the mocks
#: (``validate_mocks.REST_WINDOW_NM``)
REST_WINDOW_NM = (104.0, 160.0)
#: Match of a fitted to a published component (``validate_mocks.MATCH_KMS``)
MATCH_KMS = 20.0
#: Linking length of the absorbers
ABSORBER_KMS = 50.0
#: Redshift path of the CIV: from the Ly-a emission (the CIV 1548 above it)
#: to this velocity below the emission redshift (the associated
#: absorbers), the definition of D'Odorico et al. (2010, Sect. 2, p. 2 of
#: arXiv 0910.2126: "the interval between the Lyα emission and 5000 km s−1
#: from the C iv emission"). Used only for an object without the path of
#: their Table 1 (``z_min_civ``, ``z_max_civ`` of ``objects.csv``), which
#: takes their z_em, not that of SQUAD, and has one exception (PKS
#: 1937-101, z_max 3.400 against about 3.72 by the rule, not explained)
PROXIMITY_KMS = 5000.0
#: Range of log N of the CIV mass density
OMEGA_LOGN = (12.0, 15.0)
#: Bins of log N of the completeness and purity
LOGN_BINS = (11.5, 12.0, 12.5, 13.0, 13.5, 99.0)
#: Velocity window of the DLA comparison
DLA_KMS = 500.0
#: The chi2 and BIC per absorber (PR 7a.7): half-width of the window around
#: the CIV doublet (km/s), pixels around the absorbing ones, pixels that
#: neither model explains (chi2 per pixel above this are kept apart),
#: parameters per component (z, log N, b), sub-pixels of the model
CHI2_PAD_KMS = 200.0
CHI2_ON_FLUX = 0.995
CHI2_ON_PAD = 3
CHI2_UNEXPLAINED = 25.0
BIC_PARAMS = 3
BIC_TIE = 10.0
SUBPIX = 5
#: Components at the bounds of the fit (F196): b at the bounds of
#: ``validate_mocks.B_BOUNDS`` within B_TOL km/s, and log N from
#: LOGN_HIGH (the 3 components of F196, 15.56-17.43; the bound proper is 19)
B_BOUNDS = (1.0, 50.0)
B_TOL = 0.5
LOGN_HIGH = 15.5
CIV_DOUBLET_NM = (154.8204, 155.0781)
#: Cosmology of the mass density: H0 (km/s/Mpc), Omega_m, Omega_Lambda
COSMO = (70.0, 0.3, 0.7)


# --- Data ---------------------------------------------------------------

def data_dir(arg=None):
    path = arg or os.environ.get("ASTROCOOK_DATA")
    if not path:
        sys.exit("No data: give --data or set ASTROCOOK_DATA")
    path = Path(path)
    return path if (path / "objects.csv").exists() else path / "benchmark"


def read_objects(data):
    with open(data / "objects.csv", newline="") as f:
        return list(csv.DictReader(f))


def read_civ_list(path):
    """A list of D'Odorico et al. (2010) (or one converted to its format):
    z, observed wavelength of CIV 1548, its error, log N, its error, b, its
    error. Returns the arrays z, logN, b (the z of the list is kept)."""
    d = np.loadtxt(path, ndmin=2)
    return dict(z=d[:, 0], logN=d[:, 3], dlogN=d[:, 4], b=d[:, 5], db=d[:, 6])


def read_dlas(data, dr1):
    with open(data / "squad" / "DR1_quasars_master.csv", newline="") as f:
        for row in csv.DictReader(f):
            if row["Name_Adopt"] == dr1 and row["DLAzabs"]:
                z = [float(v) for v in row["DLAzabs"].split(",")]
                n = [float(v) for v in row["DLAlogNHI"].split(",")]
                return [dict(z=a, logNHI=b) for a, b in zip(z, n, strict=True)]
    return []


def load_spectrum(data, dr1):
    from astrocook.core.spectrum import Spectrum
    from astrocook.io.loaders import load_uves_popler
    return Spectrum(load_uves_popler(str(data / "squad" / dr1 / dr1 / f"{dr1}.fits")))


def window(spec):
    z_em = spec._data.z_em
    lo, hi = (w * (1 + z_em) for w in REST_WINDOW_NM)
    return spec.split(f"(x > {lo}) & (x < {hi})")


# --- Measures -----------------------------------------------------------

def civ_path(z_em, obj=None):
    """The redshift path of the CIV: that of Table 1 of D'Odorico et al.
    (2010) when ``obj`` (a row of ``objects.csv``) has it, else CIV 1548
    above the Ly-a emission, up to PROXIMITY_KMS below z_em."""
    if obj and obj.get("z_min_civ") and obj.get("z_max_civ"):
        return float(obj["z_min_civ"]), float(obj["z_max_civ"])
    lo = LYA_NM * (1 + z_em) / CIV_NM - 1
    hi = (1 + z_em) * (1 - PROXIMITY_KMS / C_KMS) - 1
    return lo, hi


def absorption_distance(z1, z2):
    _, om, ol = COSMO
    z = np.linspace(z1, z2, 2001)
    return float(np.trapezoid((1 + z) ** 2 / np.sqrt(om * (1 + z) ** 3 + ol), z))


def omega_civ(logn, dx):
    """Omega_CIV of the columns ``logn`` (within OMEGA_LOGN) over the
    absorption distance ``dx``."""
    h0 = COSMO[0] * 1e5 / 3.0857e24  # s^-1
    m_c = 12.011 * 1.66054e-24  # g
    G, c = 6.674e-8, 2.99792458e10
    logn = np.asarray(logn)
    sel = (logn >= OMEGA_LOGN[0]) & (logn <= OMEGA_LOGN[1])
    total = float(np.sum(10.0 ** logn[sel]))
    return 8 * np.pi * G * m_c * total / (3 * c * h0 * dx) if dx > 0 else float("nan")


def covered(spec, waves_nm):
    """Whether each wavelength falls on a pixel of ``spec`` (the loader
    drops the pixels that are not valid)."""
    xmin = spec.xmin.to_value("nm")
    xmax = spec.xmax.to_value("nm")
    i = np.clip(np.searchsorted(xmin, waves_nm, side="right") - 1, 0, len(xmin) - 1)
    return (xmin[i] <= waves_nm) & (waves_nm <= xmax[i])


def _dv(z1, z2):
    return np.abs(np.asarray(z1) - z2) / (1 + z2) * C_KMS


def match(fz, tz):
    pairs = sorted((float(_dv(a, b)), i, j) for i, a in enumerate(fz)
                   for j, b in enumerate(tz))
    used_f, used_t, out = set(), set(), []
    for dv, i, j in pairs:
        if dv > MATCH_KMS:
            break
        if i not in used_f and j not in used_t:
            used_f.add(i)
            used_t.add(j)
            out.append((i, j))
    return out


def _bin_counts(logn, hit):
    logn, hit = np.asarray(logn), np.asarray(hit, dtype=bool)
    out = []
    for lo, hi in zip(LOGN_BINS[:-1], LOGN_BINS[1:], strict=True):
        sel = (logn >= lo) & (logn < hi)
        out.append(dict(bin=f"{lo}-{hi if hi < 90 else ''}", n=int(sel.sum()),
                        hit=int(hit[sel].sum())))
    return out


def absorbers(pub, fit):
    """Friends-of-friends groups of the published and fitted components:
    per group the log of the total column of each side (None if none)."""
    items = sorted([(z, n, 0) for z, n in zip(pub["z"], pub["logN"], strict=True)]
                   + [(z, n, 1) for z, n in zip(fit["z"], fit["logN"], strict=True)])
    groups, cur = [], []
    for it in items:
        if cur and _dv(it[0], cur[-1][0]) > ABSORBER_KMS:
            groups.append(cur)
            cur = []
        cur.append(it)
    if cur:
        groups.append(cur)
    out = []
    for g in groups:
        tot = [np.log10(sum(10.0 ** n for _, n, s in g if s == side))
               if any(s == side for _, _, s in g) else None for side in (0, 1)]
        out.append(dict(z=float(np.mean([z for z, _, _ in g])), pub=tot[0], fit=tot[1]))
    return out


def compare_civ(pub, fit, path, cov=None):
    """Completeness, purity, N and b, absorbers and Omega_CIV of the fitted
    CIV components against the published ones on the path."""
    lo, hi = path
    pin = (pub["z"] >= lo) & (pub["z"] <= hi)
    if cov is None:
        cov = np.ones_like(pin)
    p = {k: v[pin & cov] for k, v in pub.items()}
    f = {k: v[(fit["z"] >= lo) & (fit["z"] <= hi)] for k, v in fit.items()}
    pairs = match(f["z"], p["z"])
    hit_p = np.zeros(len(p["z"]), bool)
    hit_f = np.zeros(len(f["z"]), bool)
    for i, j in pairs:
        hit_f[i], hit_p[j] = True, True
    dlogn = [float(f["logN"][i] - p["logN"][j]) for i, j in pairs]
    db = [float(f["b"][i] - p["b"][j]) for i, j in pairs]
    pull = [float((f["logN"][i] - p["logN"][j]) / np.hypot(p["dlogN"][j], f["dlogN"][i]))
            for i, j in pairs if np.isfinite(f["dlogN"][i])
            and np.hypot(p["dlogN"][j], f["dlogN"][i]) > 0]
    groups = absorbers(p, f)
    dx = absorption_distance(lo, hi) if hi > lo else 0.0
    return dict(
        path=[lo, hi], dX=dx, n_pub=int(len(p["z"])), n_uncovered=int((pin & ~cov).sum()),
        n_fit=int(len(f["z"])), n_match=len(pairs),
        completeness=_bin_counts(p["logN"], hit_p), purity=_bin_counts(f["logN"], hit_f),
        dlogN=dlogn, db=db, pull_logN=pull,
        absorbers=groups,
        logN_pub=[float(v) for v in p["logN"]], logN_fit=[float(v) for v in f["logN"]],
        omega_pub=omega_civ(p["logN"], dx), omega_fit=omega_civ(f["logN"], dx))

# --- chi2 and BIC per absorber (PR 7a.7) --------------------------------

def group_redshifts(zs, kms=ABSORBER_KMS):
    """Friends-of-friends groups of the redshifts: lists of indices."""
    zs = np.asarray(zs, float)
    if not len(zs):
        return []
    order = np.argsort(zs)
    out, cur = [], [order[0]]
    for a, b in zip(order[:-1], order[1:], strict=True):
        if _dv(zs[b], zs[a]) <= kms:
            cur.append(b)
        else:
            out.append(cur)
            cur = [b]
    out.append(cur)
    return out


def civ_transmission(xmin, xmax, resol, comps):
    """Noiseless transmission of CIV-only components on the pixels
    (``SUBPIX`` sub-pixels, convolved with the resolving power)."""
    from astrocook.mocks.physics import convolve_velocity, optical_depth
    f = (np.arange(SUBPIX) + 0.5) / SUBPIX
    sub = (xmin[:, None] * (xmax / xmin)[:, None] ** f[None, :]).ravel()
    tau = np.zeros_like(sub)
    for c in comps:
        tau += optical_depth(sub * 10, "CIV", c["z"], c["logN"], c["b"])
    dv = float(np.median(np.log(xmax / xmin))) * C_KMS / SUBPIX
    t = convolve_velocity(np.exp(-tau), dv, float(np.median(resol)))
    return t.reshape(-1, SUBPIX).mean(axis=1)


def absorber_chi2(spec, pub, fit, path):
    """The two CIV-only models, published and fitted, on the same pixels and
    with the continuum of the chain, per absorber.

    ``pub`` and ``fit`` are dicts of arrays (``z``, ``logN``, ``b``); only
    the components on ``path`` count. The components of the two sides are
    grouped (``ABSORBER_KMS``); per group the pixels are those within
    ``CHI2_PAD_KMS`` of both CIV lines where one of the models absorbs
    (transmission < ``CHI2_ON_FLUX``) and ``CHI2_ON_PAD`` pixels around.
    ``chi2_*`` are on all of them, ``c2_*`` (and ``bic_*``) without the
    pixels that neither model explains (other ions, bad pixels), counted
    in ``n_unexplained``. The BIC has ``BIC_PARAMS`` per component. The
    published model is not refitted on the SQUAD spectrum."""
    x, xmin, xmax = (spec.x.to_value("nm"), spec.xmin.to_value("nm"),
                     spec.xmax.to_value("nm"))
    y, dy, cont = spec.y.value, spec.dy.value, spec.get_column("cont").value
    resol = spec.get_column("resol").value
    lo, hi = path
    comps = [dict(z=float(z), logN=float(n), b=float(b), who=w)
             for w, d in (("pub", pub), ("fit", fit))
             for z, n, b in zip(d["z"], d["logN"], d["b"], strict=True) if lo <= z <= hi]
    good = np.isfinite(y) & (dy > 0) & np.isfinite(cont) & (cont > 0)
    pad = CHI2_PAD_KMS / C_KMS
    out = []
    for g in group_redshifts([c["z"] for c in comps]):
        cs = [comps[i] for i in g]
        zlo, zhi = min(c["z"] for c in cs), max(c["z"] for c in cs)
        sel = np.zeros(len(x), bool)
        for lam in CIV_DOUBLET_NM:
            sel |= (x > lam * (1 + zlo) * (1 - pad)) & (x < lam * (1 + zhi) * (1 + pad))
        sel &= good
        if sel.sum() < 10:
            continue
        P = [c for c in cs if c["who"] == "pub"]
        F = [c for c in cs if c["who"] == "fit"]
        tp = civ_transmission(xmin[sel], xmax[sel], resol[sel], P)
        tf = civ_transmission(xmin[sel], xmax[sel], resol[sel], F)
        on = (tp < CHI2_ON_FLUX) | (tf < CHI2_ON_FLUX)
        on = np.convolve(on, np.ones(2 * CHI2_ON_PAD + 1), "same") > 0
        if on.sum() < 5:
            continue
        yy, ee, cc = y[sel][on], dy[sel][on], cont[sel][on]
        rp = ((yy - cc * tp[on]) / ee) ** 2
        rf = ((yy - cc * tf[on]) / ee) ** 2
        r0 = ((yy - cc) / ee) ** 2
        ok = np.minimum(rp, rf) < CHI2_UNEXPLAINED
        n, n_ok = int(on.sum()), int(ok.sum())
        kp, kf = BIC_PARAMS * len(P), BIC_PARAMS * len(F)

        def lognt(cl):
            return float(np.log10(sum(10 ** c["logN"] for c in cl))) if cl else None
        rec = dict(z=float(np.median([c["z"] for c in cs])), n_pix=n, n_unexplained=n - n_ok,
                   n_pub=len(P), n_fit=len(F), logN_pub=lognt(P), logN_fit=lognt(F),
                   chi2_pub=float(rp.sum()), chi2_fit=float(rf.sum()), chi2_none=float(r0.sum()),
                   c2_pub=float(rp[ok].sum()), c2_fit=float(rf[ok].sum()))
        if n_ok:
            rec["bic_pub"] = rec["c2_pub"] + kp * np.log(n_ok)
            rec["bic_fit"] = rec["c2_fit"] + kf * np.log(n_ok)
        out.append(rec)
    return out


def components_at_bounds(systs):
    """Fitted components (all species) at the bounds of b or log N (F196)."""
    comps = list(systs.components) if systs else []
    b = np.array([float(c.b) for c in comps])
    n = np.array([float(c.logN) for c in comps])
    return dict(n_components=len(comps),
                b_upper=int((b >= B_BOUNDS[1] - B_TOL).sum()),
                b_lower=int((b <= B_BOUNDS[0] + B_TOL).sum()),
                logN_high=int((n >= LOGN_HIGH).sum()))


def fitted_civ(systs):
    comps = [c for c in (systs.components if systs else []) if str(c.series) == "CIV"]
    def arr(key):
        return np.array([float(getattr(c, key) if getattr(c, key) is not None else np.nan)
                         for c in comps])
    return dict(z=arr("z"), logN=arr("logN"), dlogN=arr("dlogN"), b=arr("b"), db=arr("db"))


def dla_metrics(dlas, spec, ident_spec, systs):
    from validate_mocks import candidate_list
    x = spec.x.to_value("nm")
    cands = candidate_list(ident_spec)
    comps = list(systs.components) if systs else []
    out = []
    for d in dlas:
        lam = LYA_NM * (1 + d["z"])
        rec = dict(d, in_window=bool(x.min() <= lam <= x.max()))
        if rec["in_window"]:
            ly = [c for c in cands if c["series"].startswith("Ly")]
            dv = [float(_dv(c["z"], d["z"])) for c in ly]
            rec["nearest_lyman_kms"] = min(dv) if dv else None
            near = [c for c in comps if _dv(c.z, d["z"]) < DLA_KMS]
            rec["fitted"] = sorted({str(c.series) for c in near})
            hi = [float(c.logN) for c in near if str(c.series).startswith("Ly")]
            rec["max_logN_HI"] = max(hi) if hi else None
        out.append(rec)
    return out


def chi2_on_lines(spec, real, truth):
    """The check of ``make_twins.py``: chi2 per pixel of the real flux
    against the noiseless model of the list, where it absorbs > 1 per cent."""
    model = spec.get_column("mock_flux").value
    cont = spec.get_column("cont").value
    sel = np.isin(real.xmin.to_value("nm"), np.asarray(truth.pixels.xmin_nm))
    on = model < 0.99 * cont
    r2 = ((real.y.value[sel][on] - model[on]) / real.dy.value[sel][on]) ** 2
    return dict(mean=float(np.mean(r2)), median=float(np.median(r2)), n=int(on.sum()))


def red_snr(spec, path):
    lo, hi = ((1 + z) * CIV_NM for z in path)
    x = spec.x.to_value("nm")
    sel = (x > lo) & (x < hi)
    return float(np.median(spec.y.value[sel] / spec.dy.value[sel])) if sel.any() else None


# --- One object ---------------------------------------------------------

def run_object(job):
    from validate_mocks import run_chain
    logging.disable(logging.WARNING)
    data, obj, kind, seed = Path(job["data"]), job["obj"], job["kind"], job["seed"]
    t0 = time.time()
    real = load_spectrum(data, obj["dr1"])
    z_em = real._data.z_em
    path = civ_path(z_em, obj)
    rec = dict(list=obj["list"], dr1=obj["dr1"], split=obj["split"], kind=kind, z_em=z_em)
    pub = None
    if obj["list"]:
        pub = read_civ_list(data / "dodorico" / f"{obj['list']}_civ.list")
    if kind == "twin":
        from astrocook.mocks import MockComponent, generate
        from astrocook.mocks.twins import red_side_window, twin_truth
        comps = [MockComponent("CIV", float(z), float(n), float(b))
                 for z, n, b in zip(pub["z"], pub["logN"], pub["b"], strict=True)]
        truth = twin_truth(comps, real, window_nm=red_side_window(z_em, comps), seed=seed)
        spec = generate(truth)
        rec["chi2_list_on_real"] = chi2_on_lines(spec, real, truth)
    else:
        spec = window(real)
        rec["snr_red"] = red_snr(spec, path)
    cont, ident, fit, times = run_chain(spec)
    rec["times"] = dict(times, total=time.time() - t0)
    rec["n_pixels"] = len(spec.x)
    fitc = fitted_civ(fit.systs)
    rec["n_fit_all"] = len(fit.systs.components) if fit.systs else 0
    rec["bounds"] = components_at_bounds(fit.systs)
    if pub is not None:
        waves = np.stack([(1 + pub["z"]) * CIV_NM, (1 + pub["z"]) * 155.0781], axis=1)
        cov = covered(spec, waves.ravel()).reshape(-1, 2).all(axis=1)
        rec["civ"] = compare_civ(pub, fitc, path, cov)
        rec["absorber_fit"] = absorber_chi2(fit.spec, pub, fitc, path)
        if obj.get("damped_z"):
            a, b = (float(v) for v in obj["damped_z"].split("-"))
            keep = ~((pub["z"] >= a) & (pub["z"] <= b))
            keep_f = ~((fitc["z"] >= a) & (fitc["z"] <= b))
            rec["civ_without_damped"] = compare_civ(
                {k: v[keep] for k, v in pub.items()},
                {k: v[keep_f] for k, v in fitc.items()}, path, cov[keep])
    if kind == "real":
        rec["dla"] = dla_metrics(read_dlas(data, obj["dr1"]), spec, ident.spec, fit.systs)
    return rec


# --- Summary ------------------------------------------------------------

def _med(v):
    return float(np.median(v)) if len(v) else None


def summarize(records, key="civ"):
    recs = [r[key] for r in records if key in r]
    if not recs:
        return None
    def total(name):
        out = []
        for i, b in enumerate(recs[0][name]):
            n = sum(r[name][i]["n"] for r in recs)
            h = sum(r[name][i]["hit"] for r in recs)
            out.append(dict(bin=b["bin"], n=n, hit=h, frac=h / n if n else None))
        return out
    cat = {k: sum((r[k] for r in recs), []) for k in ("dlogN", "db", "pull_logN")}
    ab = sum((r["absorbers"] for r in recs), [])
    strong_pub = [a for a in ab if a["pub"] is not None and a["pub"] >= 12.5]
    strong_fit = [a for a in ab if a["fit"] is not None and a["fit"] >= 12.5]
    both = [a["fit"] - a["pub"] for a in ab if a["pub"] is not None and a["fit"] is not None]
    dx = sum(r["dX"] for r in recs)
    lp = sum((r["logN_pub"] for r in recs), [])
    lf = sum((r["logN_fit"] for r in recs), [])
    return dict(
        n_objects=len(recs), n_pub=sum(r["n_pub"] for r in recs),
        n_uncovered=sum(r["n_uncovered"] for r in recs),
        n_fit=sum(r["n_fit"] for r in recs), n_match=sum(r["n_match"] for r in recs),
        completeness=total("completeness"), purity=total("purity"),
        dlogN_median=_med(cat["dlogN"]), db_median=_med(cat["db"]),
        dlogN_nmad=(1.4826 * _med(np.abs(np.array(cat["dlogN"]) - _med(cat["dlogN"])))
                    if cat["dlogN"] else None),
        pull_logN_median=_med(cat["pull_logN"]),
        absorbers=dict(n=len(ab),
                       completeness_ge12p5=(sum(a["fit"] is not None for a in strong_pub)
                                            / len(strong_pub) if strong_pub else None),
                       purity_ge12p5=(sum(a["pub"] is not None for a in strong_fit)
                                      / len(strong_fit) if strong_fit else None),
                       dlogNtot_median=_med(both)),
        dX=dx, omega_pub=omega_civ(lp, dx), omega_fit=omega_civ(lf, dx))


def summarize_absorbers(records):
    """The chi2 and BIC per absorber summed over the records: the absorbers
    found by both sides (published and chain), the BIC (without the pixels
    that neither model explains) that prefers each decomposition (``|dBIC|
    <= BIC_TIE`` a tie), and the components at the bounds."""
    recs = [r for r in records if "absorber_fit" in r]
    if not recs:
        return None
    ab = sum((r["absorber_fit"] for r in recs), [])
    both = [a for a in ab if a["n_pub"] and a["n_fit"] and "bic_pub" in a]
    d = np.array([a["bic_fit"] - a["bic_pub"] for a in both])
    n_ok = sum(a["n_pix"] - a["n_unexplained"] for a in both)
    n_all = sum(a["n_pix"] for a in both)
    dn = [a["logN_fit"] - a["logN_pub"] for a in both]
    bd = [r["bounds"] for r in records if "bounds" in r]
    return dict(
        n_objects=len(recs), n_absorbers=len(ab), n_both=len(both),
        n_pub_only=sum(1 for a in ab if a["n_pub"] and not a["n_fit"]),
        n_fit_only=sum(1 for a in ab if a["n_fit"] and not a["n_pub"]),
        n_comp_pub=sum(a["n_pub"] for a in both), n_comp_fit=sum(a["n_fit"] for a in both),
        n_pix=n_all, frac_unexplained=1 - n_ok / n_all if n_all else None,
        chi2_pix_pub=sum(a["c2_pub"] for a in both) / n_ok if n_ok else None,
        chi2_pix_fit=sum(a["c2_fit"] for a in both) / n_ok if n_ok else None,
        chi2_pix_pub_all=sum(a["chi2_pub"] for a in both) / n_all if n_all else None,
        chi2_pix_fit_all=sum(a["chi2_fit"] for a in both) / n_all if n_all else None,
        dbic_median=_med(d),
        n_pub_better=int((d > BIC_TIE).sum()), n_tie=int((np.abs(d) <= BIC_TIE).sum()),
        n_fit_better=int((d < -BIC_TIE).sum()),
        dlogNtot_median=_med(dn),
        bounds=dict(n_components=sum(b["n_components"] for b in bd),
                    b_upper=sum(b["b_upper"] for b in bd), b_lower=sum(b["b_lower"] for b in bd),
                    logN_high=sum(b["logN_high"] for b in bd)))


def print_absorbers(name, s):
    if not s:
        return

    def f(v):
        return "-" if v is None else f"{v:.2f}"
    print(f"\n== {name}, chi2 and BIC per absorber: {s['n_absorbers']} absorbers, "
          f"{s['n_both']} found by both ({s['n_comp_pub']} published components, "
          f"{s['n_comp_fit']} fitted), {s['n_pub_only']} published only, "
          f"{s['n_fit_only']} fitted only")
    print(f"  on the {s['n_pix']} pixels of those, {100 * (s['frac_unexplained'] or 0):.1f}% "
          f"explained by neither model apart: chi2/pixel published {f(s['chi2_pix_pub'])}, "
          f"fitted {f(s['chi2_pix_fit'])} (all pixels {f(s['chi2_pix_pub_all'])}, "
          f"{f(s['chi2_pix_fit_all'])})")
    print(f"  BIC ({BIC_PARAMS} per component): published better {s['n_pub_better']}, "
          f"tie {s['n_tie']}, fitted better {s['n_fit_better']}; median dBIC "
          f"(fitted - published) {f(s['dbic_median'])}; dlogNtot median "
          f"{s['dlogNtot_median']}")
    b = s["bounds"]
    print(f"  fitted components at the bounds: b = {B_BOUNDS[1]:.0f} km/s {b['b_upper']}, "
          f"b = {B_BOUNDS[0]:.0f} km/s {b['b_lower']}, log N >= {LOGN_HIGH} {b['logN_high']} "
          f"(of {b['n_components']})")


def print_summary(name, s):
    if not s:
        return
    print(f"\n== {name}: {s['n_objects']} objects, {s['n_pub']} published CIV components "
          f"on the path (+{s['n_uncovered']} not on valid pixels), {s['n_fit']} fitted, "
          f"{s['n_match']} matched")
    for label in ("completeness", "purity"):
        print(f"  {label:13s}" + "  ".join(
            f"{b['bin']}: {b['hit']}/{b['n']}" for b in s[label]))
    print(f"  matched: dlogN median {s['dlogN_median']}, NMAD {s['dlogN_nmad']}, "
          f"db median {s['db_median']}, pull logN median {s['pull_logN_median']}")
    a = s["absorbers"]
    print(f"  absorbers ({ABSORBER_KMS:.0f} km/s): {a['n']}; logNtot >= 12.5: completeness "
          f"{a['completeness_ge12p5']}, purity {a['purity_ge12p5']}; dlogNtot median "
          f"{a['dlogNtot_median']}")
    print(f"  Omega_CIV (logN {OMEGA_LOGN[0]}-{OMEGA_LOGN[1]}, dX {s['dX']:.2f}): published "
          f"{s['omega_pub']:.3e}, fitted {s['omega_fit']:.3e}, ratio "
          f"{s['omega_fit'] / s['omega_pub']:.2f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", help="the folder benchmark/ of astrocook-data "
                    "(default $ASTROCOOK_DATA/benchmark)")
    ap.add_argument("--split", choices=("dev", "test", "free"), default="dev")
    ap.add_argument("--frozen", action="store_true",
                    help="allow the split test (only on the frozen version)")
    ap.add_argument("--twins", action="store_true", help="also the twins of the spectra")
    ap.add_argument("--objects", nargs="*", help="only these lists or DR1 names")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--seed", type=int, default=1, help="the seed of the twins")
    ap.add_argument("--out", help="the JSON of the results (default "
                    "<data>/results/real_<split>_<date>.json)")
    args = ap.parse_args()
    if args.split == "test" and not args.frozen:
        sys.exit("The split test is blind: it runs only on the frozen version (--frozen)")
    data = data_dir(args.data)
    objs = [o for o in read_objects(data) if o["split"] == args.split
            and (not args.objects or o["list"] in args.objects or o["dr1"] in args.objects)]
    jobs = [dict(data=str(data), obj=o, kind="real", seed=args.seed) for o in objs]
    if args.twins:
        jobs += [dict(data=str(data), obj=o, kind="twin", seed=args.seed)
                 for o in objs if o["list"]]
    if args.workers > 1:
        with ProcessPoolExecutor(args.workers) as pool:
            records = list(pool.map(run_object, jobs))
    else:
        records = [run_object(j) for j in jobs]
    real = [r for r in records if r["kind"] == "real"]
    twin = [r for r in records if r["kind"] == "twin"]
    summary = dict(real=summarize(real), twin=summarize(twin),
                   real_without_damped=summarize(real, "civ_without_damped"),
                   absorber_fit=summarize_absorbers(real),
                   absorber_fit_twin=summarize_absorbers(twin),
                   dla=[dict(dr1=r["dr1"], **d) for r in real for d in r.get("dla", [])])
    for name, s in (("real", summary["real"]), ("twins", summary["twin"]),
                    ("real, without the damped systems", summary["real_without_damped"])):
        print_summary(name, s)
    print_absorbers("real", summary["absorber_fit"])
    print_absorbers("twins", summary["absorber_fit_twin"])
    for r in records:
        line = f"{r['kind']:4s} {r['list'] or '-':8s} {r['dr1']} z_em {r['z_em']:.3f}"
        line += f"  {r['times']['total']:.0f} s"
        if "civ" in r:
            c = r["civ"]
            line += f"  CIV pub {c['n_pub']} (+{c['n_uncovered']}) fit {c['n_fit']} match {c['n_match']}"
        if "chi2_list_on_real" in r:
            line += f"  chi2 list/real median {r['chi2_list_on_real']['median']:.2f}"
        if r.get("snr_red"):
            line += f"  S/N red {r['snr_red']:.0f}"
        print(line)
    for d in summary["dla"]:
        print(f"DLA {d['dr1']} z {d['z']:.3f} logNHI {d['logNHI']}: "
              + (f"nearest Lyman {d['nearest_lyman_kms']}, fitted {d['fitted']}, "
                 f"max logN HI {d['max_logN_HI']}" if d["in_window"] else "outside the window"))
    out = Path(args.out) if args.out else (
        data / "results" / f"real_{args.split}_{datetime.date.today().isoformat()}.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as f:
        json.dump(dict(args=vars(args), records=records, summary=summary), f, indent=1,
                  default=float)
    print(f"\nwritten {out}")


if __name__ == "__main__":
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    main()
