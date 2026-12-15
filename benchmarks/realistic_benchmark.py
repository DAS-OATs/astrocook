"""The development set, the grid ``realistic`` and their metrics (phase 7,
PR 7a.1-ter), on the realistic mocks of PR 7a.1-bis
(:func:`astrocook.mocks.realistic_truth`).

Run through ``validate_mocks.py --grid dev`` (16 mocks, minutes) or
``--grid realistic`` (134 mocks, the benchmark of phase 7: its milestones
and the ``--compare`` of a PR that must not change the numbers; the grids
``full`` and ``robustness`` are frozen with their reference since this PR,
Guido, 9 December 2026). This module builds the mocks of both and measures
what the metrics of ``validate_mocks.py`` do not.

*The cases* (:func:`build_mock`): ``base`` (the realistic mock as
:func:`~astrocook.mocks.realistic_truth` draws it: the forest, LLS,
sub-DLAs and DLAs of Inoue et al. 2014, the CIV and MgII systems, one
crowded saturated system, the parametric continuum), and on the same
absorbers (the draws of a case come from a generator of their own, as in
the grid ``robustness``): ``dla`` (a DLA in the forest, with its metals),
``subdla_lls`` (a sub-DLA with its metals and a Lyman-limit system,
their Ly-a in the forest), ``crowded`` (three crowded saturated CIV systems,
8-12 components in 300 km/s, F49, F176), ``forest_metals`` (three CIV
systems just red of the Ly-a emission, every component with its low ions:
their SiII, CII, SiIV, OI lines inside the forest), ``telluric`` and
``telluric_column`` (the tellurics of a combined spectrum of five
exposures, without and with the column ``telluric``), ``proximity`` (the
proximity zone, 1000-3000 km/s, and two associated systems within the
margin of F55), ``bal`` (a shallow BAL trough, tau 0.2-0.6), ``emission``
(strong emission lines, the CIV blueshifted by 1000-3000 km/s),
``control`` (only isolated components on the red side: the errors
themselves) and ``combined`` (DLA, sub-DLA and LLS, crowded systems,
tellurics with the column, proximity, BAL and emission together).

Every mock has the errors of ``errors=True`` (blaze, blue fall, the noise
rebinned) and the gaps between the arms of ``ARM_GAPS_NM``; the recipes
get the z_em perturbed by 500 km/s (``validate_mocks.z_em_perturbed``, as
the grid ``robustness``). The mock of the development set at z_em 3.5, S/N
100 has its error column scaled by ``DEV_ERROR_SCALE`` (F29: the
``error_scale`` of 7e.2 measured against it).

*The cache*: the spectrum and the truth map of each mock are cached
(``CACHE_DIR``, a pickle keyed by the truth and the source of
``astrocook/mocks``), so a second run costs only the chain and the
metrics.

*The metrics* (:func:`realistic_metrics`, ``realistic`` in the records and
in the summaries) separate the decomposition from the errors (block 7d,
F49): the pulls of the isolated components only, isolated by the truth;
the pull of the total column of a species in a system by flag (in
``validate_mocks.system_column``); the counts of the decomposition (fitted
over true per system and species, merges and splits); the confusion of
``telluric_overlap`` against the truth; the true and the flagged fraction
``saturated``; the mean transmission of the forest by z against Becker et
al. (2013); the metrics of step 1 of 7e.0-bis that the current chain has
(the bias and scatter of the continuum of the forest, chi2_nu; the
spurious lines at completeness >= 0.9 and the ``error_scale`` found wait
for the chain of 7e.2: ``None`` until then, the injected scale recorded).
Since PR 7a.6, the metric per transition, as PILOT's (Pistis et al. 2026,
`design/identification.md` section 2; :func:`transition_metrics`,
``realistic.transitions``): the completeness of each line of the true
systems and the purity of the candidates by W / sigma_W, the red side and
the forest apart, and the confusion between species; and a component is
of a species by :func:`species_of` (F194: the MgII of the low phase).
"""
import dataclasses
import hashlib
import json
import pickle
from pathlib import Path

import numpy as np

from astrocook.core.atomic_data import ATOM_DATA
from astrocook.fitting.component_flags import TELLURIC_DEPTH, TELLURIC_REACH
from astrocook.mocks import (
    DLA_LOGN, LLS_LOGN, LYMAN_SERIES, QSO_EMISSION_LINES_FULL, SUBDLA_LOGN, BALTrough,
    CIVPopulation, MockComponent, associated_absorbers, crowded_system, damped_metals, generate, mean_transmission_becker13, optical_depth,
    realistic_truth, truth_map,
)
from astrocook.mocks.physics import C_KMS, transitions
from astrocook.mocks.systems import civ_system, tau0_weak_line

ROOT = Path(__file__).resolve().parent.parent
#: The cache of the mocks and their truth maps (not in git)
CACHE_DIR = ROOT / "benchmarks" / ".cache" / "realistic"
LYA_NM, LYB_NM = 121.567, 102.572
#: The gaps between the arms (nm, observed): about where the dichroic and
#: the mosaic of the red arm of the UVES setting 390+564 leave them. A
#: choice, indicative, not read from the ESO documents (their hosts are not
#: reachable from the sessions, as in PR 7a.1-bis)
ARM_GAPS_NM = ((452.0, 458.0), (562.0, 566.0))
#: The error column of the development mock at z_em 3.5, S/N 100 scaled by
#: this (F29; S/N 100 as in 7e.0, where the scale is best measured)
DEV_ERROR_SCALE = 1.25
#: The cases of the grid realistic, besides the base
CASES = ("dla", "subdla_lls", "crowded", "forest_metals", "telluric",
         "telluric_column", "proximity", "bal", "emission", "control", "combined")
GRID_CASES = ("dla", "subdla_lls", "crowded", "telluric", "telluric_column",
              "proximity", "bal", "emission", "control", "combined")
#: The velocity range of the associated systems from z_em (km/s), within the
#: margin of F55, as the grid robustness
ASSOCIATED_KMS = (-2000.0, 3000.0)
#: The species fitted by the chain (doublets_auto), those of the metrics of
#: the components
FIT_SPECIES = ("CIV", "SiIV", "MgII")
#: A true component is isolated if no other absorber is deeper than this
#: within +-(FWHM + ISOLATION_B b) of each of its lines (the plan of 7a.1-ter)
ISOLATION_DEPTH = 0.01
ISOLATION_B = 3.0
#: The true tau_0 of the weaker line above which a component is saturated
#: (the threshold of the flag ``saturated``)
SATURATED_TAU = 3.0
#: The bins of the redshift of the Ly-a forest for its mean transmission
TRANSMISSION_DZ = 0.25
#: The edges of the bins of W / sigma_W of the metric per transition (PR
#: 7a.6, after PILOT, `design/identification.md` section 2): a choice
LINE_SNR_BINS = (0.0, 3.0, 5.0, 7.0, 10.0, 20.0, float("inf"))
#: The b (km/s) of the window of the W measured at a candidate, combined
#: with the instrumental FWHM: a choice (the b of the candidate is unknown)
CANDIDATE_B_KMS = 10.0


# --- The sets ------------------------------------------------------------

def _case(name, kind, z_em, resol, snr, seed=0, **extra):
    return dict(name=name, kind=kind, z_em=z_em, resol=resol, snr=snr, seed=seed, **extra)


#: The development set (16 mocks, a list, not a product of axes; the plan
#: of 7a.1-ter)
DEV_SET = (
    _case("base_z2.5", "base", 2.5, 45000.0, 30.0),
    _case("base_z3.5_snr100", "base", 3.5, 45000.0, 100.0, error_scale=DEV_ERROR_SCALE),
    _case("base_z4.5", "base", 4.5, 45000.0, 30.0),
    _case("r8900", "base", 3.5, 8900.0, 30.0),
    _case("snr10", "base", 3.5, 45000.0, 10.0),
    _case("dla", "dla", 3.5, 45000.0, 30.0),
    _case("subdla_lls", "subdla_lls", 4.5, 45000.0, 30.0),
    _case("crowded_r45000", "crowded", 3.5, 45000.0, 30.0),
    _case("crowded_r8900", "crowded", 3.5, 8900.0, 30.0),
    _case("forest_metals", "forest_metals", 3.5, 45000.0, 30.0),
    # At z_em 4.5 the doublets of the red side cross the telluric bands (B,
    # H2O at 720 nm, A); at 3.5 only the far red, beyond most CIV
    _case("telluric", "telluric", 4.5, 45000.0, 30.0),
    _case("telluric_column", "telluric_column", 4.5, 45000.0, 30.0),
    _case("proximity", "proximity", 3.5, 45000.0, 30.0),
    _case("bal", "bal", 3.5, 45000.0, 30.0),
    _case("emission", "emission", 2.5, 45000.0, 30.0),
    _case("control", "control", 3.5, 45000.0, 30.0),
)


def realistic_points():
    """The grid ``realistic`` (134 mocks): the base on the axes of the grid
    ``full`` (S/N 10, 30, 100; R 8900, 45000, 140000; z_em 2.5, 3.5, 4.5;
    seeds 0, 1: 54), and the cases of the grid ``robustness`` and those of
    7a.1-ter (GRID_CASES, the control included) at S/N 30, R 8900 and
    45000, z_em 3.5 and 4.5, seeds 0, 1 (80). Not in it: ``forest_metals``
    (the base has its metals in the forest; the case adds three systems
    only to look at them). Left out, as in the grid ``robustness``: the cases at
    R 140000 and at z_em 2.5 (both axes are in the base); and, unlike it,
    the cases at S/N 10 and 100 (the S/N is an axis of the base; the cases
    at three S/N would cost three times)."""
    points = []
    for snr in (10.0, 30.0, 100.0):
        for resol in (8900.0, 45000.0, 140000.0):
            for z_em in (2.5, 3.5, 4.5):
                for seed in (0, 1):
                    points.append(_case(f"base_{int(snr)}_{int(resol)}_{z_em}_{seed}",
                                        "base", z_em, resol, snr, seed))
    for kind in GRID_CASES:
        for resol in (8900.0, 45000.0):
            for z_em in (3.5, 4.5):
                for seed in (0, 1):
                    points.append(_case(f"{kind}_{int(resol)}_{z_em}_{seed}", kind,
                                        z_em, resol, 30.0, seed))
    return tuple(points)


# --- The mocks ------------------------------------------------------------

def _case_rng(case):
    """The generator of what a case adds (apart from the absorbers of the
    base, which depend on seed, R and z_em only)."""
    return np.random.default_rng([int(case["seed"]), int(case["resol"]),
                                  int(round(case["z_em"] * 100)),
                                  200 + CASES.index(case["kind"])
                                  if case["kind"] in CASES else 199])


def _forest_z(truth, margin=0.05):
    """A redshift range whose Ly-a is in the forest of the window, away
    from its edges."""
    return truth.lam_min_nm * 1.05 / LYA_NM - 1.0, truth.z_em - margin


def _add_damped(mock, rng, logn_range):
    lo, hi = _forest_z(mock.truth)
    z = float(rng.uniform(lo, hi))
    logn = float(rng.uniform(*logn_range))
    hi_comp = MockComponent(LYMAN_SERIES, z, logn, float(rng.uniform(15.0, 30.0)))
    metals, params = damped_metals(rng, z, logn)
    mock.systems.append(dict(kind="damped", z=z, logN_HI=logn, params=params,
                             components=metals))
    return [hi_comp, *metals]


def _add_lls(mock, rng):
    """A Lyman-limit system with its Ly-a in the forest of the window. Its
    limit is never in the window: 91.18 nm (1 + z) is below its start, 98
    nm (1 + z_em), for every z < z_em; its Lyman series is."""
    lo, hi = _forest_z(mock.truth)
    z = float(rng.uniform(lo, hi))
    return [MockComponent(LYMAN_SERIES, z, float(rng.uniform(*LLS_LOGN)),
                          float(rng.uniform(15.0, 30.0)))]


def _red_lo(z_em):
    """The lowest z of a CIV doublet on the red side of the Ly-a emission."""
    return LYA_NM * (1 + z_em) / 154.8 - 1.0 + 0.01


def _add_crowded(mock, rng, n=2):
    t = mock.truth
    z_top = t.z_em - 3000.0 / C_KMS * (1 + t.z_em)
    out = []
    for _ in range(n):
        s = crowded_system(rng, float(rng.uniform(_red_lo(t.z_em), z_top)))
        mock.systems.append(dict(kind="crowded", z=_system_z(s), components=s))
        out += s
    return out


def _add_forest_metals(mock, rng, n=3):
    """CIV systems just red of the Ly-a emission, each component with its
    low ions: their other lines inside the forest."""
    pop = dataclasses.replace(CIVPopulation(), low_rate=1.0)
    lo = _red_lo(mock.truth.z_em)
    out = []
    for _ in range(n):
        s = civ_system(rng, float(rng.uniform(lo, lo + 0.15)), pop,
                       hi=((14.0, 16.0), (15.0, 35.0)))
        metals = [c for c in s if not c.series.startswith("Ly")]
        mock.systems.append(dict(kind="civ", z=_system_z(metals), components=metals))
        out += s
    return out


def _add_associated(mock, rng, n=2):
    out, assoc = [], []
    z_em = mock.truth.z_em
    for _ in range(n):
        system = associated_absorbers(rng, 1, z_em, v_range_kms=ASSOCIATED_KMS)
        metals = [c for c in system if c.series != LYMAN_SERIES]
        z_sys = float(np.mean([c.z for c in metals]))
        assoc.append(dict(species=metals[0].series, z=z_sys,
                          v_kms=(z_sys - z_em) / (1 + z_em) * C_KMS))
        out += system
    return out, assoc


def _shallow_bal(rng):
    v_min = float(rng.uniform(2000.0, 10000.0))
    width = float(rng.uniform(2000.0, 6000.0))
    return BALTrough(v_min, v_min + width, float(rng.uniform(0.2, 0.6)),
                     edge_kms=min(1000.0, width / 4))


def _strong_emission(rng):
    """QSO_EMISSION_LINES_FULL with the amplitudes 1.5-2 times theirs and
    the CIV blueshifted by 1000-3000 km/s, asymmetric (0.2-0.4): the range
    of the blueshifts is a choice, within that of the quasars of the SDSS
    (Richards et al. 2011, AJ 141, 167, their Fig. 2; not verified on the
    article in this PR)."""
    lines = []
    for line in QSO_EMISSION_LINES_FULL:
        amp = line.amplitude * rng.uniform(1.5, 2.0)
        shift, asym = line.shift_kms, line.asymmetry
        if abs(line.rest_nm - 154.9) < 0.1:
            shift, asym = -rng.uniform(1000.0, 3000.0), rng.uniform(0.2, 0.4)
        lines.append(dataclasses.replace(line, amplitude=float(amp),
                                         shift_kms=float(shift), asymmetry=float(asym)))
    return lines


def _line_waves_nm(comp):
    return [ATOM_DATA[t]["wave"] / 10.0 * (1 + comp.z) for t in transitions(comp.series)]


#: The log N of the components of the control, by species: detectable and
#: unsaturated, tau_0 of the weaker line at most 2.8 at b = 8 km/s (CIV
#: 1550: f lambda 148; SiIV 1402: 358; MgII 2803: 849)
CONTROL_LOGN = {"CIV": (13.2, 14.0), "SiIV": (12.9, 13.6), "MgII": (12.5, 13.2)}


def _control_metals(rng, truth, n=(10, 6, 6), min_kms=600.0):
    """Single components of CIV, SiIV and MgII on the red side (both lines
    of the doublet between the Ly-a emission and the end of the window),
    detectable and unsaturated (log N in CONTROL_LOGN, b 8-20 km/s), no
    line within ``min_kms`` of another of them."""
    lam_lo = LYA_NM * (1 + truth.z_em) + 1.0
    lam_hi = truth.lam_max_nm - 1.0
    comps = []
    for species, count in zip(FIT_SPECIES, n, strict=True):
        waves = [ATOM_DATA[t]["wave"] / 10.0 for t in transitions(species)]
        z_lo, z_hi = lam_lo / min(waves) - 1.0, lam_hi / max(waves) - 1.0
        if species == "MgII":
            z_lo = max(z_lo, 0.0)
        placed = 0
        for _ in range(200):
            if placed == count or z_hi <= z_lo:
                break
            c = MockComponent(species, float(rng.uniform(z_lo, z_hi)),
                              float(rng.uniform(*CONTROL_LOGN[species])),
                              float(rng.uniform(8.0, 20.0)))
            new = _line_waves_nm(c)
            if all(abs(np.log(w / o)) * C_KMS > min_kms
                   for o in (w2 for d in comps for w2 in _line_waves_nm(d)) for w in new):
                comps.append(c)
                placed += 1
    return comps


def build_mock(case):
    """The realistic mock of a case (a dict of :data:`DEV_SET` or
    :func:`realistic_points`).

    Returns
    -------
    mock : RealisticMock
        Its truth and its metal systems (``kind``, ``z``, ``components``).
    extra : dict
        ``associated``, the associated systems (species, z, velocity from
        z_em), and ``error_scale``, the scale injected.
    """
    kind = case["kind"]
    if kind != "base" and kind not in CASES:
        raise ValueError(f"Unknown case {kind!r}")
    every = kind == "combined"
    rng = _case_rng(case)
    proximity = (float(rng.uniform(1000.0, 3000.0))
                 if every or kind == "proximity" else None)
    n_exp = 5 if every or kind.startswith("telluric") else 0
    mock = realistic_truth(
        case["z_em"], resol=case["resol"], snr=case["snr"], seed=case["seed"],
        errors=True, arm_gaps_nm=ARM_GAPS_NM, error_scale=case.get("error_scale", 1.0),
        n_exposures=n_exp, telluric_column=every or kind == "telluric_column",
        proximity_kms=proximity)
    comps = list(mock.truth.components)
    associated = []
    if kind == "control":
        comps = [c for c in comps if c.series.startswith("Ly")]
        metals = _control_metals(rng, mock.truth)
        mock.systems[:] = [dict(kind="control", z=c.z, components=[c]) for c in metals]
        comps += metals
    if every or kind == "dla":
        comps += _add_damped(mock, rng, DLA_LOGN)
    if every or kind == "subdla_lls":
        comps += _add_damped(mock, rng, SUBDLA_LOGN)
        comps += _add_lls(mock, rng)
    if every or kind == "crowded":
        comps += _add_crowded(mock, rng)
    if kind == "forest_metals":
        comps += _add_forest_metals(mock, rng)
    if proximity is not None:
        added, associated = _add_associated(mock, rng)
        comps += added
    changes = dict(components=sorted(comps, key=lambda c: c.z))
    if every or kind == "bal":
        changes["bal_troughs"] = [_shallow_bal(rng)]
    if every or kind == "emission":
        changes["emission_lines"] = _strong_emission(rng)
    mock.truth = dataclasses.replace(mock.truth, **changes)
    return mock, dict(associated=associated, error_scale=case.get("error_scale", 1.0))


def _system_z(components):
    metals = [c for c in components if not c.series.startswith("Ly")]
    w = np.array([10**c.logN for c in metals])
    return float(np.sum(w * [c.z for c in metals]) / w.sum())


def species_of(series):
    """The species of a series: ``"HI"`` for the Lyman series, otherwise the
    ion of its first transition (``"MgII"`` for both ``"MgII"`` and
    ``"MgII_1025,...,MgII_2803"``, F194)."""
    first = series.split(",")[0]
    return "HI" if first.startswith("Ly") else first.split("_")[0]


def _same_component(a, b):
    """``b`` is ``a`` or its copy by :func:`species_systems`."""
    return a is b or (a.z == b.z and a.logN == b.logN and a.b == b.b
                      and species_of(a.series) == species_of(b.series))


def species_systems(mock):
    """The metal systems of a realistic mock split by species, as the
    systems of ``validate_mocks`` (``species``, ``z``, ``components``, and
    ``kind``): one per system and fitted species present in it. A
    component is of a species by :func:`species_of` (F194: the low ions
    have the list of all their transitions as their series); in the system
    it is a copy with the species as its series (the doublet that the chain
    fits)."""
    out = []
    for s in mock.systems:
        for species in FIT_SPECIES:
            comps = [c if c.series == species else dataclasses.replace(c, series=species)
                     for c in s["components"] if species_of(c.series) == species]
            if comps:
                w = np.array([10**c.logN for c in comps])
                out.append(dict(species=species, kind=s["kind"], components=comps,
                                z=float(np.sum(w * [c.z for c in comps]) / w.sum())))
    return out


# --- The cache ------------------------------------------------------------

def _mocks_source_hash():
    h = hashlib.sha256()
    for path in sorted((ROOT / "astrocook" / "mocks").glob("*.py")):
        h.update(path.read_bytes())
    return h.hexdigest()[:16]


def cache_key(truth):
    """The key of a mock in the cache: its truth and the source of the
    generator."""
    text = json.dumps(truth.to_dict(), sort_keys=True, default=str)
    return hashlib.sha256((text + _mocks_source_hash()).encode()).hexdigest()[:24]


def spectrum_and_map(truth, cache_dir=CACHE_DIR):
    """The spectrum of a mock (without the true continuum, as an observed
    one) and its truth map, from the cache or made and cached."""
    path = Path(cache_dir) / f"{cache_key(truth)}.pkl" if cache_dir else None
    if path is not None and path.exists():
        with open(path, "rb") as f:
            return pickle.load(f)
    out = (generate(truth, truth_columns=False), truth_map(truth))
    if path is not None:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        with open(tmp, "wb") as f:
            pickle.dump(out, f)
        tmp.replace(path)
    return out


# --- The metrics ------------------------------------------------------------

def _fwhm_kms(truth):
    return C_KMS / truth.resol


def _reach_kms(comp):
    """How far the lines of a component can absorb above ISOLATION_DEPTH
    (km/s): generous, for the damped wings."""
    if comp.logN >= 19.0:
        return 20000.0
    if comp.logN >= 17.0:
        return 3000.0
    return 30.0 * comp.b + 300.0


def isolated_components(truth, tmap, comps):
    """Whether each of ``comps`` (true components of ``truth``) is
    isolated: no other absorber deeper than ISOLATION_DEPTH within +-(FWHM
    + ISOLATION_B b) of each of its lines in the window (and at least one
    of its lines in the window). The other
    components on their intrinsic optical depth (not convolved: the window
    already includes the FWHM), the BAL troughs and the tellurics on the
    truth map."""
    others = [(c, lam, t) for c in truth.components for t in transitions(c.series)
              for lam in [ATOM_DATA[t]["wave"] / 10.0 * (1 + c.z)]]
    lam_all = np.array([o[1] for o in others])
    reach_all = np.array([_reach_kms(o[0]) for o in others])
    side = 1.0 - (1.0 - tmap.depth["bal"]) * (1.0 - tmap.depth["telluric"])
    out = []
    for comp in comps:
        half = _fwhm_kms(truth) + ISOLATION_B * comp.b
        ok, n_in = True, 0
        for t in transitions(comp.series):
            lam0 = ATOM_DATA[t]["wave"] / 10.0 * (1 + comp.z)
            if not truth.lam_min_nm <= lam0 <= truth.lam_max_nm:
                continue
            n_in += 1
            v = np.linspace(-half, half, 201)
            lam = lam0 * np.exp(v / C_KMS)
            dv = np.abs(np.log(lam_all / lam0)) * C_KMS
            tau = np.zeros_like(lam)
            for k in np.nonzero(dv <= half + reach_all)[0]:
                c, _, tk = others[k]
                if _same_component(c, comp):
                    continue
                tau += optical_depth(lam * 10.0, tk, c.z, c.logN, c.b, c.btur)
            in_map = (tmap.x_nm >= lam[0]) & (tmap.x_nm <= lam[-1])
            if (1.0 - np.exp(-tau)).max() > ISOLATION_DEPTH or \
                    (in_map.any() and side[in_map].max() > ISOLATION_DEPTH):
                ok = False
                break
        out.append(ok and n_in > 0)
    return out


def isolated_pulls(fitted, true, isolated, match):
    """The pulls of z (km/s), log N and b of the fitted components matched
    to an isolated true one (``match``: pairs of indices into ``fitted``
    and ``true``, as ``validate_mocks.match_components``)."""
    out = {"z": [], "logN": [], "b": []}
    for i, j in match:
        if not isolated[j]:
            continue
        f, t = fitted[i], true[j]
        for par, err in (("z", f.dz), ("logN", f.dlogN), ("b", f.db)):
            if err is None or not np.isfinite(err) or err <= 0:
                continue
            out[par].append(float((getattr(f, par) - getattr(t, par)) / err))
    return out


def decomposition(system, fitted, match_kms, detectable=None):
    """The decomposition of a true system of one species by the fit: the
    fitted components of the species within ``match_kms`` of its velocity
    range; each true component to its nearest fitted one and back. A
    *merge*: a fitted component nearest to two or more true ones; a
    *split*: a true component nearest to two or more fitted ones.
    ``detectable``: whether the weaker line of the system is detectable
    (``validate_mocks.is_detectable``), recorded."""
    comps = system["components"]
    zs = [c.z for c in comps]
    lo = min(zs) - match_kms / C_KMS * (1 + min(zs))
    hi = max(zs) + match_kms / C_KMS * (1 + max(zs))
    inside = [f for f in fitted if f.series == system["species"] and lo <= f.z <= hi]
    merges = splits = 0
    if inside:
        fz = np.array([f.z for f in inside])
        tz = np.array(zs)
        to_fit = np.argmin(np.abs(tz[:, None] - fz[None, :]), axis=1)
        to_true = np.argmin(np.abs(fz[:, None] - tz[None, :]), axis=1)
        merges = int(np.sum(np.bincount(to_fit, minlength=len(inside)) >= 2))
        splits = int(np.sum(np.bincount(to_true, minlength=len(comps)) >= 2))
    return dict(species=system["species"], kind=system.get("kind"), n_true=len(comps),
                n_fitted=len(inside), n_merges=merges, n_splits=splits,
                detectable=detectable)


def telluric_truth(comp, tmap, resol):
    """Whether a line of a (fitted) component falls where the true telluric
    depth is above TELLURIC_DEPTH within TELLURIC_REACH max(b, b_inst) of
    its centre: the criterion of the flag ``telluric_overlap`` on the
    truth."""
    b_inst = C_KMS / resol / (2.0 * np.sqrt(np.log(2.0)))
    reach = TELLURIC_REACH * max(comp.b, b_inst)
    depth = tmap.depth["telluric"]
    for lam0 in _line_waves_nm(comp):
        sel = np.abs(np.log(tmap.x_nm / lam0)) * C_KMS <= reach
        if sel.any() and depth[sel].max() > TELLURIC_DEPTH:
            return True
    return False


def telluric_confusion(fitted, tmap, resol):
    """The flag ``telluric_overlap`` of the fitted components against the
    truth (:func:`telluric_truth`): counts ``tp``, ``fp``, ``fn``, ``tn``;
    None without tellurics."""
    if not tmap.depth["telluric"].any():
        return None
    out = dict(tp=0, fp=0, fn=0, tn=0)
    for f in fitted:
        flagged = "telluric_overlap" in (f.flags or ())
        true = telluric_truth(f, tmap, resol)
        out[("t" if flagged == true else "f") + ("p" if flagged else "n")] += 1
    return out


def saturation(true, fitted, match):
    """The true and the flagged fraction ``saturated``: of the true
    components (tau_0 of the weaker line above SATURATED_TAU), of the fitted
    ones (the flag), and the confusion on the matched pairs."""
    sat = [tau0_weak_line(c) > SATURATED_TAU for c in true]
    flag = ["saturated" in (f.flags or ()) for f in fitted]
    conf = dict(tp=0, fp=0, fn=0, tn=0)
    for i, j in match:
        conf[("t" if flag[i] == sat[j] else "f") + ("p" if flag[i] else "n")] += 1
    return dict(n_true=len(true), n_true_saturated=int(sum(sat)), n_fitted=len(fitted),
                n_flagged=int(sum(flag)), matched=conf)


def forest_transmission(truth, tmap, spec):
    """The mean transmission of the Ly-a forest (between the Ly-b and the
    Ly-a emission, rest frame of the true z_em) in bins of the z of Ly-a:
    the true one (the truth map, every category), the one measured (the
    flux over the estimated continuum), that of the forest of the truth
    alone (``t_forest``: the H I below log N 17.2, what Becker et al. 2013
    measure, without the strong H I and the metals) and that of Becker et
    al. (2013)."""
    x = spec.x.value
    rest = x / (1 + truth.z_em)
    sel = (rest > LYB_NM) & (rest < LYA_NM)
    if not sel.any():
        return []
    z = x / LYA_NM - 1.0
    t_true = np.interp(x, tmap.x_nm, 1.0 - _total_depth(tmap))
    t_forest = np.interp(x, tmap.x_nm, 1.0 - tmap.depth["forest"])
    t_est = spec.y.value / spec.cont.value
    edges = np.arange(np.floor(z[sel].min() / TRANSMISSION_DZ) * TRANSMISSION_DZ,
                      z[sel].max() + TRANSMISSION_DZ, TRANSMISSION_DZ)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        b = sel & (z >= lo) & (z < hi) & np.isfinite(t_est)
        if b.sum() < 100:
            continue
        zm = float(np.mean(z[b]))
        out.append(dict(z=zm, n=int(b.sum()), t_true=float(np.mean(t_true[b])),
                        t_forest=float(np.mean(t_forest[b])),
                        t_est=float(np.mean(t_est[b])),
                        t_ref=float(mean_transmission_becker13(zm))))
    return out


def _total_depth(tmap):
    return 1.0 - np.prod([1.0 - d for d in tmap.depth.values()], axis=0)


def forest_continuum(truth, spec, true_cont):
    """The bias (median of est / true - 1) and the scatter (half the 16-84
    per cent interval) of the continuum in the Ly-a forest: a metric of
    step 1 of 7e.0-bis."""
    x = spec.x.value
    rest = x / (1 + truth.z_em)
    sel = (rest > LYB_NM) & (rest < LYA_NM)
    r = spec.cont.value[sel] / true_cont[sel] - 1.0
    r = r[np.isfinite(r)]
    if not r.size:
        return None
    p16, p84 = np.percentile(r, [16, 84])
    return dict(bias=float(np.median(r)), scatter=float((p84 - p16) / 2))


def error_scale_estimate(session):
    """The scale of the errors found by the chain (F29); None until the
    chain has one (the chain of 7e.5: the prototype of 7e.2 is measured on
    the development set by ``first_pass_step1.py``, not by this module)."""
    return None


def spurious_at_completeness(session, truth):
    """The spurious lines at completeness >= 0.9 of the free lines of step
    1 (7e.0-bis); None until the chain has free lines (7e.5: the prototype
    of 7e.2 is measured by ``first_pass_step1.py``)."""
    return None


# --- The metric per transition (PR 7a.6) ------------------------------------

def _snr_bin(snr):
    """The index of the bin of LINE_SNR_BINS of a W / sigma_W."""
    return int(np.clip(np.searchsorted(LINE_SNR_BINS, snr, side="right") - 1,
                       0, len(LINE_SNR_BINS) - 2))


def snr_bin_labels():
    """The labels of the bins of LINE_SNR_BINS (``"3-5"``, ``">20"``)."""
    e = LINE_SNR_BINS
    return [f"{e[i]:g}-{e[i + 1]:g}" if np.isfinite(e[i + 1]) else f">{e[i]:g}"
            for i in range(len(e) - 1)]


def _ranked(species):
    """The transitions of a species, the stronger (f lambda) first."""
    return sorted(transitions(species),
                  key=lambda t: -ATOM_DATA[t]["f"] * ATOM_DATA[t]["wave"])


def _line_w(x, y_norm, dy_norm, lam0, half_kms):
    """The W and sigma_W (Angstrom) over +-half_kms of lam0 (nm) on the
    normalised flux and errors; None if the window has fewer than two
    pixels with finite errors (a gap, the edge)."""
    sel = np.abs(np.log(x / lam0)) * C_KMS <= half_kms
    sel &= np.isfinite(dy_norm) & np.isfinite(y_norm)
    if sel.sum() < 2:
        return None
    dlam = np.gradient(x)[sel] * 10.0
    return (float(np.sum((1.0 - y_norm[sel]) * dlam)),
            float(np.sqrt(np.sum((dlam * dy_norm[sel]) ** 2))))


def _true_label(truth, tmap, lam0, lines, match_kms):
    """What truly absorbs at lam0 (nm): the species of the strongest true
    line (N f lambda) within match_kms + its b, else ``"telluric"`` if the
    tellurics of the truth map absorb there by more than ISOLATION_DEPTH,
    else ``"none"``."""
    comps, lam, strength = lines
    dv = np.abs(np.log(lam / lam0)) * C_KMS
    near = np.nonzero(dv <= match_kms + np.array([c.b for c in comps]))[0]
    if near.size:
        return species_of(comps[near[np.argmax(strength[near])]].series)
    k = int(np.argmin(np.abs(tmap.x_nm - lam0)))
    return "telluric" if tmap.depth["telluric"][k] > ISOLATION_DEPTH else "none"


def transition_metrics(truth, tmap, spec, species_sys, candidates, match_kms, ew):
    """The completeness and purity per transition, as PILOT's (Pistis et al.
    2026; `design/identification.md` section 2), and the confusion between
    species, of one mock.

    *Completeness*: each line of each true system of FIT_SPECIES in the
    window, by its W / sigma_W (W of the truth summed over the components,
    ``ew(transition, z, logN, b)`` as ``validate_mocks.is_detectable``;
    sigma_W from the error column over the true continuum, over +-FWHM, the
    FWHM of ``is_detectable``), its rank in the multiplet (``strong``,
    ``weak``) and its side (``red`` of the Ly-a emission, or ``forest``):
    found if a candidate of the species is within match_kms of a component
    of the system (``validate_mocks.identification_metrics``; the chain
    identifies a multiplet, so its lines are found together).
    *Purity*: each metal candidate by the W / sigma_W measured on the
    spectrum at its stronger line (over the true continuum, +-the FWHM of
    the instrument and of CANDIDATE_B_KMS) and its side: correct if a true
    component of its species is within match_kms (a duplicate counts as
    correct). *Confusion*: each candidate by its species and what truly
    absorbs at its stronger line (:func:`_true_label`); ``missed`` the true
    systems not found, by species.

    Counts: ``completeness[species][rank][side]`` and
    ``purity[species][side]``, lists of [n, n_found or n_correct] per bin of
    LINE_SNR_BINS; ``confusion[species][label]``; ``missed[species]``.
    """
    x, y, dy = spec.x.value, spec.y.value, spec.dy.value
    from astrocook.mocks import continuum
    cont = continuum(truth, x)
    y_norm, dy_norm = y / cont, dy / cont
    lya_red = LYA_NM * (1 + truth.z_em)
    nbin = len(LINE_SNR_BINS) - 1
    fwhm = C_KMS / truth.resol

    def side(lam0):
        return "red" if lam0 > lya_red else "forest"

    def empty():
        return {sd: [[0, 0] for _ in range(nbin)] for sd in ("red", "forest")}

    completeness = {sp: {r: empty() for r in ("strong", "weak")} for sp in FIT_SPECIES}
    purity = {sp: empty() for sp in FIT_SPECIES}
    confusion = {sp: {} for sp in FIT_SPECIES}
    missed = dict.fromkeys(FIT_SPECIES, 0)
    metal_cands = [(sp, z) for sp, z in candidates if sp in FIT_SPECIES]
    for system in species_sys:
        sp, comps = system["species"], system["components"]
        found = any(c_sp == sp and min(_dv_kms(z, c.z) for c in comps) <= match_kms
                    for c_sp, z in metal_cands)
        missed[sp] += not found
        zs = [c.z for c in comps]
        spread = (max(zs) - min(zs)) / (1 + system["z"]) * C_KMS
        half = np.hypot(fwhm, 1.665 * max(c.b for c in comps)) + spread
        for rank, t in zip(("strong", "weak"), _ranked(sp), strict=False):
            lam0 = ATOM_DATA[t]["wave"] / 10.0 * (1 + system["z"])
            if not truth.lam_min_nm <= lam0 <= truth.lam_max_nm:
                continue
            m = _line_w(x, y_norm, dy_norm, lam0, half)
            if m is None or m[1] <= 0:
                continue
            w = sum(ew(t, c.z, c.logN, c.b) for c in comps)
            cell = completeness[sp][rank][side(lam0)][_snr_bin(w / m[1])]
            cell[0] += 1
            cell[1] += found
    lines = [(c, ATOM_DATA[t]["wave"] / 10.0 * (1 + c.z),
              10**c.logN * ATOM_DATA[t]["f"] * ATOM_DATA[t]["wave"])
             for c in truth.components for t in transitions(c.series)]
    lines = ([c for c, _, _ in lines], np.array([lam for _, lam, _ in lines]),
             np.array([st for _, _, st in lines]))
    half_c = np.hypot(fwhm, 1.665 * CANDIDATE_B_KMS)
    for sp, z in metal_cands:
        lam0 = ATOM_DATA[_ranked(sp)[0]]["wave"] / 10.0 * (1 + z)
        correct = any(species_of(c.series) == sp and _dv_kms(z, c.z) <= match_kms
                      for c in truth.components)
        label = sp if correct else _true_label(truth, tmap, lam0, lines, match_kms)
        confusion[sp][label] = confusion[sp].get(label, 0) + 1
        m = _line_w(x, y_norm, dy_norm, lam0, half_c)
        if m is None or m[1] <= 0:
            continue
        cell = purity[sp][side(lam0)][_snr_bin(m[0] / m[1])]
        cell[0] += 1
        cell[1] += correct
    return dict(completeness=completeness, purity=purity, confusion=confusion,
                missed=missed, n_systems={sp: sum(1 for s in species_sys
                                                  if s["species"] == sp)
                                          for sp in FIT_SPECIES})


def _dv_kms(z1, z2):
    return abs(z1 - z2) / (1 + z2) * C_KMS


def realistic_metrics(mock, extra, tmap, cont_spec, fitted, true, match, match_kms,
                      species_sys, detectable, fit_session=None):
    """The metrics of 7a.1-ter of one mock (the module): ``fitted`` and
    ``true`` the metal components of FIT_SPECIES, ``match`` their pairs,
    ``detectable`` whether each of ``species_sys`` is."""
    from astrocook.mocks import continuum
    truth = mock.truth
    isolated = isolated_components(truth, tmap, true)
    chi2 = [float(f.chi2) for f in fitted if f.chi2 is not None]
    return dict(
        n_isolated=int(sum(isolated)),
        isolated_pulls=isolated_pulls(fitted, true, isolated, match),
        decomposition=[decomposition(s, fitted, match_kms, d)
                       for s, d in zip(species_sys, detectable, strict=True)],
        telluric_overlap=telluric_confusion(fitted, tmap, truth.resol),
        saturation=saturation(true, fitted, match),
        saturated_fractions=mock.saturated_fractions(),
        transmission=forest_transmission(truth, tmap, cont_spec),
        step1=dict(
            forest_continuum=forest_continuum(truth, cont_spec,
                                              continuum(truth, cont_spec.x.value)),
            chi2_nu=float(np.median(chi2)) if chi2 else None,
            error_scale_injected=extra["error_scale"],
            error_scale_found=error_scale_estimate(fit_session),
            spurious_at_completeness=spurious_at_completeness(fit_session, truth)))


# --- The summary ------------------------------------------------------------

def _sum_conf(confs):
    confs = [c for c in confs if c]
    if not confs:
        return None
    out = {k: sum(c[k] for c in confs) for k in ("tp", "fp", "fn", "tn")}
    p, t = out["tp"] + out["fp"], out["tp"] + out["fn"]
    out["precision"] = out["tp"] / p if p else None
    out["recall"] = out["tp"] / t if t else None
    return out


def summarize_realistic(records, stats):
    """Pool the metrics of 7a.1-ter (``stats``: ``validate_mocks._stats``)."""
    rs = [r["realistic"] for r in records]
    pulls = {par: stats([p for m in rs for p in m["isolated_pulls"][par]])
             for par in ("z", "logN", "b")}
    dec = [d for m in rs for d in m["decomposition"]]
    fitted_dec = [d for d in dec if d["n_fitted"]]

    def dec_stats(ds):
        if not ds:
            return None
        ratio = [d["n_fitted"] / d["n_true"] for d in ds]
        return dict(n_systems=len(ds), n_true=sum(d["n_true"] for d in ds),
                    n_fitted=sum(d["n_fitted"] for d in ds),
                    n_missed=sum(1 for d in ds if not d["n_fitted"]),
                    median_ratio=float(np.median(ratio)),
                    mean_ratio=float(np.mean(ratio)),
                    frac_merge=float(np.mean([d["n_merges"] > 0 for d in ds])),
                    frac_split=float(np.mean([d["n_splits"] > 0 for d in ds])),
                    n_merges=sum(d["n_merges"] for d in ds),
                    n_splits=sum(d["n_splits"] for d in ds))
    det_dec = [d for d in dec if d["detectable"]]
    decomposition_out = dict(all=dec_stats(dec), detectable=dec_stats(det_dec),
                             fitted=dec_stats(fitted_dec),
                             by_kind={k: dec_stats([d for d in det_dec if d["kind"] == k])
                                      for k in sorted({d["kind"] for d in det_dec})})
    sat = [m["saturation"] for m in rs]
    n_true = sum(s["n_true"] for s in sat)
    n_fit = sum(s["n_fitted"] for s in sat)
    matched = _sum_conf([s["matched"] for s in sat])
    n_match = sum(matched[k] for k in ("tp", "fp", "fn", "tn")) if matched else 0
    saturation_out = dict(
        frac_true=sum(s["n_true_saturated"] for s in sat) / n_true if n_true else None,
        frac_flagged=sum(s["n_flagged"] for s in sat) / n_fit if n_fit else None,
        # On the matched pairs: the true and the flagged fraction compare
        frac_true_matched=((matched["tp"] + matched["fn"]) / n_match) if n_match else None,
        frac_flagged_matched=((matched["tp"] + matched["fp"]) / n_match) if n_match else None,
        matched=matched)
    trans = [t for m in rs for t in m["transmission"]]
    transmission = {}
    for t in trans:
        key = f"{np.floor(t['z'] / 0.5) * 0.5:.1f}"
        transmission.setdefault(key, []).append(t)
    transmission = {k: dict(n_bins=len(v),
                            t_true=float(np.mean([t["t_true"] for t in v])),
                            t_forest=float(np.mean([t["t_forest"] for t in v])),
                            t_est=float(np.mean([t["t_est"] for t in v])),
                            t_ref=float(np.mean([t["t_ref"] for t in v])))
                    for k, v in sorted(transmission.items())}
    fc = [m["step1"]["forest_continuum"] for m in rs if m["step1"]["forest_continuum"]]
    chi2 = [m["step1"]["chi2_nu"] for m in rs if m["step1"]["chi2_nu"] is not None]
    scale = [(m["step1"]["error_scale_injected"], m["step1"]["error_scale_found"])
             for m in rs if m["step1"]["error_scale_found"] is not None]
    return dict(
        transitions=summarize_transitions([m.get("transitions") for m in rs]),
        n_isolated=sum(m["n_isolated"] for m in rs),
        isolated_pulls=pulls, decomposition=decomposition_out,
        telluric_overlap=_sum_conf([m["telluric_overlap"] for m in rs]),
        saturation=saturation_out, transmission=transmission,
        step1=dict(
            forest_bias=float(np.median([f["bias"] for f in fc])) if fc else None,
            forest_scatter=float(np.median([f["scatter"] for f in fc])) if fc else None,
            chi2_nu=float(np.median(chi2)) if chi2 else None,
            error_scale=([dict(injected=a, found=b) for a, b in scale] or None),
            spurious_at_completeness=None))


def summarize_transitions(trs):
    """Pool the metric per transition of the mocks: per cell ``n`` and
    ``fraction`` (found or correct); the confusion and the missed summed
    (None if no mock has the metric)."""
    trs = [t for t in trs if t]
    if not trs:
        return None

    def pool(cells_list):
        out = []
        for k in range(len(cells_list[0])):
            n = sum(c[k][0] for c in cells_list)
            ok = sum(c[k][1] for c in cells_list)
            out.append(dict(n=n, n_ok=ok, fraction=ok / n if n else None))
        return out

    sides = ("red", "forest")
    confusion = {sp: {} for sp in FIT_SPECIES}
    for t in trs:
        for sp, row in t["confusion"].items():
            for k, v in row.items():
                confusion[sp][k] = confusion[sp].get(k, 0) + v
    return dict(
        bins=snr_bin_labels(),
        completeness={sp: {r: {sd: pool([t["completeness"][sp][r][sd] for t in trs])
                               for sd in sides} for r in ("strong", "weak")}
                      for sp in FIT_SPECIES},
        purity={sp: {sd: pool([t["purity"][sp][sd] for t in trs]) for sd in sides}
                for sp in FIT_SPECIES},
        confusion={sp: dict(sorted(row.items(), key=lambda kv: -kv[1]))
                   for sp, row in confusion.items()},
        missed={sp: sum(t["missed"][sp] for t in trs) for sp in FIT_SPECIES},
        n_systems={sp: sum(t["n_systems"][sp] for t in trs) for sp in FIT_SPECIES})


def column_by_flag(records, stats):
    """The pull and the difference of the total column of a species in a
    system (``validate_mocks.system_column``), by the flags of 7d.2 of its
    fitted components (``none``: no flag)."""
    columns = [c for r in records for c in r["fit"]["systems"] if c["fit_logN"] is not None]
    keys = sorted({f for c in columns for f in c["measurement_flags"]}) + ["none"]
    out = {}
    for k in keys:
        sel = [c for c in columns
               if (k in c["measurement_flags"] if k != "none" else not c["measurement_flags"])]
        out[k] = dict(diff=stats([c["fit_logN"] - c["true_logN"] for c in sel]),
                      pull=stats([(c["fit_logN"] - c["true_logN"]) / c["dlogN"]
                                  for c in sel if c["dlogN"]]))
    return out


def key_numbers_realistic(summary):
    """The numbers of the metrics of 7a.1-ter compared against the
    reference of the grid realistic."""
    r = summary["realistic"]
    out = {"n_isolated": r["n_isolated"]}
    for par, p in r["isolated_pulls"].items():
        out[f"iso_pull_{par}_sigma"] = p["sigma"] if p else None
        out[f"iso_pull_{par}_median"] = p["median"] if p else None
    for name in ("detectable", "fitted"):
        d = r["decomposition"][name]
        if d:
            out[f"dec_{name}_median_ratio"] = d["median_ratio"]
            out[f"dec_{name}_frac_merge"] = d["frac_merge"]
            out[f"dec_{name}_frac_split"] = d["frac_split"]
    t = r["telluric_overlap"]
    out["telluric_overlap_precision"] = t["precision"] if t else None
    out["telluric_overlap_recall"] = t["recall"] if t else None
    out["saturated_true_matched"] = r["saturation"]["frac_true_matched"]
    out["saturated_flagged_matched"] = r["saturation"]["frac_flagged_matched"]
    out["forest_cont_bias"] = r["step1"]["forest_bias"]
    out["forest_cont_scatter"] = r["step1"]["forest_scatter"]
    out["chi2_nu"] = r["step1"]["chi2_nu"]
    for k, c in summary.get("column_by_flag", {}).items():
        out[f"col_pull_{k}_sigma"] = c["pull"]["sigma"] if c["pull"] else None
    tr = r.get("transitions")
    if tr:
        # The weaker line on the red side, by its W / sigma_W, and the
        # purity of the candidates of the red side above 5 (7a.6)
        for sp in FIT_SPECIES:
            for label, c in zip(tr["bins"], tr["completeness"][sp]["weak"]["red"],
                                strict=True):
                out[f"compl_{sp}_weak_red_{label}"] = c["fraction"]
            cells = [c for label, c in zip(tr["bins"], tr["purity"][sp]["red"], strict=True)
                     if label not in ("0-3", "3-5")]
            n = sum(c["n"] for c in cells)
            out[f"purity_{sp}_red_gt5"] = (sum(c["n_ok"] for c in cells) / n) if n else None
    return out


__all__ = [
    "ARM_GAPS_NM", "CACHE_DIR", "CASES", "DEV_SET", "GRID_CASES", "build_mock",
    "cache_key", "column_by_flag", "decomposition", "forest_transmission",
    "isolated_components", "isolated_pulls", "key_numbers_realistic",
    "realistic_metrics", "realistic_points", "saturation", "spectrum_and_map",
    "species_of", "species_systems", "summarize_realistic", "summarize_transitions",
    "telluric_confusion", "telluric_truth", "transition_metrics",
]
