"""Metal systems of several species with one kinematics (phase 7, PR
7a.1-bis).

Each system is a list of :class:`~astrocook.mocks.MockComponent`: the
species of a phase share the velocities of its components. The pages are
those of the arXiv PDF; the choices that no source fixes are marked as
such. The values are declared against the sources of
:mod:`astrocook.fitting.evidence` in ``ROADMAP.md`` (PR 7a.1-bis).

*CIV systems* (:func:`civ_systems`), from the tables of Boksenberg &
Sargent (2015, ApJS 218, 7, arXiv:1410.3784, Tables 2-10, pp. 54-85; 1079
components in 201 systems of nine quasars, read in PR 7a.1-bis, the same
reading as PR 7e.1-bis): the components of the high phase (CIV, SiIV, NV)
and, in a part of them, of the low phase (CII, SiII, MgII, AlII, FeII), at
the same velocities (B&S link b of CIV and CII, p. 5).

- The columns of CIV from a broken power law: beta 1.78 +- 0.05 below
  log N 13.5 and 2.34 +- 0.09 above (maximum likelihood on the tables,
  over log N 12.5-14 and 13-15: the slope of the components steepens with
  N; the break at 13.5 a choice between the two ranges), from log N 12.
- The incidence: 65.5 CIV components per unit z above log N 12.5 (533 on a
  path of 8.14, between the Ly-a emission and 3000 km/s from z_em), no
  evolution over 1.6 < z < 4.4 (B&S, Sect. 6.3, p. 11-12).
- The components per system: a geometric distribution of mean 5.37 (B&S:
  median 4, quartiles 2 and 6, 32 of 201 single; the geometric gives 4, 2
  and 7, 19 per cent single), at most 32; their velocities separated by
  gaps drawn from an exponential of mean 24 km/s (a choice, giving about
  the spans of B&S: median 68 km/s, 90th percentile 235, see the tests).
- b of CIV: a lognormal of median 9.9 km/s and dispersion 0.53 in ln b
  (the components above log N 12.5). The b of the other ions from that of
  C with the same thermal fraction in every component: b_X^2 = b_C^2 (1 -
  f + f 12 / A_X), f = 0.515, the value that gives the b(Si) / b(C) = 0.84
  of the tables (median, quartiles 0.80-0.91; mostly linked by B&S through
  a temperature, p. 5). The low phase is narrower: b_C times 0.75 (CII
  7.4 against CIV 9.9 km/s in the tables).
- The high ions in ratio to CIV, each a Gaussian in log N (median, half
  the 16-84 range), present with the rate at which B&S detect them where
  covered, for log N(CIV) >= 12.5: SiIV -0.71 +- 0.48 (0.78), NV -0.73 +-
  0.35 (0.34). The detection rates are lower bounds of the presence, and
  the ratios of the detections biased high where the ion is weak.
- The low phase in a component with the rate of CII, 0.45: CII - CIV
  -0.09 +- 0.89, SiII - CII -0.85 +- 0.22 (B&S); MgII, AlII from SiII by
  the solar ratios of Asplund et al. (2009, ARA&A 47, 481,
  arXiv:0909.0948, Table 1 p. 42: Mg/Si +0.09, Al/Si -1.06), FeII from
  MgII by the fit of Churchill, Vogt & Charlton (2003, AJ 125, 98,
  arXiv:astro-ph/0210196, Sect. 4.2 p. 5), log N(FeII) = 0.73 log N(MgII)
  + 3.0, with a scatter of 0.4 dex (theirs is "greater than 1 dex" in the
  ratio). No ionization correction (a choice); OI only in the damped
  systems.

*Crowded saturated systems* (:func:`crowded_system`, F176, F49): 8-12
components of CIV in 300 km/s, log N 13.6-14.6, kept on purpose; the
tables of B&S give few of them (0.6 per cent of their CIV components have
tau_0 > 3 in CIV 1550, in 4 of 201 systems).

*MgII systems* below z 1.5 (:func:`mgii_systems`): the weak ones (W < 0.3
A) 1.74 per unit z (Churchill, Rigby, Charlton & Vogt 1999, ApJS 120, 51,
p. 20), mostly single clouds; the strong ones N* = 1.001 (1 + z)^0.226 per
unit z (Nestor, Turnshek & Rao 2005, ApJ 628, 637, abstract), with 7.7
clouds on average (Churchill et al. 2003, Sect. 4.1 p. 4); the clouds
f(N) ~ N^-1.59 (Sect. 4.3 p. 5), b median 5.4 km/s (Sect. 4.4 p. 6;
dispersion 0.6 in ln b, a choice from their standard deviation 4.3), FeII
as above, MgI by log N(MgI) - log N(MgII) = -0.73 log N(MgII) + 7.6 (p. 5,
scatter 0.5 dex, a choice). The ranges of the columns (11.5-13 for the
weak clouds, 12-15 for the strong systems) and the gaps between the clouds
(exponential, mean 15 km/s) are choices.

*Damped systems* (:func:`damped_metals`): the low ions of a DLA or a
sub-DLA from its N(H I):

- the metallicity of each system from a Gaussian of dispersion 0.5 dex
  ("The dispersion in [M/H] is ~0.5 dex", Rafelski, Wolfe, Prochaska,
  Neeleman & Mendez 2012, ApJ 755, 89, arXiv:1205.5047, p. 13) around a
  mean of -0.22 z - 0.65 - ln(10) 0.5^2 / 2: their fit of the cosmic mean
  weighted by N(H I) (p. 14), lowered by 0.29 dex so that the weighted
  mean of a lognormal of that dispersion is the fit (derived here); at
  least -3, the floor of the sample (p. 13). The same for the sub-DLAs (no
  measurement there; Ledoux et al. 2006 find the two populations
  indistinguishable in metallicity);
- the depletion of De Cia et al. (2016, A&A 596, A97, arXiv:1608.08621,
  Table 3 p. 9), delta_X = A2 + B2 [Zn/Fe], with [Zn/Fe] from their
  relation [Zn/Fe] = 0.73 [Zn/H] + 1.26 (scatter 0.3 dex, Fig. 6 p. 7),
  solved for [Zn/H] = [M/H] + delta_Zn, at least 0; C and N as O and Al as
  Fe (not in the table: a choice, C and N volatile, Al refractory);
- the column of each ion, N(X) = N(H I) 10^([M/H] + delta_X) (X/H)_sun
  (Asplund et al. 2009, photospheric), all in the first ion (O in OI), no
  ionization correction (a choice; it matters for the sub-DLAs);
- the kinematics: the width Delta v90 from the metallicity, log Delta v90 =
  ([M/H] + 4.33) / 1.55 (Ledoux, Petitjean, Fynbo, Moller & Srianand 2006,
  A&A 457, 71, arXiv:astro-ph/0606185, eq. 1 p. 4), with a scatter of 0.15
  dex (not given there: a choice), within 15-700 km/s (their range is
  17-720); the number of components Delta v90 / 12 km/s, between 2 and 20
  (a choice; "about five" at least in Prochaska & Wolfe 1997), their
  velocities uniform over 1.1 Delta v90, their share of the column a
  lognormal of 0.4 dex (a choice); b a lognormal of median 6.1 km/s and
  dispersion 0.4 (sigma_int = 4.3 km/s of Prochaska & Wolfe 1997, ApJ 487,
  73, arXiv:astro-ph/9704169, p. 13, as b = sqrt(2) sigma), the same for
  every ion.
"""
import dataclasses
import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from astrocook.core.atomic_data import ATOM_DATA
from astrocook.mocks.physics import C_KMS, LYMAN_SERIES, transitions
from astrocook.mocks.populations import _power_law
from astrocook.mocks.truth import MockComponent

#: The series of each ion: all its transitions in the atomic data table
#: (excited levels excluded), so that its lines in the forest are there
ION_SERIES: Dict[str, str] = {
    ion: ",".join(k for k, v in ATOM_DATA.items()
                  if k.split("_")[0] == ion and v["f"] > 0)
    for ion in ("CIV", "SiIV", "NV", "CII", "SiII", "OI", "AlII", "FeII",
                "MgII", "MgI")
}
#: Atomic masses of the elements of :data:`ION_SERIES`
ATOMIC_MASS = {"C": 12.011, "N": 14.007, "O": 15.999, "Mg": 24.305,
               "Al": 26.982, "Si": 28.086, "Fe": 55.845}
#: The thermal fraction of b^2 in every component (module, CIV systems)
THERMAL_FRACTION = 0.515
#: Solar photospheric abundances, 12 + log(X/H) (Asplund et al. 2009, Table 1)
SOLAR = {"C": 8.43, "N": 7.83, "O": 8.69, "Mg": 7.60, "Al": 6.45,
         "Si": 7.51, "S": 7.12, "Fe": 7.50, "Zn": 4.56}
#: Depletion delta_X = A2 + B2 [Zn/Fe] (De Cia et al. 2016, Table 3); C, N
#: as O and Al as Fe (a choice)
DEPLETION = {"Zn": (0.00, -0.27), "O": (-0.02, -0.15), "S": (-0.04, -0.28),
             "Si": (-0.03, -0.63), "Mg": (-0.03, -0.61), "Fe": (-0.01, -1.26)}
DEPLETION["C"] = DEPLETION["N"] = DEPLETION["O"]
DEPLETION["Al"] = DEPLETION["Fe"]
#: The low ions of the damped systems
DAMPED_IONS = ("CII", "OI", "SiII", "MgII", "AlII", "FeII")


def element(ion: str) -> str:
    """``'SiIV'`` -> ``'Si'``."""
    return ion[:2] if len(ion) > 1 and ion[1].islower() else ion[0]


def thermal_b(b_c, ion: str):
    """The b of ``ion`` in a component where C has ``b_c`` (km/s), with
    :data:`THERMAL_FRACTION`."""
    f = THERMAL_FRACTION
    return np.asarray(b_c) * np.sqrt(1.0 - f + f * ATOMIC_MASS["C"]
                                     / ATOMIC_MASS[element(ion)])


def _dz(z: float, dv_kms: float) -> float:
    return dv_kms / C_KMS * (1.0 + z)


def _lognormal(rng, median, sigma_ln, n=None):
    return median * np.exp(sigma_ln * rng.standard_normal(n))


def _broken_power_law_logn(rng, n, logn_min, logn_max, betas, logn_break):
    """log N from a power law in N with slope ``betas[0]`` below
    ``logn_break`` and ``betas[1]`` above, continuous at the break."""
    n0, n1, nb = 10**logn_min, 10**logn_max, 10**logn_break

    def integral(a, b, beta):
        e = 1.0 - beta
        return (b**e - a**e) / e
    w_lo = integral(n0, nb, betas[0])
    w_hi = integral(nb, n1, betas[1]) * nb ** (betas[1] - betas[0])
    low = rng.random(n) < w_lo / (w_lo + w_hi)
    out = np.where(low, _power_law(rng, n, n0, nb, betas[0]),
                   _power_law(rng, n, nb, n1, betas[1]))
    return np.log10(out)


@dataclasses.dataclass(frozen=True)
class CIVPopulation:
    """The parameters of :func:`civ_systems` (the module, Boksenberg &
    Sargent 2015)."""
    dndz_125: float = 65.5
    logn_range: Tuple[float, float] = (12.0, 15.0)
    betas: Tuple[float, float] = (1.78, 2.34)
    logn_break: float = 13.5
    mean_components: float = 5.37
    max_components: int = 32
    gap_kms: float = 24.0
    b_median: float = 9.9
    b_sigma_ln: float = 0.53
    high: Tuple[Tuple[str, float, float, float], ...] = (
        ("SiIV", -0.71, 0.48, 0.78), ("NV", -0.73, 0.35, 0.34))
    low_rate: float = 0.45
    cii_civ: Tuple[float, float] = (-0.09, 0.89)
    siii_cii: Tuple[float, float] = (-0.85, 0.22)
    low_b_factor: float = 0.75
    low_ions: Tuple[str, ...] = ("CII", "SiII", "MgII", "AlII", "FeII")

    def fraction_above(self, logn: float) -> float:
        """The fraction of the CIV components above ``logn``."""
        draws = _broken_power_law_logn(np.random.default_rng(0), 200000,
                                       *self.logn_range, self.betas, self.logn_break)
        return float(np.mean(draws >= logn))

    def mean_n(self) -> float:
        """The mean number of components per system (the geometric
        truncated at ``max_components``)."""
        p = 1.0 / self.mean_components
        k = np.arange(1, self.max_components + 1)
        w = p * (1 - p) ** (k - 1)
        return float(np.sum(k * w) / np.sum(w))

    def systems_per_unit_z(self) -> float:
        """The systems per unit z that give ``dndz_125`` components above
        log N 12.5."""
        return self.dndz_125 / (self.mean_n() * self.fraction_above(12.5))


#: The default population of :func:`civ_systems` (frozen, so shared safely
#: as a default argument)
DEFAULT_CIV = CIVPopulation()


def _n_components(rng, mean, max_n):
    while True:
        n = int(rng.geometric(1.0 / mean))
        if n <= max_n:
            return n


def _velocities(rng, n, gap_kms):
    v = np.concatenate([[0.0], np.cumsum(rng.exponential(gap_kms, n - 1))])
    return v - v.mean()


def _low_phase(rng, pop, z, logn_civ, b_c, at_v_z):
    """The low ions of one component (or nothing)."""
    if rng.random() >= pop.low_rate:
        return []
    cii = logn_civ + rng.normal(*pop.cii_civ)
    siii = cii + rng.normal(*pop.siii_cii)
    mgii = siii + SOLAR["Mg"] - SOLAR["Si"]
    cols = {"CII": cii, "SiII": siii, "MgII": mgii,
            "AlII": siii + SOLAR["Al"] - SOLAR["Si"],
            "FeII": 0.73 * mgii + 3.0 + 0.4 * rng.standard_normal()}
    b_low = pop.low_b_factor * b_c
    return [MockComponent(ION_SERIES[ion], at_v_z, float(cols[ion]),
                          float(thermal_b(b_low, ion)))
            for ion in pop.low_ions]


def civ_system(rng: np.random.Generator, z: float,
               pop: CIVPopulation = DEFAULT_CIV,
               n_components: Optional[int] = None,
               logn: Optional[Sequence[float]] = None,
               velocities: Optional[Sequence[float]] = None,
               hi: Optional[Tuple[Tuple[float, float], Tuple[float, float]]] = None
               ) -> List[MockComponent]:
    """One CIV system at ``z`` (the module): its components, their high
    ions and, in some, their low ions, at the same velocities. The number
    of components, their columns of CIV and their velocities (km/s, from
    ``z``) can be given. With ``hi`` = (logN range, b range) the system has
    one H I component at ``z`` (all the Lyman lines), uniform in both."""
    n = (_n_components(rng, pop.mean_components, pop.max_components)
         if n_components is None else int(n_components))
    v = _velocities(rng, n, pop.gap_kms) if velocities is None else np.asarray(velocities)
    lc = (_broken_power_law_logn(rng, n, *pop.logn_range, pop.betas, pop.logn_break)
          if logn is None else np.asarray(logn, dtype=float))
    b_c = _lognormal(rng, pop.b_median, pop.b_sigma_ln, n)
    comps = []
    for i in range(n):
        zi = float(z + _dz(z, float(v[i])))
        comps.append(MockComponent("CIV", zi, float(lc[i]), float(b_c[i])))
        for ion, ratio, sigma, rate in pop.high:
            if rng.random() < rate:
                comps.append(MockComponent(ion, zi, float(lc[i] + rng.normal(ratio, sigma)),
                                           float(thermal_b(b_c[i], ion))))
        comps.extend(_low_phase(rng, pop, z, lc[i], b_c[i], zi))
    if hi is not None:
        comps.append(MockComponent(LYMAN_SERIES, float(z), float(rng.uniform(*hi[0])),
                                   float(rng.uniform(*hi[1]))))
    return sorted(comps, key=lambda c: c.z)


def civ_systems(rng: np.random.Generator, z_min: float, z_max: float,
                pop: CIVPopulation = DEFAULT_CIV,
                hi: Optional[Tuple[Tuple[float, float], Tuple[float, float]]] = None
                ) -> List[List[MockComponent]]:
    """Random CIV systems between ``z_min`` and ``z_max``, uniform in z
    (no evolution), a Poisson number around
    :meth:`CIVPopulation.systems_per_unit_z` times the path: a list of
    systems, each that of :func:`civ_system`."""
    n = rng.poisson(pop.systems_per_unit_z() * max(z_max - z_min, 0.0))
    z = np.sort(rng.uniform(z_min, z_max, n))
    return [civ_system(rng, float(zi), pop, hi=hi) for zi in z]


def crowded_system(rng: np.random.Generator, z: float,
                   n_range: Tuple[int, int] = (8, 12), span_kms: float = 300.0,
                   logn_range: Tuple[float, float] = (13.6, 14.6),
                   pop: CIVPopulation = DEFAULT_CIV) -> List[MockComponent]:
    """A crowded saturated CIV system (F176, F49): ``n_range`` components
    with velocities uniform over ``span_kms`` and log N(CIV) uniform in
    ``logn_range``, with their other ions as in :func:`civ_system`."""
    n = int(rng.integers(n_range[0], n_range[1] + 1))
    v = np.sort(rng.uniform(-span_kms / 2, span_kms / 2, n))
    return civ_system(rng, z, pop, n_components=n, velocities=v,
                      logn=rng.uniform(*logn_range, n))


def mgii_systems(rng: np.random.Generator, z_min: float, z_max: float,
                 weak_dndz: float = 1.74, strong_clouds: float = 7.7,
                 weak_logn: Tuple[float, float] = (11.5, 13.0),
                 strong_logn: Tuple[float, float] = (12.0, 15.0),
                 beta: float = 1.59, b_median: float = 5.4,
                 b_sigma_ln: float = 0.6, gap_kms: float = 15.0
                 ) -> List[List[MockComponent]]:
    """Random MgII systems between ``z_min`` and ``z_max`` (the module):
    weak ones, one cloud (two in 30 per cent, a choice), and strong ones
    with a Poisson number of clouds around ``strong_clouds`` (at least 2);
    each cloud with MgII, FeII and MgI."""
    systems = []
    n_weak = rng.poisson(weak_dndz * max(z_max - z_min, 0.0))
    zz = np.linspace(z_min, z_max, 201)
    dndz = 1.001 * (1.0 + zz) ** 0.226
    n_strong = rng.poisson(float(np.sum(0.5 * (dndz[1:] + dndz[:-1]) * np.diff(zz))))
    kinds = [("weak", z) for z in rng.uniform(z_min, z_max, n_weak)]
    kinds += [("strong", z) for z in rng.uniform(z_min, z_max, n_strong)]
    for kind, z in sorted(kinds, key=lambda k: k[1]):
        if kind == "weak":
            n = 1 + int(rng.random() < 0.3)
            lo, hi = weak_logn
        else:
            n = max(2, int(rng.poisson(strong_clouds)))
            lo, hi = strong_logn
        v = _velocities(rng, n, gap_kms)
        logn = np.log10(_power_law(rng, n, 10**lo, 10**hi, beta))
        b = _lognormal(rng, b_median, b_sigma_ln, n)
        comps = []
        for i in range(n):
            zi = float(z + _dz(z, float(v[i])))
            comps.append(MockComponent("MgII", zi, float(logn[i]), float(b[i])))
            comps.append(MockComponent(ION_SERIES["FeII"], zi,
                                       float(0.73 * logn[i] + 3.0 + 0.4 * rng.standard_normal()),
                                       float(thermal_b(b[i] / thermal_b(1.0, "MgII"), "FeII"))))
            comps.append(MockComponent(ION_SERIES["MgI"], zi,
                                       float(logn[i] - 0.73 * logn[i] + 7.6
                                             + 0.5 * rng.standard_normal()), float(b[i])))
        systems.append(sorted(comps, key=lambda c: c.z))
    return systems


def dla_metallicity_mean(z: float, sigma: float = 0.5) -> float:
    """The mean of the metallicity of single damped systems at ``z`` (the
    module: Rafelski et al. 2012, lowered by ln(10) sigma^2 / 2)."""
    return -0.22 * z - 0.65 - math.log(10.0) * sigma**2 / 2.0


def damped_metals(rng: np.random.Generator, z: float, logn_hi: float,
                  metallicity: Optional[float] = None, sigma_m: float = 0.5,
                  ions: Sequence[str] = DAMPED_IONS) -> Tuple[List[MockComponent], dict]:
    """The low ions of a damped system at ``z`` with ``logn_hi`` (the
    module). Returns the components and the drawn parameters
    (``metallicity``, ``zn_fe``, ``dv90_kms``, ``n_components``)."""
    m = (max(rng.normal(dla_metallicity_mean(z, sigma_m), sigma_m), -3.0)
         if metallicity is None else float(metallicity))
    a2, b2 = DEPLETION["Zn"]
    zn_fe = max((0.73 * (m + a2) + 1.26) / (1.0 - 0.73 * b2) + 0.3 * rng.standard_normal(), 0.0)
    dv90 = float(np.clip(10 ** ((m + 4.33) / 1.55 + 0.15 * rng.standard_normal()), 15.0, 700.0))
    n = int(np.clip(round(dv90 / 12.0), 2, 20))
    v = rng.uniform(-0.55 * dv90, 0.55 * dv90, n)
    share = 10 ** (0.4 * rng.standard_normal(n))
    share = share / share.sum()
    b = _lognormal(rng, 6.1, 0.4, n)
    comps = []
    for ion in ions:
        el = element(ion)
        a, bb = DEPLETION[el]
        total = logn_hi + m + a + bb * zn_fe + SOLAR[el] - 12.0
        for i in range(n):
            comps.append(MockComponent(ION_SERIES[ion], float(z + _dz(z, float(v[i]))),
                                       float(total + np.log10(share[i])), float(b[i])))
    return (sorted(comps, key=lambda c: c.z),
            dict(metallicity=m, zn_fe=zn_fe, dv90_kms=dv90, n_components=n))


def tau0_weak_line(comp: MockComponent) -> float:
    """The central optical depth (of the Gaussian core) of the weaker of the
    two strongest lines of ``comp`` (its only line if one): tau_0 =
    1.497e-15 N f lambda / b, lambda in Angstrom, b in km/s."""
    fl = sorted((ATOM_DATA[t]["f"] * ATOM_DATA[t]["wave"] for t in transitions(comp.series)),
                reverse=True)
    weak = fl[1] if len(fl) > 1 else fl[0]
    b = math.hypot(comp.b, comp.btur)
    return 1.497e-15 * 10**comp.logN * weak / b


def saturated_fraction(components: Sequence[MockComponent], tau_min: float = 3.0,
                       series: Optional[str] = None,
                       logn_min: Optional[float] = None) -> float:
    """The fraction of ``components`` (of ``series``, above ``logn_min``, if
    given) with :func:`tau0_weak_line` above ``tau_min``: the fraction of
    true components the flag ``saturated`` should find (block 7d). In the
    tables of Boksenberg & Sargent (2015), 0.6 per cent of the CIV
    components have tau_0 > 3 in CIV 1550, 1.1 per cent of those above log
    N 12.5 (PR 7a.1-bis)."""
    sel = [c for c in components
           if (series is None or c.series == series)
           and (logn_min is None or c.logN >= logn_min)]
    if not sel:
        return float("nan")
    return float(np.mean([tau0_weak_line(c) > tau_min for c in sel]))


__all__ = ["ATOMIC_MASS", "CIVPopulation", "DAMPED_IONS", "DEFAULT_CIV", "DEPLETION",
           "ION_SERIES", "SOLAR", "civ_system", "civ_systems", "crowded_system",
           "damped_metals", "dla_metallicity_mean", "mgii_systems",
           "saturated_fraction", "tau0_weak_line", "thermal_b"]
