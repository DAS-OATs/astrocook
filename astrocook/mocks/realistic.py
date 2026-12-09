"""The realistic mock (phase 7, PR 7a.1-bis): a builder of a
:class:`~astrocook.mocks.MockTruth` with the populations of
:mod:`astrocook.mocks.igm` and :mod:`astrocook.mocks.systems`, a
parametric continuum, realistic errors and the tellurics of a combined
spectrum, each an option of :func:`realistic_truth`. The development set
of 7a.1-ter is made of these.

*The window*: from ``rest_min_nm`` (98 nm, a slice of the Ly-b forest
between the Ly-g and Ly-b emission) to ``rest_max_nm`` (170 nm: AlII 1670,
FeII 1608), not the whole UVES range (Guido, 9 December 2026: the cost).

*The absorbers*: the H I of Inoue et al. (2014), forest, Lyman-limit
systems, sub-DLAs and DLAs, every one with the whole Lyman series and its
Lyman limit, between the z where Ly-a enters the window and z_em; the
low ions of the sub-DLAs and DLAs (log N >= 19,
:func:`~astrocook.mocks.systems.damped_metals`); the CIV systems at z >=
1.5 and the MgII systems below (the range of the samples of each, 1.6-4.4
and 0.4-2.3), from the z where their reddest line enters the window to
3000 km/s from z_em (the path of Boksenberg & Sargent 2015), so that the
metals inside the forest are there; each CIV system with one H I at its
z, log N uniform in 14-16 and b in 15-35 km/s (the choice of the grid
``full``, not a measurement); ``n_crowded`` crowded saturated systems on
the red side (F176).

*The continuum*: the broken power law of Telfer et al. (2002, ApJ 565, 773,
arXiv:astro-ph/0109531, Table 1 p. 6, all quasars): alpha_nu -0.69 red of
the break and -1.76 blue of it (F_lambda slopes -1.31 and -0.24), the
break at 125 nm ("from around 1200 to 1300 A", p. 4: the middle); the
emission lines of :data:`~astrocook.mocks.QSO_EMISSION_LINES_FULL`; a
perturbation of 3 per cent on 5000 km/s (a choice: "a few per cent on
scales of thousands of km/s"). Normalised to 1 at 145 nm rest.

*The errors* (``errors=True``): the blaze leaves 20 per cent at the edges
of orders 3500 km/s wide, the blue arm falls below 330 nm (width 15 nm),
the noise rebinned from native pixels of 0.8 pixels; ``arm_gaps_nm`` and
``error_scale`` as given. Indicative of a merged UVES spectrum, not
measured (the ESO documents were not read: their hosts are not reachable
from the sessions); 7a.3 builds the semi-twins on the real errors.

*The tellurics* (``n_exposures``): the exposures of a combined spectrum,
their barycentric shifts uniform within +-30 km/s, their airmass uniform
in 1.0-1.8 and PWV in 1-6 mm, equal weights, clipped at 3 sigma; with
``telluric_column`` the column ``telluric`` with a residual of 3 per cent.
"""
import dataclasses
from typing import Dict, List, Optional, Tuple

import numpy as np

from astrocook.core.atomic_data import ATOM_DATA
from astrocook.mocks.igm import inoue_absorbers
from astrocook.mocks.physics import C_KMS, transitions
from astrocook.mocks.populations import SUBDLA_LOGN
from astrocook.mocks.systems import (
    ION_SERIES, CIVPopulation, civ_systems, crowded_system, damped_metals, mgii_systems,
    saturated_fraction,
)
from astrocook.mocks.truth import (
    QSO_EMISSION_LINES_FULL, ContinuumShape, MockComponent, MockTruth, NoiseModel,
    TelluricExposures, TelluricModel,
)

LYA_NM = 121.567
#: The pixels per FWHM and the largest sub-pixel (km/s), as the grid ``full``
PIXELS_PER_FWHM = 2.5
MAX_SUBPIXEL_KMS = 1.0
#: The redshift between the populations of MgII and CIV systems
Z_CIV_MIN = 1.5


@dataclasses.dataclass
class RealisticMock:
    """A realistic mock: its truth, and what the truth does not group.

    Attributes
    ----------
    truth : MockTruth
    systems : list of dict
        One per metal system: ``kind`` (``'civ'``, ``'crowded'``,
        ``'mgii'``, ``'damped'``), ``z`` and ``components`` (its metal
        components, in ``truth.components``), and for the damped ones the
        drawn ``params`` and ``logN_HI``.
    """
    truth: MockTruth
    systems: List[Dict]

    def saturated_fractions(self, tau_min: float = 3.0) -> Dict[str, float]:
        """The fraction of the true metal components of each kind of
        system, and of the CIV components of the CIV systems, with tau_0 >
        ``tau_min`` in the weaker of their two strongest lines
        (:func:`~astrocook.mocks.systems.saturated_fraction`): to compare
        with the 0.6 per cent of the CIV components of Boksenberg & Sargent
        (2015), and with the 44 per cent of the metal components of the
        grid ``full`` (block 7d). Kinds with no system are left out."""
        out: Dict[str, float] = {}
        for kind in ("civ", "crowded", "mgii", "damped"):
            comps = [c for s in self.systems if s["kind"] == kind for c in s["components"]]
            if comps:
                out[kind] = saturated_fraction(comps, tau_min)
        civ = [c for s in self.systems if s["kind"] == "civ" for c in s["components"]]
        if civ:
            out["civ_CIV"] = saturated_fraction(civ, tau_min, series="CIV")
        return out


def _reddest_rest_nm(series: str) -> float:
    return max(ATOM_DATA[t]["wave"] for t in transitions(series)) / 10.0


def realistic_truth(z_em: float, resol: float = 45000.0, snr: Optional[float] = 30.0,
                    seed: int = 0, rest_min_nm: float = 98.0,
                    rest_max_nm: float = 170.0, n_crowded: int = 1,
                    continuum_perturbation: float = 0.03, errors: bool = False,
                    arm_gaps_nm: Tuple[Tuple[float, float], ...] = (),
                    error_scale: float = 1.0, n_exposures: int = 0,
                    telluric_column: bool = False,
                    proximity_kms: Optional[float] = None,
                    civ: Optional[CIVPopulation] = None,
                    tau_floor: float = 1e-5) -> RealisticMock:
    """A realistic mock at ``z_em`` (the module), reproducible from its
    arguments. ``snr`` is per pixel at the continuum (with a noise floor of
    0.1, as the grid ``full``); ``civ`` the population of the CIV systems
    (``None``: :class:`~astrocook.mocks.systems.CIVPopulation`)."""
    civ = CIVPopulation() if civ is None else civ
    rng = np.random.default_rng([int(seed), int(resol), int(round(z_em * 100))])
    lam_min, lam_max = rest_min_nm * (1 + z_em), rest_max_nm * (1 + z_em)
    systems: List[Dict] = []
    comps: List[MockComponent] = list(inoue_absorbers(
        rng, lam_min / LYA_NM - 1.0, z_em, z_em=z_em if proximity_kms else None,
        proximity_kms=proximity_kms))
    for c in [c for c in comps if c.logN >= SUBDLA_LOGN[0]]:
        metals, params = damped_metals(rng, c.z, c.logN)
        comps += metals
        systems.append(dict(kind="damped", z=c.z, logN_HI=c.logN, params=params,
                            components=metals))
    z_top = z_em - 3000.0 / C_KMS * (1 + z_em)
    ions = ["CIV"] + [h[0] for h in civ.high] + list(civ.low_ions)
    reddest = max(_reddest_rest_nm(ION_SERIES.get(ion, ion)) for ion in ions)
    z_lo = max(lam_min / reddest - 1.0, Z_CIV_MIN)
    for s in civ_systems(rng, z_lo, z_top, civ, hi=((14.0, 16.0), (15.0, 35.0))):
        comps += s
        systems.append(dict(kind="civ", z=_system_z(s),
                            components=[c for c in s if not c.series.startswith("Ly")]))
    mg_lo = lam_min / 285.3 - 1.0
    mg_hi = min(lam_max / 279.6 - 1.0, Z_CIV_MIN)
    if mg_hi > max(mg_lo, 0.0):
        for s in mgii_systems(rng, max(mg_lo, 0.0), mg_hi):
            comps += s
            systems.append(dict(kind="mgii", z=_system_z(s), components=s))
    red_lo = LYA_NM * (1 + z_em) / 154.8 - 1.0 + 0.01
    for _ in range(n_crowded):
        s = crowded_system(rng, float(rng.uniform(red_lo, z_top)), pop=civ)
        comps += s
        systems.append(dict(kind="crowded", z=_system_z(s), components=s))

    noise = None
    if errors or arm_gaps_nm or error_scale != 1.0:
        noise = NoiseModel(
            blaze_depth=0.2 if errors else 0.0,
            blue_fall_nm=330.0 if errors else None, blue_fall_width_nm=15.0,
            arm_gaps_nm=tuple(tuple(g) for g in arm_gaps_nm),
            rebin_pixel=0.8 if errors else None, error_scale=error_scale)
    exposures = None
    if n_exposures:
        te_rng = np.random.default_rng([int(seed), 4])
        exposures = TelluricExposures(
            tuple(TelluricModel(airmass=float(te_rng.uniform(1.0, 1.8)),
                                pwv_mm=float(te_rng.uniform(1.0, 6.0)),
                                shift_kms=float(te_rng.uniform(-30.0, 30.0)))
                  for _ in range(n_exposures)), column=telluric_column)
    dv = C_KMS / resol / PIXELS_PER_FWHM
    truth = MockTruth(
        components=sorted(comps, key=lambda c: c.z), lam_min_nm=lam_min,
        lam_max_nm=lam_max, dv_kms=dv, resol=resol, snr=snr, z_em=z_em,
        seed=int(seed), oversample=max(1, int(np.ceil(dv / MAX_SUBPIXEL_KMS))),
        cont_slope=-1.31, cont_ref_nm=145.0 * (1 + z_em),
        emission_lines=list(QSO_EMISSION_LINES_FULL), lyman_limit=True,
        noise_floor=0.1,
        continuum_shape=ContinuumShape(125.0, -0.24, continuum_perturbation, 5000.0),
        noise_model=noise, telluric_exposures=exposures,
        proximity_kms=proximity_kms, tau_floor=tau_floor)
    return RealisticMock(truth, systems)


def _system_z(components) -> float:
    metals = [c for c in components if not c.series.startswith("Ly")]
    w = np.array([10**c.logN for c in metals])
    return float(np.sum(w * [c.z for c in metals]) / w.sum())


__all__ = ["RealisticMock", "realistic_truth"]
