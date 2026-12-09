"""The H I absorbers of the intergalactic medium after Inoue et al. 2014
(phase 7, PR 7a.1-bis, F187).

The model of Inoue, Shimizu, Iwata & Tanaka (2014, MNRAS 442, 1805,
arXiv:1402.0677; the pages are those of the arXiv PDF): the absorbers are
the sum of two components, the Lyman-alpha forest (LAF) and the DLA one,
each with its own distribution of z and of N (their eq. 4, p. 2):

    d^2 n / dz dN = f_LAF(z) g_LAF(N) + f_DLA(z) g_DLA(N),

g_i(N) = B_i N^-beta_i exp(-N / N_c), normalised to 1 between N_l and N_u
(eq. 5, p. 3), f_i(z) broken power laws in 1 + z (eqs. 6 and 7), A_i the
number of absorbers with N_l <= N <= N_u per unit z at z_i,1. The values of
their Table 1 (p. 3): log N_l = 12, log N_u = 23, log N_c = 21; LAF A =
500, beta 1.7, z1 = 1.2, z2 = 4.7, gamma 0.2, 2.7, 4.5; DLA A = 1.1, beta
0.9, z1 = 2.0, gamma 1.0, 2.0. Each component covers every column, from
the forest to the DLAs ("each component has in fact all types of
absorbers", p. 3). The Doppler parameters: the distribution of Hui &
Rutledge (1999), dn/db ~ b_sigma^4 / b^5 exp(-b_sigma^4 / b^4), with b_sigma
= 23 km/s (measured by Janknecht et al. 2006), mean 28 km/s (Inoue et al.,
p. 6, where it enters the transmission through its mean only; here each
line is drawn from it).

Inoue et al. set the parameters "by eye" (p. 2) against the incidence of
the absorbers (their Fig. 2: for log N > 13.6 the ranges of Weymann et al.
1998, Kim et al. 2001 and Janknecht et al. 2006) and the mean transmission
(their Fig. 5: Faucher-Giguere et al. 2008, Becker et al. 2013 and
others), with which "the agreement is not perfect at z ~ 4.6". Above log N
13.64 this gives 179 lines per unit z at z 3 and 326 at z 4, against 187
and 325 of Kim et al. (2002), the source of the incidence of the forest in
:mod:`astrocook.fitting.evidence` (the sources overlap through Kim et al.
2001; ``ROADMAP.md``, PR 7a.1-bis). The mean transmission of the mocks is
checked against Becker, Hewett, Worseck & Prochaska (2013, MNRAS 430,
2067, arXiv:1208.2584, eq. 5 p. 10): tau_eff = 0.751 ((1 + z) / 4.5)^2.90
- 0.132, valid over 2 < z < 5 (:func:`mean_transmission_becker13`), with
metals, on the absolute scale of Faucher-Giguere et al. (2008) at z <=
2.5; one of the data sets Inoue et al. matched, so it is a check of the
implementation more than an independent one.
"""
import dataclasses
from typing import List, Optional, Tuple

import numpy as np

from astrocook.mocks.physics import LYMAN_SERIES
from astrocook.mocks.populations import _power_law, proximity_omega
from astrocook.mocks.truth import MockComponent

#: log N_l, log N_u, log N_c of Inoue et al. (2014), Table 1
LOGN_L, LOGN_U, LOGN_C = 12.0, 23.0, 21.0
#: b_sigma (km/s) of the distribution of Hui & Rutledge (1999), as in
#: Inoue et al. (2014), p. 6, after Janknecht et al. (2006)
B_SIGMA_HR = 23.0


@dataclasses.dataclass(frozen=True)
class IGMComponent:
    """One component of the model of Inoue et al. (2014): its number per
    unit z ``amplitude`` at ``z_breaks[0]``, the slopes ``gammas`` of
    f(z) ~ (1 + z)^gamma below, between and above the breaks, and the
    slope ``beta`` of g(N)."""
    name: str
    amplitude: float
    beta: float
    z_breaks: Tuple[float, ...]
    gammas: Tuple[float, ...]

    def dndz(self, z) -> np.ndarray:
        """f(z): the absorbers with N_l <= N <= N_u per unit z."""
        zp = 1.0 + np.asarray(z, dtype=float)
        z1 = 1.0 + self.z_breaks[0]
        out = self.amplitude * (zp / z1) ** self.gammas[0]
        out = np.where(zp >= z1, self.amplitude * (zp / z1) ** self.gammas[1], out)
        if len(self.z_breaks) > 1:
            z2 = 1.0 + self.z_breaks[1]
            above = self.amplitude * (z2 / z1) ** self.gammas[1] * (zp / z2) ** self.gammas[2]
            out = np.where(zp >= z2, above, out)
        return out


#: The two components of Inoue et al. (2014), Table 1
INOUE_LAF = IGMComponent("LAF", 500.0, 1.7, (1.2, 4.7), (0.2, 2.7, 4.5))
INOUE_DLA = IGMComponent("DLA", 1.1, 0.9, (2.0,), (1.0, 2.0))


def _logn_grid() -> np.ndarray:
    return np.linspace(LOGN_L, LOGN_U, 4401)


def column_fraction(component: IGMComponent, logN_range: Tuple[float, float]) -> float:
    """The fraction of the absorbers of ``component`` (between N_l and N_u)
    with log N in ``logN_range``."""
    logn = _logn_grid()
    n = 10.0**logn
    # g(N) dN = g(N) N ln10 dlogN
    dens = n ** (1.0 - component.beta) * np.exp(-n / 10**LOGN_C)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (dens[1:] + dens[:-1]) * np.diff(logn))])
    lo, hi = (np.interp(v, logn, cum) for v in logN_range)
    return float((hi - lo) / cum[-1])


def expected_absorbers(component: IGMComponent, z_min: float, z_max: float,
                       logN_range: Tuple[float, float] = (LOGN_L, LOGN_U)) -> float:
    """Expected number of absorbers of ``component`` between ``z_min`` and
    ``z_max`` with log N in ``logN_range``."""
    z = np.linspace(z_min, z_max, 2001)
    f = component.dndz(z)
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(z))
                 * column_fraction(component, logN_range))


def _sample_z(rng, n, component, z_min, z_max):
    z = np.linspace(z_min, z_max, 4001)
    f = component.dndz(z)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(z))])
    return np.interp(rng.random(n) * cum[-1], cum, z)


def _sample_logn(rng, n, beta, logN_range):
    """log N from N^-beta exp(-N / N_c) in ``logN_range`` (rejection on the
    cutoff)."""
    out = np.empty(0)
    while out.size < n:
        m = 2 * (n - out.size) + 16
        cand = _power_law(rng, m, 10**logN_range[0], 10**logN_range[1], beta)
        cand = cand[rng.random(m) < np.exp(-cand / 10**LOGN_C)]
        out = np.concatenate([out, cand])
    return np.log10(out[:n])


def hui_rutledge_b(rng: np.random.Generator, n: int,
                   b_sigma: float = B_SIGMA_HR) -> np.ndarray:
    """Doppler parameters from dn/db ~ b_sigma^4 / b^5 exp(-b_sigma^4 / b^4)
    (Hui & Rutledge 1999), by the inverse of its cumulative,
    exp(-b_sigma^4 / b^4): mean Gamma(3/4) b_sigma = 28.2 km/s for 23."""
    u = rng.random(n)
    return b_sigma * (-np.log(u)) ** -0.25


def inoue_absorbers(rng: np.random.Generator, z_min: float, z_max: float,
                    logN_range: Tuple[float, float] = (LOGN_L, LOGN_U),
                    components: Tuple[IGMComponent, ...] = (INOUE_LAF, INOUE_DLA),
                    series: str = LYMAN_SERIES, z_em: Optional[float] = None,
                    proximity_kms: Optional[float] = None) -> List[MockComponent]:
    """Random H I absorbers between ``z_min`` and ``z_max`` from the model
    of Inoue et al. (2014) (the module): for each of its components a
    Poisson number of absorbers around :func:`expected_absorbers`, z from
    its f(z), log N from its g(N) within ``logN_range``, b from
    :func:`hui_rutledge_b`; every absorber with the whole Lyman series by
    default. With ``z_em`` and ``proximity_kms`` the columns are reduced as
    in the proximity zone of :func:`~astrocook.mocks.lya_forest`."""
    zs, logns = [], []
    for comp in components:
        n = rng.poisson(expected_absorbers(comp, z_min, z_max, logN_range))
        zs.append(_sample_z(rng, n, comp, z_min, z_max))
        logns.append(_sample_logn(rng, n, comp.beta, logN_range))
    z = np.concatenate(zs)
    logN = np.concatenate(logns)
    b = hui_rutledge_b(rng, len(z))
    if proximity_kms is not None:
        if z_em is None:
            raise ValueError("proximity_kms needs z_em")
        logN = logN - np.log10(1.0 + proximity_omega(z, z_em, proximity_kms))
    order = np.argsort(z)
    return [MockComponent(series, float(z[i]), float(logN[i]), float(b[i]))
            for i in order]


def mean_transmission_becker13(z) -> np.ndarray:
    """Mean Lyman-alpha transmission of Becker et al. (2013), eq. 5:
    exp(-(0.751 ((1 + z) / 4.5)^2.90 - 0.132)), for 2 < z < 5."""
    zp = 1.0 + np.asarray(z, dtype=float)
    return np.exp(-(0.751 * (zp / 4.5) ** 2.90 - 0.132))


__all__ = ["INOUE_DLA", "INOUE_LAF", "IGMComponent", "column_fraction",
           "expected_absorbers", "hui_rutledge_b", "inoue_absorbers",
           "mean_transmission_becker13"]
