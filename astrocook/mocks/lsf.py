"""A tabulated instrumental profile for the mocks (phase 7, PR 7d.8).

The mocks keep a copy of their own of the tabulated LSF, independent of
:mod:`astrocook.fitting` (as their Voigt profile and their convolution):
:class:`MockLSF` holds kernels at reference wavelengths, and
:func:`convolve_table` convolves a flux on the sub-pixels with the kernel
at the wavelength of each sub-pixel, the linear interpolation between the
two references around it (the nearest one outside them), the same rule as
:class:`astrocook.core.lsf_table.LSFTable`, written again here.

:func:`espresso_like_lsf` is a model of a non-Gaussian LSF for the
measurement of 7d.8 (the bias of b and log N fitted with a Gaussian), not
a measurement of ESPRESSO: a top hat convolved with a Gaussian, with a
shoulder on one side, its width changing along the spectrum. The real LSF
of ESPRESSO is asymmetric, non-Gaussian and changes along the detector
(Schmidt & Bouchy 2024, arXiv:2404.05283; ``docs/lsf.md``); the numbers
of the model are chosen to give the FWHM of R = 140000 and a shape visibly
far from a Gaussian, not fitted to it.
"""
import dataclasses
from typing import Sequence, Tuple

import numpy as np
from scipy.special import erf

from astrocook.core.lsf_table import LSFTable
from astrocook.mocks.physics import C_KMS


@dataclasses.dataclass(frozen=True)
class MockLSF:
    """Kernels L(u) of the instrumental profile at reference wavelengths
    (nm, increasing), on velocities u (km/s, increasing, the same for all;
    u = observed - line). The kernels need not be normalised."""
    wave_nm: Tuple[float, ...]
    velocity_kms: Tuple[float, ...]
    kernels: Tuple[Tuple[float, ...], ...]
    source: str = ""

    @classmethod
    def from_dict(cls, data: dict) -> "MockLSF":
        return cls(tuple(data["wave_nm"]), tuple(data["velocity_kms"]),
                   tuple(tuple(k) for k in data["kernels"]), data.get("source", ""))

    def as_lsf_table(self) -> LSFTable:
        """The same kernels as the :class:`~astrocook.core.lsf_table.LSFTable`
        that the spectrum of the mock carries (the instrument's own table,
        as a pipeline would give it)."""
        return LSFTable(np.array(self.wave_nm), np.array(self.velocity_kms),
                        np.array(self.kernels), self.source)


def _shape(u: np.ndarray, top_fraction: float, shoulder: float,
           shoulder_offset: float) -> np.ndarray:
    """The shape of :func:`espresso_like_kernel` for a nominal width 1."""
    width = top_fraction
    sigma = max((1.0 - top_fraction) / 1.5, 1e-3)
    box = 0.5 * (erf((u + 0.5 * width) / (np.sqrt(2) * sigma))
                 - erf((u - 0.5 * width) / (np.sqrt(2) * sigma)))
    bump = shoulder * np.exp(-0.5 * ((u - shoulder_offset) / 0.5) ** 2)
    return box + bump


def _half_width_crossings(u: np.ndarray, k: np.ndarray) -> float:
    """The FWHM of a kernel sampled finely (linear between the samples)."""
    half = 0.5 * k.max()
    above = np.flatnonzero(k >= half)
    i0, i1 = above[0], above[-1]
    left = u[i0 - 1] + (half - k[i0 - 1]) / (k[i0] - k[i0 - 1]) * (u[i0] - u[i0 - 1])
    right = u[i1] + (k[i1] - half) / (k[i1] - k[i1 + 1]) * (u[i1 + 1] - u[i1])
    return float(right - left)


def espresso_like_kernel(u: np.ndarray, fwhm_kms: float, top_fraction: float = 0.7,
                         shoulder: float = 0.15, shoulder_offset: float = 0.6
                         ) -> np.ndarray:
    """A top hat convolved with a Gaussian (the top hat ``top_fraction`` of
    the width, the Gaussian the rest), plus a Gaussian shoulder of relative
    height ``shoulder`` at ``shoulder_offset`` widths to the red, scaled so
    that its FWHM is ``fwhm_kms``. Not normalised."""
    grid = np.linspace(-4.0, 4.0, 8001)
    f1 = _half_width_crossings(grid, _shape(grid, top_fraction, shoulder, shoulder_offset))
    return _shape(np.asarray(u, dtype=float) * f1 / fwhm_kms, top_fraction, shoulder,
                  shoulder_offset)


def espresso_like_lsf(lam_min_nm: float, lam_max_nm: float, resol: float = 140000.0,
                      widening: float = 0.15, n_ref: int = 5, step_kms: float = 0.05,
                      **kernel_kwargs) -> MockLSF:
    """A :class:`MockLSF` with :func:`espresso_like_kernel` at ``n_ref``
    wavelengths between ``lam_min_nm`` and ``lam_max_nm``, the nominal
    FWHM c / ``resol`` at the centre, ``widening`` wider at the red end
    than at the blue one (a kernel that changes along the spectrum)."""
    wave = np.linspace(lam_min_nm, lam_max_nm, n_ref)
    fwhm0 = C_KMS / resol
    scale = 1.0 + widening * ((wave - wave.mean()) / (lam_max_nm - lam_min_nm))
    half = 3.0 * fwhm0 * float(scale.max())
    n = int(np.ceil(half / step_kms))
    u = step_kms * np.arange(-n, n + 1)
    kernels = tuple(tuple(espresso_like_kernel(u, fwhm0 * s, **kernel_kwargs).tolist())
                    for s in scale)
    return MockLSF(tuple(wave.tolist()), tuple(u.tolist()), kernels,
                   f"ESPRESSO-like model of the mocks, R = {resol:.0f} at the centre")


def _bracket(lsf_wave: np.ndarray, lam_nm: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """The lower reference and the weight of the upper one at each
    wavelength (the nearest reference outside the table)."""
    if lsf_wave.size == 1:
        return np.zeros(lam_nm.shape, dtype=int), np.zeros(lam_nm.shape)
    pos = np.interp(lam_nm, lsf_wave, np.arange(lsf_wave.size))
    lower = np.minimum(np.floor(pos).astype(int), lsf_wave.size - 2)
    return lower, pos - lower


def convolve_table(flux: np.ndarray, lam_nm: np.ndarray, dv_kms: float,
                   lsf: MockLSF) -> np.ndarray:
    """Convolution of ``flux``, on a grid uniform in velocity (step
    ``dv_kms``, wavelengths ``lam_nm``), with the kernel of ``lsf`` at each
    point: O(v) = sum_k L(k dv) F(v - k dv) / sum_k L(k dv), the kernel
    linear between its samples and interpolated in wavelength. The flux is
    extended with its edge values. The step should resolve the kernel (the
    ``oversample`` of the mock)."""
    flux = np.asarray(flux, dtype=float)
    n = flux.size
    vel = np.asarray(lsf.velocity_kms, dtype=float)
    ker = np.asarray(lsf.kernels, dtype=float)
    lower, a = _bracket(np.asarray(lsf.wave_nm, dtype=float), np.asarray(lam_nm, dtype=float))
    upper = np.minimum(lower + 1, ker.shape[0] - 1)
    k_min = int(np.floor(vel[0] / dv_kms))
    k_max = int(np.ceil(vel[-1] / dv_kms))
    pad = max(abs(k_min), abs(k_max))
    padded = np.concatenate([np.full(pad, flux[0]), flux, np.full(pad, flux[-1])])
    num = np.zeros(n)
    den = np.zeros(n)
    for k in range(k_min, k_max + 1):
        at = np.array([np.interp(k * dv_kms, vel, row, left=0.0, right=0.0) for row in ker])
        w = (1.0 - a) * at[lower] + a * at[upper]
        if not np.any(w):
            continue
        num += w * padded[pad - k: pad - k + n]
        den += w
    return num / den


def table_fwhm(lsf: MockLSF, i: int) -> float:
    """The FWHM (km/s) of the kernel ``i`` (for the checks)."""
    vel = np.asarray(lsf.velocity_kms)
    k = np.asarray(lsf.kernels[i])
    above = vel[k >= 0.5 * k.max()]
    return float(above[-1] - above[0])


__all__: Sequence[str] = ("MockLSF", "convolve_table", "espresso_like_kernel",
                          "espresso_like_lsf", "table_fwhm")
