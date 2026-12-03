"""A tabulated instrumental profile (line spread function, LSF), as a
function of the wavelength (phase 7, PR 7d.8; ``ROADMAP.md``, "The
tabulated LSF").

The LSF of a spectrograph is not always a Gaussian: that of ESPRESSO is
asymmetric and has a flat top, and its shape changes along the detector
(Schmidt & Bouchy 2024, arXiv:2404.05283); see ``docs/lsf.md`` for the
sources. An :class:`LSFTable` holds kernels L(u), with u the velocity of
the observed light from the line (km/s), at some reference wavelengths;
the kernel at any wavelength is the linear interpolation, at each u, of
the two references around it (the nearest one outside them), so that a
kernel that changes along the spectrum is followed (essential for
ESPRESSO).

The table belongs to a spectrum: it lives in the metadata of the spectrum
under :data:`META_KEY`, follows the history of the session and the undo
with no extra code, and is a file of its own in the archive,
``<name>_lsf_table.json`` (``astrocook.io.archive_data``). The convolution
of the fitter (:mod:`astrocook.fitting.lsf`) uses it in place of the
Gaussian of the ``resol`` column when present; the ``resol`` column is not
changed by it, and keeps the other uses of the resolution (the flags of
the components, the windows around the lines, the detection). Designed so
that a fit of several spectra, each with its own table, would use it as it
is (a direction after phase 7).

The kernels are normalised to unit area. Each is taken as linear between
its samples, so that its cumulative distribution (:meth:`LSFTable.cdf`),
which the convolution over a pixel needs, is exact.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple

import numpy as np
from scipy.integrate import trapezoid

#: The key of the table in the metadata of the spectrum
META_KEY = "lsf_table"
#: The version of the schema of :meth:`LSFTable.to_dict`
SCHEMA_VERSION = 1
#: The name of the schema, written in the file
SCHEMA_NAME = "astrocook.lsf_table"

C_KMS = 299792.458
#: Gaussian FWHM / sigma
FWHM_TO_SIGMA = 1.0 / (2.0 * np.sqrt(2.0 * np.log(2.0)))


@dataclass(frozen=True, eq=False)
class LSFTable:
    """Kernels of the instrumental profile at reference wavelengths.

    Parameters
    ----------
    wave_nm : array (m,)
        The reference wavelengths (nm), increasing.
    velocity : array (k,)
        The velocities (km/s) at which the kernels are sampled, increasing,
        the same for all: u = v_observed - v_line, 0 the nominal centre.
    kernels : array (m, k)
        The response at each velocity, non-negative; normalised to unit
        area when the table is made. Outside ``velocity`` the response is
        0.
    source : str
        Where the table comes from (a file, an instrument, a model), for
        the user.
    """
    wave_nm: np.ndarray
    velocity: np.ndarray
    kernels: np.ndarray
    source: str = ""
    _cum: np.ndarray = field(init=False, repr=False)

    def __post_init__(self) -> None:
        wave = np.atleast_1d(np.asarray(self.wave_nm, dtype=float))
        vel = np.asarray(self.velocity, dtype=float)
        ker = np.atleast_2d(np.asarray(self.kernels, dtype=float))
        if vel.ndim != 1 or vel.size < 3:
            raise ValueError("the LSF table needs at least 3 velocities")
        if ker.shape != (wave.size, vel.size):
            raise ValueError(f"the kernels must be (wavelengths, velocities) = "
                             f"({wave.size}, {vel.size}), not {ker.shape}")
        if not (np.all(np.isfinite(wave)) and np.all(np.isfinite(vel))
                and np.all(np.isfinite(ker))):
            raise ValueError("the LSF table has values that are not finite")
        if np.any(np.diff(wave) <= 0) or np.any(np.diff(vel) <= 0):
            raise ValueError("the wavelengths and the velocities of the LSF table "
                             "must be increasing")
        if np.any(wave <= 0):
            raise ValueError("the wavelengths of the LSF table must be positive")
        if np.any(ker < 0):
            raise ValueError("the LSF table has a negative response")
        area = trapezoid(ker, vel, axis=1)
        if np.any(area <= 0):
            raise ValueError("a kernel of the LSF table has no area")
        if not np.allclose(area, 1.0, rtol=1e-12, atol=0.0):
            # Normalised once: a table read back keeps its numbers
            ker = ker / area[:, None]
        for name, value in (("wave_nm", wave), ("velocity", vel), ("kernels", ker)):
            value.setflags(write=False)
            object.__setattr__(self, name, value)
        # The cumulative distribution at the samples (trapezoids)
        steps = 0.5 * (ker[:, 1:] + ker[:, :-1]) * np.diff(vel)[None, :]
        cum = np.concatenate([np.zeros((wave.size, 1)), np.cumsum(steps, axis=1)], axis=1)
        cum.setflags(write=False)
        object.__setattr__(self, "_cum", cum)

    # --- comparisons and copies (numpy arrays: not the dataclass ones) ---

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, LSFTable):
            return NotImplemented
        return (self.source == other.source
                and np.array_equal(self.wave_nm, other.wave_nm)
                and np.array_equal(self.velocity, other.velocity)
                and np.array_equal(self.kernels, other.kernels))

    __hash__ = None  # type: ignore[assignment]  # mutable-looking arrays: not hashable

    def __deepcopy__(self, memo: dict) -> "LSFTable":
        return self  # immutable (read-only arrays): the copies of the metadata share it

    # --- the kernel at a wavelength ---

    @property
    def n_ref(self) -> int:
        """The number of reference wavelengths."""
        return int(self.wave_nm.size)

    @property
    def reach(self) -> Tuple[float, float]:
        """The velocities (km/s) where the kernels start and end:
        (``velocity[0]``, ``velocity[-1]``)."""
        return float(self.velocity[0]), float(self.velocity[-1])

    def bracket(self, wave_nm: Any) -> Tuple[np.ndarray, np.ndarray]:
        """For each wavelength (nm), the lower reference ``m`` and the weight
        ``a`` of the upper one: the kernel there is
        ``(1 - a) * kernels[m] + a * kernels[m + 1]`` (``a`` = 0 and ``m`` the
        nearest reference outside the table; ``m + 1`` is never read when
        ``a`` = 0)."""
        w = np.atleast_1d(np.asarray(wave_nm, dtype=float))
        if self.n_ref == 1:
            return np.zeros(w.shape, dtype=int), np.zeros(w.shape)
        m = np.clip(np.searchsorted(self.wave_nm, w, side='right') - 1, 0, self.n_ref - 2)
        lo, hi = self.wave_nm[m], self.wave_nm[m + 1]
        a = np.clip((w - lo) / (hi - lo), 0.0, 1.0)
        # Below the first reference a = 0 (m = 0); above the last, a = 1:
        # take the last reference with a = 0, so that m + 1 is not needed
        top = a >= 1.0
        m = np.where(top, m + 1, m)
        a = np.where(top, 0.0, a)
        return m, a

    def kernel_at(self, wave_nm: float) -> np.ndarray:
        """The kernel (unit area) at a wavelength (nm), on :attr:`velocity`."""
        m, a = self.bracket(wave_nm)
        m0, a0 = int(m[0]), float(a[0])
        if a0 == 0.0:
            return np.array(self.kernels[m0])
        return (1.0 - a0) * self.kernels[m0] + a0 * self.kernels[m0 + 1]

    def cdf(self, m: int, u: np.ndarray) -> np.ndarray:
        """The cumulative distribution of the kernel of the reference ``m``
        at the velocities ``u`` (km/s): exact for a kernel linear between
        its samples; 0 below the table, 1 above it."""
        vel, ker, cum = self.velocity, self.kernels[m], self._cum[m]
        u = np.asarray(u, dtype=float)
        j = np.clip(np.searchsorted(vel, u, side='right') - 1, 0, vel.size - 2)
        d = np.clip(u - vel[j], 0.0, vel[j + 1] - vel[j])
        slope = (ker[j + 1] - ker[j]) / (vel[j + 1] - vel[j])
        out = cum[j] + ker[j] * d + 0.5 * slope * d ** 2
        out = np.where(u <= vel[0], 0.0, out)
        return np.where(u >= vel[-1], 1.0, out)

    def fwhm_at(self, wave_nm: float) -> float:
        """The full width at half maximum of the kernel at a wavelength (km/s),
        between the outermost crossings of half the peak (linear between the
        samples)."""
        k = self.kernel_at(wave_nm)
        v = self.velocity
        half = 0.5 * float(np.max(k))
        above = np.flatnonzero(k >= half)
        i0, i1 = int(above[0]), int(above[-1])

        def cross(i: int, j: int) -> float:
            # Between the samples i (below half) and j (above)
            if k[j] == k[i]:
                return float(v[j])
            return float(v[i] + (half - k[i]) / (k[j] - k[i]) * (v[j] - v[i]))

        left = float(v[0]) if i0 == 0 else cross(i0 - 1, i0)
        right = float(v[-1]) if i1 == v.size - 1 else cross(i1 + 1, i1)
        return right - left

    def resolving_power_at(self, wave_nm: float) -> float:
        """c / FWHM of the kernel at a wavelength: the R of the Gaussian of
        the same FWHM."""
        return C_KMS / self.fwhm_at(wave_nm)

    def equivalent_resolution(self, wave_nm: Any) -> np.ndarray:
        """The R of the Gaussian of the same FWHM at each wavelength (nm):
        that of each reference, linear between them (the nearest beyond
        them). For the uses of the resolution that need one number (the
        flags of the components), not for the convolution."""
        r_ref = np.array([self.resolving_power_at(float(w)) for w in self.wave_nm])
        w = np.asarray(wave_nm, dtype=float)
        if self.n_ref == 1:
            return np.full(w.shape, r_ref[0])
        return np.interp(w, self.wave_nm, r_ref)

    def min_fwhm(self) -> float:
        """The smallest FWHM of the references (km/s): the fine grid of the
        convolution resolves it."""
        return min(self.fwhm_at(float(w)) for w in self.wave_nm)

    # --- builders ---

    @classmethod
    def from_function(cls, wave_nm: Sequence[float], velocity: Sequence[float],
                      kernel: Any, source: str = "") -> "LSFTable":
        """A table from a function ``kernel(wave_nm, velocity) -> response``,
        called once per reference wavelength."""
        vel = np.asarray(velocity, dtype=float)
        rows = [np.asarray(kernel(float(w), vel), dtype=float) for w in wave_nm]
        return cls(np.asarray(wave_nm, dtype=float), vel, np.array(rows), source)

    @classmethod
    def gaussian(cls, wave_nm: Sequence[float], resol: Any, n_sigma: float = 5.0,
                 step_kms: Optional[float] = None, source: str = "") -> "LSFTable":
        """Gaussian kernels of resolving power ``resol`` (one value, or one
        per reference): the same profile as the Gaussian path, as a table
        (for tests and comparisons)."""
        wave = np.asarray(wave_nm, dtype=float)
        r = np.broadcast_to(np.asarray(resol, dtype=float), wave.shape)
        sigma = C_KMS / r * FWHM_TO_SIGMA
        half = n_sigma * float(np.max(sigma))
        step = step_kms if step_kms is not None else float(np.min(sigma)) / 30.0
        n = int(np.ceil(half / step))
        vel = step * np.arange(-n, n + 1)
        ker = np.exp(-0.5 * (vel[None, :] / sigma[:, None]) ** 2)
        return cls(wave, vel, ker, source or "Gaussian, R = " + ", ".join(f"{v:.0f}" for v in r))

    # --- the file of the archive ---

    def to_dict(self) -> Dict[str, Any]:
        return {"schema": SCHEMA_NAME, "schema_version": SCHEMA_VERSION,
                "source": self.source, "wave_nm": self.wave_nm.tolist(),
                "velocity_kms": self.velocity.tolist(),
                "kernels": self.kernels.tolist()}

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "LSFTable":
        """The table of :meth:`to_dict`.

        Raises
        ------
        ValueError
            Not a table of this schema, a later version of it, or a table
            that is not valid.
        """
        if d.get("schema") != SCHEMA_NAME:
            raise ValueError(f"not an LSF table: schema {d.get('schema')!r}")
        version = d.get("schema_version")
        if not isinstance(version, int) or version > SCHEMA_VERSION:
            raise ValueError(f"the version {version} of the schema is not known to this "
                             f"Astrocook (it reads up to {SCHEMA_VERSION})")
        return cls(np.asarray(d["wave_nm"], dtype=float),
                   np.asarray(d["velocity_kms"], dtype=float),
                   np.asarray(d["kernels"], dtype=float), str(d.get("source", "")))

    def describe(self) -> str:
        """One line for the user."""
        lo, hi = float(self.wave_nm[0]), float(self.wave_nm[-1])
        where = f"at {lo:.1f} nm" if self.n_ref == 1 else f"at {self.n_ref} wavelengths, {lo:.1f}-{hi:.1f} nm"
        text = f"tabulated LSF {where}"
        return f"{text} ({self.source})" if self.source else text
