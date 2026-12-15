"""The reader of a combined spectrum of UVES_popler (phase 7, PR 7a.3).

UVES_popler (M. T. Murphy) writes a combined echelle spectrum as a FITS
image of nine rows on a log-linear grid, the format of the SQUAD DR1
spectra (Murphy et al. 2019, MNRAS 482, 3458). The rows used here, by the
keywords ``ARRAY1``-``ARRAY5`` of the header: the normalised flux, the
normalised error (no information where it is not positive), the normalised
expected fluctuation, the continuum by which the data are normalised, and
the status of the pixel (1: valid). The centre of pixel ``i`` (from 0) is
``10 ** (CRVAL1 + i * CD1_1)`` Angstrom (``CRPIX1`` = 1); its edges are
half a step away in log. The table ``CombinedSpecInfo`` gives the resolving
power along the spectrum (``NomResolPower``, from the slit, and
``ArcResolPower``, measured on the arc lines).

:func:`read_popler` returns the arrays in nm and in the units of the
continuum (flux and error times it), for the given pixels of a twin
(:class:`~astrocook.mocks.GivenPixels`); it is not a loader of the
sessions.
"""
from __future__ import annotations

import dataclasses
from typing import Optional

import numpy as np
from astropy.io import fits


@dataclasses.dataclass(frozen=True)
class PoplerSpectrum:
    """A UVES_popler spectrum: pixel edges (nm), flux, error and continuum
    in the units of the continuum, the status of each pixel, the resolving
    power of ``CombinedSpecInfo`` (columns ``resol_wave_nm``,
    ``resol_nominal``, ``resol_arc``; empty if the table is missing), and
    the ``OBJECT`` and ``UP_ZEM`` of the header."""
    xmin_nm: np.ndarray
    xmax_nm: np.ndarray
    flux: np.ndarray
    dy: np.ndarray
    cont: np.ndarray
    status: np.ndarray
    resol_wave_nm: np.ndarray
    resol_nominal: np.ndarray
    resol_arc: np.ndarray
    object_name: str = ""
    z_em: Optional[float] = None

    @property
    def x_nm(self) -> np.ndarray:
        return np.sqrt(self.xmin_nm * self.xmax_nm)

    @property
    def valid(self) -> np.ndarray:
        """The pixels with status 1, a positive error and a positive,
        finite continuum."""
        return ((self.status == 1) & (self.dy > 0) & np.isfinite(self.dy)
                & (self.cont > 0) & np.isfinite(self.cont) & np.isfinite(self.flux))

    def resolving_power(self, lo_nm: float, hi_nm: float, arc: bool = True) -> Optional[float]:
        """Median resolving power between ``lo_nm`` and ``hi_nm`` (the arc
        lines, or with ``arc=False`` the nominal one of the slit), ``None``
        if no sample is there."""
        r = self.resol_arc if arc else self.resol_nominal
        sel = (self.resol_wave_nm >= lo_nm) & (self.resol_wave_nm <= hi_nm) & (r > 0)
        return float(np.median(r[sel])) if np.any(sel) else None


def _row(header, name: str) -> int:
    for k in range(1, int(header["NAXIS2"]) + 1):
        if str(header.get(f"ARRAY{k}", "")).strip().lower().startswith(name):
            return k - 1
    raise ValueError(f"no row '{name}' in the UVES_popler header")


def read_popler(path: str) -> PoplerSpectrum:
    """Read a UVES_popler FITS file (format in the docstring of the
    module)."""
    with fits.open(path) as hdul:
        header = hdul[0].header
        if str(header.get("CTYPE1", "")).strip().upper() != "LOGLIN":
            raise ValueError(f"{path}: not a log-linear UVES_popler spectrum")
        data = np.asarray(hdul[0].data, dtype=float)
        step = float(header.get("CD1_1", header.get("CDELT1")))
        start = float(header["CRVAL1"]) - (float(header.get("CRPIX1", 1)) - 1) * step
        log_c = start + step * np.arange(data.shape[1])
        xmin = 10 ** (log_c - 0.5 * step) / 10.0
        xmax = 10 ** (log_c + 0.5 * step) / 10.0
        cont = data[_row(header, "continuum")]
        flux = data[_row(header, "normalized flux")] * cont
        dy = data[_row(header, "normalized error")] * cont
        status = data[_row(header, "status")].astype(int)
        names = [h.name.upper() for h in hdul]
        if "COMBINEDSPECINFO" in names:
            info = hdul[names.index("COMBINEDSPECINFO")].data
            rw = np.asarray(info["Wavelength"], dtype=float) / 10.0
            rn = np.asarray(info["NomResolPower"], dtype=float)
            ra = np.asarray(info["ArcResolPower"], dtype=float)
        else:
            rw = rn = ra = np.array([])
        zem = header.get("UP_ZEM")
        return PoplerSpectrum(xmin, xmax, flux, dy, cont, status, rw, rn, ra,
                              str(header.get("OBJECT", "")).strip(),
                              None if zem is None else float(zem))
