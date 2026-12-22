"""Spectral templates shipped with the package (``astrocook/data``)."""
import functools
from pathlib import Path
from typing import Tuple

import numpy as np

DATA_DIR = Path(__file__).resolve().parent.parent / 'data'


@functools.cache
def qso_composite() -> Tuple[np.ndarray, np.ndarray]:
    """
    QSO composite spectrum, used to trace the Lyman-alpha emission when
    fitting the continuum (``Spectrum.fit_continuum(template=True)``).

    Read once from ``qso_composite.dat`` (the same file as V1).

    The composite of Stevans et al. (2014; HST/COS, below 1200 A rest,
    corrected for the H I absorption), Harris et al. (2016; BOSS,
    1130-2500 A, also corrected), Vanden Berk et al. (2001; SDSS,
    2500-3900 A) and Glikman et al. (2006; SDSS, above 3600 A), rescaled
    and rebinned to 100 km/s (``docs/templates.md``).

    Returns
    -------
    x : numpy.ndarray
        Rest-frame wavelength, in Angstrom.
    y : numpy.ndarray
        Flux of the composite, in arbitrary units.

    Both arrays are read-only, since they are shared by all the callers.
    """
    x, y = np.loadtxt(DATA_DIR / 'qso_composite.dat', unpack=True)
    x.flags.writeable = False
    y.flags.writeable = False
    return x, y
