"""Readers of published lists of absorption components (phase 7, PR 7a.3).

:func:`read_dodorico2010` makes a :class:`~astrocook.core.system_list.SystemList`
from a list of CIV components in the format of D'Odorico et al. (2010,
MNRAS 401, 2715), as provided by the authors: one component per line, seven
columns separated by blanks,

====  =====================================================  =========
col   quantity                                               unit
====  =====================================================  =========
1     z of the component
2     observed wavelength of CIV 1548 (vacuum)               Angstrom
3     its uncertainty                                        Angstrom
4     log N                                                  cm^-2
5     its uncertainty
6     b                                                      km/s
7     its uncertainty                                        km/s
====  =====================================================  =========

The redshift is taken from column 1; its uncertainty from column 3, as
sigma_lambda / lambda_rest (in the lists the wavelength of column 2 is
(1 + z) times 1548.204 Angstrom, the rest wavelength of the paper, within
0.01 Angstrom; 1548.2049 in Astrocook, 0.2 km/s apart). Blank lines and lines starting with
``#`` are skipped. The components are a model of the CIV only: the SiIV,
the other ions and the H I of the same systems are not in these lists.
"""
from __future__ import annotations

import numpy as np

from astrocook.core.atomic_data import ATOM_DATA
from astrocook.core.structures import ComponentData, SystemListData
from astrocook.core.system_list import SystemList

#: The source of the lists read by :func:`read_dodorico2010`, written in the
#: metadata of the system list.
DODORICO2010 = "D'Odorico et al. 2010, MNRAS 401, 2715"


def read_dodorico2010(path: str) -> SystemList:
    """The CIV components of a list of D'Odorico et al. (2010) (format in
    the docstring of the module), in the order of the file."""
    rows = []
    with open(path, encoding="utf-8") as f:
        for n, line in enumerate(f, start=1):
            text = line.strip()
            if not text or text.startswith("#"):
                continue
            fields = text.split()
            if len(fields) != 7:
                raise ValueError(f"{path}, line {n}: expected 7 columns, found {len(fields)}")
            rows.append([float(v) for v in fields])
    data = np.array(rows, dtype=float).reshape(-1, 7)
    rest_aa = ATOM_DATA["CIV_1548"]["wave"]  # Angstrom
    comps = [ComponentData(id=i + 1, z=z, dz=dlam / rest_aa, logN=logn, dlogN=dlogn,
                           b=b, db=db, series="CIV")
             for i, (z, _lam, dlam, logn, dlogn, b, db) in enumerate(data)]
    return SystemList(SystemListData(components=comps,
                                     meta={"source": DODORICO2010, "file": str(path)}))
