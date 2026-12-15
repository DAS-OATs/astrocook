"""The measures of the benchmark on the real spectra (PR 7a.4), on
synthetic lists: the data of the benchmark are private."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "benchmarks"))

import real_benchmark as rbr  # noqa: E402


def _list(z, logn, b=None):
    z = np.asarray(z, float)
    n = len(z)
    return dict(z=z, logN=np.asarray(logn, float), dlogN=np.full(n, 0.05),
                b=np.asarray(b if b is not None else [10.0] * n, float), db=np.full(n, 1.0))


def test_civ_path():
    lo, hi = rbr.civ_path(3.0)
    assert lo == pytest.approx(121.567 * 4 / 154.8204 - 1)
    assert hi == pytest.approx(4 * (1 - 5000 / rbr.C_KMS) - 1)


def test_civ_path_of_the_table():
    obj = {"z_min_civ": "2.770", "z_max_civ": "3.400"}
    assert rbr.civ_path(3.787, obj) == (2.770, 3.400)
    assert rbr.civ_path(3.0, {"z_min_civ": "", "z_max_civ": ""}) == rbr.civ_path(3.0)


def test_omega_civ_range_and_scale():
    dx = 2.0
    one = rbr.omega_civ([14.0], dx)
    # Omega_CIV = 8 pi G m_C N / (3 c H0 dX), H0 70 km/s/Mpc: 8.20e-9 for
    # N 1e14, dX 2 (by hand: 3.346e-15 / 4.081e-7)
    assert one == pytest.approx(8.20e-9, rel=0.002)
    assert rbr.omega_civ([14.0, 11.0, 16.0], dx) == pytest.approx(one)
    assert rbr.omega_civ([14.0, 14.0], 2 * dx) == pytest.approx(one)


def test_absorption_distance():
    # dX/dz = (1+z)^2 / E(z): 1.92 at z = 1 (Omega_m 0.3)
    assert rbr.absorption_distance(1.0, 1.001) / 0.001 == pytest.approx(
        4 / np.sqrt(0.3 * 8 + 0.7), rel=1e-3)


def test_match_one_to_one_closest_first():
    dz = 10.0 / rbr.C_KMS * 3.0  # 10 km/s at z = 2
    pairs = rbr.match([2.0, 2.0 + dz], [2.0 + dz])
    assert pairs == [(1, 0)]
    assert rbr.match([2.0], [2.0 + 3 * dz]) == []


def test_absorbers_total_columns():
    dz = 30.0 / rbr.C_KMS * 3.0
    groups = rbr.absorbers(_list([2.0, 2.0 + dz, 2.1], [13.0, 13.0, 12.0]),
                           _list([2.0 + dz / 2], [13.2]))
    assert len(groups) == 2
    assert groups[0]["pub"] == pytest.approx(13.0 + np.log10(2))
    assert groups[0]["fit"] == pytest.approx(13.2)
    assert groups[1]["fit"] is None


def test_compare_civ_counts_path_and_coverage():
    pub = _list([1.0, 2.0, 2.1, 2.2], [13.0, 12.2, 13.6, 12.7])
    fit = _list([2.0, 2.1, 2.3], [12.3, 13.5, 12.8])
    cov = np.array([True, True, True, False])
    res = rbr.compare_civ(pub, fit, (1.5, 2.5), cov)
    assert (res["n_pub"], res["n_uncovered"], res["n_fit"], res["n_match"]) == (2, 1, 3, 2)
    comp = {b["bin"]: (b["hit"], b["n"]) for b in res["completeness"]}
    assert comp["12.0-12.5"] == (1, 1) and comp["13.5-"] == (1, 1)
    pur = {b["bin"]: (b["hit"], b["n"]) for b in res["purity"]}
    assert pur["12.5-13.0"] == (0, 1)
    assert res["dlogN"] == pytest.approx([0.1, -0.1])
    summary = rbr.summarize([dict(civ=res), dict(civ=res)])
    assert summary["n_pub"] == 4 and summary["completeness"][1]["frac"] == 1.0
    assert summary["omega_fit"] / summary["omega_pub"] == pytest.approx(
        (10**12.3 + 10**13.5 + 10**12.8) / (10**12.2 + 10**13.6))


def test_test_split_is_blind(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["real_benchmark.py", "--split", "test"])
    with pytest.raises(SystemExit, match="blind"):
        rbr.main()
