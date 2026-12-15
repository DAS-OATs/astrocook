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


# --- chi2 and BIC per absorber (PR 7a.7) -------------------------------

class _Q:
    def __init__(self, v):
        self.value = np.asarray(v, float)

    def to_value(self, unit):
        return self.value


class _Spec:
    """The columns that ``absorber_chi2`` reads, on synthetic pixels."""

    def __init__(self, comps, spike=None, seed=3):
        xmin = np.geomspace(600.0, 650.0, 6001)[:-1]
        xmax = np.geomspace(600.0, 650.0, 6001)[1:]
        self.cols = dict(xmin=xmin, xmax=xmax, x=0.5 * (xmin + xmax),
                         resol=np.full(len(xmin), 45000.0), cont=np.ones(len(xmin)))
        t = rbr.civ_transmission(xmin, xmax, self.cols["resol"], comps)
        self.cols["dy"] = np.full(len(xmin), 0.02)
        y = t + np.random.default_rng(seed).normal(0, 0.02, len(t))
        if spike is not None:
            y[spike] -= 0.5
        self.cols["y"] = y
        self.x, self.xmin, self.xmax = _Q(self.cols["x"]), _Q(xmin), _Q(xmax)
        self.y, self.dy = _Q(y), _Q(self.cols["dy"])

    def get_column(self, name):
        return _Q(self.cols[name])


def _comps(z, logn, b):
    return [dict(z=zz, logN=n, b=bb) for zz, n, bb in zip(z, logn, b, strict=True)]


def _as_list(comps):
    return {k: np.array([c[k] for c in comps], float) for k in ("z", "logN", "b")}


def test_group_redshifts():
    z = np.array([2.0, 2.0002, 2.5, 2.0001])
    assert sorted(sorted(g) for g in rbr.group_redshifts(z)) == [[0, 1, 3], [2]]
    assert rbr.group_redshifts([]) == []


def test_absorber_chi2_prefers_the_true_decomposition():
    z1 = 3.0
    truth = _comps([z1, z1 + 0.0004], [14.0, 13.6], [8.0, 12.0])
    one = _comps([z1 + 0.0002], [14.2], [25.0])
    other = _comps([3.1], [13.5], [10.0])       # an absorber only the chain has
    spec = _Spec(truth + _comps([3.1], [13.5], [10.0]))
    out = rbr.absorber_chi2(spec, _as_list(truth), _as_list(one + other), (2.9, 3.2))
    assert len(out) == 2
    a = next(r for r in out if r["n_pub"] and r["n_fit"] and r["z"] < 3.05)
    assert (a["n_pub"], a["n_fit"]) == (2, 1)
    assert a["chi2_pub"] / a["n_pix"] == pytest.approx(1.0, abs=0.3)
    assert a["chi2_fit"] > 3 * a["chi2_pub"]
    assert a["bic_pub"] < a["bic_fit"]
    assert a["logN_pub"] == pytest.approx(np.log10(10 ** 14 + 10 ** 13.6))
    f = next(r for r in out if r["n_fit"] and not r["n_pub"])
    assert f["logN_pub"] is None and f["chi2_none"] > f["chi2_fit"]


def test_absorber_chi2_keeps_apart_the_pixels_neither_explains():
    truth = _comps([3.0], [14.0], [8.0])
    base = _Spec(truth)
    i = int(np.argmin(np.abs(base.cols["x"] - 154.8204 * 4.0)))   # on the line
    spec = _Spec(truth, spike=slice(i - 1, i))
    a = rbr.absorber_chi2(spec, _as_list(truth), _as_list(truth), (2.9, 3.1))[0]
    assert a["n_unexplained"] >= 1
    assert a["chi2_pub"] > a["c2_pub"] + 100          # the spike is in chi2, not in c2
    assert a["c2_pub"] / (a["n_pix"] - a["n_unexplained"]) < 1.5
    assert a["bic_pub"] == pytest.approx(a["bic_fit"])  # same list, same BIC


def test_absorber_chi2_only_on_the_path():
    truth = _comps([3.0], [14.0], [8.0])
    assert rbr.absorber_chi2(_Spec(truth), _as_list(truth), _as_list(truth), (3.2, 3.4)) == []


def test_summarize_absorbers_counts_and_bounds():
    def ab(npub, nfit, dbic, n=100, unexpl=0):
        return dict(n_pix=n, n_unexplained=unexpl, n_pub=npub, n_fit=nfit, logN_pub=13.0,
                    logN_fit=13.1, chi2_pub=100.0, chi2_fit=120.0, c2_pub=100.0, c2_fit=120.0,
                    bic_pub=0.0, bic_fit=dbic)
    recs = [dict(absorber_fit=[ab(2, 1, 40.0), ab(1, 1, 3.0), ab(0, 1, 0.0), ab(2, 0, 0.0)],
                 bounds=dict(n_components=10, b_upper=2, b_lower=0, logN_high=1)),
            dict(absorber_fit=[ab(1, 2, -30.0, unexpl=10)],
                 bounds=dict(n_components=5, b_upper=1, b_lower=1, logN_high=0))]
    s = rbr.summarize_absorbers(recs)
    assert (s["n_absorbers"], s["n_both"], s["n_pub_only"], s["n_fit_only"]) == (5, 3, 1, 1)
    assert (s["n_pub_better"], s["n_tie"], s["n_fit_better"]) == (1, 1, 1)
    assert s["frac_unexplained"] == pytest.approx(10 / 300)
    assert s["chi2_pix_pub"] == pytest.approx(300 / 290)
    assert s["bounds"] == dict(n_components=15, b_upper=3, b_lower=1, logN_high=1)
    assert rbr.summarize_absorbers([dict()]) is None
