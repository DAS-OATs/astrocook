"""The development set, the grid ``realistic`` and their metrics
(benchmarks/realistic_benchmark.py, phase 7, PR 7a.1-ter): the sets, the
cases of the builder, and the metrics on cases with a known answer."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "benchmarks"))

import realistic_benchmark as rb  # noqa: E402
import validate_mocks as vm  # noqa: E402

from astrocook.core.structures import ComponentData  # noqa: E402
from astrocook.mocks import MockComponent, MockTruth  # noqa: E402
from astrocook.mocks.physics import C_KMS  # noqa: E402
from astrocook.mocks.systems import tau0_weak_line  # noqa: E402
from astrocook.mocks.truthmap import CATEGORIES, TruthMap  # noqa: E402


def _z_offset(z, dv_kms):
    return z + dv_kms / C_KMS * (1 + z)


def _fit(series, z, logN=13.0, b=10.0, flags=(), dz=1e-5, dlogN=0.05, db=0.5):
    return ComponentData(id=1, z=z, dz=dz, logN=logN, dlogN=dlogN, b=b, db=db,
                         series=series, chi2=1.0, flags=flags)


def _tmap(x, **depths):
    depth = {c: np.zeros(len(x)) for c in CATEGORIES}
    depth.update({k: np.asarray(v, dtype=float) for k, v in depths.items()})
    return TruthMap(np.asarray(x, dtype=float), depth)


# --- The sets ---------------------------------------------------------------

def test_dev_set():
    """16 mocks, the cases of the plan, unique names."""
    names = [c["name"] for c in rb.DEV_SET]
    assert len(names) == 16 and len(set(names)) == 16
    kinds = {c["kind"] for c in rb.DEV_SET}
    assert kinds == {"base", *rb.CASES} - {"combined"}
    base = {(c["z_em"], c["resol"], c["snr"]) for c in rb.DEV_SET if c["kind"] == "base"}
    assert {(2.5, 45000.0, 30.0), (3.5, 45000.0, 100.0), (4.5, 45000.0, 30.0),
            (3.5, 8900.0, 30.0), (3.5, 45000.0, 10.0)} == base
    assert {c["resol"] for c in rb.DEV_SET if c["kind"] == "crowded"} == {8900.0, 45000.0}
    assert sum(c.get("error_scale", 1.0) != 1.0 for c in rb.DEV_SET) == 1


def test_realistic_grid_covers_full_and_robustness():
    """The axes of ``full`` and the cases of ``robustness``."""
    points = rb.realistic_points()
    assert len(points) == 134
    assert len({p["name"] for p in points}) == len(points)
    base = [p for p in points if p["kind"] == "base"]
    full = vm.GRIDS["full"]
    for axis in ("snr", "resol", "z_em"):
        assert {p[axis] for p in base} == set(full[axis])
    covered = {"dla": "dla", "subdla": "subdla_lls", "bal": "bal", "emission": "emission",
               "telluric": "telluric", "proximity": "proximity", "combined": "combined"}
    assert set(covered) == set(vm.ROBUSTNESS_CASES)
    assert set(covered.values()) <= {p["kind"] for p in points}
    assert vm.grid_points("realistic", cases=["bal"]) == [p for p in points
                                                          if p["kind"] == "bal"]


def test_frozen_grids_unchanged():
    """``full`` and ``robustness`` keep their points (their reference is
    frozen)."""
    assert len(vm.grid_points("full")) == 135
    assert len(vm.grid_points("robustness")) == 252
    assert set(vm.FROZEN_GRIDS) == {"full", "robustness"}


# --- The cases --------------------------------------------------------------

def _case(kind, **kw):
    return dict(rb._case(kind, kind, kw.pop("z_em", 3.5), kw.pop("resol", 45000.0),
                         kw.pop("snr", 30.0)), **kw)


def test_cases_share_the_base_absorbers():
    base, _ = rb.build_mock(_case("base"))
    for kind in ("dla", "telluric", "bal", "emission"):
        mock, _ = rb.build_mock(_case(kind))
        comps = {(c.series, c.z, c.logN) for c in mock.truth.components}
        assert {(c.series, c.z, c.logN) for c in base.truth.components} <= comps


def test_case_additions():
    base, _ = rb.build_mock(_case("base"))
    n_damped = sum(s["kind"] == "damped" for s in base.systems)
    dla, _ = rb.build_mock(_case("dla"))
    new = [s for s in dla.systems if s["kind"] == "damped"]
    assert len(new) == n_damped + 1 and new[-1]["logN_HI"] >= 20.3
    crowded, _ = rb.build_mock(_case("crowded"))
    assert sum(s["kind"] == "crowded" for s in crowded.systems) == 3
    tell, _ = rb.build_mock(_case("telluric_column"))
    assert tell.truth.telluric_exposures.column
    assert not rb.build_mock(_case("telluric"))[0].truth.telluric_exposures.column
    prox, extra = rb.build_mock(_case("proximity"))
    assert prox.truth.proximity_kms and len(extra["associated"]) == 2
    bal, _ = rb.build_mock(_case("bal"))
    assert 0.2 <= bal.truth.bal_troughs[0].tau_max <= 0.6
    em, _ = rb.build_mock(_case("emission", z_em=2.5))
    civ = [e for e in em.truth.emission_lines if abs(e.rest_nm - 154.9) < 0.1][0]
    assert -3000.0 <= civ.shift_kms <= -1000.0
    for kind in ("base", "dla"):
        mock, _ = rb.build_mock(_case(kind))
        assert mock.truth.noise_model.arm_gaps_nm == rb.ARM_GAPS_NM
    with pytest.raises(ValueError):
        rb.build_mock(_case("nothing"))


def test_forest_metals_have_lines_in_the_forest():
    mock, _ = rb.build_mock(_case("forest_metals"))
    lya = rb.LYA_NM * (1 + mock.truth.z_em)
    added = mock.systems[-3:]
    for s in added:
        waves = [w for c in s["components"] for w in rb._line_waves_nm(c)]
        assert any(w < lya for w in waves)
        civ = [c for c in s["components"] if c.series == "CIV"]
        assert all(1548.2 / 10 * (1 + c.z) > lya for c in civ)


def test_control_is_isolated():
    """The metal components of the control are isolated by the truth."""
    mock, _ = rb.build_mock(_case("control"))
    metals = [c for c in mock.truth.components if not c.series.startswith("Ly")]
    assert len(metals) == 22
    assert {c.series for c in metals} == {"CIV", "SiIV", "MgII"}
    x = np.linspace(mock.truth.lam_min_nm, mock.truth.lam_max_nm, 2000)
    assert all(rb.isolated_components(mock.truth, _tmap(x), metals))
    # Unsaturated, as the flag ``saturated`` defines it
    assert max(tau0_weak_line(c) for c in metals) < 3.0


def test_species_systems():
    mock, _ = rb.build_mock(_case("crowded"))
    systems = rb.species_systems(mock)
    assert all(s["species"] in rb.FIT_SPECIES for s in systems)
    assert all(c.series == s["species"] for s in systems for c in s["components"])
    assert sum(s["kind"] == "crowded" and s["species"] == "CIV" for s in systems) == 3


# --- The cache --------------------------------------------------------------

def test_cache(tmp_path):
    truth = MockTruth([MockComponent("CIV", 2.0, 13.0, 10.0)], 460.0, 470.0, 3.0,
                      z_em=2.5, seed=1)
    spec, tmap = rb.spectrum_and_map(truth, tmp_path)
    assert len(list(tmp_path.glob("*.pkl"))) == 1
    spec2, tmap2 = rb.spectrum_and_map(truth, tmp_path)
    assert np.array_equal(spec.y.value, spec2.y.value)
    assert np.array_equal(tmap.depth["metal"], tmap2.depth["metal"])
    other = MockTruth([MockComponent("CIV", 2.0, 13.5, 10.0)], 460.0, 470.0, 3.0,
                      z_em=2.5, seed=1)
    assert rb.cache_key(other) != rb.cache_key(truth)


# --- The metrics ------------------------------------------------------------

def _truth(comps):
    return MockTruth(comps, 440.0, 480.0, 2.6, resol=45000.0, snr=30.0, z_em=2.5)


def test_isolated_components():
    a = MockComponent("CIV", 1.9, 13.0, 10.0)
    near = MockComponent("CIV", _z_offset(1.9, 15.0), 13.0, 10.0)
    far = MockComponent("CIV", _z_offset(1.9, 2000.0), 13.0, 10.0)
    x = np.linspace(440.0, 480.0, 4000)
    assert rb.isolated_components(_truth([a, far]), _tmap(x), [a, far]) == [True, True]
    assert rb.isolated_components(_truth([a, near]), _tmap(x), [a]) == [False]
    # No line in the window: not isolated (not measured)
    out = MockComponent("CIV", 1.5, 13.0, 10.0)
    assert rb.isolated_components(_truth([out]), _tmap(x), [out]) == [False]
    # A telluric line on the CIV 1548 line
    lam = 154.8204 * 2.9
    tell = np.where(np.abs(x - lam) < 0.01, 0.2, 0.0)
    assert rb.isolated_components(_truth([a]), _tmap(x, telluric=tell), [a]) == [False]


def test_isolated_pulls():
    true = [MockComponent("CIV", 2.0, 13.0, 10.0), MockComponent("CIV", 2.1, 13.0, 10.0)]
    fitted = [_fit("CIV", 2.0, logN=13.1, dlogN=0.05), _fit("CIV", 2.1, logN=13.5)]
    pulls = rb.isolated_pulls(fitted, true, [True, False], [(0, 0), (1, 1)])
    assert pulls["logN"] == [pytest.approx(2.0)]


def test_decomposition():
    z0 = 2.0
    true = [MockComponent("CIV", _z_offset(z0, v), 13.0, 8.0) for v in (-30, 0, 30)]
    system = dict(species="CIV", kind="crowded", components=true)
    merged = [_fit("CIV", z0)]
    d = rb.decomposition(system, merged, 20.0, True)
    assert (d["n_true"], d["n_fitted"], d["n_merges"], d["n_splits"]) == (3, 1, 1, 0)
    split = [_fit("CIV", _z_offset(z0, v)) for v in (-35, -25, 0, 30)]
    d = rb.decomposition(system, split, 20.0)
    assert (d["n_fitted"], d["n_merges"], d["n_splits"]) == (4, 0, 1)
    d = rb.decomposition(system, [_fit("SiIV", z0)], 20.0)
    assert d["n_fitted"] == 0


def test_telluric_confusion():
    x = np.linspace(440.0, 480.0, 8000)
    z_on, z_off = 1.9, 1.95
    lam = 154.8204 * (1 + z_on)
    tell = np.where(np.abs(x - lam) < 0.005, 0.3, 0.0)
    tmap = _tmap(x, telluric=tell)
    fitted = [_fit("CIV", z_on, flags=("telluric_overlap",)), _fit("CIV", z_off),
              _fit("CIV", z_on), _fit("CIV", z_off, flags=("telluric_overlap",))]
    assert rb.telluric_confusion(fitted, tmap, 45000.0) == dict(tp=1, fp=1, fn=1, tn=1)
    assert rb.telluric_confusion(fitted, _tmap(x), 45000.0) is None


def test_saturation():
    true = [MockComponent("CIV", 2.0, 15.0, 5.0), MockComponent("CIV", 2.1, 12.5, 10.0)]
    fitted = [_fit("CIV", 2.0, flags=("saturated",)), _fit("CIV", 2.1, flags=("saturated",))]
    s = rb.saturation(true, fitted, [(0, 0), (1, 1)])
    assert (s["n_true_saturated"], s["n_flagged"]) == (1, 2)
    assert s["matched"] == dict(tp=1, fp=1, fn=0, tn=0)


class _Col:
    def __init__(self, v):
        self.value = np.asarray(v, dtype=float)


class _Spec:
    def __init__(self, x, y, cont):
        self.x, self.y, self.cont = _Col(x), _Col(y), _Col(cont)


def test_forest_transmission_and_continuum():
    z_em = 3.0
    truth = MockTruth([], 98.0 * 4, 170.0 * 4, 2.6, z_em=z_em)
    x = np.linspace(400.0, 490.0, 20000)
    tmap = _tmap(x, forest=np.full(len(x), 0.3))
    spec = _Spec(x, np.full(len(x), 0.7), np.ones(len(x)))
    bins = rb.forest_transmission(truth, tmap, spec)
    assert bins and all(b["t_true"] == pytest.approx(0.7) for b in bins)
    assert all(b["t_est"] == pytest.approx(0.7) for b in bins)
    assert all(rb.LYB_NM * 4 / rb.LYA_NM - 1 - 0.25 <= b["z"] <= z_em for b in bins)
    fc = rb.forest_continuum(truth, spec, np.full(len(x), 1.25))
    assert fc["bias"] == pytest.approx(-0.2) and fc["scatter"] == pytest.approx(0.0)


def test_column_by_flag():
    rec = {"fit": {"systems": [
        dict(fit_logN=13.1, true_logN=13.0, dlogN=0.1, measurement_flags=[]),
        dict(fit_logN=13.0, true_logN=13.5, dlogN=0.1, measurement_flags=["saturated"]),
        dict(fit_logN=None, true_logN=13.5, dlogN=None, measurement_flags=[])]}}
    out = rb.column_by_flag([rec], vm._stats)
    assert out["none"]["pull"]["median"] == pytest.approx(1.0)
    assert out["saturated"]["diff"]["median"] == pytest.approx(-0.5)


def test_match_components_is_closest_first():
    true = [MockComponent("CIV", 2.0, 13.0, 10.0)]
    fitted = [_fit("CIV", _z_offset(2.0, 10.0)), _fit("CIV", _z_offset(2.0, 3.0)),
              _fit("SiIV", 2.0)]
    assert vm.match_components(fitted, true) == [(1, 0)]


# --- The snapshots of the fits (benchmarks/plot_fits.py) --------------------

def test_plot_fits_control(tmp_path):
    """The figure of the control: one PNG, four zooms on the control
    components."""
    import logging

    import plot_fits
    case = next(c for c in rb.DEV_SET if c["name"] == "control")
    logging.disable(logging.WARNING)
    try:
        path = plot_fits.figure(case, tmp_path / "fits", cache_dir=tmp_path / "cache")
    finally:
        logging.disable(logging.NOTSET)
    assert path.name == "fit_control.png" and path.stat().st_size > 10000
    mock, _, fit = plot_fits.run(case, tmp_path / "cache")
    zooms = plot_fits.picks(case, mock, fit)
    assert len(zooms) == 4 and all(t.startswith("control") for _, _, t in zooms)
