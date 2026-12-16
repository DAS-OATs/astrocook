"""The strong absorbers found before step 1 (phase 7, PR 7e.4,
``astrocook.fitting.strong_absorbers``): the damped components (their
profile, the search, the span without knots, the first pass with them) and
the BAL regions (the search by the criterion of Weymann et al., the mask)."""
import math

import numpy as np
import pytest

from astrocook.fitting import first_pass as fp
from astrocook.fitting import strong_absorbers as sa
from astrocook.mocks import MockComponent, MockTruth, generate
from astrocook.mocks.physics import C_KMS, LYMAN_SERIES
from astrocook.mocks.truth import BALTrough


def test_damped_span_grows_with_the_column():
    """The span of a damped Ly-a (the wing above 1 per cent) widens with
    the column as N^(1/2): about +-1600 km/s at log N 19, +-5100 at 20."""
    x = np.exp(np.linspace(np.log(470.0), np.log(530.0), 60000))
    z = 500.0 / 121.567 - 1.0
    half = {}
    for logn in (19.0, 20.0):
        m = sa.damped_mask(x, [[z, logn, 20.0]], 0.01)
        (i0, i1), = [iv for iv in sa.intervals(m) if x[iv[0]] < 500.0 < x[iv[1]]]
        half[logn] = C_KMS * math.log(x[i1] / x[i0]) / 2
    assert half[19.0] == pytest.approx(1600.0, rel=0.1)
    assert half[20.0] == pytest.approx(5100.0, rel=0.1)
    assert half[20.0] / half[19.0] == pytest.approx(math.sqrt(10.0), rel=0.05)


def test_damped_tau_has_the_lyman_series():
    """The optical depth of a damped component holds its Ly-b too."""
    z = 3.0
    lyb = 102.572 * (1 + z) * 10.0
    tau = sa.damped_tau(np.array([lyb]), [[z, 20.0, 20.0]])
    assert tau[0] > 100.0
    assert "Ly_b" in sa.LYMAN_LINES and len(sa.LYMAN_LINES) == len(LYMAN_SERIES.split(","))


def test_intervals():
    assert sa.intervals(np.array([0, 1, 1, 0, 1], bool)) == [(1, 2), (4, 4)]
    assert sa.intervals(np.zeros(3, bool)) == []


def test_spline_without_knots_in_the_excluded_intervals():
    x = np.exp(np.linspace(np.log(480.0), np.log(560.0), 20000))
    v = C_KMS * np.log(x / x[0])
    full = fp.GlobalSpline(x, 3.5)
    lo, hi = 10000.0, 22000.0
    cut = fp.GlobalSpline(x, 3.5, exclude=[(lo, hi)])
    assert np.any((full.inner > lo) & (full.inner < hi))
    assert not np.any((cut.inner > lo) & (cut.inner < hi))
    assert cut.inner[0] == 0.0 and cut.inner[-1] == pytest.approx(v[-1])
    assert cut.n < full.n


def _dla_mock(seed=2):
    """A DLA in a sparse forest at z_em 3.5, R 8900, S/N 30."""
    rng = np.random.default_rng(seed)
    lo, hi = 480.0, 520.0
    zs = rng.uniform(lo / 121.567 - 1, hi / 121.567 - 1, 40)
    comps = [MockComponent("Ly_a", float(z), float(rng.uniform(12.8, 14.0)),
                           float(rng.uniform(20.0, 35.0))) for z in zs]
    comps.append(MockComponent(LYMAN_SERIES, 500.0 / 121.567 - 1.0, 20.4, 20.0))
    truth = MockTruth(components=comps, lam_min_nm=lo, lam_max_nm=hi, dv_kms=8.0,
                      resol=8900.0, snr=30.0, z_em=3.5, seed=seed, oversample=3)
    return truth, generate(truth)


def test_find_damped_on_a_mock():
    """The DLA of the mock found from its black core, its column within
    0.15 dex, and nothing else (the forest lines are narrow)."""
    truth, spec = _dla_mock()
    x, y, dy = spec.x.value, spec.y.value, spec.dy.value
    good = np.isfinite(y) & (dy > 0)
    sp = fp.GlobalSpline(x, truth.z_em)
    sp.start(y, dy, good)
    found, seeds = sa.find_damped(x, spec.xmin.value, spec.xmax.value, y, dy, truth.resol,
                                  truth.z_em, sp(), good, sa.DampedOptions())
    assert len(found) == 1
    z, logn, _b = found[0]
    z_true = 500.0 / 121.567 - 1.0
    assert abs(z - z_true) / (1 + z_true) * C_KMS < 50.0
    assert logn == pytest.approx(20.4, abs=0.15)
    assert any(s.get("accepted") for s in seeds)
    # Given, no search
    known, rec = sa.find_damped(x, spec.xmin.value, spec.xmax.value, y, dy, truth.resol,
                                truth.z_em, sp(), good,
                                sa.DampedOptions(known=((z_true, 20.4, 20.0),)))
    assert known == [[z_true, 20.4, 20.0]] and rec == [dict(known=True)]


def test_first_pass_with_damped():
    """Off: nothing changes (the default); on: the DLA in the model, no knot
    in its span, its column refitted near the truth, the region ``dla``
    recorded, and no free line at the cap of the column."""
    truth, spec = _dla_mock()
    args = (spec.x.value, spec.xmin.value, spec.xmax.value, spec.y.value, spec.dy.value,
            truth.resol, truth.z_em)
    off = fp.first_pass_arrays(*args)
    assert off.strong is None and len(off.damped) == 0 and off.regions == []
    on = fp.first_pass_arrays(*args, damped=sa.DampedOptions())
    assert len(on.damped) == 1
    assert on.damped[0, 1] == pytest.approx(20.4, abs=0.1)
    assert np.isfinite(on.damped_errors[0, 1])
    (reg,) = on.regions
    assert reg["kind"] == "dla" and reg["lam_lo"] < 500.0 < reg["lam_hi"]
    assert on.strong is not None and len(on.strong["refit"]) == 1
    assert on.n_at_cap == 0
    cont = spec.get_column("cont").value
    inner = (spec.x.value > 482.0) & (spec.x.value < 518.0)
    assert np.median(np.abs(on.cont[inner] / cont[inner] - 1)) < 0.03


def test_find_bal_regions():
    """A trough of CIV below 0.9 over 4000 km/s: found by the criterion,
    its velocities within the edges, the regions of every ion marked;
    a shallower one (above 0.9) or a narrower one (under 2000 km/s) not."""
    z_em = 2.5
    x = np.exp(np.linspace(np.log(400.0), np.log(560.0), 40000))
    cont = np.ones_like(x)
    v_civ = C_KMS * np.log(154.9 * (1 + z_em) / x)
    rng = np.random.default_rng(0)
    dy = np.full_like(x, 0.02)

    def trough(v0, v1, depth):
        return np.where((v_civ > v0) & (v_civ < v1), depth, 0.0)
    opts = sa.BALOptions()
    for v0, v1, depth, n in ((6000.0, 10000.0, 0.3, 1), (6000.0, 10000.0, 0.05, 0),
                             (6000.0, 7500.0, 0.3, 0)):
        y = cont * (1 - trough(v0, v1, depth)) + dy * rng.standard_normal(len(x))
        ranges, regions = sa.find_bal_regions(x, y, dy, z_em, np.ones(len(x), bool), opts, cont)
        assert len(ranges) == n
        if n:
            lo, hi = ranges[0]
            assert v0 - 300.0 < lo < v0 + 300.0 and v1 - 300.0 < hi < v1 + 300.0
            assert {r["ion"] for r in regions} >= {"CIV", "SiIV", "NV", "Ly_a"}
            m = sa.region_mask(x, regions)
            assert m[np.argmin(np.abs(v_civ - 8000.0))]


def test_first_pass_with_bal_known():
    """A BAL given: its pixels masked (no line, the model undefined there),
    the regions recorded; the troughs in the truth of a mock."""
    trough = BALTrough(5000.0, 9000.0, 0.5)
    truth = MockTruth(components=[MockComponent("CIV", 3.0, 13.5, 10.0)], lam_min_nm=600.0,
                      lam_max_nm=700.0, dv_kms=6.0, resol=8900.0, snr=50.0, z_em=3.5, seed=1,
                      oversample=3, bal_troughs=[trough])
    spec = generate(truth)
    x = spec.x.value
    r = fp.first_pass_arrays(x, spec.xmin.value, spec.xmax.value, spec.y.value, spec.dy.value,
                             truth.resol, truth.z_em,
                             bal=sa.BALOptions(known=((5000.0, 9000.0),)))
    bal = [g for g in r.regions if g["kind"] == "bal"]
    assert {g["ion"] for g in bal} == {"CIV", "SiIV"}
    m = sa.region_mask(x, bal)
    assert m.sum() > 100
    assert np.all(np.isnan(r.model[m]))
    lam = r.lam_nm
    assert not np.any(sa.region_mask(lam, bal))
    cont = spec.get_column("cont").value
    assert np.median(np.abs(r.cont[m] / cont[m] - 1)) < 0.02
