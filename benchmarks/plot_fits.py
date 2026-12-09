"""Snapshots of the fits of the mocks of the development set (phase 7, PR
7a.1-ter): one PNG per mock, to look at what the numbers of
``validate_mocks.py --grid dev`` summarise.

Each figure has the whole spectrum on top (the flux, the true and the
estimated continuum) and below it four zooms in velocity on chosen systems,
normalised by the estimated continuum: the data, the truth (the true
transmission times the true continuum) and the model of the fit, with a
tick for each true component (orange) and each fitted one (blue), the flags
of the fitted ones abbreviated above it. The mock is that of the
benchmark (the cache of ``realistic_benchmark``), the chain that of
``validate_mocks.run_chain`` (the GUI defaults), with the z_em perturbed as
in the benchmark.

The zooms, by mock: the isolated components of the control; the crowded
systems (``crowded_*``); the fitted components flagged
``telluric_overlap`` (``telluric*``); otherwise the CIV systems with the
most true components among those with a fitted one. These snapshots found
F188 (the telluric counted twice in the A band) and a control with
saturated SiIV and MgII in the first version of 7a.1-ter.

Not a test (not collected by pytest). Usage::

    python benchmarks/plot_fits.py [--out DIR] [--names NAME ...] [--no-cache]

The figures go to ``benchmarks/.cache/fits`` by default (not in git).

``--names`` takes the names of the development set (``DEV_SET``; by
default control, crowded_r45000, crowded_r8900, telluric_column,
base_z4.5, base_z3.5_snr100).
"""
import argparse
import logging
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import realistic_benchmark as rb  # noqa: E402
import validate_mocks as vm  # noqa: E402

from astrocook.core.atomic_data import ATOM_DATA  # noqa: E402
from astrocook.mocks import continuum  # noqa: E402
from astrocook.mocks.physics import C_KMS, transitions  # noqa: E402

DEFAULT_NAMES = ("control", "crowded_r45000", "crowded_r8900", "telluric_column",
                 "base_z4.5", "base_z3.5_snr100")
#: The colours: data grey, truth orange, fit and estimated continuum blue
#: (the first two hues of the categorical palette of the dataviz guide)
C_DATA, C_TRUE, C_FIT = "#8a8a8a", "#f47230", "#257de0"
INK, INK2 = "#222222", "#6b6b6b"
#: Half the width of a zoom (km/s)
HALF_KMS = 400.0


def strongest(series):
    """The strongest line of a series (largest f lambda)."""
    return max(transitions(series), key=lambda t: ATOM_DATA[t]["f"] * ATOM_DATA[t]["wave"])


def run(case, cache_dir):
    """The mock of a case of the development set, its truth map and the
    result of the chain."""
    mock, _ = rb.build_mock(case)
    spec, tmap = rb.spectrum_and_map(mock.truth, cache_dir)
    z_used, _ = vm.z_em_perturbed(case["snr"], case["resol"], case["z_em"], case["seed"])
    _, _, fit, _ = vm.run_chain(spec.with_properties(z_em=z_used))
    return mock, tmap, fit


def _fitted(fit):
    return list(fit.systs.components) if fit.systs else []


def zoom(ax, mock, tmap, fit, series, z, title=""):
    """One zoom: the data, the truth and the fit around the strongest line
    of ``series`` at ``z``, normalised by the estimated continuum."""
    s = fit.spec
    x, y, est = s.x.value, s.y.value, s.cont.value
    model = s.model.value if s.has_aux_column("model") else est
    line = strongest(series)
    lam0 = ATOM_DATA[line]["wave"] / 10.0 * (1 + z)
    v = np.log(x / lam0) * C_KMS
    sel = np.abs(v) <= HALF_KMS
    true_t = np.interp(x[sel], tmap.x_nm, 1.0 - vm.total_depth(tmap))
    true_c = continuum(mock.truth, x[sel])
    ax.step(v[sel], y[sel] / est[sel], where="mid", color=C_DATA, lw=0.8, label="data")
    ax.plot(v[sel], true_t * true_c / est[sel], color=C_TRUE, lw=1.4, ls="--",
            label="truth")
    ax.plot(v[sel], model[sel] / est[sel], color=C_FIT, lw=1.6, label="fit")
    for c in mock.truth.components:
        vc = (c.z - z) / (1 + z) * C_KMS
        if c.series == series and abs(vc) <= HALF_KMS:
            ax.plot([vc, vc], [1.18, 1.28], color=C_TRUE, lw=1.2)
    for c in _fitted(fit):
        vc = (c.z - z) / (1 + z) * C_KMS
        if c.series == series and abs(vc) <= HALF_KMS:
            ax.plot([vc, vc], [1.05, 1.15], color=C_FIT, lw=1.6)
            if c.flags:
                ax.text(vc, 1.30, ",".join(f[:4] for f in c.flags), fontsize=6,
                        color=INK2, ha="center", rotation=90, va="bottom")
    ax.set_ylim(-0.1, 1.6)
    ax.set_xlim(-HALF_KMS, HALF_KMS)
    ax.axhline(1.0, color=INK2, lw=0.5, alpha=0.4)
    ax.set_title(title, loc="left", color=INK)
    ax.set_xlabel(f"km/s from {line.replace('_', ' ')}")


def _near(fit, series, comps, kms=50.0):
    return [f for f in _fitted(fit) if f.series == series
            and min(abs(f.z - c.z) / (1 + c.z) * C_KMS for c in comps) < kms]


def by_kind(mock, fit, kind, species="CIV", n=4):
    """The systems of a kind with a fitted component, the most true
    components first: (series, z, title)."""
    systems = sorted((s for s in rb.species_systems(mock)
                      if s["kind"] == kind and s["species"] == species),
                     key=lambda s: -len(s["components"]))
    out = []
    for s in systems:
        nf = len(_near(fit, species, s["components"]))
        if nf:
            out.append((species, s["z"], f"{kind} {species}, z {s['z']:.4f}: "
                        f"{len(s['components'])} true, {nf} fitted"))
    return out[:n]


def control_picks(mock, fit):
    out = []
    for species, n in (("CIV", 2), ("SiIV", 1), ("MgII", 1)):
        systems = [s for s in mock.systems if s["components"][0].series == species]
        for s in systems[:n]:
            c = s["components"][0]
            out.append((species, c.z, f"control {species}, log N {c.logN:.2f}, b {c.b:.1f}"))
    return out


def telluric_picks(mock, fit):
    out = []
    for c in _fitted(fit):
        if ("telluric_overlap" in (c.flags or ()) and c.series in rb.FIT_SPECIES
                and all(abs(c.z - z) / (1 + z) * C_KMS > 200 for _, z, _ in out)):
            out.append((c.series, c.z, f"{c.series} on a telluric line, z {c.z:.4f}"))
    return out


def picks(case, mock, fit):
    """The four zooms of a mock (the module)."""
    kind = case["kind"]
    if kind == "control":
        out = control_picks(mock, fit)
    elif kind == "crowded":
        out = by_kind(mock, fit, "crowded", n=3)
    elif kind.startswith("telluric"):
        out = telluric_picks(mock, fit)
    else:
        out = by_kind(mock, fit, "crowded", n=1) if case["snr"] >= 100 else []
    return (out + by_kind(mock, fit, "civ"))[:4]


def figure(case, out_dir, cache_dir=rb.CACHE_DIR):
    """The figure of one case of the development set, written as
    ``fit_<name>.png`` in ``out_dir``; returns its path."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlesize": 9})
    mock, tmap, fit = run(case, cache_dir)
    fig = plt.figure(figsize=(11, 7.2), constrained_layout=True)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.1, 1.1])
    ax = fig.add_subplot(gs[0, :])
    s = fit.spec
    x = s.x.value
    ax.plot(x, s.y.value, color=C_DATA, lw=0.3, label="data")
    ax.plot(x, continuum(mock.truth, x), color=C_TRUE, lw=1.2, ls="--",
            label="true continuum")
    ax.plot(x, s.cont.value, color=C_FIT, lw=1.2, label="estimated continuum")
    top = np.nanpercentile(s.y.value, 99.5)
    ax.set_ylim(-0.1 * top, 1.15 * top)
    ax.set_xlabel("wavelength (nm)")
    ax.set_ylabel("flux")
    ax.legend(loc="upper right", frameon=False, ncol=3, fontsize=8)
    ax.set_title(f"{case['name']}: z_em {case['z_em']}, R {int(case['resol'])}, S/N "
                 f"{int(case['snr'])}", loc="left", color=INK)
    ax.set_title("zooms: ticks orange = true components, blue = fitted (flags "
                 "abbreviated above)", loc="right", color=INK2, fontsize=8)
    for k, (series, z, title) in enumerate(picks(case, mock, fit)):
        a = fig.add_subplot(gs[1 + k // 2, k % 2])
        zoom(a, mock, tmap, fit, series, z, title=title)
        if k == 0:
            a.legend(loc="lower left", frameon=False, ncol=3, fontsize=7)
        if k % 2 == 0:
            a.set_ylabel("flux / est. continuum")
    path = Path(out_dir) / f"fit_{case['name']}.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=110)
    plt.close(fig)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    names = [c["name"] for c in rb.DEV_SET]
    parser.add_argument("--out", default=str(rb.CACHE_DIR.parent / "fits"),
                        help="the folder of the PNG files (default benchmarks/.cache/fits, "
                             "not in git)")
    parser.add_argument("--names", nargs="*", default=list(DEFAULT_NAMES), choices=names,
                        help="the mocks of the development set to draw")
    parser.add_argument("--no-cache", action="store_true",
                        help="the mocks made again, not cached")
    args = parser.parse_args()
    logging.disable(logging.WARNING)
    cache = None if args.no_cache else rb.CACHE_DIR
    for name in args.names:
        case = next(c for c in rb.DEV_SET if c["name"] == name)
        print(figure(case, args.out, cache))


if __name__ == "__main__":
    main()
