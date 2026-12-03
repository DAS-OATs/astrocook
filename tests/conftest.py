"""Shared pytest configuration and fixtures.

Numerical snapshots
-------------------
The ``snapshot`` fixture compares the output of the current code with
reference arrays stored in ``tests/snapshots/<name>.npz``. These are
characterization tests: they record what the code does now, not what is
correct, and catch unintended numerical changes during refactoring.

Reference files are never written automatically. To create or update them
after an intended change, run::

    pytest --update-snapshots

(add ``--run-slow`` to include the slow snapshots) and review the resulting
diff before committing it.
"""
import logging
from pathlib import Path

import numpy as np
import astropy.units as au
import pytest

SNAPSHOT_DIR = Path(__file__).parent / "snapshots"
DATA_DIR = Path(__file__).parent / "data"

# Real spectrum used by the snapshots of continuum, identification and fit.
# The archive does not store the emission redshift: value given by the
# maintainer.
J0103_SESSION = DATA_DIR / "J0103-1305_metallines_lya_new.acs2"
J0103_Z_EM = 4.072
# Lyman-alpha forest, Ly-alpha emission (616.7 nm) and red side, including
# the default rest-frame regions of fit_powerlaw (128-136 nm).
J0103_WINDOW_NM = (570.0, 700.0)
# Resolving power of the J0103-1305 spectrum (given by the maintainer). The
# archive does not store it (saved by an older version of the software).
J0103_RESOL = 45000.0


@pytest.fixture(autouse=True)
def _gaps_file(tmp_path, monkeypatch):
    """The gaps recorded by a test (phase 6-ter, PR 5b) go to a file of the
    test, never to the one of the user."""
    monkeypatch.setenv("ASTROCOOK_GAPS_FILE", str(tmp_path / "gaps.jsonl"))


@pytest.fixture(autouse=True)
def _restore_logging_disable():
    """A test leaves the global ``logging.disable`` as it found it: the
    ``run_point`` functions of the benchmarks call
    ``logging.disable(logging.WARNING)`` (right for a worker process of
    theirs, never restored), and a test that runs one silenced the warnings
    and the progress lines of every later test of its pytest-xdist worker
    (the MCP tests of the warnings and of the progress, found in PR 7d.6)."""
    level = logging.root.manager.disable
    yield
    logging.disable(level)


@pytest.fixture(autouse=True)
def _isolated_qsettings(tmp_path_factory, monkeypatch):
    """``QSettings`` of a test never reads or writes the user's real ones
    (phase 7-quater, U2): before this the GUI tests wrote the recent files,
    the theme and the working folder of the machine they ran on. Every test
    gets its own folder of INI files (``astrocook.gui.settings.app_settings`` uses the INI format, on every
    platform; the two-argument ``QSettings(org, app)`` ignores the default
    format, so the code and the tests go through that function)."""
    try:
        from PySide6.QtCore import QSettings
        from astrocook.gui import settings
    except ImportError:  # the core tests need no Qt
        yield
        return
    # Not inside ``tmp_path``: tests list the content of their own folder
    folder = tmp_path_factory.mktemp("qsettings")
    for scope in (QSettings.Scope.UserScope, QSettings.Scope.SystemScope):
        QSettings.setPath(QSettings.Format.IniFormat, scope, str(folder))
    monkeypatch.setattr(settings, "SETTINGS_FORMAT", QSettings.Format.IniFormat)
    yield


@pytest.fixture(autouse=True)
def _no_modal_message_box(monkeypatch):
    """A message box that nobody answers blocks the test for ever (there is
    no timeout): ``QMessageBox.exec`` fails with the text of the box. A test
    that expects a message patches ``_show_custom_message`` of its window (or
    ``QMessageBox.exec`` itself, to look at the box)."""
    try:
        from PySide6.QtWidgets import QMessageBox
    except ImportError:  # the core tests need no Qt
        return

    def unanswered(self):
        raise AssertionError(f"A message box was opened that the test does "
                            f"not answer: {self.windowTitle()!r}: {self.text()}")
    monkeypatch.setattr(QMessageBox, "exec", unanswered)


def pytest_addoption(parser):
    parser.addoption(
        "--update-snapshots", action="store_true", default=False,
        help="Write the numerical snapshots in tests/snapshots/ instead of "
             "comparing against them.")
    parser.addoption(
        "--run-slow", action="store_true", default=False,
        help="Also run the tests marked 'slow' (e.g. the full chain on "
             "J0103-1305, about 15 minutes).")


def pytest_collection_modifyitems(config, items):
    if config.getoption("--run-slow"):
        return
    skip = pytest.mark.skip(reason="slow test: run with --run-slow")
    for item in items:
        if "slow" in item.keywords:
            item.add_marker(skip)


def _to_arrays(values):
    """Convert a dict of arrays/Quantities to plain arrays (units as strings)."""
    arrays = {}
    for key, value in values.items():
        if isinstance(value, au.Quantity):
            arrays[key] = np.asarray(value.value)
            arrays[f"{key}__unit"] = np.array(value.unit.to_string())
        elif value is None:
            arrays[key] = np.array("None")
        else:
            arrays[key] = np.asarray(value)
    return arrays


class Snapshot:
    def __init__(self, update: bool):
        self.update = update

    def check(self, name: str, values: dict, rtol: float = 1e-10, atol: float = 0.0):
        """
        Compare ``values`` with the snapshot ``name``.

        Parameters
        ----------
        name : str
            Snapshot file name (without extension) in ``tests/snapshots/``.
        values : dict
            Arrays, Quantities (value and unit are both checked) or ``None``.
        rtol, atol : float
            Tolerances for floating-point arrays (``np.testing.assert_allclose``).
            NaNs must match exactly.
        """
        path = SNAPSHOT_DIR / f"{name}.npz"
        arrays = _to_arrays(values)

        if self.update:
            SNAPSHOT_DIR.mkdir(exist_ok=True)
            np.savez_compressed(path, **arrays)
            return

        if not path.exists():
            pytest.fail(f"Missing snapshot {path.name}: run pytest --update-snapshots")

        with np.load(path, allow_pickle=False) as ref:
            assert sorted(ref.files) == sorted(arrays), (
                f"Snapshot {name}: keys differ (stored {sorted(ref.files)}, "
                f"got {sorted(arrays)})")
            for key in ref.files:
                expected, actual = ref[key], arrays[key]
                assert expected.shape == actual.shape, (
                    f"Snapshot {name}[{key}]: shape {actual.shape}, "
                    f"expected {expected.shape}")
                if np.issubdtype(expected.dtype, np.inexact):
                    np.testing.assert_allclose(
                        actual, expected, rtol=rtol, atol=atol, equal_nan=True,
                        err_msg=f"Snapshot {name}[{key}]")
                else:
                    np.testing.assert_array_equal(
                        actual, expected, err_msg=f"Snapshot {name}[{key}]")


@pytest.fixture(scope="session")
def j0103_session():
    """The J0103-1305 session (spectrum with continuum, and system list)."""
    from astrocook.session.session import Session
    session = Session.open_new(str(J0103_SESSION), "J0103-1305", None, "auto")
    return session[0] if isinstance(session, (list, tuple)) else session


@pytest.fixture(scope="session")
def j0103_window(j0103_session):
    """
    Raw J0103-1305 spectrum in ``J0103_WINDOW_NM``: x, xmin, xmax, y, dy and
    resol only, with ``z_em = J0103_Z_EM``. Saved continuum and model are
    left out, so that each stage can be run from scratch.
    """
    from astrocook.core.spectrum import Spectrum
    from astrocook.core.structures import DataColumn, SpectrumData

    spec = j0103_session.spec
    x = spec.x.value
    sel = (x > J0103_WINDOW_NM[0]) & (x < J0103_WINDOW_NM[1])

    def col(q):
        return DataColumn(q.value[sel], q.unit)

    data = SpectrumData(
        x=col(spec.x), xmin=col(spec.xmin), xmax=col(spec.xmax),
        y=col(spec.y), dy=col(spec.dy),
        aux_cols={"resol": col(spec.get_column("resol"))},
        z_em=J0103_Z_EM,
    )
    return Spectrum(data)


@pytest.fixture(scope="session")
def j0103_window_with_continuum(j0103_session, j0103_window):
    """
    ``j0103_window`` plus the continuum and the absorbed-region mask saved
    in the session (``cont`` and ``abs_mask = ~mask_unabs``). These are the
    frozen inputs of the identification and fit stages: a change in the
    continuum algorithm does not propagate to their snapshots.
    """
    from astrocook.core.spectrum import Spectrum
    from astrocook.core.structures import DataColumn
    import dataclasses

    spec = j0103_session.spec
    x = spec.x.value
    sel = (x > J0103_WINDOW_NM[0]) & (x < J0103_WINDOW_NM[1])
    cont = spec.get_column("cont")
    unabs = spec.get_column("mask_unabs").value[sel].astype(bool)

    aux = dict(j0103_window._data.aux_cols)
    aux["cont"] = DataColumn(cont.value[sel], cont.unit)
    aux["abs_mask"] = DataColumn(~unabs, au.dimensionless_unscaled)
    return Spectrum(dataclasses.replace(j0103_window._data, aux_cols=aux))


@pytest.fixture(scope="session")
def j0103_window_for_fit(j0103_window_with_continuum):
    """
    ``j0103_window_with_continuum`` with the global resolving power set to
    ``J0103_RESOL`` (as with "Set properties" in the GUI). The all-NaN
    ``resol`` column of the archive is kept, so the fitter uses the global
    value.
    """
    return j0103_window_with_continuum.with_properties(
        z_em=J0103_Z_EM, resol=J0103_RESOL, overwrite_resol_col=False)


@pytest.fixture
def snapshot(request):
    return Snapshot(update=request.config.getoption("--update-snapshots"))


#: The parameter renamed by the fixture ``renamed_parameter``: the old name
#: ``sigma_old`` of ``sigma_kms`` of ``flux.smooth``
RENAMED_RECIPE = ("flux", "smooth")
RENAMED = ("sigma_old", "sigma_kms")


@pytest.fixture
def renamed_parameter(monkeypatch):
    """The registry with ``sigma_kms`` of ``flux.smooth`` declared as renamed
    from ``sigma_old`` (its alias), as a real renaming would declare it
    (phase 6-quater, PR 2); no recipe of the package is renamed. Yields the
    spec of the recipe."""
    import dataclasses
    from types import MappingProxyType

    from astrocook.recipes import registry
    category, name = RENAMED_RECIPE
    old, new = RENAMED
    spec = registry.RECIPES[category][name]
    params = tuple(dataclasses.replace(p, aliases=(old,)) if p.name == new else p
                   for p in spec.params)
    renamed = dataclasses.replace(spec, params=params)
    recipes = dict(registry.RECIPES)
    recipes[category] = MappingProxyType({**registry.RECIPES[category], name: renamed})
    monkeypatch.setattr(registry, "RECIPES", MappingProxyType(recipes))
    yield renamed
