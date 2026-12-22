# CLAUDE.md

Context for Claude Code sessions on Astrocook. The plan is in `ROADMAP.md`
(about 1000 lines, 13 November 2026): do not read it whole. Read the section
of the phase in progress (phase 7; a PR of the
phase: its row of the plan), "Rules and decisions in force", and the open rows of the findings register (section 3.2) and of
the issues (section 3.1).
`ROADMAP_HISTORY.md` is the archive of the concluded phases: search it with
`grep` for a detail (a finding, an issue, a PR), never read it whole.

## Language
Everything committed to the repository (code, comments, docs, commit
messages, PR descriptions) is in English. Conversations with Guido are in
Italian.

## Working with Guido
- Do not subscribe to PR activity (no automatic watching of the PRs).
- After opening a PR, do not check its CI and do not schedule reminders
  for it: Guido checks the CI himself (changed in November 2026). Say in
  the summary which checks were run locally.
- Short progress messages during the work are fine; at the end of each
  task, a discursive summary of what was done, why, what was found and
  what is left (not just a terse list). Do not wait for long test runs to
  finish before sending it: report their result when it comes.

## Choice of the model (agreed with Guido, November 2026)
Guido gives each PR (except the smallest) a conversation of its own, and
chooses its model. At the start of each phase, when its plan is written,
say for each PR whether Sonnet is enough, with an estimate of its time,
and write both in the plan of the phase in `ROADMAP.md`.

Orchestration (agreed with Guido, 13 November 2026, the criterion that
spends the fewest tokens): the state of a phase lives in `ROADMAP.md`,
not in a conversation. A conversation of a PR starts from its row of the
plan and reports through its PR description and the update of that row.
A planning conversation lasts one block of a phase (e.g. 7a), not the
whole phase: it writes the details of the block, reviews only the PRs of
judgement (the description, `git diff --stat`, the central files), and
closes with the block. The planning conversation of a block opens the
sessions of its PRs (`create_session`: the repository, the model of the
plan, a prompt of a few lines that points to the row of the PR, the tag
of the block, e.g. `phase-7a`, and the title by the convention below),
for Guido to work in; it does not follow them, and no conversation reads
the transcripts of another. Titles of the sessions: `<PR> · <subject>`
(e.g. `7a · planning`, `7a.1 · new mocks`, `B1 · script console`); a
session opened by hand gives itself that title at its start
(`set_session_title`).
Token economy (agreed with Guido, 10 December 2026). The cost of a
session grows as the number of its steps times the size of its context
(each step reads the whole context again), not with what it writes; a
conversation resumed after about an hour rewrites its whole context into
the cache. Hence:
- The plan stays short: a row done in one sentence (what, the PR, where
  the detail is: the PR description, `design/`); the detail of the rows
  and of the closed findings moves to `ROADMAP_HISTORY.md` at the closing
  of each block, not of the phase.
- Long outputs (benchmark runs, test runs, logs) go to a file; read their
  summary or `grep` them, never paste them whole into the context.
- A session of a PR closes at the merge of its PR: what follows goes to
  a new session with a prompt of a few lines.
- Guido groups his answers to a planning conversation in one message
  when he comes back to it after hours.
- Sonnet for the work that executes a protocol already decided (running
  the benchmark and collecting its numbers, updating the rows of the plan,
  the bookkeeping of the PRs); Opus for the design and the reading of the
  results.
- A conversation whose context passes about 150 thousand tokens is
  compacted (`/compact`) or replaced by a new one with a short prompt; the
  coordination conversation of a phase (e.g. `7 · piano della fase`) is
  compacted after each round of decisions.

Calibration (phase 6-quater): PRs 1-7 took one working day in all, about
1 h for a mechanical PR (Sonnet) and 2-4 h for a review (Opus); the
estimates of the plan had been 4-8 times longer. Later in the phase a
mechanical PR estimated at 1 h took about 2 with tests, documentation and
screenshots (PRs 11, 12): estimate 2 h for those.
- Sonnet is enough for mechanical work with a criterion of success that
  a tool checks: lint and type-checker warnings, renamings with aliases,
  moving modules, wiring an existing piece of data to another place (e.g.
  the labels of the menus from the registry), short texts whose content
  is already decided. Tell it the rule "no change of behaviour" in the
  prompt (e.g. for the type checker: `assert` or `cast`, no new branches).
- Opus for the work of judgement: the design of a mechanism used by
  several PRs, the review of the interface of the recipes (names, types,
  defaults, units), anything that can change the numerical results or
  touches the science, the plans of the phases.

## Project
Astrocook: a Python package for the analysis of quasar spectra (continuum,
identification of absorption systems, Voigt fitting). PySide6 GUI +
scriptable API. Author and maintainer: Guido Cupani (INAF–OATs).
Current version: 2.10.0 (22 December 2026: on 2.9.3 of 10 December, the
co-addition of the telluric transmission, F190, and the fixes of the loaders
and of the interface reported by users, F195, F198-F203, F205; 2.9.1 of 26
November was the first with the LICENSE, the citation and the publication on
PyPI), from the branch `release/2.8.x`, without phase 7: its changes are
cherry-picked from master, which still says 2.7.0. It is on PyPI (`pip install astrocook`). Python ≥3.12.
License: GPLv3 or later (`LICENSE`), copyright INAF. To cite: the paper Cupani
et al. 2026 (Proc. SPIE 14155, 141551X, doi:10.1117/12.3101756) and the Zenodo
DOI of the software, 10.5281/zenodo.1346736 (`CITATION.cff`, README, `docs/credits.md`).

## Architecture (v2)
- `astrocook/core/` – immutable dataclasses (`structures.py`), `Spectrum`,
  pure functions in `spectrum_operations.py`, system list. The bottom layer:
  it does not import `recipes/` or `session/`.
  Methods return new objects: do not mutate state in place. `Spectrum`
  (`spectrum.py`) holds the data, columns and conversions; its other
  methods are in mixins by theme (`spectrum_continuum.py`,
  `spectrum_lines.py`, `spectrum_flux.py`, `spectrum_combine.py`,
  `spectrum_expressions.py`, phase 5): a new method goes in the mixin of
  its theme, and builds its result with `self.__class__(...)`.
- `astrocook/session/` – `Session` (`session.py`) and `SessionHistory`
  (`history.py`), moved out of `core/` in phase 6-quater, PR 5. The old
  paths `astrocook.core.session` and `astrocook.core.session_manager` stay
  as lazy aliases (module `__getattr__`, no warning): new code imports from
  `astrocook.session`.
- Class names: no `V2` suffix since phase 6-quater, PR 6 (`Spectrum`,
  `Session`, `DataColumn`, `RecipeAbsorbers`, `MainWindow`, ...). The old
  names (`SpectrumV2`, ...) are served by a module `__getattr__` made by
  `astrocook/_renamed.py` (`renamed(__name__, {old: new})`): the same class,
  with a `DeprecationWarning`, for scripts only (archives and logs hold no
  class names). A class renamed later gets its entry in the module that
  defines it. The `"AstrocookV2"` of `QSettings` stays (the key of the
  user's saved settings).
- `astrocook/fitting/` – Voigt fitting (`voigt_fitter.py`), constraints
  (`voigt_model.py`), Bayesian engine (`bayesian_fitter.py`).
- `astrocook/recipes/` – user-facing operations, with structured parameters.
- `astrocook/gui/` – PySide6 interface. Split in phase 5, as the spectrum:
  `MainWindow` (`main_window.py`) inherits its mixins by theme
  (`main_menus.py`, `main_panels.py`, `continuum_controls.py`,
  `main_sessions.py`, `main_recipes.py`, `main_scripts.py`), the main plot
  `SpectrumPlotWidget` (`pyside_plot.py`) those of the continuum editor and
  of the mouse (`continuum_editor.py`, `plot_mouse.py`), and its
  `plot_spectrum` calls one method per layer; the System Inspector keeps its
  table, velocity plot and Details panel in `inspector_table.py`,
  `velocity_plot.py` and `inspector_details.py` (phase 7, PR 7d.9). A
  new method goes in the module of its theme; `tests/test_gui_structure.py`
  checks the interface of the split classes.
  The user's settings (phase 7-quater, U2): `gui/settings.py` builds the
  `QSettings` (`app_settings()`, the only place: the tests redirect it to a
  folder of their own) and holds the keys, defaults and readers of
  *Edit > Settings...* (`gui/settings_dialog.py`). A setting is about the
  interface only: nothing outside `gui/` reads it, and none changes a number.
- `astrocook/io/` – loaders and V1 → V2 migration. The structured data
  that a FITS header cannot hold (the identification of
  `core/identification.py`, the Bayesian samples, the upper limits of
  `core/upper_limits.py`, the tabulated LSF of `core/lsf_table.py`) are files of their own
  in the `.acs2` tar, by the table of `io/archive_data.py` (phase 7, PR
  7c.3): a new one gets its entry there. The tables of the files are read by the names of
  their columns by `io/tables.py` (phase 7-ter, T2), shared by the loader
  of the text tables and `import_model`.
- `astrocook/mcp_server/` – MCP server for agents (pilot, `ROADMAP.md`
  section 4.1): a thin layer over the recipes, optional `[mcp]` extra.
- `astrocook/mocks/` – synthetic spectra with known parameters, independent
  of the fitting code (do not make it depend on `fitting/`).
- V1 code: removed from the package in phase 3. V1 `.acs` archives are read
  by `astrocook/io/v1_archive.py`; the V1 routines used by the parity tests
  are verbatim copies in `tests/reference/v1/` (test-only, do not edit).

## How to work
- Environment: in cloud sessions `.claude/hooks/session-start.sh` installs
  the Qt system libraries and the package (with `[dev]` extras) into
  `.venv/`, and sets `QT_QPA_PLATFORM=offscreen` and `MPLBACKEND=Agg`.
  Locally: `python -m venv .venv && .venv/bin/pip install -e ".[dev]"`.
- Lint: `ruff check .` (config in `pyproject.toml`; the pyflakes rules
  and flake8-bugbear, `B`, since phase 6-quater; `tests/reference/v1/`
  excluded). A `zip()` says `strict=True` where its inputs have the same
  length by construction, `itertools.pairwise` for consecutive pairs. New
  code must not add warnings.
- Types: `mypy` (no arguments; config in `[tool.mypy]` of `pyproject.toml`,
  no strict option). It checks the whole package (`recipes/`,
  `mcp_server/`, `core/`, `fitting/` and `gui/`) with zero errors since
  phase 6-quater, PR 4-bis. New code must not add errors. A mixin of the
  spectrum inherits `HostBase` (`core/_spectrum_host.py`) and one of the
  main window `HostBase` of `gui/_window_host.py` (the plot mouse one,
  `gui/_plot_host.py`): what it uses of the class that mixes it in is
  declared there (types only, `object` at run time), and the methods of
  the spectrum that return a new one are annotated `-> Self`; a new
  attribute or method used across mixins is declared there too. To narrow
  an `Optional` use `spec_of(session)` or `column_of(spec, name)`
  (`recipes/_spectrum.py`), `assert` or `cast` (in `gui/` always `cast`:
  an event handler must raise what it raised), no new branches; a Qt enum
  is written with its class (`Qt.CursorShape.WaitCursor`); a
  `# type: ignore[code]` says why, and a real bug found goes in the
  findings register instead of being fixed.
- CI (GitHub Actions, `.github/workflows/tests.yml`): `pytest` on Python
  3.12 and 3.13 (coverage report on 3.13), `ruff check .` and `mypy`
  (the `types` job, on the full `[dev]` install). The slow
  tests (`pytest --run-slow -m slow`) run in a separate job, not on pull
  requests: after each merge to master, weekly (Mondays) and on demand
  from the Actions page.
- Launch the GUI: `astrocook [file ...]`, `python -m astrocook` or
  `python run_astrocook.py` (launcher in `astrocook/_run_astrocook.py`)
  (headless: `QT_QPA_PLATFORM=offscreen`).
- Tests: `pytest` (config in `pyproject.toml`), in parallel with
  `OMP_NUM_THREADS=1 pytest -n auto` (pytest-xdist, ~3 minutes instead of ~7;
  the CI does so, one BLAS thread per worker); coverage with `pytest --cov=astrocook` (86%, the GUI 85%, the core
  92%, after phase 6-bis): before changing production code, add
  characterization tests for the behaviour involved.
- Which tests to run locally (agreed with Guido, November 2026): the test
  files of the change and those of the code it touches (e.g. the recipes
  changed: their review, inputs, errors, registry and MCP schema tests),
  plus `ruff check .` and `mypy`; the full suite is left to the CI of the
  PR (in the cloud sessions it takes about 25 minutes on 4 cores, not 3).
  Run it in full only for a change across the package (a rename, a moved
  module, a shared mechanism such as `typed_recipe` or the registry). Say
  in the PR which tests were run.
- Warnings are errors in the tests (`filterwarnings = ["error"]` in
  `pyproject.toml`, phase 6): a test that expects a warning says so
  (`pytest.warns`, or `warnings.catch_warnings` with a local filter); a
  warning that a new release of a dependency brings is fixed in the code,
  or ignored by its own entry in `filterwarnings`, with its reason; in the
  package, a cosmetic warning of a library is silenced where it is raised,
  never with a global filter.
- Numerical snapshots: `tests/snapshots/*.npz`, compared by the `snapshot`
  fixture (`tests/conftest.py`). Regenerate only for an intended change
  (`pytest --update-snapshots`) and say so in the PR.
- Work in small PRs; the test suite must be green before and after.
- Do not change numerical behaviour without Guido's agreement: if a
  behaviour looks like a bug, report it instead of silently fixing it.
- User documentation (Sphinx + MyST) lives in `docs/`, published by
  `.github/workflows/docs.yml` (`build_site.sh`) on `gh-pages`, one version
  per release: the root holds the docs of the latest release, rebuilt from
  its tag when the release is published; `/dev/` holds the docs of master,
  rebuilt after each merge; `/v1/` the V1 docs. Before publishing a
  release, update the "preferred" entry of `switcher.json` on master (the
  release build checks it). `deploy_docs.sh stable|dev` does the same by
  hand.
- Screenshots of the tutorials: `docs/screenshots/make_screenshots.py`
  rebuilds them from the GUI (README in the same folder); rerun the scenes
  touched by a change of the GUI, look at every image, commit those that
  changed.
- Document everything found and used (sources, references, measurements,
  decisions) when it happens, not afterwards: in `docs/` for users (e.g.
  `docs/atomic_data.md`), in `ROADMAP.md` and the findings register for the
  development.
- Heuristics (thresholds, penalties, bounds, magic numbers) often encode a
  purpose that no test records (e.g. the penalty on b > 50 km/s kept the
  forest fits fast, F32). Before removing or changing one, ask Guido what it
  is for; when the purpose is known, write it as a comment next to the code.
- Slow tests and benchmark (agreed with Guido, October 2026): before asking
  for the merge, run the slow tests (`pytest --run-slow -m slow`, here or
  from the Actions page on the branch) and, in phase 4, the full mock
  benchmark (`validate_mocks.py --compare`) only for PRs that can change
  the numerical results of fitting, identification or the automatic
  pipelines; report the results in the PR. For changes that by
  construction leave the results unchanged (e.g. what a pipeline stores
  besides its results, refactoring covered by the snapshots, docs), the
  fast suite is enough: say in the PR why the numbers cannot change, and
  leave the slow tests to the CI job after the merge. When the benchmark
  cannot measure a fix (e.g. F55: no absorption beyond z_em in the mocks),
  a targeted test replaces it; the same when no slow test and no pipeline
  goes through the code changed (check with `grep` first, e.g. PR 10-bis
  of 6-quater: nothing calls `fit_bayesian`): say so in the PR and skip
  them.

## Direction
- v2: consolidation (tests and CI, cleanup, decoupling from legacy,
  refactoring, error handling).
- Astrocook as a tool for agents: MCP server over the recipes, API with
  structured outputs, reliable natural-language log.
- v3 (horizon): a collection of complete models with alternative
  identifications and credibility, generated automatically in under an hour.
- Papers (`ROADMAP.md`, section 6; the full plan in the private
  `astrocook-data`, `papers/plan.md`): a reference paper (MNRAS) with the
  validation on mocks and the automatic re-analysis of the sample of
  D'Odorico et al. (2010) where SQUAD DR1 has the spectrum (22 objects),
  after phase 7. Its test part (15 spectra, HE0940–1050 among them) stays
  blind until then: develop only on the mocks, the 7 development spectra,
  the 6 SQUAD spectra outside the paper and the twins.

## Current status
Phases 0, 1, 1-bis, 2, 2-bis, 3, 3-bis, 4, 5, 5-bis, 6, 6-bis, 6-ter and
6-quater are done (October-November 2026; short summaries and the result of
each in `ROADMAP.md`, the detail in `ROADMAP_HISTORY.md`). Release 2.7.1
(17 November 2026, a bug-fix release on 2.7.0 of 13 November; 2.6.0 was
10 November) is published by Guido on GitHub with the macOS app, not on
PyPI. The
benchmark of phase 7, since PR 7a.1-ter (9 December 2026), is the grid
`realistic` of `benchmarks/validate_mocks.py` (134 realistic mocks; its
cases and metrics in `benchmarks/realistic_benchmark.py`), its reference
`benchmarks/results/validate_mocks_realistic_reference.json`: a PR that
must not change the results is checked with
`validate_mocks.py --grid realistic --compare` against it, and the
development set (`--grid dev`, 16 mocks, the default) answers the question
of a PR. The grids `full` and `robustness` are frozen with their reference
(`validate_mocks_robustness_baseline.json`, last regenerated in PR
7c.4d-ter, 26 November 2026): not run during the development, once more at
the closing of phase 7 (7.Z); the results of 2.2.0
(`validate_mocks_baseline.json`) are kept as history
(`--compare-baseline`). `metals_auto` is not run by the benchmark (phase
6-ter, PR 7-quater).

Phase 6-quater (review of the recipe parameters, PRs #752-#768, closed in
PR 13 on 13 November 2026) left: aliases for renamed parameters and
classes, mypy at zero errors, one set of column names, the units of the
flux (`arb_flux`), the menus from the registry, the shorter MCP
descriptions (`SHARED_PARAMS`); the numbers of the benchmark unchanged (full run
on the final master identical to the baseline). What still holds is in "Rules and decisions in force"
(`ROADMAP.md`).

Phase 7 (robust components: emission model, identification, fit) is in
progress, its plan agreed on 13 November 2026: four blocks, 7a (measure:
new mocks, metrics, the twin, the real spectra, the evaluation of a model
on fixed pixels), 7b (emission model), 7c (identification), 7d
(components and fit), each component with a design document in `design/`
first. Block 7c closed on 30 November 2026 (7c.Z: what the prototype taught,
in `design/identification.md`); the rest of 7b and 7c goes to block 7e
(the whole model, emission and absorption together). Block 7d closed on
3 December 2026 (the flags of the components, the fit records and the
Details panel, upper limits, the tabulated LSF, F59 measured; `ROADMAP.md`,
"Result of block 7d"). Block 7a closed on 15 December 2026 (the realistic
mocks and the grid `realistic`, the twins, the benchmark on the real spectra
of the development split; `ROADMAP.md`, "Result of block 7a"). Phase 7-ter (external models: `import_model`, the column `telluric`; PRs T1-T4
and R, release 2.8.0 from `release/2.7.x` without phase 7) was planned on
20 November 2026, interleaved with phase 7 (`ROADMAP.md`, "Phase 7-ter").
Phase 7-bis (small technical fixes, PRs B1-B11, interleaved with
it) is done (16 November 2026; `ROADMAP.md`, "Phase 7-bis"). The real spectra of the benchmark (the sample of D'Odorico et
al. 2010, public, kept private for the blindness) live in the
private `astrocook-data` (`benchmark/`): nothing of them, data or
per-object results, enters this public repository (`ROADMAP.md`, phase
7, "Data and blindness").

Open constraints:
- The DOI of INAF (`10.20371/INAF/SW/...`): requested by Guido on 26
  November 2026 for release 2.9.1 (abstract prepared); the answer is pending
  and it is not decided whether to keep it beside Zenodo's DOI, which is the
  one in use. The publication on PyPI (#549) is done: 2.9.1 of 26 November
  (trusted publishing by `.github/workflows/publish.yml`; a release goes to
  PyPI, a manual run to TestPyPI).
- Waiting for data from Guido: sessions for the log replay, sample files for
  the loaders, X-Shooter VIS/NIR data (F15).
- One PR at a time: wait for the merge before opening the next. New
  conversations for the PRs of a block are opened by the planning
  conversation of that block, on Guido's confirmation of the merge of the
  previous one (16 November 2026). In phase 7 the second lane (block 7d,
  26 November-3 December 2026) is closed: again one PR of the phase at a
  time (besides one of another phase interleaved, as 7-ter).
- Questionable behaviour found along the way goes in the findings register
  (`ROADMAP.md`, section 3.2), reviewed with Guido; anything that loses user
  data or crashes is reported at once. Update this section and the progress
  table of `ROADMAP.md` at the end of each phase.
