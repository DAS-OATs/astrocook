# Astrocook – Development Roadmap

Working document, based on an analysis of the v2.0.1 code (October 2026).
It collects the assessment of the current state, the consolidation plan for
v2 and the vision for a future v3. Update it at the end of each phase.
The detail of the concluded parts (phases 0 to 6-quater, closed findings and issues, the MCP pilot, the trials of the full server) is in `ROADMAP_HISTORY.md`, moved verbatim: search it with `grep`, do not read it whole.

---

## 1. Current state (v2.0.1)

The state of the code when this roadmap was written (October 2026): ~53k lines of Python, of which ~26k active V2 code and ~22.5k in `astrocook/legacy/` (removed in phase 3); I/O, flux operations, continuum, identification and Voigt fitting, a PySide6 GUI and a scriptable API. Its description of the layout, strengths and weaknesses is superseded by phases 1 to 6-bis (the architecture is in `CLAUDE.md`, the weaknesses became the findings register, section 3.2). Full text: `ROADMAP_HISTORY.md`, "1. Current state (v2.0.1)".

## 2. Scientific assessment

### Voigt fitting – solid
- Exact profile via the Faddeeva function (`wofz`); thermal and turbulent b
  added in quadrature.
- Gaussian convolution with constant R, per-pixel R or per-component R.
- `least_squares` (TRF) with physical bounds and `x_scale='jac'`;
  constraints between components; iterative addition of components with an
  AIC criterion.
- Bayesian engine (emcee; dynesty with evidence).

**To check / missing:**
1. **No oversampling:** the model is evaluated at pixel centres. For lines
   that are narrow compared to the pixel, this can bias b and N.
   *First check to do.*
2. **Uncertainties not scaled by the reduced χ²:** the comment in
   `fitting/voigt_fitter.py` (~line 936) says they are, the code does not.
   To be clarified whether this is intended. *First check to do.*
   Checked (phase 1, item 9): with a correct error spectrum the unscaled
   errors are right; with a wrong one they are wrong by the same factor.
   V1 scaled them (lmfit default). Decision pending (F29).
3. Gaussian instrumental profile only (no tabulated LSF, useful for
   ESPRESSO/UVES). A tabulated LSF, as a function of the wavelength, since
   phase 7, PR 7d.8 (`docs/lsf.md`).
4. No zero-level offset and no free local continuum in the fitting window.

### Continuum – weak point
Current algorithm (`find_absorbed_regions` + `fit_continuum`): running mean
with iterative sigma clipping (different scales inside/outside the Lyα
forest), linear interpolation over absorbed regions, global "fudge" factor,
Gaussian smoothing.

Limitations: in the high-z forest the level starts too low, and a single
global factor cannot correct an error that grows with z; `/8` window
heuristic inherited from V1; QSO template is a composite only, PCA not
implemented; no continuum uncertainty and no propagation to N, b.

Directions (increasing effort):
1. Local continuum (low-order polynomial) fitted together with the lines.
2. Spline with adaptive knots and uncertainty (e.g. Gaussian process).
3. Prediction of the forest continuum from the red side (PCA/ML on mocks).
4. Correction based on the redshift evolution of the mean absorption.

### System identification – sound but limited
Current algorithm (`SpectrumV2.identify_lines`): absorbed regions from the
mask, merged when closer than a velocity threshold
(`merge_regions_by_velocity`); for each multiplet, candidates from the
kinematic overlap of the apparent optical depth profiles
(`_find_kinematic_doublet_candidates`), rated with a score based on the
relation F₁ = F₂^γ (`rate_doublet_candidate`). The V1 approach (product of
significances on a common z grid, `_abs_like`) is no longer used.

Limitations: only the first two lines of each multiplet, one series at a
time; no global conflict resolution; F₁ = F₂^γ holds for the intrinsic
profile, not after convolution; yes/no outcome, not probabilistic; Lyα
interlopers not modelled.

Directions:
1. Probabilistic identification as a comparison between hypotheses.
2. Identify → fit → residuals → identify loop.
3. Detectors trained on mocks for specific species (CIV, MgII, DLAs).

### Validation
Before new algorithms: quantitative validation with simulated spectra
(known parameters, various S/N and resolutions) and comparison with VPFIT or
other tools. Possible basis for a paper on Astrocook 2.

---

## 3. v2 consolidation

**Principle:** build the safety net first, then touch the code. Each step is
a small PR, with the test suite green before and after.

### Rules and decisions in force
Rules and decisions taken in the concluded phases that still hold, copied verbatim from their phase (or shortened where the text was a chronicle), each with its origin. The rest of those phases is in `ROADMAP_HISTORY.md`.

#### Mock benchmark and baseline (phase 4; PRs #602-#604, #631)
`benchmarks/validate_mocks.py` runs the chain of the pilot on a grid of mocks with known parameters. The baseline file is `benchmarks/results/validate_mocks_baseline.json` (that of 2.2.0; the 2.1.0 one is kept as `validate_mocks_baseline_2.1.0.json`). `validate_mocks.py --compare` prints the key numbers of a new run next to it. When a PR must be measured on it (only the PRs that can change the results of fitting, identification or the automatic pipelines), and when the slow tests are enough: `CLAUDE.md`, "Slow tests and benchmark" (agreed with Guido, October 2026).

**Baseline** (version 2.1.0, October 2026; PRs #602, #603 and the PR that
added this paragraph). The full grid of `benchmarks/validate_mocks.py`
(135 mocks, 26 minutes with 4 workers, deterministic: two runs gave the
same numbers). Its summary is in
`benchmarks/results/validate_mocks_baseline_2.1.0.json` (until 2.2.0
in `validate_mocks_baseline.json`, now the baseline of 2.2.0, see
"Result of the phase"); `--compare` prints
the key numbers of a new run next to it, and a slow test runs the reduced
grid (16 mocks) against loose thresholds, to catch regressions.

   - identification: a candidate is correct when its series and z match a
     true system within 20 km/s; precision (purity) and recall
     (completeness) per species, in bins of logN and S/N, recall counted
     on the systems above a detection limit (proposed: the weaker line of
     the doublet detected at 3 sigma in the noiseless mock, from its
     equivalent width and the S/N; to be confirmed with the benchmark); duplicates (F49) and
     candidates beyond z_em (F55) counted apart; the fraction of the
     absorbed pixels explained;
   - fit: true and fitted components matched in z; bias and pulls of z,
     logN and b, spurious components, components at the bounds and with
     absurd errors (#517, F52), reduced chi2.
   Grid: S/N 10, 30, 100; R 8900 (X-Shooter VIS), 45000 (UVES),
   140000 (ESPRESSO HR); z_em 2.5, 3.5, 4.5; 5 random seeds each (135
   mocks, a few minutes: the chain takes ~1 s on a mock).

*Still to decide, when the item comes:* the decisions listed in each
issue (the proximity margin of F55: 3000 km/s, Guido). The detection limit of the recall
stays at 3 sigma (Guido, with the baseline below: the identification
should improve down to it).

**Result of the phase** (master after #631, October 2026; same grid,
24 minutes with 4 workers), against the baseline above:

| | 2.1.0 | End of phase 4 |
|---|---|---|
| Continuum, forest (5th percentile) | 0.936 (0.820) | 0.943 (0.830) |
| Continuum, red side | 1.002 | 1.002 |
| CIV purity / completeness / duplicates | 0.986 / 0.849 / 505 | 0.993 / 0.874 / 168 |
| SiIV purity / completeness / duplicates | 0.967 / 0.686 / 267 | 0.989 / 0.690 / 69 |
| MgII purity / completeness / duplicates | 0.980 / 0.906 / 345 | 0.988 / 0.902 / 96 |
| Fit: matched / spurious / flagged | 1534 / 428 / 413 | 1170 / 11 / 22 |
| Pull width z / logN / b | 1.78 / 2.29 / 2.07 | 4.14 / 5.38 / 4.34 |
| Pull width, single components (one fitted near) | 1.05 / 1.27 / 1.04 | 1.10 / 1.03 / 1.15 |
| System column: fitted / spread / pull width | 828 / 0.10 dex / 1.24 | 840 / 0.077 dex / 2.27 |
| System column spread at R = 8900 | 0.39 dex | 0.095 dex |
| Median reduced chi2 | 1.07 | 1.25 |

Completeness against the significance of the weaker line: 0.10 at 3-5
sigma (was 0.05), 0.44 at 5-10 (0.30), 0.91 above 10 (0.91).

*Left for the next phases*: F52 (absurd errors without NaN, partly
covered by the flags), F56 (forest continuum at high z and low S/N:
the emission model of phase 7), F57 (completeness down to 3 sigma), F58
(decomposition), F59 residual (+0.05 dex at R = 8900), the components
that reach `max_logN` = 19 in the forest fits (phase 7). With the release the
baseline file became that of 2.2.0 (this run; Guido's decision): the
later phases are measured against it. That of 2.1.0 is kept in
`benchmarks/results/validate_mocks_baseline_2.1.0.json`.

#### The reference of the benchmark (phase 7, PR 7c.1; the plan of 7c, Guido, 16 November 2026)
From PR 7c.1 the reference of the mock benchmark, on both grids (`full` and `robustness`), is `benchmarks/results/validate_mocks_robustness_baseline.json`, made by the PR 7a.2 and regenerated after the fix of F68 (the scoring of the doublets in the logarithmic frame of their lags), and again in PR 7c.4d-ter after PR #825 (the errors of the pipelines by the analytic Jacobian). `validate_mocks.py --compare` prints next to it the numbers of phase 4 and the metrics of phase 7 of a run of either grid; `--save-reference` rewrites the entry of the grid run. The baseline of 2.2.0, `validate_mocks_baseline.json`, is kept as history (`--compare-baseline`), with that of 2.1.0. A PR that changes the results on purpose regenerates the reference of both grids and says so; one that must not change them shows `--compare` identical. The Ly-a/Ly-b pairs are measured apart, by `benchmarks/validate_lyab_pairs.py`: the mocks of `validate_mocks.py` start at 104 nm in the rest frame, above the Ly-b emission, and hold no Ly-b line. *Since PR 7a.1-ter (9 December 2026; Guido, 9 December 2026)* the benchmark of phase 7 is the grid `realistic` (134 realistic mocks of 7a.1-bis, `--grid realistic`; its cases and metrics in `benchmarks/realistic_benchmark.py`), its reference `benchmarks/results/validate_mocks_realistic_reference.json` (with that of the development set, `--grid dev`, the default): `--compare` and `--save-reference` work on it as above, at the milestones of the phase and for a PR that must not change the numbers (the full run 7.5 minutes on 4 cores, with the mocks cached under `benchmarks/.cache/`); a PR runs the development set (16 mocks, under a minute) for its question. The grids `full` and `robustness` are frozen with the reference above: not run during the development, once more at the closing of phase 7 (7.Z) for the continuity; `--save-reference` refuses them.

#### One default per recipe parameter (phase 4; #573, F40, #605)
A recipe parameter has one default, the same in the GUI, the scripts and the MCP server (the schema of the recipe, now read through the registry); a new parameter follows the rule (for example the z window of #518).

#### GUI benchmark (phase 5; `benchmarks/bench_gui.py`, #634; agreed with Guido, October 2026)
Run by hand, like `bench_fitting.py`, before and after each change of the GUI that can affect its speed, on the same machine; the PR states the numbers.

**GUI benchmark** (`benchmarks/bench_gui.py`, run by hand like
`bench_fitting.py`): the GUI offscreen on the small J0103-1305 archive of
the tests (2156 pixels, 764 components), four cases (a fifth,
`select_row`, added with the fifth fix below), each ended after the
pending Qt events (deferred draws, the result processed with a `QTimer`)
and the median of 5 runs: the first opening of the System Inspector in a
new main window, a second opening, a full redraw of the main plot, and
*Refit Selected* on the first CIV component (z = 3.0085), split into the
recipe in the worker thread and the rest (GUI). `--profile DIR` writes a
`cProfile` file per case. Before the phase (2.2.0, cloud container,
Python 3.13):

| Case | Time (s) |
|---|---|
| `inspector_first` | 3.96 |
| `inspector_again` | 2.25 |
| `main_plot` | 0.21 |
| `refit` | 12.96 |
| `refit_recipe` | 11.19 |
| `refit_gui` | 1.78 |

Runs on the same machine differ by ~10%. In the profile of `refit`, the
table is again the largest part of the GUI time (the link-colour delegate
and `SystemTableModel.data`). The recipe itself (~11 s for one CIV
component, `refit_all` with `group_depth` 2 and `max_nfev` 200) is the
fit, not the GUI: outside this phase.

- GUI benchmark (`bench_gui.py`, the best of two runs, alternating, on one
  machine; the end of phase 5, #663, against master after #688): first
  opening of the System Inspector 0.56 → 0.50 s, next openings
  0.34 → 0.28 s, redraw of the main plot 0.127 → 0.099 s (the legend
  removed, F86), selection of a row 0.174 → 0.144 s, the GUI part of a
  refit 0.61 → 0.57 s; the fit itself unchanged (10.7 s). No regression
  from the new features.

#### Parallel tests (phase 5)
**Parallel tests** (agreed with Guido, October 2026, before the split of
the GUI): `pytest-xdist` in the `test` extra, `pytest -n auto` in the CI.
Measured on 4 cores (as the GitHub runners): the fast suite 440 → 161 s,
the same tests passing and the same coverage (67%). The slow job stays
serial (one test of ~10 minutes dominates it, and each process would
rebuild the costly fixtures). During the split of the GUI the targeted
tests run locally, the full suite in the CI.

#### Screenshots of the tutorials (phase 5)
**Screenshots of the tutorials** (agreed with Guido, October 2026): the
images of the tutorials are rebuilt by a script,
`docs/screenshots/make_screenshots.py`, which runs the real GUI offscreen at
twice the logical resolution, one *scene* per image (spectra, recipes, view,
menus and dialogs, crop), on two spectra provided by Guido ("My QSO", "My
other QSO", kept private in the repository `DAS-OATs/astrocook-data`,
which can also hold the other data that cannot be published). The images no
longer need to be taken by hand on the Mac after each change of the GUI;
`tests/test_screenshots.py` runs two scenes in CI, so a change of the GUI
that breaks the script shows up in its pull request. Writing the scenes
found F63 (data loss in *Set session properties*) and F64 (invisible
checkboxes on Linux and Windows, fixed).

#### Texts and colours of the GUI (phase 5-bis; PRs #664-#688, each change agreed with Guido on screenshots)
One rule for the texts: Title Case in menus and buttons, sentence case in options; "Show ..." instead of "Toggle ..."; whole words instead of abbreviations where there is room ("Set Resolution...", not "Set R..."); the session log in a fixed-width font. The colours of the interface are in one module, `gui/theme.py` (a palette per role, light and dark, dark mode following the system or chosen in *View > Appearance*): none is written in a stylesheet, and a new role is added to both palettes (F89, F90 were the roles missing from the dark one). The plots stay white; *View > Plot Colours* offers the standard palette or a colour-blind safe one. The screenshots of the tutorials are rebuilt at each PR that changes the GUI.

#### Rule of the log messages (phase 6; PR 1, #691; applied by #693-#701)
**Rule of the log messages** (proposed in PR 1, agreed with Guido;
applied package by package from PR 4):
- *Levels.*
  - DEBUG: for the development (internal steps, intermediate values);
    never needed by the user.
  - INFO: what the user wants to read in the log window: what an
    operation did, with the numbers that describe its result ("Fitted 12
    components in 3 groups"); a few lines per recipe, not one per
    iteration.
  - WARNING: the operation gave its result, but the result needs a
    check, or something was done instead of what was asked (a value
    replaced by a default, a column dropped, a step skipped); the message
    says what was done instead.
  - ERROR: the operation did not give its result; the message says why
    and, when it can, what to do.
  - Progress (PR 5a): the lines that the progress dialog of the long
    recipes reads stay INFO, one per step or group ("Fitting group 3
    of 120: CIV at z = 2.3406."): the dialog shows the last INFO as its
    status; `>> PROGRESS: n` sets its bar.
- *One log per error.* An unexpected exception is logged once, where it
  is caught at a boundary (rows B), with the traceback; the code below
  does not log and re-raise (rows R), it puts the context in the
  exception message (`raise ValueError(...) from e`).
- *Texts.* Sentences in English, starting with a capital letter; no
  prefixes with the name of the function or of the step (`"rebin: "`,
  `"Auto-continuum: "`, `"Split: "`): the logger of the module tells
  where a message comes from; no arrows, banners or indentation inside
  the message (`"  -> Estimated R ~ ..."`, `"--- Executing ---"`); values
  with their units, parameters with the names of the dialogs; f-strings
  are fine.
- *The same situation, the same words.* A message used by more than one
  module, or a situation reported in several places (a missing
  continuum, `z_em` not set, a session not found), is defined once in
  `recipes/messages.py` (#566).
- *Library warnings.* A cosmetic warning of a library is silenced where
  it is raised (`warnings.catch_warnings`), never with a global filter.

The texts taken from V1 (`recipes/messages.py`) change too where they do
not follow the rule: the log of a session records the recipes and their
parameters, which the replay reads; the messages are not stored in it.

#### Broad except clauses (phase 6; PR 1, #691, and #694-#701)
**Inventory of the broad except clauses** (PR 1, master after release
2.3.0, `a5b506a`): 189 clauses in `astrocook/` that catch every
exception (12 bare `except:`, 177 `except Exception`, none with
`BaseException`), found by walking the syntax tree.
`tests/test_broad_excepts.py` holds their number per file: a new broad
clause fails the test, and a PR that removes or narrows one lowers the
count there and marks its row here as done. Ruff's `BLE001` was
considered and not used: it does not report a clause that re-raises or
logs with `exc_info=True`, so it misses 59 of the 189 (the entry points
of the recipes among them).

Action proposed for each clause:
- **N** – narrow: catch only the exceptions the code expects; the
  behaviour does not change.
- **B** – boundary: a recipe entry point, a worker thread, a Qt slot, a
  tool of the MCP server, where an unexpected error must not stop the
  application: stays broad, logged once with the traceback
  (`exc_info=True`) and, in the GUI, shown to the user; the `return 0` of
  the recipes becomes an exception in phase 6-bis.
- **C** – cleanup: removing a matplotlib artist, disconnecting a callback,
  closing a dialog, where a failure is expected and harmless: narrowed and
  kept silent, with a comment.
- **R** – remove: the clause adds nothing (`raise e`, or a log line
  before a re-raise, so the same error is logged twice, the second time
  by the caller); the context goes into the exception message.
- **D** – discuss: after a failure the code goes on with a result that
  looks valid (unchanged data, an empty list, a 0, a step skipped) and
  says so only in the log, or not at all (F95).

The inventory of the 189 clauses, with the decisions on each row (rows D of core, fitting and io, of the GUI and the hook, of the recipes), is in `ROADMAP_HISTORY.md`, phase 6. At the end of the phase 47 clauses were left, all boundaries.

#### Conventions of the recipe API (phase 6-bis; PRs #705-#723)
**Result of the phase** (November 2026, PRs #705-#723). The recipe API,
without a change of the numerical results except where Guido decided it
(F102, F103):
- Registry: one read-only description of each recipe (`RecipeSpec`,
  `ParamSpec`), the only reader of the schemas (F79, half of F12), read by
  the GUI, the scripts, the log and the MCP server; per parameter its
  type, bounds, choices, kind (session, column), whether it is offered to
  agents; per recipe what it requires and provides. Every recipe and
  parameter described for a reader and a model (F48).
- Typed parameters: one conversion at the boundary (`typed_recipe`),
  numbers and booleans or the strings of the dialogs and of old logs;
  values without a physical meaning refused (F46); the log records the
  values used, defaults included (#573). Batteries of edge inputs for all
  the recipes, compared before and after each PR (no valid case changed);
  mutation testing of the conversion and of the registry (Guido's
  question on the tests adapted with the code).
- Exceptions: `RecipeError` (`InvalidParameter`, `RecipeFailed`,
  `MissingPrerequisite`) that names the recipe, the steps and the reason;
  no recipe returns 0 any more; the failures logged once, where they are
  caught.
- Structured result: `run` gives a `RecipeResult` (the session, what
  changed by a generic comparison, the warnings, the steps, the values
  used, the reasons of what was removed or discarded, the candidates of
  the identification with region and score, the flag `not_fitted`, the
  steps provided, and the empty fields for phase 7); the GUI says it in the
  status bar and the log.
- Prerequisites: the resolver, the policy of the scripts (`provide`,
  `raise`), the GUI asks for the continuum as for z_em and the resolution,
  the MCP server says what is missing; a step provided is a state and a
  log entry of its own.
- Renamed parameters (phase 6-quater, PR 2): a parameter renamed keeps its
  old names as `aliases` in the registry, silent and permanent; the logs of
  the archives, the scripts and the MCP tools that use an old name still
  run; the log, the methods text, the Log Scripter, the dialogs and the
  schemas show the new name only; the old and the new name together are an
  error. A renaming adds the old name to `aliases` and a row to the table
  below (and to `RENAMED` of `tests/test_recipe_aliases.py`).

  | Recipe | Old name | New name | PR |
  |---|---|---|---|
  | `file.export_ascii` | `path` | `folder` | 6-quater, PR 7 |
  | `edit.trim_common` | `others_names` | `other_sessions` | 6-quater, PR 9 |

- *Prerequisites of the recipes* (proposed in phase 6, PR 5c, after an
  analysis asked by Guido, November 2026; to be refined with him before
  the work starts). What a recipe needs and does not find, and who fills
  the gap, today in three uncoordinated ways: the GUI asks for `z_em` and
  the resolution (`_check_and_handle_requirements`, two lists written by
  hand, out of step with the recipes: e.g. `refit_all` with a region needs
  `z_em` and is not listed), then resumes the recipe; some recipes run
  another one with its defaults (the continuum by `estimate_auto` in
  `populate_from_identification`, `fit_component`, `optimize_system`,
  `refit_all`; the mask by `find_absorbed` in `identify_lines` and
  `components_auto`), in the GUI, the scripts and the MCP server alike;
  others run degraded with a WARNING (`z_em` not set: the forest treated as
  the rest of the spectrum). Guido's goal: a flexible system that
  interprets what the user needs, not one that only says "run that other
  recipe first"; the same principle in a different form for each way of
  use, because who decides how to fill the gap is different:
  - *MCP*: the agent decides. That it notices that the continuum needs
    `z_em`, and tries to estimate it by itself even without a recipe for
    it, is a feature, as long as it is shown clearly to the user; when a
    recipe fills the gap one day (as `estimate_auto` does for the
    continuum), the agent should see it and choose to run it, with a
    notice. The server makes the prerequisites explicit and machine
    readable instead of filling them silently: a tool that cannot run
    answers with what is missing and the recipes that provide it (e.g.
    the continuum is missing; `continuum_estimate_auto` provides it and
    needs `z_em`; `z_em` has no provider, it is set with `set_properties`);
    an option to fill them with the defaults is possible, the step then
    reported in the result.
  - *GUI*: the user decides at the time: the dialog of `z_em` generalized
    to any prerequisite, with the choices taken from the registry (for
    the continuum: estimate with the defaults, open Auto-estimate
    Continuum, cancel), the recipe resumed afterwards, as now.
  - *Scripts*: nobody can decide at the time, so the author of the script
    decides beforehand: a policy declared per session or per call
    (e.g. `on_missing="provide"`: the providers run with their defaults,
    with a WARNING; `"raise"`: a `MissingPrerequisite` exception that names
    what is missing and the call that provides it), possibly per
    prerequisite; the default to be chosen so that the numbers do not
    change in phases 6 and 6-bis (the continuum provided, as now).
  - *Common parts*: the registry declares what each recipe *requires*
    (`z_em`, resolution, continuum, mask) and what it *provides*
    (`estimate_auto` the continuum, `set_properties` `z_em` and the
    resolution, which it can also estimate from "N pixels"), once, for
    the three uses; one resolver in the core (pure: the state of the
    session and a recipe in, what is missing and who provides it out);
    in every use, a step added to fill a gap is a log entry of its own,
    with its reason ("Auto-estimate Continuum, run before Refit All: the
    spectrum had no continuum"), for the reader of the log and for the
    replay (today the log records only the outer recipe).
  - Done in phase 6 (PR 5c), independent of this: the failure of the
    automatic continuum handled, a fit without a resolution said at
    WARNING, `refit_all` saying that it estimates the continuum. The
    lists of the GUI move to the registry here (Guido).

#### Lessons for the full server (section 4.2, MCP pilot report)
**Lessons for the full server** (section 4; not changed in the pilot):
- tools to inspect (list components, describe a session) and to act
  (delete, refit, add a component), and to duplicate, list and close
  sessions;
- destructive recipes report what they remove, and offer a dry run or a
  "keep existing" option, or the server keeps the previous state;
- flags: the tolerance of "at a bound" is too tight (logN = 10.013 is not
  flagged), and the flags above;
- progress notifications for long recipes (the recipes already log
  `>> PROGRESS: n`);
- separate limits per list, filters, a metals-first option.

#### Decisions of phases 2 and 3 still in force (agreed with Guido, October 2026)
- Docker containers (`containers/`, broken since the V1 launchers moved):
  decided with Guido (October 2026): no renewal for now; `containers/` is
  removed in phase 3; a headless image comes with the full MCP server
  (section 4); an image with the GUI only if users ask for it.
- saving in the V1 `.acs` format removed (Guido's decision); V1 archives are
  read by a native reader, `io/v1_archive.py`, checked against the former
  reader on Guido's archives and on two small anonymised test archives
  (`tests/data/v1_*.acs`); F42, F43, F44 fixed along the way;
- logging is left to the application (Guido's decision): importing the
  package no longer configures it; new tutorial *Using Astrocook from
  Python*;
Data files used only by the V1 code, removed from `astrocook/data/`
(October 2026, agreed with Guido): `defaults.json`, `espr_spec_form.dat`,
`table2_inoue.dat` and the telluric data. The telluric data, useful for a
future telluric correction in V2 (e.g. masking of telluric lines), are kept
as assets of the pre-release
[`data-telluric-2026`](https://github.com/DAS-OATs/astrocook/releases/tag/data-telluric-2026)
(not a software release): `sky_telluric.fits` (ESO SkyCalc sky model,
300-2500 nm, 18 columns; V1 used `lam`, `flux_ael`, `trans_ma`) and
`telluric.dat` (360-808 nm, value and T/F flag, origin to be documented),
with their SHA-256. `telluric.fits` was byte-identical to
`sky_telluric.fits`. When V2 needs them, download them on first use and
cache them (e.g. `astropy.utils.data.download_file`), checking the
SHA-256; all files are also in the git history.

#### Decisions of phases 6-ter and 6-quater still in force (November 2026)
The rest of these phases (the plans, the tables reviewed with Guido, the result of each PR) is in `ROADMAP_HISTORY.md`.
- *A server open to new recipes* (6-ter, Guido): a recipe added to the registry reaches the MCP server as a tool with no server code. The tool, its schema and its description come from the registry; nothing in the server names a recipe except the list of the excluded ones, each with its reason (the list is empty); the output of a tool is built from `RecipeResult` only; a test adds a fake recipe and a test checks that every recipe is a tool or excluded. What an agent needs and a recipe can give goes into the recipe or the `RecipeResult`, not into the server. Nothing is lost: every state is kept (`session_undo`, `session_redo`, `session_duplicate`) and `session_close` refuses to lose changes. The tools are not grouped by menu (the trials of 4.3: the cost of the 65 tools in context is accepted, both agents advised against grouping); a recipe silent for more than 20 s sends a heartbeat, and the GUI's Stop and `session_cancel` are one cancellation (`RecipeCancelled`).
- *A renamed parameter keeps its old name as an alias* (6-quater, PR 2): `ParamSpec.aliases`, silent and permanent (no warning, no version of removal: the archives are not changed once saved, F109, and their logs must replay; an alias costs one line). One translation, `RecipeSpec.canonical`, where the parameters enter a recipe, where the log records them (every log written has the new names) and when an archive's log is read. The old and the new name together are an `InvalidParameter`. `build_spec` refuses an alias that is the name or alias of another parameter.
- *A renamed class keeps its old name* (PR 6): `astrocook/_renamed.py`, `__getattr__ = renamed(__name__, {old: new})` in the module that defines it, the same class with a `DeprecationWarning` (for scripts only: archives and logs hold no class names); no version of removal before 3.0. No `V2` suffix in new names. `SessionV2` and the others are served the same way; `astrocook.core.session` and `session_manager` are lazy aliases of `astrocook.session`.
- *One set of names of the columns* (PR 8, F120): those of the GUI (`λ`, `λmin`, `λmax`, `F`, `dF`, the others by their own name; `core/column_names.py`), wherever a column is named (parameters, expressions, MCP tools); `lam`, `lammin`, `lammax` their ASCII spelling (the ASCII export); the names of the data (`x`, `y`, `dy`, ...) are silent and permanent aliases.
- *The units of the flux* (PR 8-bis, F129-F131): a loader assigns a physical unit to the flux only when the file says it (`BUNIT`, `TUNIT`, a known descriptor); otherwise `arb_flux` (`core/units.py`), an Astrocook unit that the archives and the FITS files read back. The unit is declared without converting by `yunit` of `set_properties`; `y_convert` converts and refuses an arbitrary flux. `export_ascii` writes ECSV with the units and `z_em`; a column without a unit (`cont`, `model`) is in the unit of the flux. A recipe that combines spectra converts to the units of its own spectrum or of the reference before comparing or scaling (`recipes/_combine.py`, `core/spectrum_combine.py`).
- *Parameters that name other sessions* (PR 9): kinds `session` and `sessions` of the registry, one rule in `recipes/_sessions.py`: names (in a script also the sessions themselves), a name not found is a `RecipeFailed` naming it, the log records names.
- *Refuse before the recipe runs* (PRs 7-10): an unknown component, a series not in `ATOM_DATA`, an unknown column or a value out of range is an `InvalidParameter` (the checks of the components in `recipes/_components.py`), not a result that looks valid; no default for a parameter that has no sensible one. A review PR does not change the numbers of a valid call: characterization tests first, fingerprints of the valid calls taken on master before the change.
- *Types* (PRs 3-4-bis): mypy gives zero errors on the whole package and new code adds none (rules in `CLAUDE.md`); ruff `B` is on (`zip(..., strict=True)` where the lengths agree by construction).
- *The menus come from the registry* (PR 11, F107, F125): the `menu` key of a recipe is the only place where the label of an entry is written (`"Edit > Set &Properties"`); the order and separators stay in `RECIPE_LAYOUT`; the `brief` is a sentence, used where a message says what a recipe did (log, status bar, MCP descriptions), not a label; every recipe has a `url` (a section of its tutorial) that a test checks. The tooltips are the `details` (F151, B3).
- *The descriptions of the MCP tools* (PR 12): `SHARED_PARAMS` in `mcp_server/schemas.py` is the only source of the descriptions of `session_id`, `provide_missing`, `max_listed` and `reason`, read by the tools of the recipes and of the sessions; `tests/test_mcp_schemas.py` caps them at 160 characters each, 24 000 in all over the 48 recipe tools and 300 for any description of any tool. A new description is shorter or says something of its recipe. The workflows of the instructions (`INSTRUCTIONS_WORKFLOWS`) are read by a test from the registry: a renamed tool or parameter fails it.

### Phase 0 – Environment
Done (October 2026). SessionStart hook for cloud sessions, `pytest-qt` and `pytest-cov` in the `[test]` extra, Ruff with the pyflakes rules only; the four tests out of date with the API fixed, the suite green. #476 and #481 (ASCII export without `import re`, found by Ruff) fixed with a regression test.
Full text: `ROADMAP_HISTORY.md`, "Phase 0 – Environment".

### Phase 1 – Safety net (pilot)
Done (October 2026). The safety net before touching the code: numerical snapshots (pure functions, continuum, identification, Voigt model and fit, `SpectrumV2` methods, the full chain on J0103-1305 and on a mock, with intent checks), V1/V2 parity tests, the mock generator, recipe-level and GUI smoke tests, `.acs2` round trips, the error-scaling check, mutation testing (`mutmut`, by hand), timing benchmark of the fit, and the findings register (section 3.2, F1-F33). The slow tests (full chain on J0103-1305) run in a separate CI job. Still waiting for data from Guido: sessions for the log replay, sample files for the loaders.
Full text: `ROADMAP_HISTORY.md`, "Phase 1 – Safety net (pilot)".

### Phase 2 – Cleanup and packaging
Done (October 2026), PRs #543-#554, release 2.0.3, no numerical change. Obsolete files removed (~54 MB of backup data in every package), `pyproject.toml` cleaned (placeholders, unused dependencies), the `astrocook` command, `extractall` with `filter="data"` (F35), F18 and F31 closed. LICENSE (GPLv3 or later) waits for INAF: PR #549 stays a draft (see "Releases").
Full text: `ROADMAP_HISTORY.md`, "Phase 2 – Cleanup and packaging".

### Phase 2-bis – Leftovers of phase 2
Done (October 2026). F34 (window icon); the ~80 pyflakes warnings cleaned up, each checked by hand, and the full `ruff check .` in CI; the Sphinx warnings; the optional `[bayes]` extra (emcee, dynesty, corner). Found F36 and F37 (#559 and #560, fixed in phase 3-bis).
Full text: `ROADMAP_HISTORY.md`, "Phase 2-bis – Leftovers of phase 2".

### Phase 3 – Decoupling from legacy
Done (October 2026), PRs #565-#584. `astrocook/legacy/` (~22,500 lines), `containers/` and the `[legacy]` extra removed (the wheel from 79.7 to 2.6 MB); V1 `.acs` archives read by `io/v1_archive.py` (saving removed); the V1 routines of the parity tests kept as verbatim copies in `tests/reference/v1/`; logging left to the application; the documentation published per version (#569, #570). Fixed F42-F44; found F38-F41. The decisions still in force are in "Rules and decisions in force".
Full text: `ROADMAP_HISTORY.md`, "Phase 3 – Decoupling from legacy".

### Phase 3-bis – Small fixes before 2.1.0
Done (October 2026), PRs #587-#592, then release 2.1.0 (GitHub and macOS app, not PyPI). Branching recipes logged only in the new session (#575, F41); the core no longer imports the GUI (F6, `core/debug_hooks.py`); stable link colours (F13); `dbtur` stored after a fit (#559, F36); the version in `.acs2` archives (F45); `norm` of `rebin` no longer offered (#560, F37, Guido's decision). Note on F8 for #526.
Full text: `ROADMAP_HISTORY.md`, "Phase 3-bis – Small fixes before 2.1.0".

### Phase 4 – Scientific correctness
Done (October 2026), PRs #601-#631, then release 2.2.0. First a validation on mocks (extended mocks #602, `benchmarks/validate_mocks.py` #603, baseline of 2.1.0), then each fix measured on it: #573 (#605), #518 (#606), #568 (#607-#609, the single table of atomic data), F49 (#611), F55 (#612), F50 (#613), #465 (#614), F14 (#618), F61 (#619), F62 (#624), #526 (#615-#617, #625: resolution as a column, exact convolution), #623 (#626), #517 (#627-#629), F63 (#631).
Measured result against 2.1.0 (same grid): duplicates CIV 505 → 168, SiIV 267 → 69, MgII 345 → 96; purity 0.99 for the three doublets; spurious components 428 → 11; flagged 413 → 22; system column at R = 8900 0.39 → 0.095 dex; forest continuum 0.936 → 0.943. The pulls of the components are wider (1.78 → 4.14 for z) not because of the fitter (isolated components still ~1.1) but because the systems are fitted with fewer components (F58, phase 7). The baseline of the benchmark became that of 2.2.0 (table in "Rules and decisions in force").
Full text: `ROADMAP_HISTORY.md`, "Phase 4 – Scientific correctness".

### Phase 5 – Splitting large files
Done (October 2026), PRs #634-#662, release 2.3.0 with 5-bis. Pure refactoring and performance: the snapshots and the mock benchmark unchanged. The GUI benchmark (`bench_gui.py`, #634); the System Inspector ~7× faster to open (5.07 → 0.74 s) and the selection of a row ~3× (0.59 → 0.21 s); `spectrum.py` 2826 → 774 lines (five mixins), `main_window.py` 4831 → 541, `pyside_plot.py` 2884 → 1266, `system_inspector.py` 2239 → 1085; tests in parallel (440 → 161 s); coverage 67% → 81%; the screenshots of the tutorials rebuilt by a script. Fixed F7, F66, F74, F82 (data loss in the ASCII export), F83, F63, F64 and the calibration (#642); found F66-F84.
Full text: `ROADMAP_HISTORY.md`, "Phase 5 – Splitting large files".

### Phase 5-bis – GUI look and ergonomics
Done (October-November 2026), PRs #664-#688, release 2.3.0. Dark mode and *View > Appearance* (`gui/theme.py`), the toolbar of the plots redesigned, a status bar, one rule for the texts, the main plot without title and legend, the System Inspector refined, the *Identifications* window as a table of doublets, recent files and window geometry, *View > Plot Colours*. Fixed F67, F69-F71, F73, F75-F78, F80, F81, F85-F92 and #630; F93 left for phase 7. Snapshots and mock benchmark unchanged; numbers change only in the calibration (F69, F70) and in the errors of linked parameters (#630). GUI benchmark: no regression (redraw of the main plot 0.127 → 0.099 s). Coverage 82%.
Full text: `ROADMAP_HISTORY.md`, "Phase 5-bis – GUI look and ergonomics".

### Phase 6 – Error handling
Done (November 2026), PRs #691-#701, release 2.4.0. The broad `except` clauses 189 → 47, all boundaries (`tests/test_broad_excepts.py` holds the count per file): the others narrowed or removed, the fallbacks that went on with a result that looked valid (F95, 24 rows, each decided with Guido) now stop with their reason; one logger per module and one rule for the messages (#566; both in "Rules and decisions in force"); a hook shows the unexpected errors of the GUI; the fast suite from 123 warnings to 0, warnings are errors in the tests. Snapshots and mock benchmark unchanged. Fixed F94 (data loss when a save fails), F95, F96, F98, F99; F97 and F100 right after the phase.
Full text: `ROADMAP_HISTORY.md`, "Phase 6 – Error handling".

### Phase 6-bis – Recipe API
Done (November 2026), PRs #705-#723, release 2.5.0. One read-only registry of the recipes (`recipes/registry.py`), typed parameters converted at the boundary, exceptions (`recipes/errors.py`) instead of `return 0`, the structured result (`recipes/result.py`, `run`), the prerequisites (`recipes/prerequisites.py`), all the texts reviewed, the MCP pilot on the new API and the generator of the schemas of the tools. The conventions are in "Rules and decisions in force". Numbers unchanged except F102 and F103 (Guido's decisions). Found and fixed F49 (rest), F50 and F55 (parameters), F102-F105; F12 and F79 closed. Tests 1308 → 3288, coverage 86%.
Full text: `ROADMAP_HISTORY.md`, "Phase 6-bis – Recipe API".

### Phase 6-ter – Full MCP server
Done (November 2026), PRs #726-#747 and the closing PRs, release 2.6.0 (10 November 2026, PR 9, #751; on GitHub with the macOS app, not on PyPI). The full MCP server, a thin layer over the package: 65 tools, 48 generated from the registry of the recipes (none excluded, F106 made `export_ascii` one) and 17 of the server (the sessions with undo, redo and duplicate, the inspection, notes and gaps, the log as text, the cancellation, `gui_open`); the outputs built from `RecipeResult` only; progress notifications, a heartbeat and a cancellation shared with the GUI's Stop; the GUI following a session of the server (read only, with an editable copy); the headless Docker image with its CI job; trials with fresh agents (section 4.3). Found F106-F121. Numbers: the recipes unchanged but for `metals_auto` (PR 7-quater: it keeps the ions found, skips those outside the spectrum and at the bounds of the fit; the benchmark does not run it, a targeted test measures it); the mock benchmark of 2.6.0 identical to the baseline in all 19 rows; 3601 tests collected.
Left from this phase (not in a plan yet): a measure of the fit for the agents (residuals, chi2, AIC and BIC on a fixed set of pixels); the chi2 of the groups in the result of every fit; a redo that cancels the gap `undone` of the state undone; the publication of the image on GHCR (after #549); F112, F114, F115, F116 (register, 3.2).
Full text (plan, decisions, result of each PR and of the phase, trials): `ROADMAP_HISTORY.md`, "Phase 6-ter – Full MCP server" and "4.3 Full server: trials with fresh agents".

### Phase 6-quater – Review of the recipe parameters
Done (November 2026), PRs #752-#768 and the closing PR 13; released as 2.7.0 (PR 14, 13 November 2026). Named after 2.5.0 (Guido): the parameters and interfaces of the recipes reviewed recipe by recipe, adapted to each procedure, for the recipes that phase 7 does not rewrite (file, flux, edit, the manual fits; those of the continuum and the identification go with phase 7), with what the code review of 2.5.0 proposed (ruff `B`, the type checker, `Session` out of `core/`, the `V2` suffixes) and what 6-ter left (F107, the descriptions shared by the tools, the banner of a followed session). The plan was agreed with Guido on 11 November 2026 (PR 1); each PR had a conversation of its own, with the model chosen by the rule of `CLAUDE.md`. Full plan, tables reviewed with Guido, decisions and "Result of PR n" of each PR: `ROADMAP_HISTORY.md`, "Phase 6-quater".

**Plan of the phase** (estimates in working time of the session, before Guido's review; the estimates of PRs 1-8 were 4-8 times too long, recalibrated on PR 8):

| PR | Content | Model | Estimate | Done |
|---|---|---|---|---|
| 1 | Ruff `B` on, its 33 warnings fixed | Sonnet | 1-2 h | 11 Nov |
| 2 | Aliases of renamed names: one mechanism in the registry (the old name accepted by the logs, the scripts and the MCP tools), reused for the classes | Opus | half a day | 11 Nov |
| 3, 4, 4-bis | Type checker: mypy in CI on `recipes/` and `mcp_server/`, then `core/` and `fitting/`, then `gui/` | Sonnet | half a day each | 11 Nov |
| 5 | `Session` and `SessionHistory` out of `core/`, into `astrocook/session/` | Sonnet | 2-3 h | 11 Nov |
| 6 | The `V2` suffixes dropped (21 classes), with the aliases of PR 2 | Sonnet | half a day | 11 Nov |
| 7 | Review of file and flux (8 recipes) | Opus | half a day | 11 Nov |
| 8 | Review of edit on columns and expressions, F120 (one set of column names) | Opus | half a day to a day | 12 Nov |
| 8-bis | The units of the flux and the CSV files (F129-F131) | Opus | 3-4 h | 12 Nov |
| 9 | Review of edit on several spectra (9 recipes) | Opus | 2-3 h | 12 Nov, about 4 h |
| 10, 10-bis | Review of the manual fits (components and constraints), then of `optimize_system` and `fit_bayesian` with the samplers | Opus | 3-5 h (two PRs) | 12 Nov, about 3 h and 2 h |
| 11 | F107: the labels of the menus from the registry; F125: the pages of the docs for the *Help* button | Sonnet | 1 h | 12 Nov, about 2 h |
| 12 | MCP server: the shared descriptions shorter, the workflows in the instructions, the banner of a followed session | Sonnet | 1 h | 13 Nov, about 2 h |
| 13 | Closing of the phase: the review of the findings without a phase with Guido, "Result of the phase", the progress table, the rules in force, `CLAUDE.md`, the concluded detail to `ROADMAP_HISTORY.md` (documents only) | Sonnet | 1 h | 13 Nov |
| 14 | Release 2.7.0: the version, the CHANGELOG (the summary of the phase and the numerical results), the "preferred" entry of `switcher.json`; the slow tests and the full mock benchmark (`validate_mocks.py --compare`) on the final master, as for 2.6.0 (about 20 minutes, to be run in the background); the release and the macOS app published by Guido | Sonnet | 1 h of mechanical work, about 2 h with the CHANGELOG, the checks and the benchmark (the calibration of the phase: the mechanical PRs estimated at 1 h took about 2 with tests and documentation) | after PR 13 |

**Result of the phase** (November 2026, PRs #752-#768; the detail of each PR in `ROADMAP_HISTORY.md`):
- *What was done.* PR 1: ruff `B` on, 33 warnings fixed. PR 2: the old name of a renamed parameter an alias in the registry, silent and permanent (`ParamSpec.aliases`, `RecipeSpec.canonical`). PRs 3, 4, 4-bis: mypy on the whole package, from 840 errors (143 + 336 + 361) to zero, in CI (job `types`). PR 5: `astrocook/session/`. PR 6: the 21 classes without `V2`, the old names served by `astrocook/_renamed.py` with a `DeprecationWarning`. PR 7: file and flux (one parameter renamed: `folder` of `export_ascii`). PR 8: edit on columns and expressions, one set of column names (`core/column_names.py`, F120). PR 8-bis: the units of the flux (`arb_flux`, `core/units.py`) and `export_ascii` in ECSV with units. PR 9: edit on several spectra, one rule for the parameters that name other sessions (`recipes/_sessions.py`), the sessions combined in the units of a reference. PRs 10 and 10-bis: the manual fits, the checks of components, series and links in `recipes/_components.py`, the samplers of `fit_bayesian`. PR 11: the labels of the menus from the registry (`menu` key) and the `url` of every recipe. PR 12: the descriptions of the parameters shared by the tools -34% (`SHARED_PARAMS`), a paragraph of workflows in the instructions, pid and version in the banner of a followed session. PR 13: this closing.
- *Numbers.* 31 findings found (F122-F152), 27 closed (24 fixed, F147 documented, F126 and F128 accepted) and 4 open (F148 and F149 for phase 7, F151 and F152 for phase 7-bis); closed here also F107, F117, F120 and F125, brought from 6-ter. Ruff `B`: 33 warnings to zero. Mypy: zero errors on 93 source files. Tests: 3601 collected at 2.6.0, 4060 now, none failing (the two expected failures, F17 and F28, are strict xfails).
- *Numerical result: unchanged on the benchmark, by construction.* No PR touched the continuum, the identification, the fitting or the automatic pipelines, so the mock benchmark of phase 4 cannot move; the full run on the final master (PR 14) is identical to the baseline in all 19 rows. PR by PR: PRs 1, 3, 4, 4-bis (lint and types: `assert`, `cast`, no new branches), 5 and 6 (modules and names moved; one snapshot of `v1_archive` regenerated, whose `repr` carried the old class name), 11 and 12 (texts, labels, addresses, a banner): nothing numerical. PR 2: names only. PRs 7, 8, 9, 10: the values of a valid call unchanged, checked by the fingerprints and snapshots of `test_valid_results_unchanged` taken on master before each change (the tolerances in the history); what changed is that invalid values are refused before the recipe runs. Changed on purpose (all agreed with Guido, none read by the benchmark): the units of the flux (PR 8-bis: a loader assigns a physical unit only when the file says it, otherwise `arb_flux`; the values do not change, and `cont` converts with the flux, F130); the spectra combined in different units (PR 9: `coadd`, `equalize_and_stitch` and `equalize` convert before scaling, F132-F134 and F138; the same results with the sessions in one unit; `equalize_order=-1` of old logs is read as None); the samplers of PR 10-bis (nested sampling no longer crashes and its posterior is weighted, F139 and F140; MCMC unchanged up to 16 free parameters, `max(32, 2 * ndim)` walkers, F141; no pipeline and no slow test call `fit_bayesian`, a targeted test measures it).
- *Found along the way, reported at once:* F135 (the recipes that read other sessions crashed in a script without a GUI) and F139 (the crash of nested sampling), both fixed.
- *Left.* Phase 7 (the continuum and the identification; F148 and F149 for `optimize_system`) and phase 7-bis (small fixes); the review with Guido of the findings without a phase (PR 13) is in the register, 3.2.
- *Calibration.* PRs 1-7 took one working day in all; a mechanical PR about 1 h estimated and 2 h with tests and documentation, a review PR 2-4 h. The 14 PRs took about three working days of the sessions, against the 6-9 days of the first plan.

### Phase 7 – Robust components: emission model, identification, fit
Agreed with Guido at the start of the MCP pilot (October 2026); scope and plan agreed on 13 November 2026, after 2.7.0. The goal of section 5, a complete fit of a spectrum in a single operation, rests on its components: today the continuum works "well enough" but is not robust, gives no uncertainty and fails in some cases (DLAs, among others); the identification is fairly accurate, but it cannot account for *all* the absorption; the automatic fits miss components that an agent finds by eye. The phase redesigns them, and takes in every limit of the recipes that the agents met in the trials (sections 4.2 and 4.3: "the agents met the limits of the recipes, not of the interface") and the open directions of section 2:
- **Emission model:** continuum (and emission lines) with an uncertainty, robust to strong absorbers (DLAs, BALs) and to the forest, and an estimate of z_em;
- **Absorption identification:** every absorbed region accounted for, identified or explicitly unidentified, with alternatives and a credibility, tellurics recognised;
- **Components and fit:** flags and uncertainties that say when a component is unreliable, components added where the residuals ask for them, a measure of a model on fixed pixels to compare alternatives, upper limits.

**Scope: phase 7 against 7-bis** (Guido, 13 November 2026). Phase 7 takes what changes *what* Astrocook computes or decides (algorithms, criteria, new capabilities of analysis), each PR measured on the benchmark; phase 7-bis what changes *how* the results are exposed, stored, packaged or shown, and the bugs outside the algorithms (no new algorithm; the numbers of the pipelines unchanged, except a fix stated as such). By this rule F72, F84, F102, the immediate fix of F112 and the reason in the report of F149 moved to 7-bis; F68 (a bug that changes the identification) stays here, as the first PR of 7c. One phase, in four blocks; the reference paper (section 6) waits for its end, or, if it must come out first, takes what is done by then (Guido).

**Method** (unchanged from the first plan of the phase): for each component a design document first (options, costs, what the literature does), in `design/` (a folder of the repository, not of the published docs), read and decided by Guido; then a prototype measured on the benchmark, next to the old algorithm and selectable, until the benchmark shows it better; then it becomes the default, with the change stated in the release notes. After #465 the automatic continuum is an iterative clipping with three measured patches (masked running mean in km/s, rejection of upward spikes with two thresholds, local S/N); Guido would like a simpler approach with a statistical basis to replace it (directions: spikes recognised by their width, narrower than the resolution element; the continuum from the upper envelope of the flux or from the mean absorption expected at each redshift; the 0.055 sigma bias of one-sided clipping, F60). Proposed (code review of 2.5.0, to be agreed with the first design document): a ceiling on the complexity of the new code, no function above 20 (`radon cc`), among the criteria of the new algorithms.

**Data and blindness.**
- The mock benchmark of phase 4 keeps its grid and baseline (`validate_mocks.py --compare` stays valid); the new cases (DLAs, tellurics, emission lines, BALs) are a second grid of their own (7a.1).
- Real spectra (Guido, 13 November 2026; they replace the 3-5 proprietary spectra agreed earlier the same day): the sample of D'Odorico et al. (2010) (33 quasars, their Table 1: 25 UVES and 8 HIRES of Boksenberg et al. 2003; the "28" of the first plan was a mistake, found at the planning of 7a, 15 December 2026) where SQUAD DR1 has the spectrum: 22 objects, the 21 with a UVES list and Q2237-0608 (BR 2237-0607) with its HIRES list, in the reductions of SQUAD DR1 (Murphy et al. 2019, MNRAS 482, 3458), not in those of the paper: the difference is stated, and its effect on the comparison measured (7a.4). The reference is the published analysis (its CIV and SiIV components), not a truth: on these spectra the benchmark measures the agreement with it, and with the DLAs of the SQUAD catalogue; the continuum has no reference there (the mocks measure it). The spectra are public, but the blindness of the test part is a discipline, not an access control (Guido, 13 November 2026): the spectra and every per-object result live in the private `DAS-OATs/astrocook-data` (folder `benchmark/`), found as the spectra of the screenshots (`--data`, `$ASTROCOOK_DATA/benchmark`, a folder ignored by git); this public repository holds the code and, at most, aggregate numbers Guido chooses to publish. The benchmark on them runs locally, in a cloud session with `astrocook-data` attached, or in a workflow of the private repository that checks out this one (its logs and artifacts stay private; the CI of this repository never reads private data). *Split* (proposed at the planning of 7a, stratified by z_em and S/N; Guido, 13 November 2026; revised on 15 December 2026, after the check of the paper): *development*, 7 spectra with a list, used in the phase: Q0329-385, HE1341-1020, PKS0237-23 (z_em < 2.5), PKS0329-255, Q0453-423, HE1347-2457 (2.5-3.2), PKS2126-158 (> 3.2); *test*, the other 15 (14 UVES and Q2237-0608 at z_em 4.56 with its HIRES list), blind until the version is frozen, HE0940–1050 among them. *Free development* (no published analysis, so not blind): the 6 SQUAD spectra of the first manifest that are not in the paper, J0103+1316, J0407-4410, Q1209+0919 (S/N 20), SDSS J1249-015, J1320-052, J1621-0042 (the continuum, the chain without a comparison, real continuum shapes for the mocks). *Missing*: 4 objects of the paper with a UVES list and no SQUAD spectrum in the first manifest, looked for by their coordinates in the SQUAD DR1 catalogue (`benchmark/squad/DR1_quasars_master.csv`, 15 December 2026): PKS2000-330 is there (J200324-325144, status 0, within 0.2 arcsec) and joins the test once its spectrum is downloaded (Guido; the benchmark then has 23 objects, the test 16); J2233-606 is in the catalogue (J223337-603329) with status 5 and no wavelength coverage, so no usable spectrum; B1422+231 and HS1946+7658 are not in DR1 (HS1946+7658, at declination +77, does not rise at Paranal: its spectrum in the paper is not UVES, to ask V. D'Odorico). The SiIV lists come later (V. D'Odorico): until then the comparison is on the CIV only.
- HE0940–1050 is one of the test spectra and stays blind (section 6). The synthetic twins (7a.3) are made for the spectra whose published analysis gives a model; those of the development part are the realistic cases of the phase.

**Plan** (13 November 2026; estimates in working time of the session, before Guido's review, calibrated on 6-quater: about 2 h for a mechanical PR with tests and documentation, 2-4 h for a review; the prototypes are new ground and their estimates are rougher). The PRs of 7-bis (B1-B11, next section) are interleaved (Guido, 13 November 2026): at most one PR of 7 and one of 7-bis open at a time, each on its own branch; a 7-bis PR touches in `ROADMAP.md` only its own row of the plan and of the register, and is rebased on master before the merge.

*7a – Measure* (first: the prototypes of 7b-7d have nothing to be measured against without it)

| PR | Content | Model | Estimate | Done |
|---|---|---|---|---|
| 7a.1 | Mocks with BAL troughs, a richer set of emission lines, a telluric model and proximity zone, new fields of `MockTruth` off by default (numbers of the old mocks unchanged). | Opus | half a day to a day | done (PR #777); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7a |
| 7a.1-bis | Realistic mocks (Inoue forest, multi-species systems, DLA metals, continuum shapes, errors, given pixels, combined tellurics) in `astrocook/mocks` only. | Opus | 1 day | done (PR #869); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7a |
| 7a.1-ter | The development set (grid `dev`, 16 mocks) and the grid `realistic` (134 mocks) with their metrics and references, in `benchmarks/`. | Opus | half a day to 1 day | done (PR #870); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7a |
| 7a.2 | Metrics of the benchmark for the goals of phase 7 (`phase7` in the records of `validate_mocks.py`), with the truth map of 7a.1. | Opus | 3-4 h | done (PR #783); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7a |
| 7a.3 | The twins and the import of the published analysis: the loader of UVES_popler spectra (SQUAD DR1), `mocks/twins.py`, the CIV twins of the red side in `astrocook-data`. | Opus | half a day | done (PR #887, astrocook-data PR #4); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7a |
| 7a.4 | The benchmark on the real spectra (`benchmarks/real_benchmark.py`, the CIV of D'Odorico et al. 2010 on the path of their Table 1, the DLAs of SQUAD; the test split only with `--frozen`). | Opus | 3-4 h | done (PR #889, astrocook-data PR #7); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7a |
| 7a.5 | F154: `absorbers.evaluate_model`, the evaluation of a model on fixed pixels without fitting (recipe, menu, MCP tool). | Opus | 3-4 h | done (PR #785); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7a |
| 7a.6 | The benchmark fixed (F194) and the metric per transition (completeness and purity by W / sigma_W, the confusion between species). | Opus | 2 h | done (PR #886); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7a |
| 7a.7 | The chi2 and BIC per absorber in `benchmarks/real_benchmark.py` (after the closing of the block, for 7e.5): the published and the fitted CIV grouped into absorbers (50 km/s), the two CIV-only models on the same pixels and continuum, the pixels that neither explains apart, the BIC with 3 parameters per component, and the components at the bounds of b or log N (F196); the protocol and the first numbers in `astrocook-data`, `benchmark/results/comparison_2026-12-15/` (its README). No change of the chain | Sonnet | 2 h | |

**Result of block 7a** (closed on 15 December 2026, the planning conversation of the block; PRs #777, #783, 7a.5, #869, #870, #886, #887, #889; astrocook-data #3-#7). *Mocks*: realistic mocks (7a.1-bis): systems of several species with one kinematics, the forest of Inoue et al. 2014 (F187 closed), DLAs with their metals, parametric continua, realistic errors (F29), a mock on given pixels, the tellurics of a combined spectrum and the column `telluric`; the share of saturated metal components 5 per cent (44 in `full`). *Benchmark*: the grid `realistic` (134 mocks) replaces `full` and `robustness` (frozen, run again at 7.Z), the development set `dev` (16 mocks, minutes), metrics that separate the decomposition from the errors (7a.1-ter) and the metric per transition (7a.6: CIV completeness of the weaker line 0.10 at 3-5 sigma, 0.43 at 7-10, against about 0.9 of PILOT from 7; nothing found in the forest; F57). *Real spectra*: the sample corrected (33 quasars in D'Odorico et al. 2010, not 28; the benchmark the 22 with a SQUAD DR1 spectrum and a list, development 7, test 15, 6 SQUAD spectra outside the paper free for development; "Data and blindness"), the twins (7a.3) and the benchmark on the real spectra (7a.4), run on the development split only: the chain fits 127 CIV components where the paper has 298, completeness of the absorbers 0.71 (twins 0.80), purity 0.94, Omega_CIV 0.83 of the published; on the same pixels and continuum the BIC prefers the published decomposition in 44 of the 59 absorbers both find (5 ties), while the total columns agree (median -0.017 dex, NMAD 0.034); 46 published absorbers missed (21 above log N 12.5); 8 fitted components at the bounds of b or log N (F196). *So*: the chain is right on the totals and wrong on the decomposition and the weak lines; the targets of 7e.5 are the BIC per absorber against the published fit, the totals kept, no component at a bound, the completeness of the weak lines. *Open, waiting for V. D'Odorico*: the SiIV lists, the damped systems in the statistics of 2010, the spectrum of HS1946+7658; PKS2000-330 (in SQUAD DR1, not yet downloaded).

*7b – Emission model*

| PR | Content | Model | Estimate | Done |
|---|---|---|---|---|
| 7b.1 | Design document: the options for the continuum (upper envelope, splines with adaptive knots and uncertainty, Gaussian processes, PCA prediction of the forest from the red side, the mean transmission expected at each redshift, spikes recognised by their width, the F60 bias), the DLAs and BALs (masked or modelled with their wings), the emission lines and z_em (F153), the telluric model (7b.6: a fit with templates per molecule, as Molecfit without its line-by-line radiative transfer, the templates from SkyCalc runs per PWV made by Guido or from the split by wavelength of 7a.1; Molecfit itself, as an external option), the uncertainty of the continuum and its propagation to N and b (a free local continuum and zero level in the fit window, section 2); F53, F56. The common decisions with 7c (`design/identification.md`, "Common decisions with 7b", accepted by Guido on 18 November 2026): the vocabulary of the regions (the enumeration of 7c.3) adopted, or its differences discussed; 7b writes the regions it owns (the masks of the BAL troughs, of the DLA cores and wings) and the column `telluric` (the model transmission, 1 where there is none) | Opus | half a day, then Guido's reading | merged into the design document of the whole model (7e.1), as its first chapter: the likelihood and the emission components (Guido, 26 November 2026, after the closing of 7c) |
| 7b.2 | Prototype of the continuum, selectable next to `estimate_auto` (the method a parameter of the recipe, its default the old one), with its uncertainty; measured on both grids and on the development spectra | Opus | 1-2 days | reduced (Guido, 26 November 2026): only the starting continuum of the joint fit (and the recipe for who does not want the whole model), without the bias of F168; the continuum with its uncertainty is a component of the model of 7e |
| 7b.3 | F153: an estimator of z_em from the emission lines (and the onset of the forest), as a recipe; its accuracy on the mocks | Opus | half a day | |
| 7b.4 | The uncertainty of the continuum in the fit: a local continuum (and zero level) free in the fit window, or the continuum uncertainty propagated to N and b, as decided in 7b.1 | Opus | 1 day | moved to block 7e (Guido, 26 November 2026): the uncertainty of the continuum comes from the joint fit (the coefficients of the continuum marginalised) |
| 7b.5 | The new continuum the default, if the benchmark shows it better; the release notes | Sonnet | 1 h | moved to block 7e (Guido, 26 November 2026) |
| 7b.6 | The telluric model, in-house (suggested by V. D'Odorico; Guido, 13 November 2026): a fit of the telluric transmission with the templates of 7a.1 (a depth per part, H2O apart from the rest, a small velocity shift, the resolution of the spectrum), with the local continuum, as a recipe; measured on the telluric case of the robustness grid and on the development spectra; it writes the column `telluric` of 7-ter (T1); the proposal of a simultaneous fit with one telluric component per exposure: phase 7-ter, "Proposal for phase 7" | Opus | 1-2 days | the approach to be decided in 7e.1 (Guido, 26 November 2026; the question in the paragraph of block 7e); decided in 7e.1 (decision 4, 4 December 2026) and taken up by 7e.3 |

*7c – Identification*

| PR | Content | Model | Estimate | Done |
|---|---|---|---|---|
| 7c.1 | F68: the Ly-a/Ly-b pairs, the scoring of every doublet in one logarithmic velocity frame. | Opus | 2-3 h, plus about 2.5 h of benchmark | done (PR #793); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |
| 7c.2 | Design document `design/identification.md`: identification as a comparison between hypotheses, with the decisions of Guido. | Opus | half a day to a day, plus a few hours for the experiment, then Guido's reading | done (PR #797); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |
| 7c.3 | The structure of the candidates with their alternatives and credibility (`core/identification.py`) and `io/archive_data.py`, the mechanism for the structured data of the `.acs2` archive. | Opus | half a day | done (PR #801); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |
| 7c.4 | Prototype of the identification, selectable next to `identify_lines`, by `design/identification.md` (sections 3, 5, 6, 10-12 and the decisions of 18 November 2026), in four PRs (Guido, 18 November 2026): each measured alone, the numbers of the pipelines changed only by 7c.4c and only with `method="hypotheses"`. On the current continuum (`estimate_auto`, the common decision with 7b); the tellurics (also the mask of the bands before 7b.6, section 7) in 7c.5, the prior of the incidence not in the prototype; the development spectra when the data of 7a.4 arrive | | | |
| 7c.4a | The evaluation in a window (`fitting/evaluation_window.py`): short fits on a slice of the spectrum, with a cache for the components outside the group. | Opus | 3-4 h | done (PR #804); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |
| 7c.4b | Detection by matched filters (`core/line_detection.py`, F57), not yet used by the pipelines. | Opus | half a day | done (PR #805); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |
| 7c.4c | The prototype `identify_lines(method="hypotheses")`: groups, n + 1 hypotheses per group, short fit of the finalists, SpIC_H weights. | Opus | 1-1.5 days | done (PR #807); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |
| 7c.4c-bis | The base of the prototype: F169 (score of a pair on the peaks of the de-blending) and the other fixes before the sweep. | Opus | 3-4 h, plus the benchmark | done (PR #818); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |
| 7c.4d | The sweep of the anchored systems (`fitting/hypotheses_sweep.py`, option `sweep` of `identify_lines`). | Opus | half a day | done (PR #820); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |
| 7c.4d-bis | F167 and F171: the analytic Jacobian of the convolved Voigt model and the model only on the pixels of the fit. | Opus | half a day to a day | done (PR #825); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |
| 7c.4d-ter | The reference of the benchmark regenerated on master after #825, and F173 (the excited lines of CII and SiII as series of their own). | Opus | 2 h | done (PR #838); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |
| 7c.4d-ter-bis | F175: the cause of the runs of `metals_auto` that differ on the same input (the order of a set of UUIDs in `get_connected_group`), fixed. | Opus | 2 h | done (PR #841); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |
| 7c.4d-quater | The Laplace evidence of a hypothesis in place of an information criterion, an experiment: it does not separate where the criteria fail; SpIC_H kept, the evidence on the near-ties only. | Opus | half a day | done (PR #844); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |
| 7c.4e | The joint recipe of identification and fit (F170, decided by Guido on 20 November 2026): its design first, a section of `design/identification.md` read by Guido, then the code. Requirements: (1) a pipeline of atomic recipes, each exposed (GUI, MCP) and logged: the detection (7c.4b), the groups and their alternatives, the evaluation and short fit of an alternative, the refinement by the residuals, the acceptance; (2) its output all the alternatives with their weights (the structure of 7c.3, calibrated by F164), and a recipe to accept another alternative of a group; (3) the same yardstick for an agent's own models (`evaluate_model` on fixed pixels); (4) the MCP descriptions present the two ways (the joint recipe and the atomic recipes by hand) with their trade-offs, none preferred (the default of 7c.8 is that of the GUI pipeline). The current recipes kept; `doublets_auto` (and maybe `lya_auto`) superseded, kept for the replay of the logs. Open to an alternative proposer of the hypotheses by machine learning, judged by the same comparison (after phase 7). 7d.4 (F58, components from the residuals) to be reviewed on it. Decided at the planning (Guido, 24 November 2026): (a) the state between the atomic steps in the structure of 7c.3 (the `Identification` of the metadata of the spectrum, in the archive): each step reads and writes it, so the steps replay from the log, undo with the history, and an agent can stop halfway and resume; (b) the model is that of the joint recipe: after the acceptance, a full fit of the groups of the fit (full iterations, the bounds of the pipelines, the flags of 7d when they exist); decision "the short fit as starting values, not the model" of `design/identification.md` (section 12) revised and so annotated; the alternatives keep the parameters of their short fit; (c) this PR: the design section (read by Guido) and the chain of atomic recipes on the algorithms of today, with the recipe to accept another alternative and the MCP descriptions; the design also describes as steps of the chain the joint hypothesis per system of F174 direction 1 (7c.4f) and the prior of the single lines with the width, directions 2 and 4 (7c.4g); (d) the names of the recipes proposed by the design, by the conventions of the recipe API ("Rules and decisions in force"), decided by Guido at the reading. (e) The chain follows the procedure of an expert, organic and global rather than one local group at a time (Guido, 26 November 2026: without it the performance will not improve by much): *outside the forest*, (1) the doublets found and fitted, (2) the isolated lines correlated with the doublets found; *in the Ly-a forest*, (3) everything fitted as Ly-a, removing only the lines too narrow for an H I, (4) the narrow lines left correlated with the doublets found, (5) at the redshifts of the strongest systems, the possible coincidences wrongly fitted as Ly-a looked for; *in the rest of the forest* (the Ly-b forest and below), (6) the Ly-b of each Ly-a added in its range of redshifts, the rest filled with other Ly-a, (7) step (6) extended gradually to as many Lyman transitions as possible, (8) the lines too narrow removed and compared with the strongest systems as in the Ly-a forest. Each step an atomic recipe of the chain; its decisions by the comparison of hypotheses (with the evidence, if 7c.4d-quater shows it better: "too narrow for an H I" is then the prior of b, not a cut); the higher Lyman orders used in the model of the forest, step by step (this revises decision 7 of `design/identification.md`, which kept them out of the identification: here the whole forest is modelled, so the blends that motivated it are in the model); the joint hypothesis per system of 7c.4f is steps (2), (4), (5) and (8). After 7c.4d-bis, -ter, -ter-bis, -quater | Opus | 1.5-2 days, plus Guido's reading of the design || moved to block 7e (Guido, 26 November 2026) |
| 7c.4f | F174 direction 1: one joint hypothesis per system and phase in the sweep, the low ions (CII, SiII, OI, AlII, FeII, ...) and the high ions (CIV, SiIV, NV) each with one shared kinematics (z linked across the ions, b linked or by the mass), in place of one ion at a time; a step of the chain of 7c.4e, as its design describes it; after 7c.4d-bis (the size of these fits). To measure: the ions of the rich systems of `validate_sweep.py` (0.23-0.70 today), the false species on the grid full, the calibration, the time | Opus | 1 day || moved to block 7e (Guido, 26 November 2026) |
| 7c.4g | Material of 7e, not a PR (rewritten by Guido, 30 November 2026, after 7c.4d-quater; it was F174 direction 2, a prior for the single lines of the sweep in place of `SWEEP_TIE`): the prior of a chance coincidence is already in `astrocook/fitting/evidence.py` (PR #844: the incidence per species, `at_system` for a species at a known system, the unidentified lines at the rate of the regions of the spectrum, `region_rates`); the width is a filter of the candidates (step 3 of the procedure of the expert, row 7c.4e: the lines too narrow for an H I, at R >= 45000; `validate_widths.py`), not a prior of the decision; the incidence waits for its calibration on the twins (F164, F182). The tie of the sweep is decided as in row 7e.1. Taken up by the design of 7e.1 | | | moved to block 7e (Guido, 26 November 2026); rewritten as material of 7e (Guido, 30 November 2026) |
| 7c.5 | Tellurics in the identification and in the fit: the model of 7b.6 (F155) used to flag or mask the telluric lines (F54), and to anchor no metal hypothesis on telluric pixels (F172) | Opus | 2-3 h || moved to block 7e (Guido, 26 November 2026) |
| 7c.6 | The output of the pipelines: the candidates, their alternatives and the dropped ones with their score (F119, decided on PR 7 of 6-ter) in `RecipeResult.extra` and in the MCP outputs; F112 (`IdentificationSummary`) rebuilt on them. From 7c.3 (PR #801): the outputs read the structure of `core/identification.py` (`identification` in the metadata of the spectrum), not the `*_json` maps of the header nor `region_identifications`, which the recipes (`recipes/absorbers.py`) and `mcp_server/outputs.py` read today; the uuids of the structure are those given by `populate_from_identification`, so a component removed by a later refit keeps its uuid there: the outputs check them against the system list (a stale uuid reported as such, not as a system) | Sonnet | 2 h || moved to block 7e (Guido, 26 November 2026) |
| 7c.7 | The GUI of the identification: alternatives and credibility in the Identifications window and the System Inspector; screenshots, agreed with Guido. From 7c.3 (PR #801): the window reads the pairs from the edges of the structure of `core/identification.py` instead of finding them again from the overlap of the redshift ranges (the rest of F93, item 1), and the GUI (`identification_viewer_dialog.py`, `plot_mouse.py`, `main_panels.py`, `main_sessions.py`) reads the structure instead of the `*_json` maps and `region_identifications`; the uuids of the structure can be stale after a refit (as in 7c.6); the maps are then removed from the writer (`spectrum_lines.py`) once nothing reads them, while the archives written before 7c.3, which have the maps and no structure, still open with their identifications (the structure built from the maps at the load, or the maps read as a fallback: to decide at the start of 7c.7) | Opus | half a day || moved to block 7e (Guido, 26 November 2026) |
| 7c.8 | The new identification the default, if the benchmark shows it better; the release notes | Sonnet | 1 h || moved to block 7e (Guido, 26 November 2026) |
| 7c.Z | Closing of block 7c: "What the prototype taught" in `design/identification.md` and the result of the block (below). | Opus | 2 h | done (PR #847); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7c |

**Result of block 7c** (16-30 November 2026, PRs #793, #797, #798, #801, #804, #805, #807, #818, #820, #825, #838, #841, #844 and #847; the detail in `design/identification.md`, "What the prototype taught"). Kept: the fix of F68 in the default method (the Ly-a/Ly-b pairs scored, SiIV at 5-10 sigma 0.27 -> 0.45); the structure of the candidates and the structured data of the archive (7c.3); the evaluation in a window (7c.4a); the detection by matched filters (7c.4b, its false regions mostly F168); the calibration of F164 in `validate_mocks.py`; the analytic Jacobian (7c.4d-bis, for every pipeline); the prototype `identify_lines(method="hypotheses")` selectable, not the default, with the sweep of the H I (purity 0.96). The numbers against `doublets`: on the identification of the metals the same completeness and a lower purity (grid full CIV 0.868/0.972 against 0.870/0.993, robustness 0.771/0.789 against 0.809/0.859), on the fit after it much better (full 1558 true components against 1242, the widths of the pulls 1.6-2.2 against 3.9-5.2, 55 spurious against 12), 5.7 s median to identify against 0.17 s; the Ly-a/Ly-b pairs of the forest not yet working (purity 0.80 against 0.84). What did not work, and why: every remaining failure is two hypotheses with the same chi2 (the rarer species of the sweep, F174; the telluric doublets, F172; a metal of the forest against two Ly-a), which the criteria cannot separate and the evidence, with priors of population, separates only on the ties (7c.4d-quater); what decides lies outside the pixels of a group (the coherence of a system, the width, the incidence, the tellurics), and the comparison one group at a time, against an under-modelled background and a fixed continuum, cannot see it. Hence block 7e, the whole model. Decided at the closing (Guido, 30 November 2026): SpIC_H at the centre, the evidence on the near-ties (row 7e.1); 7c.4g material of 7e; F182 (the priors of `evidence.py`). Moved to block 7e: 7c.4e, 7c.4f, 7c.4g, 7c.5, 7c.6, 7c.7, 7c.8. Open findings carried to 7e: F164, F168, F172, F174, F182; F170 decided (the chain of 7e).

*7d – Components and fit*

| PR | Content | Model | Estimate | Done |
|---|---|---|---|---|
| 7d.1 | Design document (short): flags and uncertainties of the components (F52, F116: unresolved, saturated, absurd errors), the addition of components from the residuals (F58, F118), the acceptance of a component or an ion (F121), the components at `max_logN` = 19 in the forest fits, the fits at low resolution (F59) | Opus | 3-4 h | folded into 7d.2 for the flags (its design in the details below, "The flags of 7d.2"); the rest moved to 7e with 7d.3-7d.5 (Guido, 26 November 2026) |
| 7d.2 | F52, F116: the flags of the components whose values are not measured (`unresolved`, `saturated`, `large_errors`, `telluric_overlap`), set by the fitter. | Opus | 4-6 h | done (PR #839); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7d |
| 7d.3 | `optimize_system`: the window on every line of the multiplet (F148), a stop criterion that sees a misfit spread over many pixels (F118), the fits that do not converge (F149) | Opus | half a day to a day || moved to block 7e (Guido, 26 November 2026) |
| 7d.4 | F58: `doublets_auto` adds components from the residuals (with 7d.3); to be reviewed on the joint recipe of 7c.4e, whose refinement by the residuals already adds components (F170, 20 November 2026) | Opus | 1 day || moved to block 7e (Guido, 26 November 2026) |
| 7d.5 | F121 and the forest fits: the acceptance of a trial ion of `metals_auto` by its AIC, and the components that reach `max_logN` | Opus | half a day || moved to block 7e (Guido, 26 November 2026) |
| 7d.6 | F59: the cause of the system column at R = 8900 measured, and the flag `hidden_saturation`. | Opus | half a day | done (PR #857); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7d |
| 7d.7 | F156: upper limits on the column of a species not detected (`absorbers.upper_limit`, `absorbers.delete_upper_limit`), stored and shown in the Inspector. | Opus | half a day to a day | done (PR #843); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7d |
| 7d.8 | The tabulated instrumental profile `LSFTable` (`core/lsf_table.py`) next to the Gaussian one, as a function of the wavelength. | Opus | 1 day | done (PR #852); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7d |
| 7d.9 | The Details panel of the System Inspector and the fit records (`FitRecord`: chi2, AIC, BIC, pixels, convergence) stored and exposed by the MCP. | Opus | 1 day | done (PR #840); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7d |

*Order of 7d* (block closed): moved verbatim to `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7d.

*The flags of 7d.2* (block closed): moved verbatim to `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7d.

*The Details panel* (block closed): moved verbatim to `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7d.

*Upper limits* (block closed): moved verbatim to `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7d.

*The tabulated LSF* (block closed): moved verbatim to `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7d.

**Result of block 7d** (closed on 3 December 2026, the planning conversation of the block; PRs 7d.2, 7d.9 #840, 7d.7 #843, 7d.8 #852, 7d.6 #857, in this order, the second lane of the phase). The fitter now says when a value is not measured: the flags `unresolved`, `saturated`, `large_errors`, `telluric_overlap` (7d.2) and `hidden_saturation` (7d.6), annotations only, in the results, the archive, the methods text, the MCP outputs and the System Inspector. Each group fit leaves a `FitRecord` (chi2, AIC, BIC, pixels, free parameters, convergence), shown by the Details panel of the System Inspector and by the MCP (7d.9). Upper limits on the column of a species not detected (`absorbers.upper_limit`, profile likelihood or equivalent width), stored in the system list (7d.7). A tabulated LSF as a function of the wavelength, in the metadata and the archive, used by the convolution when present, the Gaussian path unchanged (7d.8). F59 measured (7d.6): not the convolution, but the saturation hidden by the decomposition (one fitted component for a blend of narrow saturated ones, F176), now flagged. Closed or fixed: F52, F59 (the cause; the remedy is F176), F116, F156, F183. *Left to block 7e*: the decomposition where the data and the model disagree (F58, F118, F176, with 7d.3 and 7d.4), the acceptance of an ion (7d.5, F121); the flags of 7d are the input of step 1 of the holistic flow. *After phase 7*: the fit of several spectra at once (orders not merged, the exposures of a combined spectrum, each with its LSF and tellurics: F186, section 5, "Path"). The numbers of the pipelines are unchanged by the block (annotations, a new recipe, a convolution used only with a table).

*7e – The whole model* (Guido, 26 November 2026: after 7b, a single design for the emission and the absorption together, in place of continuing 7c)

**The holistic flow** (Guido, 26 November 2026, to be measured by 7e.0 and designed in 7e.1): (1) a first pass that models the continuum and the absorption together (a spline and free lines, no species assumed for the cosmological lines, a minimal telluric model), until the model explains the spectrum (the stop by the evidence, the reduced chi2 as a check); (2) candidate systems from the fitted lines, by the ratios of their fitted wavelengths, from the doublets, the forest left out until enough robust candidates are found on the red side (the velocity structures compared, not single components, F170; the odds of a chance coincidence from the density of the fitted lines, F174 direction 2); (3) the fit again with the identifications, which are improved (a constrained system has fewer parameters than its free lines with the same chi2, so the evidence prefers it: the problem of the same chi2 of 7c), with the search of partners and other ions at the known redshifts (the weak lines below the threshold alone, F57). The eight steps of the expert (row 7c.4e) work on the fitted lines. Risks, for 7e.0: the degeneracy of continuum and lines in the forest at high z (a prior on the continuum), the stop rule with a wrong error spectrum (F29), the cost of a whole spectrum (windows with overlap, a local spline, the analytic Jacobian).

**Tellurics in a combined spectrum** (discussed by Guido with S. Cristiani, 26 November 2026; to be decided in 7e.1). In a spectrum combined from several exposures the telluric absorption is not a template times a depth: each exposure has its own barycentric shift (tens of km/s) and depth, and the clipping of the combination removes pixels of some exposures depending on the tellurics and on the astrophysical lines (Cristiani: so the combined absorption is not a true sum and cannot be fitted correctly, above all where it overlaps astrophysical absorption). Guido: a usable model, not a physical one, fitting the observed telluric profile with several components (not Voigt), together with the astrophysical model. Proposed: telluric components as nuisance lines, allowed only at the positions of the telluric lines of the template within the range of the barycentric shifts of the exposures (from the headers when there), with a width not below the instrumental one and their depths within a band of a molecule loosely tied (a prior); the evidence decides telluric against astrophysical; the astrophysical components that overlap a telluric one flagged (7d.2) and their errors not trusted; a per-exposure correction made before the combination (the column `telluric` of 7-ter, Molecfit) used when the data bring it.

**Benchmark in development** (proposed, Guido, 26 November 2026, to be confirmed on the PR that wrote it): during the development the benchmark confirms the direction, it does not assess everything. A PR runs the development set of 7a.1-bis (minutes) with the numbers of its question and a look at the fits of a few mocks and of the development spectra; the full benchmark runs at the milestones (on the grid `realistic` of 7a.1-ter, which replaces `full` and `robustness`; those two frozen as history, run once more at the closing, 7.Z: Guido, 9 December 2026) (the end of a prototype, before a default changes, the closing), in the background or in the private workflow, not before each merge: a regression it finds is a finding. To make it cheaper: the truth map cached (about 50 s per mock today).

| PR | Content | Model | Estimate | Done |
|---|---|---|---|---|
| 7e.0 | The experiment on step 1 of the holistic flow (`benchmarks/holistic_step1.py`, report in `design/whole_model.md`, section 1): the joint fit of a continuum spline and free lines holds as the backbone. | Opus | 1 day (4-5 h the script, about 1 h of CPU, 2 h the report and figures) | done (PR #856); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7e |
| 7e.0-bis | The experiment of 7e.0 with the moves it lacked (removal of lines, bound on b), `design/whole_model.md` section 2 (the reading in #862). | Opus | half a day | done (PR #861); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7e |
| 7e.1 | Design document of the whole model, `design/whole_model.md`, read by Guido (every proposal accepted). | Opus | 1 day, then Guido's reading | done (PR #863); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7e |
| 7e.1-bis | F182: the priors of `fitting/evidence.py` verified on the articles (`design/whole_model.md` section 8); the corrections applied in #866. | Opus | 2 h | done (PR #865); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7e |
| 7e.2 | The prototype of step 1 in the package, `fitting/first_pass.py` (`first_pass`), not called by the pipelines. | Opus | 2 days | done (PR #873); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7e |
| 7e.2-bis | The prior on the mean transmission of the forest in the prototype of step 1 (`ForestPrior`, off by default), measured: not enough (its sigma is the size of the bias, the error at R 8900 is in the shape of the continuum; the realistic mocks are 2-15 per cent below Becker et al., F192); `design/whole_model.md` section 10. | Opus | 1 day | done (PR #880); the detail in `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done", 7e |
| 7e.2-ter | The stiffness of the continuum of the forest in the prototype of step 1, the cheaper prior on the shape suggested by 7e.2-bis (`design/whole_model.md` 10.3-10.5: the error of the forest at R 8900 is in the shape of the continuum from window to window; the knots at 8000 km/s took the median bias to 0 and doubled the scatter). An option of `first_pass` (`forest_stiffness`, None: off, the default; no number changes without it): a penalty on the second differences of the coefficients of the spline with their peak in the forest and in the Ly-b region, relative to the level of the continuum (residuals (c[j-1] - 2 c[j] + c[j+1]) / (s c[j]), s the allowed fractional curvature per knot), appended to the residuals of the fits of the windows (the rows that touch a free coefficient, the others fixed) and to the polish of the spline, beside its present weak smoothing; the knots unchanged (4000 km/s). Measured with `benchmarks/first_pass_step1.py` (variants `fallback_stiff_<s>`, the fallback rule): first a grid of s (e.g. 0.05, 0.02, 0.01, 0.005) on `r8900` and `crowded_r8900` (5 minutes each), then the best one or two on the whole development set and on the forest windows of 7e.0, against the fallback records of 7e.2 (the runs are deterministic). The goal: the median bias of the forest at R 8900 and z_em 4.5 smaller without a larger scatter, R 45000 and the Ly-b region not worse. Report in a section 11 of `design/whole_model.md`; if no s helps, say so, with the numbers. After 7e.2-bis | Sonnet (a measure with its criterion decided; the design of the penalty fixed here) | half a day, 4-6 hours of CPU | Measured, no s helps (`design/whole_model.md` section 11): at the designed rule (rows that touch a free coefficient) every s of 0.05-0.005 is worse than the fallback on `r8900` and `crowded_r8900` (bias to -30 %, scatter 18-29 %; one LinAlgError at s 0.02), the neighbours not yet fitted pulling at the mean-flux start; with only the rows of fitted coefficients (diagnostic `stiffness_fitted_only`) s 0.05 gives -2.7 / 12.8 against -4.5 / 5.4 and tighter s changes the sign: the bias is traded for the scatter. The full dev set not run. Option `forest_stiffness` stays, off. Open for Guido: the rule of the rows; the prior from outside (red side, PCA). PR open on base master. |
| 7e.3 | The tellurics as parts of the model (4.7; the approach of 7b.6 decided, decision 4): the column `telluric` when the data bring it, the template per molecule summed over the barycentric shifts of the exposures, the nuisance components that are not Voigt, the two rules (no doublet on telluric pixels unless it beats the telluric explanation by more than T; the flag `telluric_overlap`); F54, F155, F172. After 7e.2 | Opus | 1-2 days | |
| 7e.4 | The DLAs (and sub-DLAs, Lyman-limit systems) as components found first, with no knots in their wings, and the BALs as regions (4.5, 4.6, decision 3). After 7e.2 | Opus | 1 day | |
| 7e.5 | Steps 1-2 of the expert (outside the forest) on the fitted lines, joint per phase (7c.4f, F174 direction 1), the test of the doublets from the fitted lines (decision 10); step 3 of the flow on them, the fit with the identifications (5.5, 5.6); the chain of atomic recipes with the names of 5.7 (7c.4e, F170). After 7e.2 | Opus | 1-2 days | |
| 7e.6 | Steps 3-5 of the expert (the Ly-a forest; the width as a filter, 7c.4g). After 7e.5 | Opus | 1 day | |
| 7e.7 | Steps 6-8 of the expert (the Lyman series, the Ly-b region). After 7e.6 | Opus | 1 day | |
| 7e.8 | The outputs (7c.6, 5.8). After 7e.5 | Sonnet | 2 h | |
| 7e.9 | The GUI (7c.7, 5.8), the screenshots. After 7e.8 | Opus | half a day | |
| 7e.10 | The default (7c.8, 7b.5), the release notes, the full benchmark on the grid `realistic` (7a.1-ter; Guido, 9 December 2026) | Sonnet | 2 h | |

*Closing*

| PR | Content | Model | Estimate | Done |
|---|---|---|---|---|
| 7.Z | Closing of the phase: "Result of the phase", the progress table, the rules in force, `CLAUDE.md`, the detail to `ROADMAP_HISTORY.md`; the full benchmark on the grid `realistic`, and a last run of the frozen grids `full` and `robustness` against their reference, for the continuity with the benchmark before phase 7 (the paper; Guido, 9 December 2026), and the slow tests on the final master; the release | Sonnet | 2 h | |

*Order* (revised, Guido, 26 November 2026, after the holistic flow). Done: 7a.1, 7a.2, 7a.5, block 7c (7c.1-7c.4d-quater and its closing, 7c.Z, 30 November 2026). Then: 7e.0 (the experiment on step 1; done, 3 December 2026); 7e.0-bis (the same with the removal of lines and b bounded, before 7e.1: Guido, 3 December 2026); 7e.1, one design document of the whole model (its first chapter what 7b.1 was), read by Guido; the prototypes of 7b that stand alone (7b.2 reduced to the starting continuum without the bias of F168, 7b.3, 7b.6, the DLAs as components) and those of 7e, with a planning conversation of block 7e. 7a.1-bis (the realistic mocks) and 7a.1-ter (the development set, its metrics and the grid `realistic`; split by Guido, 9 December 2026) before the prototypes are measured, on the second lane, free after block 7d, in parallel with 7e.1-bis. In parallel, a second lane of phase 7 (Guido, 26 November 2026): 7d.2 (with the flags of 7d.1), 7d.9, 7d.7, 7d.8, 7d.6 ("Order of 7d"; block 7d closed on 3 December 2026, "Result of block 7d"), now a single lane; at most one PR of the main lane (7b, 7e) and one of 7d open at a time, besides one of 7-bis. 7a.3 and 7a.4 done before the prototypes of 7e are measured (block 7a closed on 15 December 2026, "Result of block 7a"). Checkpoints with Guido after 7e.0 and after the first prototype of step 1. Estimate (26 November 2026): 4-6 weeks of the sessions, the closing of the phase in early to mid January 2027; the paper after it (the run on the 20 test spectra, the analysis, the writing). *The prototypes of 7e* (written at the planning of 7e from section 6 of `design/whole_model.md`, passed as it is by Guido, 4 December 2026, decision 12): 7a.1-bis and 7e.1-bis (F182) first, then 7e.2 and the checkpoint on the criterion of the stop; after it 7e.3, 7e.4 and 7e.5, then 7e.6, 7e.7, 7e.8, 7e.9, 7e.10; 7b.3 (z_em) stands alone, at any time. The prior on the shape of the continuum of the forest in 7e.2 if R 8900 needs it, otherwise a PR of its own after 7a.1-bis.

*Findings* (register, 3.2): F51, F52, F53, F54, F56, F57, F58, F59, F68, F93, F116, F118, F119 (the scoring), F121, F148, F149 (the criterion), F153-F156, F164 (the calibration of the credibility, with 7c.2), F168, F170, F172, F174, F182 (from block 7c); F60 (the 0.055 sigma bias, closed in phase 4, its rest here); #455.

**Orchestration of the conversations** (agreed with Guido, 13 November 2026; the criterion that spends the fewest tokens). The state of the phase lives in this section, not in a conversation. Each PR has a conversation of its own, opened by Guido with the model of the plan and a prompt of a few lines that points to its row here; it reports through its PR description and the update of its row. A planning conversation per block (7a, 7b, ...), not one for the whole phase: it starts from this section, writes the details of the block, opens the sessions of its PRs (title `<PR> · <subject>`, the model of the plan, the tag of the block, a prompt that points to the row), reviews only the PRs of judgement (description, `git diff --stat`, the central files) and closes when the block closes. No conversation follows the sessions it opened or reads the transcripts of another (`CLAUDE.md`, "Choice of the model").

### Phase 7-bis – Small fixes
Agreed with Guido in the review of the findings of PR 13 of 6-quater and with the scope of phase 7 (13 November 2026): what changes how the results are exposed, stored, packaged or shown, and the bugs outside the algorithms; no algorithm of the continuum, the identification or the fit. Interleaved with phase 7 (Guido, 13 November 2026; the rules in "Plan" of phase 7). Some PRs wait for a choice of Guido, written in the row.

| PR | Content | Model | Estimate | Done |
|---|---|---|---|---|
| B1 | F101: `AppController.run_recipe` corrected (the console is kept); the comment of `_NE_GLOBAL_DICT` (`core/spectrum_expressions.py`), which says that `median`, `mean`, `std` work in NumExpr (F128: they do not; no change of behaviour) | Sonnet | 1 h | done (13 November 2026): `run_recipe` runs the recipe through the registry (`recipes.run`), synchronously, on the session given, and returns the new session or the value (Guido's choice); `tests/test_gui_scripting.py` |
| B2 | F152: the `model` column recomputed from the new parameters after `update_component(s)` and `update_constraint`, without a fit (proposed), or the warning "please refit" turned on again; choice: Guido | Sonnet | 2 h | done (16 November 2026; choice of Guido: the model redrawn): `update_component`, `update_components` and `update_constraint` (with a link) recompute the `model` column from the new parameters, without a fit (`_redrawn` in `recipes/absorbers.py`, as `delete_component`); nothing is done without a `model` column (never fitted) or without a continuum; freezing or freeing leaves the model as it is. The snapshots of the manual fits with `update_*` or a link changed in the `model` only (components unchanged); the fits do not change. The instructions of the MCP server and `docs/tutorials/agents.md` say it. The GUI dialog stays off (it would say "refit" to see the model: now not needed). Tests: `tests/test_update_redraws_model.py`; the `resol` of the parsing cases is now 20000 instead of 2 (R=2 exhausted the memory of the convolution, now that the model is computed: not a case of use, see the note of F152) |
| B3 | F151: the tooltips of the entries from `details` or from a `tooltip` key of the registry; choice: Guido | Sonnet | 2 h | done (16 November 2026): from `details` (Guido's choice); `RECIPE_TOOLTIPS` removed; the 10 `details` over 200 characters shortened, a test keeps them ≤ 200 |
| B4 | F114: the `[bayes]` extra in the Docker image (its size measured) or the description of the tool saying it is not there | Sonnet | 1-2 h | done: the extra is in the image (+~1.7 MB, measured with pip: no Docker daemon here; Guido chose it, 16 November 2026) |
| B5 | F30: the edges of `running_std` (and of `running_mean`, unused in the package since #465: corrected or removed); changes the numbers of `calculate_running_std` at the edges, with Guido's agreement first | Sonnet | 1-2 h |  done (16 November 2026): truncated window at the edges for both functions (Guido's choice); `running_mean` corrected, not removed; 2 snapshots regenerated (h=1, 10: only the first/last h pixels differ) |
| B6 | F84: the reference redshift of a conversion of the x axis to velocity kept with the spectrum, and used by the conversions back | Opus | 3-4 h | done (16 November 2026; the design agreed with Guido; PR #779): `SpectrumData.z_ref` (None for an axis in wavelength), set by `x_convert`, read by `Spectrum.axis_z_ref()` (z_em when not known: an axis loaded in velocity, an archive saved before), kept in the `.acs2` (FITS key `Z_REF`, written only for an axis in velocity: the old archives read as before) and in the exported CSV. `x_convert` back to wavelength at the z_ref kept (another one refused, `InvalidParameter`); velocity to velocity re-centred at a z_ref given (before: the values unchanged); `'_current_'` is z_em from a wavelength, the z_ref kept from a velocity. The ticks of the systems, `rebin` and `coadd` use it; two axes in velocity with different z_ref are not combined (`stitch`, `coadd`, `equalize`). The MCP summary of the spectrum says it (`z_ref`). No snapshot changed; nothing in the pipelines converts to velocity. Tests: `tests/test_velocity_axis_z_ref.py`, one in `tests/test_main_plot_systems.py`. Found: F159 |
| B7 | F72: the boolean masks follow a `rebin` or a resampling (the rule, e.g. a new pixel masked if any old pixel in it was: Guido) | Sonnet | 2 h | done (16 November 2026; rule chosen by Guido: *any*, a new pixel is masked if any masked old pixel overlaps it; beyond the data and in gaps False; *Co-add* carries no column but now says so): `follow_mask` in `core/spectrum_operations.py`, used by `rebin` and `resample_on_grid`; no snapshot changed (the masks were dropped before) |
| B8 | F102: the refit of the cleanup of `lya_auto` and `forest_auto` limited to their region; the slow tests (it changes the numbers of these pipelines, not of the benchmark) | Opus | 2-3 h | done (16 November 2026; region chosen by Guido; PR #786): `lya_auto` was already limited (6-bis, PR 4c); `forest_auto` works in `all_ly_forest` (Lyman limit to Ly-alpha emission): the identification on a copy of `abs_mask` restricted to it (the mask of the session given back as it was), both refits with `region_limit`; a CIV of the red side is no longer refitted (`test_forest_auto_does_not_refit_the_red_side`). No snapshot, slow test or benchmark pipeline runs `forest_auto` (off the menus: scripts and MCP); F162 found. Guido's iterative scheme for the whole forest (Ly-alpha forest first, then the higher orders, then Ly-alpha in the Ly-beta/gamma/delta forests, to convergence) is for 7c/7d, not here |
| B9 | The outputs: F112 (the immediate contradiction of `IdentificationSummary`, before 7c.6 rebuilds it), F149 (the reason of a rejected candidate in the report of `optimize_system`, not "AIC changes by inf"), F157 (the chi2 of the groups in the result of every fit) | Sonnet | 2 h | done, 16 November 2026 (PR of the branch `claude/b9-fit-outputs`): F112 (the systems of the summary come from `extra['candidates']`), F149 (the reason and `converged: False` in `tried`, `start_fit` in the report), F157 (`chi2r` in `components_changed`, `fit` also when a fit changes components); only outputs, the numbers of the fits unchanged |
| B10 | F115, the mechanical part: the declared gaps out of the methods text, the name of the spectrum, `session_methods` writing the text to a file; the prose of the paragraphs after phase 7 (Guido's text) | Sonnet | 2 h done, 16 November 2026 (PR of the branch `claude/b10-methods-text`): the declared gaps are out of the text and listed in `MethodsText.gaps` and the `gaps` of the result of `session_methods`; a generic name of the session (`spectrum`, `session`, ...) no longer names the spectrum; `session_methods(path, overwrite)` writes the text to a file (`write_methods`), the file and folder rules in the docs; the prose of the paragraphs is untouched (Guido's text, after phase 7). Tests: methods text, MCP sessions/server/gaps, registry, menus, session log; ruff, mypy. Slow tests and benchmark not needed: only the text produced changes |
| B11 | F158: the residuals under `spectrum_plot`, and a plot of several transitions in velocity around a redshift, as MCP tools (the plotting of `astrocook/plotting.py`) | Sonnet | 2-3 h | done (16 November 2026): `spectrum_plot(residuals=)` and the new tool `spectrum_plot_velocity` (names, defaults and results chosen with Guido); the helpers shared with the Inspector in `plotting.py`; the Inspector untouched (F163); no number changes |
| B12 | `SystemList._compute_fixed_aic` (`core/system_list.py`) removed: called by nobody since 7a.5 (`evaluate_model` computes the statistics of a model on fixed pixels); no change of behaviour (Guido, 16 November 2026) | Sonnet | 1 h | |
| B13 | Two MCP tests that failed intermittently under pytest-xdist (the warning of `run_recipe`, the progress notifications; found in PR 7d.6, #857) | Sonnet | 1 h | done (3 December 2026, #860): the leak was `logging.disable(logging.WARNING)` of `run_point` of `benchmarks/validate_mocks.py`, called by `test_robustness_point` and never restored, which silenced warnings and progress lines for the later tests of the worker; an autouse fixture of `tests/conftest.py` restores `logging.disable` after each test. Tests only, no change of the package |
| B14 | The plan compacted (Guido, 10 December 2026; `CLAUDE.md`, "Token economy"): the section of phase 7 is about 165 KB (some 40 thousand tokens, read at the start of every session); each row done reduced to one sentence (what, the PR number, where the detail is), its text moved verbatim to `ROADMAP_HISTORY.md` (a section "Phase 7: the detail of the rows done", by block), the same for the details paragraphs of the blocks closed (7c, 7d) and the closed findings still in the register; nothing deleted, every PR and finding number still found by `grep` in one of the two files; the missing PR numbers added (7d.2 #839, 7d.7 #843, B13 #860). No change of meaning: the open rows, the rules in force and the decisions untouched. The size of the section before and after in the PR | Sonnet | 2 h | done (10 December 2026, PR of B14): 28 rows done of 7a, 7c, 7d and 7e reduced to one sentence with their PR (the missing numbers added: 7d.2 #839, 7d.7 #843, B13 #860); the detail paragraphs of block 7d and 27 closed findings of the register moved verbatim to `ROADMAP_HISTORY.md`, "Phase 7: the detail of the rows done" (checked by a script: every line removed from `ROADMAP.md` is found verbatim there, and every PR, finding and row number of the old text is still found by `grep` in one of the two files). Section of phase 7: 164.6 KB -> 41.5 KB (`ROADMAP.md` 379 KB -> 230 KB; `ROADMAP_HISTORY.md` +158 KB). The results of blocks 7c and 7d and every open row left as they were |

**Result of the phase** (13-16 November 2026; one conversation per PR, opened by the planning conversation, each merged before the next opened):
- *What was done.* B1 (#772): the script console's `app.run_recipe` runs the recipe on the session given through the registry (F101); the comment of `_NE_GLOBAL_DICT` corrected (F128). B2 (#774): the `model` column redrawn after `update_component(s)` and `update_constraint` (F152). B3 (#775): the tooltips of the menus from `details` (F151). B4 (#776): the `[bayes]` extra in the Docker image (F114). B5 (#778): the truncated window at the edges of `running_mean` and `running_std` (F30). B6 (#779): the reference redshift kept with the spectrum (F84). B7 (#780): the boolean masks follow `rebin` and the resampling, rule *any* (F72). B8 (#786): `forest_auto` limited to `all_ly_forest` (F102). B9 (#788): the outputs of the identification and of the fits (F112, F149, F157). B10 (#790): the methods text without the declared gaps, `session_methods` to a file (F115, mechanical part). B11 (#791): the residuals under `spectrum_plot` and the new tool `spectrum_plot_velocity` (F158).
- *Numbers that changed, each with Guido's agreement.* B5 (the edges of `calculate_running_std`; two snapshots regenerated), B7 (the masks are kept, not dropped), B8 (`forest_auto`; the slow tests 5/5). The other PRs change what is exposed or stored, not the numbers (each PR says in its description which tests were run and why the numbers cannot change).
- *Found along the way.* F159 (the recipes that fail on an axis in velocity), F161 (the integer columns interpolated by `rebin`), F162 (`z_em_margin_kms` in the pipelines of the forest), F163 (the two pieces of code of the velocity plot): open, to be reviewed with Guido.
- *Left.* F28 (with 7c.3), F15 (the X-Shooter VIS/NIR data), the prose of F115 (after phase 7, Guido's text).

F15 (`equalize_and_stitch` with narrow absorption) waits for the X-Shooter VIS/NIR data; if they have not arrived by the closing of phase 7, it is closed as not verifiable, the bias documented. F28 (the Bayesian samples in the archive) goes with 7c.3 (one mechanism for the structured data of the archive). Not in the phase (not scheduled yet): the technical issues of 3.1 (#424, #471, #478, #479, #446, #437, item 2 of #573) and the test of `gui/corner_plot.py`.

### Phase 7-ter – External models (release 2.8.0)
Requested by V. D'Odorico (20 November 2026): load into a spectrum the telluric models made by a collaborator (Molecfit fits of the spectra of a sample, ASCII files with the columns `x xmin xmax trans_molecfit dy`), so that the transmission is used with the continuum in the normalization of the fits of the absorbers, as for the spectra that already carry it. Agreed with Guido (20 November 2026):
- the files of the models are models, not spectra: the relevant columns are `x` (with `xmin`, `xmax`) and the transmission; the `dy` of those files is the error of the science spectrum (in counts), left there for the co-addition, not an error of the model, and is ignored;
- a model is a column of the spectrum with a role, not a session of a new kind: one recipe, `import_model`, which reads a file (or the spectrum of another session), takes the column of the model, brings it onto the grid of the spectrum (a copy when the axis is the same within a tolerance, otherwise an average over the pixels, `xmin`-`xmax`) and writes it in the column of its role, with undo, log and archive for free; in the registry (so scripts and MCP), from *File > Import Model...*;
- the roles: `telluric` (the transmission, dimensionless, 1 beyond the model), `cont` (a continuum, in the unit of the flux, NaN beyond it), `model` (an absorption model, in the unit of the flux as the `model` of Astrocook, or normalized and multiplied by the normalization at the import; the normalization beyond it); all in 2.8.0, one PR each;
- the column of the transmission is `telluric` (the name of `design/identification.md`, section 7, and of 7b.1), `telluric_model` (read by the core until now) an old name, renamed at the load;
- a spectrum that carries a telluric column is recognised at the load (point 2 of V. D'Odorico): the column goes to `telluric`, unless the flux is already corrected, which the spectrum says with a flag of its metadata (`TELLURIC_CORRECTED`, `design/identification.md`, section 7): with it the normalization is `cont`, without it `cont × telluric`;
- the models are in the frame of the spectrum (those of the request barycentric, as the spectra): no shift at the import;
- the automatic continuum (`fit_continuum` estimates `cont` on the flux as it is) is out of these PRs;
- out of the block, to be discussed again (Guido): the co-addition of telluric models fitted on the single exposures, formatted as spectra, to rebuild the signature of the co-added science spectrum (the weights of `coadd` are 1/dy², so the models need the `dy` of the science exposures; no equalization and no clipping for them; the weights of the two co-additions coincide only if the science exposures were not rescaled differently);
- release 2.8.0 (not 2.7.2: new functions), made from `release/2.7.x` (2.7.1) with the commits of these PRs cherry-picked, so that it holds nothing of phase 7 (7c.1 changes the identification, 7c.3-7c.4 are not complete); phase 7 goes into 2.9.0 or 3.0.0.

*Proposal for phase 7, not of this block* (Guido, 20 November 2026; to discuss in the conversation of 7b): a simultaneous fit of the absorbers (Voigt parameters) and of "telluric systems" (atmospheric parameters), the tellurics with one component per exposure for the different barycentric shifts. Noted at the planning: the shifts of the components are known (the BERV of each exposure) and so are their weights (those of the co-addition), so that only a few atmospheric parameters stay free (free shifts of the exposures of one night, within about 1 km/s, are degenerate); the telluric parameters are global and the Voigt ones local, so the fit has two levels (the tellurics on the regions without absorbers, then the local fits with cont × telluric × absorption, at most a scale of the tellurics free there), which is also the *telluric* hypothesis of the identification (k = 0 locally); the templates of SkyCalc leave residuals of a few per cent in the deep bands against a line-by-line model (Molecfit), so the import of an external model stays useful. Continues 7b.6 and 7c.5.

| PR | Content | Model | Estimate | Done |
|---|---|---|---|---|
| T1 | The column `telluric`: the core (`Spectrum.norm`, `fit_continuum` with `renorm_model`, the columns of `smooth`, the calibration from magnitudes) reads `telluric`; `telluric_model` renamed at the load of the archives (as `sanitize_legacy_tellurics`) and of the files; the docs that name it. The flag `TELLURIC_CORRECTED` in the metadata (kept in the archive), read by `Spectrum.norm`, settable by the user (proposed: a parameter of `set_properties`). The telluric columns of the loaders (FT4): the transmission of the X-Shooter loader (`mtrans` of `TELLURIC_DATA`) and the `TELLURIC` of PypeIt to `telluric`, the flag set where the flux is already corrected (to verify on the ESO Phase 3 standard and on a sample file: the comment of the X-Shooter loader takes `FLUX_REDUCED` as the uncorrected flux, which is not established); the ESPRESSO S2D `telluric_corr` (a transmission or its inverse?) left as it is until a file is checked. Characterization tests first; for the archives and the spectra without a telluric column the numbers cannot change; the spectra of the loaders with one change on purpose (the CHANGELOG says so) | Opus | half a day | #808 (branch `claude/7ter-t1-telluric-column`), about 2 h: `core/telluric.py` (the column, the flag, `migrate_telluric` when a spectrum is built, as the resolution: `telluric_model` → `telluric`, a boolean `telluric` of V1, the mask of `telluric_mask`, → `telluric_mask`, a `telluric` met with `telluric_model` → `telluric_unused`), `set_properties(telluric_corrected='yes'|'no')`; numbers unchanged but for the ASCII telluric files (their `telluric` now enters the normalization); the X-Shooter flux taken as corrected, to verify (FT4); FT5 (`sanitize_legacy_tellurics` never called) |
| T2 | `import_model(source, kind="telluric", column=None)`: the mechanism of the block with the role `telluric`. One reader of the tables by column name, shared with the loaders: ASCII with a commented header or without, separated by spaces, tabs or commas, the CSV and ECSV of `export_ascii`, the FITS of Astrocook, the Molecfit outputs (`mtrans`); the column of the model by a known name (`telluric`, `telluric_model`, `trans_molecfit`, `mtrans`, `TELLURIC`) or given; `source` a file or another session. The grid: copy within a tolerance, otherwise an average over the pixels (a mask of the pixels the model does not cover); a model that does not overlap the spectrum refused. The ASCII spectra with named columns opened by the same reader (FT2), their telluric column recognised as in T1; the loader `ascii_telluric_model` absorbed (FT1): a file with a model and no flux, opened as a spectrum, refused with a message that points to *File > Import Model...*. The GUI entry and its dialog (file, role, column), the MCP schema; the tutorial (a section on the external models, in the continuum tutorial or a page of its own) and a screenshot of the dialog. FT3 (`import_ascii`) to review with Guido here | Opus | half a day to a day | #811 (branch `claude/7ter-t2-import-model`), about 3 h: `import_model(file_path, source_session, role='telluric', column)` (two parameters for the source rather than one `source`: a file and a session are different kinds for the registry, the dialog and the MCP schema; `role` rather than `kind`, the word of the decisions, `kind` being a key of the registry); the roles a table, `MODEL_ROLES` of `recipes/_models.py` (the column, the names, the value beyond, the check of the values, what to say after): T3 and T4 add an entry and a choice of `role`; the grid in `core/model_grid.py` (a copy where the model is on the grid of the spectrum within 0.1 pixel over the overlap, also a part or a wider grid; otherwise the average over the pixels, the integral conserved; a pixel covered in part mixed with the value beyond when it is finite; the threshold 0.1 pixel and the coverage 0.999 confirmed by Guido, 20 November 2026); the reader `io/tables.py` (text with a header, also commented, separated by spaces, tabs or commas; ECSV; FITS, one row of arrays flattened, the axis borrowed from another extension of the same length; the axis in nm without a unit in a text file, the rule of the FITS loaders for FITS), shared with the new loader `ascii_table` (FT2, FT1; the old format name an alias) and with `_load_named_csv`; a transmission with a unit refused, values outside 0-1 a WARNING, the flag `TELLURIC_CORRECTED` a WARNING; the dialog: the generic one, with a *Browse...* button for `file_path` and the open sessions; tutorial `docs/tutorials/external_models.md`, screenshot `external_models_import_dialog` made on a mock with the O2 A band (public data: the private spectra of the screenshots were not reachable from the session). FT3 (Guido: the minimal checks) fixed; FT5 deferred by Guido to R or later. No number of the fits changes (the spectra without a telluric column and the CSV files are read as before); the old ASCII telluric files no longer get their transmission in `model`. Tested by Guido on the Molecfit models of the request (copied, as expected); from that test: the dialog brought back in front after *Browse...*, a tolerance of 1e-3 for the warning on a transmission beyond 0-1 (the models reach 1 plus a little; confirmed by Guido, 20 November 2026, as the 0.1 pixel and the 0.999 above: so said next to the constants, `TRANSMISSION_TOLERANCE`, `SAME_GRID_TOLERANCE`, `COVERED_FRACTION`, in T3), and the findings FT6-FT8 |
| T3 | The role `cont`: a continuum in the unit of the flux (checked and converted as in `import_ascii`; a normalized one refused, or multiplied by nothing: to decide in the PR), NaN beyond the model; `renorm_model` as in `fit_continuum` (the `model` follows the new continuum, choice of the user) | Opus | 2-3 h | #813 (branch `claude/7ter-t3-import-cont`), about 1 h 30: the entry `cont` of `MODEL_ROLES` (names `cont`, `continuum`; NaN beyond, only the pixels covered in full, as in the grid code) and `role` choices `telluric`, `cont`. Decided with Guido (20 November 2026): a column with a unit converted to the unit of the flux (`spectral_density` at the wavelengths of the model, so also per unit frequency), refused if it cannot be (a length; a physical flux into `arb_flux`); without a unit taken in the unit of the flux and refused when its median and that of the flux, over the pixels covered, differ by more than a factor 10 (`CONTINUUM_SCALE_FACTOR`: a normalized continuum is refused, not multiplied); NaN beyond the model also where the spectrum had a continuum (a WARNING with the pixels left without one); `renorm_model` a hidden parameter as in `fit_continuum` (`True`, `agents: False`, the GUI asks with the same dialog), so the signature gains one parameter at its end: the model divided by the old continuum and multiplied by the new, kept as it was where either is not finite. Two new fields of `ModelRole`, `check` (on the grid) and `renormalizes_model`. Files: `recipes/_models.py`, `recipes/file.py`, `gui/main_recipes.py`, `core/model_grid.py` (comments only), tests `test_import_model.py`, `test_recipe_registry.py`, `docs/tutorials/external_models.md`, `CHANGELOG.md`. No number changes but those of the new role (the role `telluric` and the other recipes untouched) |
| T4 | The role `model`: in the unit of the flux, or normalized (0-1, multiplied by `cont × telluric` at the import: a continuum needed); the normalization beyond it; the docs say that a fit overwrites it and that it is not tied to the system list | Opus | 2-3 h | #814 (branch `claude/7ter-t4-import-model-role`), about 1 h 30: the entry `model` of `MODEL_ROLES` (name `model`) and the `role` choice `model`. Decided with Guido (20 November 2026): "normalized" said by the user, a new parameter `normalized: bool = False` at the end of the signature (a box in the dialog, visible to the agents), not recognised from the values; beyond the model the normalization (`Spectrum.norm`, so the continuum alone with `TELLURIC_CORRECTED`, 1 for a flux already normalized without a continuum), NaN where the spectrum has none, with a WARNING (as the continuum of T3). In the unit of the flux the model is prepared and checked as a continuum (`_prepare_in_flux`, shared with `cont`; without a unit the factor 10 of `CONTINUUM_SCALE_FACTOR`, the refusal pointing to `normalized=True`), the pixels not covered in full taking the normalization; normalized: dimensionless (a unit refused), 0-1 with the tolerance of a transmission (a WARNING beyond), 1 beyond and mixed at the edges as a transmission, then multiplied by the normalization, refused without one; `normalized=True` with another role an `InvalidParameter`. Two new fields of `ModelRole`, `normalizable` and `beyond_is_norm`. The imported model is not tied to the system list: a fit, or a change of the components that redraws the model (`_redrawn`, `_without_components`), overwrites it (tested). Files: `recipes/_models.py`, `recipes/file.py`, tests `test_import_model.py`, `docs/tutorials/external_models.md` (section 6, *The Absorption Model*), the screenshot `external_models_import_dialog` (the new box), `CHANGELOG.md`. Depends on T1-T3 only. No number changes but those of the new role (a log message of `cont` changes its words) |
| FT7 | The redshift cursor must never change the area of the plot (FT7, Guido, 20 November 2026): the label of the cursor out of the constrained layout (`set_in_layout(False)`) and kept inside the axes, also when the first line of the cursor is out of view; a test that the axes keep their position when the cursor opens | Sonnet | 1-2 h | done: PR FT7 (branch `claude/ft7-cursor-label-layout`; `pyside_plot.py`, `tests/test_plot_parts.py`; no dependence on master after 2.7.1) |
| FT8 | *Set Properties* as a prerequisite (FT8, Guido, 20 November 2026): the field R left empty (the placeholder "not set" of F63) instead of "0"; the refusal of `resol="0"` stays (refuse before running); `resol=""` taken as "keep the current value" in scripts too, as the message says; a failure of `set_properties` does not drop the waiting recipe in silence (the dialog again, or a message that it did not run) | Sonnet | 1-2 h | done, branch `claude/ft8-set-properties-prerequisite`: the field `resol` of the dialog empty with "not set" when there is no resolution (`_launch_recipe_dialog`); `set_properties(resol="")` keeps the current value (scripts, log, MCP), `"0"` still refused; a failure of `set_properties` opened as a prerequisite shows the message and opens its dialog again with what was typed, the recipe still waiting (option chosen by Guido, 20 November 2026; Cancel in the dialog drops it as before); any other failure drops the waiting recipe and says in the message that it did not run. Files: `gui/main_recipes.py`, `recipes/edit.py`, `tests/test_main_recipes.py`, `tests/test_recipe_inputs_edit.py`. No number changes |
| FU1 | the depth of the undo (`session/history.py`, `core/methods_text.py`, `gui/main_sessions.py`) | The *Settings...* dialog (U2) was to have the depth of the undo, but it is not there: forgetting the oldest states changes what the program writes. `methods_text` reads `states[i - offset]` with `offset = log.current_index - current_index`, so a trimmed list makes it say that the first steps were "read from the archive"; the copy of a session as a branch (`main_sessions.py`, `states[1:current_index + 1]`) and the save (`states[0]` as the initial state of the archive) also read the list. A limit only on `can_undo` would free no memory, which is the reason for a depth. A real depth needs a pinned initial state, a count of the trimmed states used by `methods_text` and the branch copy, and tests of all three | Memory of long sessions (a state holds a copy of the spectrum); no result changes today | U2 (25 November 2026) | open; to decide with Guido whether to do it (Opus, a PR of its own) |
| R | Release 2.8.0: the branch from `release/2.7.x` (its head, the commit of 2.7.1, not the tag `v2.7.1`: see the row of 2.7.1 in "Releases"), the commits of T1-T4 cherry-picked (conflicts resolved, the tests of the files touched run on the branch), the version, the CHANGELOG (the telluric columns that now enter the normalization), the "preferred" entry of `switcher.json` on master; the tag on the release branch | Sonnet | 2 h | done (21 November 2026), about 1.5 h: the branch `claude/release-2-8-0` from `0c60404` (2.7.1) with 9 commits cherry-picked (T1 `c0c9e605` and its screenshot, T2 `a663e3ad` and `64c980d1`, T3 `13fc6ce4`, T4 `1826298f`, FT7 `c7fc5c2e`, FT8 `bc7fbd13`; the ROADMAP-only commits and the ROADMAP/CHANGELOG hunks of the others left out). Conflicts: `edit.py` (the details of `set_properties`), `CLAUDE.md` (the line on `io/tables.py`, without the archive data of 7c.3), `io/loaders.py` (`spectrum_from_table` without the `z_ref` of B6/F84, not on the branch), `tests/test_recipe_registry.py` (49 recipes on the branch: 48 + `import_model`). The scene `external_models_import_dialog` and its helper left out of `make_screenshots.py` (the mocks of 7a.1 are not on the branch; the PNG stays). Version 2.8.0 (`pyproject.toml`, `__init__.py`, `README.md`), `CHANGELOG.md` entry; on master the entry moved from Unreleased to `[2.8.0]` and `switcher.json`. Benchmark not run: no fitting, identification or pipeline code is touched, and the mocks of the benchmark have no telluric column. The tag `v2.8.0` goes on the head of the release branch (Guido) |

*Order.* T1, T2, T3, T4, FT7, FT8, R (FT7 and FT8 added after T4 by Guido, 20 November 2026), one at a time, interleaved with phase 7 (the rule of 7-bis). Each PR on master as usual; its description lists the files it touches and anything of master after 2.7.1 it depends on, for the cherry-picks of R. In all about two working days.

*Findings* (register, 3.2): FT1-FT8 (numbered apart, with the prefix FT, so as not to collide with the F numbers of the PRs of phase 7 not yet merged; Guido, 20 November 2026).

### Phase 7-quater – Software update
Proposed by Guido (25 November 2026): an entry *Software Update...* in a menu, so that the user can update Astrocook from the GUI. A side project, parallel to phase 7 (to use the waiting time of the benchmark runs); one PR at a time as in 7-bis and 7-ter, on its own `claude/...` branch while #549 is open. Agreed with Guido (25 November 2026), level 1 only (a fully automatic update is not wanted, and there is no Apple Developer account for signing and notarization):
- the entry (*Help* menu; on macOS also in the application menu through the Qt menu role, to check on a real macOS) asks `https://api.github.com/repos/DAS-OATs/astrocook/releases/latest` and compares its `tag_name` with `astrocook.__version__` through `packaging.version` (never string equality: the releases 2.7.x/2.8.x do not come from master). The request is made in a thread (a Qt signal brings the result back to the GUI), carries a generic User-Agent and nothing of the user, and fails silently when the network is absent (a message in the dialog only when the user asked for the check);
- what the dialog offers depends on how Astrocook is installed, recognised at run time: (1) the frozen app (`sys.frozen`, macOS): *Download* fetches the asset `Astrocook.dmg` of the release in a thread, with a progress bar, verifies its SHA-256 against the `digest` field that the GitHub API gives for every asset (no asset `.sha256`, no new step in the release process; to check on a real release at the start of the PR, with the `.sha256` asset as the fallback; when the field is missing the download goes on and the dialog says it was not verified) and opens it with `open`; the user then closes Astrocook and drags the new app into Applications (no replacement of the running app: that would need Sparkle, level 2); (2) an editable install or a git checkout: the dialog says that a new version exists and to `git pull`, and touches nothing; (3) any other install (pip: Linux, Windows, macOS from source): the dialog shows the command to run, with a *Copy* button, and does nothing else (`pip install -U git+https://github.com/DAS-OATs/astrocook@vX.Y.Z` while there is no PyPI, `pip install -U astrocook` after #549). No `pip` run from the GUI (venv, conda, permissions, modules already imported: a failed update would leave a broken installation without a GUI); to be reconsidered only if somebody asks, and then only inside a venv (`sys.prefix != sys.base_prefix`);
- the release notes of the release are shown in the dialog (the body of the GitHub release, as plain text);
- an automatic check at the start is a separate choice, off by default (a box in Preferences, at most once a day): proposed in the PR, to be confirmed with Guido.

Names of the assets (decided with Guido, 25 November 2026): the fixed name `Astrocook.dmg`, as in `docs/installation.md`; if a second architecture comes, the app will choose by name and `platform.machine()` (e.g. `Astrocook-arm64.dmg`). The checksum protects against a corrupt download only (it comes from the same release and channel as the file). Level 2 (Sparkle on macOS, an appcast on `gh-pages`, a key for each release) is dropped: it would need the Apple Developer account and a fully automatic update is not wanted.

| PR | Content | Model | Estimate | Done |
|---|---|---|---|---|
| U1 | *Software Update...*: a module in `astrocook/gui/` (the version check with the network mocked in the tests, the recognition of the installation, the download with checksum, the dialog with its three variants), the menu entry, `docs/installation.md` (a section on the updates) and a screenshot of the dialog (a mock release: no network in the scene). Characterization tests first for the version comparison (pre-releases, `2.8.0` against `2.10.0`, a tag with `v`); the tests of the menus and of `test_gui_structure.py` | Sonnet | 3 h | 25 November 2026: `astrocook/gui/software_update.py`, Help entry, `tests/test_software_update.py` (21 tests, network faked), docs, screenshot `installation_software_update`; `packaging` declared as a dependency (already pulled by matplotlib); the automatic check at start is not done, to confirm with Guido; macOS menu role and the `digest` field of a real release to check by hand |
| U2 | *Settings...*: a dialog with three tabs, in the first version: *General* (the automatic check for updates at the start, off by default, with its frequency: every start, daily, weekly, the box proposed in U1; the number of recent files; the confirmation before closing with unsaved sessions; the initial working folder, the last used or a fixed one), *Appearance* (the theme and the plot colours, now in the View menu, kept there too; the font size of tables and panels; the line width of the plot; the initial unit of the x axis and the decimals of the tables), *Performance* (the depth of the undo history; the threshold above which the plot downsamples, to measure with `benchmarks/bench_gui.py`). The existing keys of `QSettings("Astrocook", "AstrocookV2")` are kept as they are (no migration). *Advanced* (reset all settings, show the settings folder, verbosity of the GUI log) is not in this PR. Rule: no setting changes a number, and none applies to scripts, MCP or the log (a recipe default stays in the registry; atomic-data lists and thresholds of identification or fit are never settings). On macOS the entry is *Settings...* (Cmd+, `PreferencesRole`, in the application menu; to check on a real Mac), elsewhere in *Edit* (to confirm). Check first how the tests isolate `QSettings` from the user's real ones, and fix it in the same PR if they do not. Tests of the dialog (read, write, defaults, reset) and of each setting's effect; a screenshot of each tab; `docs/` (a page or a section on the settings) | Sonnet | 3 h | done (25 November 2026), branch `claude/u2-settings`: `gui/settings.py` (keys, defaults, readers; `app_settings()` is the only place that builds the `QSettings`, the format is NativeFormat and the tests put it to INI in a folder of their own: the two-argument `QSettings(org, app)` ignores `setDefaultFormat`, so the tests used to read and write the real settings of the machine on Linux), `gui/settings_dialog.py`, *Edit > Settings...* (`PreferencesRole`, `Ctrl+,`), the check at start (`software_update.start_update_check`, 3 s after the window shows, only when on and due), the scenes `settings_general/appearance/performance`, `docs/settings.md`. Settings done: check at start + frequency, recent files, confirmation of closing a changed session, starting folder (last / fixed), theme and plot colours (shared with the View menu), font size (the application font), line width (a factor on flux, error, continuum and model of the main plot), initial x unit, decimals (the wavelengths of the Data Inspector), downsample threshold. A development install (editable or git checkout) is never compared with the releases, because on master `__version__` is 2.7.0 while the code holds 2.8.0 and more (Guido, 25 November 2026): the *Software Update* dialog says "development installation (version X, commit abc1234): updates are made with git" (the commit only when `git` reads it), with no network request, and the check at start skips it with no window and no request; tests for both with the network faked (`git_commit` in `software_update.py`). **Not done: the depth of the undo** (FU1). Measure of the threshold in `docs/settings.md`: the default 1 000 000 stays (0.47 s whole against 0.22 s decimated; 3 M pixels 1.28 s against 0.46 s; `bench_gui.py` has no scene for the plot of a long spectrum, a one-off script was used). To check on a real Mac: the entry in the application menu and Cmd+, |
| U3 | Corrections to *Settings...* (Guido, 26 November 2026, after trying U2 on macOS): (1) the font: *System* (0 pt) shows the application much smaller than before the dialog, and no size in points matches the old look; the group labels of the right panel (the `CollapsibleSection` headers, a `QToolButton` with `font-weight: bold` in a stylesheet) are smaller than before while the labels of the single parameters are unchanged. The setting becomes a choice *Small / Normal / Large* (the key `font_size`, a number of points, goes: not released, no migration; a new key, e.g. `font_scale`, values `small`, `normal`, `large`), *Normal* the default and exactly the look before U2: for *Normal* no `QApplication.setFont` is called at all (suspected cause, to verify: `apply_font_size(0)` at start sets an explicit application font that replaces the fonts the platform gives to each class of widget, so everything takes the same one and the headers, bound to it by their stylesheet, shrink; offscreen it may not show: compare the fonts of a `QLabel`, a `QTableView`, a `QHeaderView` and a header of `CollapsibleSection` with the release 2.8.0), and going back to *Normal* at run time restores the original fonts; *Small* and *Large* scale the original sizes by a factor (about 0.85 and 1.2: to look at in screenshots) keeping their relations, headers included (a stylesheet with a font size in points or px does not follow: the explicit sizes of `main_panels.py`, `main_window.py`, `plot_mouse.py` and others are not changed, as written in the tooltip; to check that the headers and the labels of the parameters scale together). (2) The settings apply at once, without OK: every control calls the same code as *Apply* when it changes (the spin boxes and the line edit on a finished edit, not at every digit); the buttons become *Close* and *Restore Defaults* (which also applies); no *Cancel*, no *OK*. Tests: *Normal* does not call `setFont`, the choice round trip, the effect without OK, the key read from the old settings ignored without error; a screenshot of the Appearance tab and the docs (`docs/settings.md`) updated. No number changes | Sonnet | 2-3 h | done (26 November 2026): `theme.apply_font_scale` (never `setFont` for *Normal*; for *Small* / *Large* the original font of the application and of each class of widget in `_FONT_CLASSES`, scaled by 0.85 / 1.2; back to *Normal* gives the originals), the key `font_scale` (the old `font_size` is never read), `SettingsDialog` applies on every change (`_loading` guards load and restore), buttons Close and Restore Defaults. The suspected cause could not be reproduced offscreen (the Qt font hash survives `setFont` there); the fix does not depend on it, and what to look at on macOS is in the PR (manual check for Guido). Tests: `tests/test_settings.py`; screenshots of the three tabs redone, no other scene changes on Linux (offscreen fonts unchanged) |
| R2 | Release 2.9.0 (Guido, 25 November 2026: U1, U2 and U3 in a new release, not a `2.9.0.dev0` on master): the branch from the release branch (its head, as for 2.8.0: see the row R of 7-ter and "Releases"), the commits of U1, U2 and U3 cherry-picked (the ROADMAP-only hunks left out, the tests of the files touched run on the branch), so that it holds nothing of phase 7; the version 2.9.0 (`pyproject.toml`, `__init__.py`, `README.md`), the CHANGELOG entry, the "preferred" entry of `switcher.json` on master; the tag on the release branch (Guido). The version of master stays 2.7.0 until phase 7 is released (the version string of master says nothing about its contents: the development installs are no longer compared with the releases, see U2). Benchmark not run: no fitting, identification or pipeline code is touched | Sonnet | 2 h | done (26 November 2026): the branch `claude/release-2-9-0` from `2ac7cbd` (the head of `release/2.8.x`, 2.8.0) with 6 commits cherry-picked (U1 `c1bed8e` and its CI fix `8deca64`; U2 `97fb427`, `dedab60` development installs, `65a48c2` the `QSettings` folder in the tests; U3 `fad2eec`; the ROADMAP-only commits and hunks left out). Conflicts: `tests/test_main_menus.py` (the entry *Evaluate Model...* of 7a.5 is not on the branch), `CLAUDE.md` (the paragraph on `gui/settings.py` kept, without the archive data of 7c.3), `ROADMAP.md` and `CHANGELOG.md` (the branch's own, edited by hand); U3 conflicted only in `ROADMAP.md`. Nothing of phase 7 (nor #825, 7c.4d-bis) in `git diff --stat origin/release/2.8.x` (38 files: `gui/`, `docs/`, `tests/`, `pyproject.toml`, `Dockerfile`, `CLAUDE.md`, `CHANGELOG.md`, `README.md`, `__init__.py`). One fix of its own: the fake release of the update tests was `v2.9.0`, equal to the version now installed, and became `v3.0.0`. Version 2.9.0, `CHANGELOG.md` entry (U1, U2, U3); on master (this PR) the entry moved from Unreleased to `[2.9.0]`, `switcher.json`, `CLAUDE.md`. Tests run on the branch: settings, software update, QSettings isolation, menus, `test_gui_structure.py`, registry, cards, smoke, sessions, plot colours and parts, theme; `ruff check .` and `mypy`. Benchmark not run: no fitting, identification or pipeline code is touched. The tag `v2.9.0` goes on the head of the release branch after the merge of its PR (Guido) |

*Findings* (register, 3.2): numbered `FU1`, ... FU1 (undo depth) is open.

### Code quality (review of 2.5.0)
A review of the code of 2.5.0 (November 2026, after the question of how
the package compares with similar codes), with measurements, and where
each proposal could go. **Proposals**; the three assigned to 6-ter
were moved to the start of 6-quater at its closing (Guido) and done there
(the table below); the others are not in a plan yet.

*Measurements* (2.5.0, before phases 6-ter and 6-quater changed the package):
- Coverage 86% (`pytest -n 4 --cov=astrocook`, slow tests skipped).
  Lowest: `io/loaders.py` 17% (waits for sample files),
  `gui/corner_plot.py` 0%, `gui/main_window.py` 61%,
  `gui/system_inspector.py` 69%.
- Cyclomatic complexity (`radon cc`): average 5.1 over 1000 functions,
  methods and classes; 31 above 20, the highest
  `SystemTableModel.data` (68, `gui/inspector_table.py`),
  `RecipeAbsorbersV2.refit_all` (58, 293 lines),
  `PlotMouseMixin.show_data_tooltip` (58),
  `MainPanelsMixin._update_ui_state` (56),
  `MainRecipesMixin._process_recipe_result` (54),
  `VelocityPlotWidget._update_plot` (52),
  `MainRecipesMixin._on_recipe_requested` (48),
  `LinesMixin.identify_lines` (43, 307 lines),
  `VoigtFitterV2.prepare_fit_context` (42). 25 functions are longer
  than 150 lines. Phase 5 split the files, not the functions.
- Types: 45% of the functions annotate their return type; no type
  checker in CI.
- Ruff runs the pyflakes rules only. With flake8-bugbear (`B`): 33
  warnings, 21 of them `zip()` without `strict`; the two of `B023`
  (a function defined in a loop, `voigt_fitter.py` and `io/adapter.py`)
  checked and harmless (the function is called in the same iteration).
- Layers: `core/session.py` imports `recipes` and `io`, so the core is
  not the bottom layer (no cycle today; `SessionV2` is imported from
  `astrocook.core` in 72 places).
- No bare `except`, no `print`, no TODO left; `core`, `fitting`,
  `recipes`, `io` and `mcp_server` import neither Qt nor matplotlib.

*Proposals and where they could go:*

| Proposal | Phase | Why there |
|---|---|---|
| A type checker (mypy or pyright) in CI, gradually: `recipes/` and `mcp_server/` first, then `core/` and `fitting/`; the GUI last, if ever | 6-quater (moved from 6-ter, PR 8; done, the whole package, 11 November 2026) | the server builds the tools from the typed parameters: checked types serve the agents first |
| `SessionV2` (and `SessionHistory`) out of `core/`, e.g. into `astrocook/session/`, the old import kept as an alias | 6-quater, PR 5 (done, 11 November 2026) | the headless server works on the sessions; the core becomes the bottom layer |
| Ruff with `B` (flake8-bugbear), a PR of its own; the style rules (`E`, `W`) left out | first PR of 6-quater (moved from 6-ter, PR 8; done) | small and mechanical; finds bugs, not style |
| The `V2` suffixes of the class names (`SpectrumV2`, `RecipeAbsorbersV2`, ...) dropped, the old names kept as aliases | 6-quater, PR 6 (done, 11 November 2026) | changes the interface of the scripts, as a renamed parameter: the same mechanism of aliases |
| The complex functions of the recipes that phase 7 does not rewrite (e.g. `RecipeEditV2.equalize_and_stitch`, 31) | 6-quater, PR 9 (done for `equalize_and_stitch` and `stitch`, 12 November 2026) | the recipes are reviewed one by one there |
| `identify_lines`, `refit_all` and the rest of the continuum and identification: a ceiling on the complexity of the new code (e.g. no function above 20) among the criteria of the new algorithms | 7 | phase 7 rewrites them: cleaning them before would be work thrown away |
| The complex functions of the GUI (the list above) and the mixins of `MainWindowV2`, which share their state through `self` | a phase after 7 (name to Guido) | phase 7 changes the GUI of the identification (alternatives, credibility) |
| Coverage of `io/loaders.py` | when the sample files arrive | waits for data from Guido |
| A test of `gui/corner_plot.py` | any time | one small PR |

### Releases
So far, releases have been distributed as a macOS app through the GitHub
releases page (not the Mac App Store); Astrocook is not on PyPI yet.
Sequence agreed with Guido (October 2026): phase 2 → 2.0.3 → phase 2-bis
→ phase 3 → phase 3-bis → 2.1.0 → MCP pilot → phase 4 → 2.2.0 → phase 5 →
phase 6 → full MCP server (section 4). Revised after phase 3: 2.1.0 is
published on GitHub (with the macOS app) without waiting for PyPI.
Revised at the start of the MCP pilot (validation on mocks in phase 4,
phases 6-bis and 7 agreed): phase 4 (validation first) →
2.2.0 → phase 5 → phase 6 → phase 6-bis → full MCP server → phase 7.
Revised at the start of phase 5 (October 2026): phase 5 → phase 5-bis →
2.3.0 → phase 6 → phase 6-bis → full MCP server → phase 7.
Revised at the end of phase 6 (November 2026, Guido): phase 6 → 2.4.0 →
phase 6-bis → full MCP server → phase 7 (the fix of a data loss, F94, and
the changed behaviour on failures, published before 6-bis changes the
interface of the recipes).
Revised at the end of phase 6-bis (November 2026, Guido): phase 6-bis →
2.5.0 → full MCP server → phase 7 (the new interface of the recipes,
published stable before the full server is built on it).
Named after 2.5.0 (November 2026, Guido): each step a phase with its own
name, in the order in which they are done: phase 6-ter – full MCP server;
phase 6-quater – review of the recipe parameters (the recipes that phase 7
does not rewrite); phase 7 – robust components.
**LICENSE and PyPI** (agreed with Guido, October 2026): an independent
step, not tied to a phase. Done (26 November 2026): the LICENSE and the
copyright (INAF) are settled; the first release with them and the first on
PyPI is **2.9.1**, made from `release/2.8.x` without phase 7 (PRs #830, #831,
#832 and #833, merged) and published the same day. Sequence followed:
publishers registered on PyPI and TestPyPI and environments `pypi` and
`testpypi` created on GitHub (Guido); this workflow on master
(`.github/workflows/publish.yml`, trusted publishing: a published release
goes to PyPI, a manual run to TestPyPI); a test on TestPyPI; the release
`v2.9.1` with the macOS app, which published on PyPI (checked: version,
license, metadata, files, the Publish and Docs runs). The request of the DOI of
INAF was opened by Guido on 26 November 2026 (abstract prepared, version
2.9.1): the answer is pending, and Zenodo's DOI stays the one in use.
Astrocook installs with `pip install astrocook`.
Documentation (agreed with Guido, October 2026): the root of the website
shows the docs of the latest release, `/dev/` those of master (see
`.github/workflows/docs.yml`). Before publishing a release, update the
"preferred" entry of `switcher.json` on master to the new version.
Steps of a release (as for 2.0.2 and 2.0.3): a release PR on master with
the version in `pyproject.toml`, `astrocook/__init__.py` and `README.md`,
the "preferred" entry of `switcher.json`, and the `CHANGELOG.md` entry
(the "Unreleased" section renamed, with a summary of the numerical
changes); after the merge, the macOS app (`build_app.sh`, on a Mac) and
the GitHub release with tag `v<version>` and the app attached, which
publishes the docs of the tag at the root of the website.
- **2.0.2 (corrective), released after phase 1-bis (October 2026):** the
  fixes of phase 1-bis (F1, F2, F10 minimal, F11, F16, F19, F20, F23-F27,
  F29, F32, #534) and issues #480, #442, together with the earlier fixes
  (ASCII export #476/#481, warning on saving to V1 `.acs`). #465 and the
  rest of F10 were deferred (#465, #526). Release notes in `CHANGELOG.md`
  state which numerical results change.
- **2.0.3 (packaging), after phase 2 (October 2026):** the `astrocook`
  command, installation with pip from GitHub, images in the package,
  macOS build fixes, safe unpacking of archives (F35), automatic docs
  deployment, cleanup; no numerical result changes. No license
  yet (#549).
- **2.1.0 (first consolidated release), after phases 3 and 3-bis (October
  2026):** V2 no
  longer depends on `legacy/` (removed), native reader of the V1 archives,
  `.acs` saving removed, smaller wheel, the fixes of phase 3-bis. Published
  on GitHub with the macOS app, as before; not on PyPI (no LICENSE yet,
  #549).
- **2.1.1 (only if INAF answers before phase 4):** LICENSE and first
  publication on PyPI, no other changes.
- **2.2.0, after phase 4 (October 2026):** the scientific-correctness
  fixes (#526, #517, #465, #518, #568, #573, F14, F49, F50, F55, F61-F63,
  F65); release notes state which numerical results change; new docs
  pages *Science* and *Accuracy* (the results on the mock benchmark);
  baseline of the benchmark moved to 2.2.0. Published on GitHub with the
  macOS app; not on PyPI (INAF has not answered yet, #549).
- **2.3.0, after phases 5 and 5-bis (November 2026):** the faster System Inspector, the split of the large files, the
  GUI review of phase 5-bis, F7; the results of fitting, identification
  and the pipelines unchanged (the *Accuracy* page stays as for 2.2.0);
  the release notes state the three fixes that change numbers elsewhere:
  F69 and F70 (calibration) and #630 (errors of linked parameters).
  A stable point before phases 6 and 6-bis, which change the interface
  of the recipes. Published on GitHub with the macOS app; not on PyPI
  (INAF has not answered yet, #549).
- **2.4.0, after phase 6 (November 2026):** error handling: the broad
  except clauses 189 → 47, all boundaries; the fallbacks that went on with
  a result that looked valid stop with their reason (F95); one logger per
  module and one rule for the messages (#566); the hook for unexpected
  errors in the GUI; F94 (data loss when a save failed), F96-F100. The
  results of fitting, identification and the pipelines unchanged (the
  *Accuracy* page as for 2.2.0); the release notes state the changed
  behaviour on failures. A minor version, not 2.3.1, because the
  behaviour changes (Guido agreed). A stable point before phase 6-bis.
  Published on GitHub with the macOS app; not on PyPI (INAF has not
  answered yet, #549).
- **2.5.0, after phase 6-bis (November 2026):** the recipe API: one
  registry of the recipes, typed parameters, exceptions instead of `0`,
  the structured result (`run`), the prerequisites (estimated, asked or
  said), the texts reviewed, the MCP pilot on the new API; F12, F46, F48,
  F49, F50, F55 (parameters), F79, F102-F105. Numbers: the *Accuracy*
  page unchanged; changed on purpose F103 (spectra without a continuum)
  and F102 (`lya_auto`). A minor version, as 2.4.0 (Guido): the interface
  of the recipes for scripts changes (exceptions), the logs replay
  unchanged. Published on GitHub with the macOS app; not on PyPI (INAF
  has not answered yet, #549).
- **2.6.0, after phase 6-ter (10 November 2026):** the full MCP server (65 tools, 48 generated from the registry, sessions with undo and redo, the log as text, cancellation, the GUI following a session, a headless Docker image); F106-F121. Numbers: unchanged on the benchmark (identical in all 19 rows) except `metals_auto` (not run by it: a targeted test). Published on GitHub with the macOS app; not on PyPI (#549).
- **2.7.0 (13 November 2026, PR 14), after phase 6-quater:** the review of the recipe parameters: the aliases of the renamed parameters (`folder` of `export_ascii`, ...), the classes without `V2` (the old names still served, with a `DeprecationWarning`), mypy on the whole package in CI, one set of names of the columns, the units of the flux (`arb_flux`) and the CSV files in ECSV, the recipes refusing invalid values before they run, the labels of the menus from the registry, the shorter descriptions of the MCP tools; F122-F152, F107, F120, F125. Numbers: unchanged on the benchmark (the full run on the final master, 135 mocks, 1884 s, identical to the baseline in all 19 rows; slow tests 5 of 5); changed on purpose, and said in the notes, the units of the flux, the spectra combined in different units and the samplers of `fit_bayesian`. A minor version (the interface of the scripts changes: names, refusals). Published by Guido on GitHub with the macOS app, not on PyPI.
- **2.7.1 (17 November 2026), bug-fix release:** 2.7.0 with the fixes of [#781](https://github.com/DAS-OATs/astrocook/issues/781) (saving after the automatic identification, PR #782) and [#794](https://github.com/DAS-OATs/astrocook/issues/794) (Return in a cell editor of the System Inspector, PR #795), reported by a user. Made from the branch `release/2.7.x` (the tag `v2.7.0` and the two commits cherry-picked), not from master, so that it holds nothing of phase 7 (7c.1 changes the identification); on master only the `CHANGELOG.md` entry and `switcher.json`. Agreed with Guido for this release (17 November 2026); the tag `v2.7.1` goes on `release/2.7.x`. Found at the planning of 7-ter (20 November 2026): the tag `v2.7.1` is on the merge of PR #796 on master (`aeabbaf`, version 2.7.0 in `pyproject.toml`, phase 7 up to 7c.1 included), not on the head of `release/2.7.x` (`0c60404`, version 2.7.1); the macOS app was built from `0c60404` (checked by Guido); the tag moved there and the docs at the root rebuilt from it (Guido, 20 November 2026).
- **2.8.0 (21 November 2026), after phase 7-ter:** the external models (`import_model`, roles `telluric`, `cont`, `model`) and the column `telluric`; made from `release/2.7.x` with the commits of 7-ter cherry-picked, without phase 7 (Guido, 20 November 2026); phase 7 in 2.9.0 or 3.0.0. Branch `release/2.8.x` (proposed) from `release/2.7.x`, nine commits of 7-ter cherry-picked, nothing of phase 7; the tag `v2.8.0` on its head, not on master (the version of master stays 2.7.0); on master only the `CHANGELOG.md` entry and `switcher.json`. FT5 not included (deferred, it needs a real V1 archive).
- **2.9.2 (published 3 December 2026, from `release/2.8.x`; PR #851) and the 3.0.0: what not to forget** (Guido, 3 December 2026). The 2.9.2 took the fix of #848 and the commits `c2228cf`, `a2a338c` of #849 (`SpectrumData` and `SystemListData` convert `meta` to a `dict`), cherry-picked with `-x`, never `05232c7` (findings and changelog, master only). (1) The test `test_identification_on_a_v1_session` of #848 needs `identify_lines` to store the `Identification` (PR 7c.3), which `release/2.8.x` does not have: in the release only its assertion that the metadata are a `dict` is kept, the part on `identify_lines` is left out (on that branch the original bug did not show: the fix is there as a defence and for coherence). (2) The 3.0.0 is built from master, not by merging the release branch. (3) Done (3 December 2026): the entries of #848 and #849 moved from `[Unreleased]` to a section 2.9.2 of the CHANGELOG of master, so that the 3.0.0 does not list as new what the 2.9.2 shipped, and `switcher.json` updated. Lesson of the 2.9.2: the release workflow `Docs` checks the "preferred" entry of `switcher.json` on master and failed because the release was published before that PR was merged; the order is: the release branch merged, the PR on master merged, then the release published (or `Docs` run again with the tag). (4) The version of master (still 2.7.0) is set by the bump of the 3.0.0, taking nothing from the release branch.
- **2.9.3 (10 December 2026, from `release/2.8.x`)**: #874 (*Apply Expression* on the axis, the column buttons of the expression dialogs, the tutorial of `x_convert` and `y_convert`) cherry-picked with `-x`, adapted to the line (no `z_ref` in `SpectrumData`, B6 is not there; the Script Console example with `s.edit.x_convert`, since `app.run_recipe` returns nothing there, F101). Same order as 2.9.2: the release branch merged, this PR on master (switcher, CHANGELOG section) merged, then the release published.

### 3.1 User-reported issues
GitHub issues are the single source of truth; this section only says *when*
each open issue is addressed. Rule of thumb: bugs before refactoring,
features after, except urgent features in stable areas.

| When | Issues | Notes |
|---|---|---|
| Hotfix (17 November 2026, urgent) | [#794](https://github.com/DAS-OATs/astrocook/issues/794) | `Return` in the editor of a cell of the System Inspector also ran *Refit Selected* (`refit_all`), so the value typed was lost and a frozen parameter came back to its old value: the keys of the table, added in phase 5-bis (2.3.0), had the context `WidgetWithChildrenShortcut`, which includes the editor; now `WidgetShortcut` (the table alone). The fit engine was right: a frozen logN changed by hand stays at its value after `refit_all`. Test `test_inspector_keys_while_editing_a_cell`; done (PR #795), confirmed by the reporter, released in 2.7.1 with the fix of #781 |
| With the natural-language log work | [#424](https://github.com/DAS-OATs/astrocook/issues/424) | logging of manual continuum edits |
| Phase 6-bis (item 3); after the full MCP server (item 2, Guido, November 2026) | #573, items 2 and 3 (closed with item 1 in phase 4) | a user configuration file for the recipe defaults and fit settings (item 2); the session log records the values actually used, not "default" (item 3, PR 2 of phase 6-bis); to be opened as issues when scheduled |
| Phase 6 | [#566](https://github.com/DAS-OATs/astrocook/issues/566) | centralize the log messages (started in phase 3 with `recipes/messages.py`), with the move to per-module loggers; done in phase 6: the loggers per module in PR 3 (#693; `tests/test_logging.py` checks that no module logs on the root logger), the shared messages in `recipes/messages.py` with the PRs per package (#694-#700); the issue to be closed (Guido) |
| After phase 5 | [#471](https://github.com/DAS-OATs/astrocook/issues/471) | combining order-separated spectra; touches `SpectrumV2` (coadd/stitch) |
| After phase 5 | [#478](https://github.com/DAS-OATs/astrocook/issues/478), [#479](https://github.com/DAS-OATs/astrocook/issues/479) | GUI features; wait for the GUI split |
| After phase 5 | [#446](https://github.com/DAS-OATs/astrocook/issues/446), [#437](https://github.com/DAS-OATs/astrocook/issues/437) | flux-calibration filters; independent, not urgent. With them (Guido, October 2026, after F70): a more sophisticated algorithm for the wavelength dependence of the calibration curve (today linear between the effective wavelengths of the filters and constant beyond, solved to reach every magnitude); to be opened as an issue when scheduled |
| When needed (not scheduled; Guido, October 2026) | — | transitions of the V1 table not in the single table of #568 (H2 with non-unique names, CO, Paschen, Brackett, SiI, Balmer beyond H_e, stellar and blended emission markers): added when an analysis needs them, each with its source (the V1 file is in `tests/reference/v1/data/atom_par.dat`) |
| To be decided (Guido) | [#455](https://github.com/DAS-OATs/astrocook/issues/455) (pending question) | standard multiplets (`STANDARD_MULTIPLETS`) for the 10 metal species with 3+ transitions in the table and no entry; unchanged by #568, which touched only the table of transitions; the choice of the multiplets used by the identification belongs to phase 7 (design document of PR 7c.2) |

The closed issues (phases 0 to 6-bis) are in `ROADMAP_HISTORY.md`, "3.1 User-reported issues", one row each.

Each bug fix comes in a small PR with a test reproducing the bug.
Only issues on GitHub are considered; requests received elsewhere should be
opened as issues first.

### 3.2 Findings register
Questionable behaviours and technical debt found during phase 1. Nothing
here is fixed silently: at the end of the phase Guido decides, for each
item, whether to open an issue, fix it within a later phase, or accept it.
Exception: anything that loses user data or crashes is reported at once.

The rows here are the open ones, each with its phase (reviewed with Guido at the closing of phase 6-quater, 13 November 2026: phase 7 for the continuum, the identification and the components; phase 7-bis for the small fixes).

| ID | Area | Finding | Impact | Recorded by | Status |
|---|---|---|---|---|---|
| F15 | `equalize_and_stitch` | The scale factor is a median of the ratio of the two arms in the overlap: with narrow absorption (e.g. tellurics) seen at two different resolutions, it is biased by ~1-1.5% in a mock with equivalent-width-conserving tellurics around 1000 nm (no bias without tellurics). Possibly related to #477; to be checked on real X-Shooter VIS/NIR data | numerical | — (mock in the PR that added this row) | open: phase 7-bis, when the X-Shooter VIS/NIR data arrive (Guido, 13 November 2026); without them by then, closed as not verifiable, the bias documented |
| F28 | `.acs2` Bayesian samples | The posterior samples stored by `fit_bayesian` in the system list metadata (`bayesian_results`, used by the corner plot) are dropped on save without a warning: the FITS header cannot hold them. The fitted values and errors are kept | data loss (recomputable) | `test_bayesian_results_are_saved` | open; since phase 6 (PR 7) a WARNING says at the save that the samples are not saved (astropy skipped them with a warning of its own); phase 7-bis (Guido, 13 November 2026): the samples in the archive; with 7c.3 (Guido, 13 November 2026): one mechanism for the structured data of the archive **Fixed in phase 7, PR 7c.3** (18 November 2026): the samples are a file of their own in the `.acs2` tar, `<name>_bayesian_samples.npz` (no pickle, a schema name and version; the components sampled together share one entry, saved once), by the mechanism of the structured data of the archive (`astrocook/io/archive_data.py`), which also saves the identification; the WARNING at the save removed |
| F51 | `identify_lines` (forest) | Every absorbed region of the forest without a metal candidate is assigned to Ly-a (score 0, no test), even when Ly-a is not among the requested `multiplets`: `multiplets='CIV'` on the full-chain mock gives 233 Ly-a and 6 CIV candidates. In the MCP pilot the Ly-a candidates crowded out the metals in the output (833 on J0103-1305). Found in the MCP pilot (report) | behaviour | — | open: phase 7 (Guido, 13 November 2026); PR 7c.4c: with `method="hypotheses"` the Ly-a of the forest only when `Ly_a` or `Ly_ab` is asked, the assumed apart from the identified (kind `FOREST_ASSUMED`, score 0); the default of `doublets` unchanged, still open until 7c.8 |
| F52 | `VoigtFitterV2` (uncertainties) | Components that end at the bounds of a fit get uncertainties far beyond any meaning, stored as results without a warning: in the `doublets_auto` fit of J0103-1305 (MCP pilot), four CIV components at z = 3.927 with logN = 10.0 and b = 1.0 km/s have dz up to 131, dlogN up to 3800 and db up to 9e4 km/s; 21 of the 101 new components have dlogN > 1 or db > b. Related to F20, F21. Found in the MCP pilot (report) | numerical, error handling | — | open: with [#517](https://github.com/DAS-OATs/astrocook/issues/517); since its PR 1 the components at a bound carry a flag (`ComponentDataV2.flags`), so their errors can be told apart; phase 7 (Guido, 13 November 2026), with F116; the flag `large_errors` and its criterion in PR 7d.2 (agreed with Guido, 26 November 2026); done in PR 7d.2 (27 November 2026): the fitter sets `large_errors` (dlogN > 1, db > b, or c dz / (1 + z) > max(b, b_inst)), the benchmark reads it; the errors themselves are unchanged |
| F53 | continuum (forest at high z) | On an ESPRESSO spectrum of J0959+1312 (z_em ~ 4.06), `estimate_auto` flags 100% of the pixels between 525 and 600 nm as absorbed, so the continuum there is a straight interpolation between the edges of the interval (flat, above the 99th percentile of the flux, ignoring the wing of the Ly-a emission); with `template=True` it follows the template, still with no free pixel, and lies below the flux peaks at 565-590 nm (6% of the pixels above C + 2 sigma). Reported by the agent in Guido's MCP trial; not reproduced here (the spectrum is not in the repository) | numerical | — | open: phase 7 (emission model); with #465 |
| F54 | identification (tellurics) | No telluric masking: the O2 A band (759-770 nm) gives spurious doublets with good scores, CIV at z = 3.927 in J0103-1305 (4 components at the bounds, F52) and CIV z = 3.928 with MgII z = 1.733 in J0959+1312 (fitted together, reduced chi2 12). Found in the MCP pilot (trials) | behaviour | — | open: phase 7 (identification); telluric data in the pre-release `data-telluric-2026` |
| F56 | continuum (forest) | Measured on the mock benchmark (phase 4 baseline, 135 mocks): `estimate_auto` gives a forest continuum (Ly-b to Ly-a) low by 6.4% in the median, 13% at S/N 10, 12% at z_em = 4.5, with 5% of the forest pixels more than 18% low (34% at z_em = 4.5); the red side is within 0.2%. Quantifies F17 and the known low forest continuum (F53 on real data) | numerical | `benchmarks/validate_mocks.py`, baseline | improved by #465 (measured on the mock benchmark (2.1.0 + F49/F50 → #465): forest continuum 0.936 → 0.943 (5th percentile 0.820 → 0.830), red side unchanged (1.002); S/N 10: 0.875; S/N 5: 0.80, the limit of clipping). Also found: spikes falling on absorbed pixels and raised to the continuum level become anchors and raise the forest continuum slightly, i.e. the bias comes from the shortage of anchors at the continuum level. Open: phase 7 (emission model) |
| F57 | identification (completeness) | On the mock benchmark the metal doublets are found only well above the detection limit: none of the systems whose weaker line is below 3 sigma, 5% of those at 3-5 sigma, 30% at 5-10 sigma, 91% above 10; completeness over the systems above 3 sigma 0.85 for CIV, 0.69 for SiIV, 0.91 for MgII. Purity is high (0.97-0.99) | behaviour | `benchmarks/validate_mocks.py`, baseline | improved by #465 (wider window on the red side, 400 km/s instead of ~100: weak lines are flagged better): completeness 3-5 sigma 0.03 → 0.10, 5-10 sigma 0.35 → 0.44, CIV 0.857 → 0.874. Why: `find_absorbed_regions` is both the continuum step and the line detector (`identify_lines` takes its regions from `abs_mask`); a weak line pulls down the running mean of a narrow window by a good fraction of its own depth, so its pixels do not reach 2 sigma; with a window 4 times wider the line weighs 4 times less, and purity is unchanged (clipping still at 2 sigma). Direction for phase 7: decouple the detection from the continuum, e.g. search the lines on the flux normalised by the final, smooth continuum, with a filter matched to the expected line width instead of a per-pixel threshold. Open: phase 7; PR 7c.1 (F68, the doublets scored in the frame of their lags): SiIV completeness 0.690 → 0.857 on the full grid, above 10 sigma 0.76 → 0.93; PR 7c.4b (the matched filters, not yet in the pipelines): the weaker line of the metal systems at 2-3 sigma in a region 0.08 → 1.00 with the doublets (0.69 lines alone), at 3-5 sigma 0.38 → 1.00, at the price of 4-14 false regions per 1e4 km/s on the red side (F168); still open: phase 7 (7c.4c uses them); PR 7c.4c (the prototype, `method="hypotheses"`): detectable pixels outside every region 0.100 → 0.009 (full grid), completeness at 5-10 sigma 0.48 → 0.55 but above 10 sigma 0.95 → 0.87 (F169, F170) |
| F58 | `doublets_auto` (decomposition) | On the mock benchmark the systems with several components are decomposed differently from the truth: where one fitted component stands for several true ones the pulls of the matched component are 4-6.5 wide, and spurious components appear next to real ones (F49); the total column of each system is right (median difference -0.002 dex, pull width 1.0-1.1 at R >= 45000). The pipeline adds one component per candidate and never adds components from the residuals | behaviour | `benchmarks/validate_mocks.py`, baseline | open: phase 7 (Guido, October 2026; confirmed 13 November 2026) |
| F59 | fit at low resolution | At R = 8900 the total column of the metal systems is off by 0.39 dex (spread) with a pull width of 2.5, against 0.03-0.07 dex and ~1 at R = 45000-140000. Possible causes: unresolved saturated components (physics), and the convolution kernel computed at the median wavelength (rest of F10, up to +53%/-26% in width at the edges of a window) | numerical | `benchmarks/validate_mocks.py`, baseline | partly fixed by #526 (PR 3, exact convolution): at R 8900 the spread of the system column goes from 0.175 dex (master after #465; 0.39 in the 2.1.0 baseline) to 0.102, the median reduced chi2 from 2.45 to 1.61 and the flagged components from 30 to 16; R 45000 and 140000 unchanged (0.046 and 0.015 dex). After F61: 0.095 dex at R 8900, 0.041 at R 45000. What is left at R 8900 (median reduced chi2 1.6) is probably the physics of unresolved saturated components; to be looked at in phase 7. Measured in PR 7d.6 (3 December 2026): not the convolution (the model of the fitter at the true values within 1e-4 of the noiseless mocks, the noiseless fits within 0.001 dex); the unresolved saturation hidden by the decomposition (the chain fits 1.06 components per system against 2.58 at R 8900; the unflagged systems saturated in the truth -0.33 dex, the others -0.03): see F176 and the row of 7d.6; closed with block 7d (3 December 2026): the flag `hidden_saturation` of PR 7d.6 marks these systems, the remedy is F176 (block 7e) |
| F93 | `identify_lines` (identifications) | The identification is by doublets only: two absorbed regions are a candidate when they overlap once one is shifted by the separation of the doublet in velocity (the ratio of the wavelengths), and the pair is accepted when the R^2 of F_1 = F_2^gamma (gamma from f and lambda of the two lines) is above 0.5 (metals only redward of Ly_a). Three things found while rebuilding the Identifications window: (1) the pairs are not stored: each region keeps only its candidates ([transition, score]), and the window finds the pairs again from the overlap of the redshift ranges and the shared score; (2) the multiplets with more than two lines (FeII, SiII, NI, ...) are never searched, only those with exactly two members; (3) the regions of the forest that no doublet identified are labelled Ly_a with score 0, an assignment and not an identification (lya_auto calls the recipe with "Ly_a" alone, not a doublet, so all its regions are so labelled). Found in phase 5-bis | behaviour | `test_identification_viewer.py` (the window) | to be discussed in phase 7 (identification, Guido's algorithmic choices): store the pairs with their redshift and score; the window shows the doublets as the recipe finds them and the assumed Ly_a as such Item 1 **fixed in phase 7, PR 7c.3** (18 November 2026): the pairs are stored, as the edges of the structure of the identification (`core/identification.py`, in the metadata of the spectrum and in the archive), with their regions, transitions, redshift, lag and score; the window still finds them again (its reading of the structure is 7c.7); items 2 and 3 with 7c.4; PR 7c.4c: with `method="hypotheses"` the assumed Ly-a is a kind of its own (`FOREST_ASSUMED`), and the alternatives of each group are stored with their weights (items 2 and 3 for the prototype; in the window with 7c.7) |
| F112 | MCP output of the pipelines (`IdentificationSummary`) | The result of `absorbers_doublets_auto` says `identification.n_systems: 0` and `systems_by_series: {}` while its notes say "3 candidate systems found" and three components are fitted (65 on J0103-1305): the summary counts the candidate systems of the metadata of the spectrum, which the pipeline does not leave there. Both agents of PR 7 noted the contradiction | output | — | open: phase 7 (Guido, 13 November 2026), with the output of the pipelines: what they leave in `RecipeResult.extra`; the immediate contradiction **fixed in phase 7-bis, PR B9** (the candidate systems of the summary are those the recipe reports in `extra['candidates']`, the same as its notes; the summary has no region and score of the systems yet), the output rebuilt in phase 7, PR 7c.6 (Guido, 13 November 2026) |
| F115 | methods text (`methods_text`) | Seen by the agent of trial 1 of PR 7: the declared gaps (meant for the developers) are in the text for the paper, as written (decision of PR 5c); the first sentence names the spectrum by the name of the session ("The spectrum of spectrum"); the reasons open each paragraph as written, which reads oddly in a paper; `session_methods` gives the text only inside its JSON, so the agent wrote it to a file with its own Python (declared as a gap) | output, cosmetic | — | mechanical part done in B10 (16 November 2026: gaps out of the text, the generic name of the session, `session_methods` with `path`); open: the prose of the paragraphs (the reasons open each paragraph as written), after phase 7 (Guido's text, PR 5c) |
| F116 | flags of the components | No flag for components unresolved (b well below the instrumental b: 1.4-2.8 km/s at R = 45000 in J0103-1305) or saturated (MgII at logN 15.06 ± 0.24), which both agents of PR 7 judged unreliable by hand; the flags of #517 cover the bounds and the window only | behaviour | — | open: phase 7 (Guido, 13 November 2026), with F52 (the flags of #517 cover the bounds and the window only); the flags `unresolved` and `saturated` and their criteria in PR 7d.2 (agreed with Guido, 26 November 2026); fixed in PR 7d.2 (27 November 2026): on J0103-1305 the MgII at logN 15.2 is `saturated` and the components with b < 2 km/s `unresolved` (those at 2.0-2.8 km/s are not: the threshold b < 0.5 b_inst) |
| F118 | `optimize_system` (stop criterion, output) | On the mock of trial 3 (PR 7) the optimizer added nothing to a single CIV that hides two components 9.4 km/s apart, where a second component added by hand lowers the chi2 on fixed pixels from 55.4 to 37.1 (dAIC -12): it tries a component only where a residual pixel exceeds `threshold_sigma` (2.5), and the deepest was 2.1 sigma (the reason is an INFO line of the log, not in the result: the agent saw "1 component changed" and nothing else). A systematic misfit spread over many pixels is not seen. Related to F58 (the pipelines never add components from the residuals) | behaviour, output | — | open: the criterion to phase 7 (a heuristic, Guido's); decided (Guido, on PR 7): the reason of the stop (e.g. the deepest residual against `threshold_sigma`) and the AIC of each component tried in `RecipeResult.extra`, numbers unchanged, fixed in PR 7-ter (`details.optimization`: `start_aic`, `tried`, `stopped`), the criterion open: phase 7 |
| F119 | `doublets_auto` (scoring of the candidates) | The SiIV doublet of the z = 2.2 system of the mock of trial 3 (logN 12.9, b 9, S/N 50; depths 0.55 and 0.33) is found as a kinematic candidate but scored R^2 = 0.483, below the threshold of 0.5, and dropped; 0.485 with the true continuum, so the continuum (on the wing of the NV emission) is not the cause. The candidates dropped are not in the result: the agent found the SiIV by eye | behaviour, output | — | open: the scoring to phase 7 (identification); decided (Guido, on PR 7): the candidates dropped, with their score, in `RecipeResult.extra`, fixed in PR 7-ter (`details.dropped_candidates`: series, z, score, threshold, x range; not the forest doublets, which no score accepts), the scoring open: phase 7; PR 7c.1: the scoring misaligned the SiIV lines by 6 km/s (F68): a clean mock SiIV with the parameters of this system now scores 0.99 (0.56 before); the mock of trial 3 not rerun |
| F121 | `metals_auto` (acceptance of a trial ion) | `metals_auto` kept a trial ion if its fit gave logN >= 12 and 2 <= b <= 50 km/s; `aic_penalty` was accepted and not used, while its description, the `details` of the registry and the methods text said that an ion is kept if it decreases the AIC by it. Once the ions found were kept (F111), the criterion kept 192 ions of 239 on J0103-1305, 67 of them with b = 50 km/s (the bound), 9 with logN = 19 (the bound), 30 with an AIC change above -5; on the mock of trial 1 a spurious SiIV at z = 1.83 (logN 12.80, b = 50.0) | behaviour | — | partly fixed (Guido's choice, PR 7-quater): an ion is not kept with b or logN at the bounds of the fit (within 0.1 per cent) nor with an AIC change above `-aic_penalty` (against the same model without it, on the pixels of its fit), and each ion tried is reported with the reason (`tried`). Open (phase 6-quater or 7): on the mock of trial 1 a spurious CII at z = 1.83 in the forest is still kept (logN 12.58, b 18, AIC change -33); a trial ion that absorbs a Lyman-alpha line improves the AIC anyway, and the model without it keeps the neighbours refitted with it (a bias towards keeping): the comparison with the alternative identification (Lyman-alpha) is for phase 7; measured on the mocks (the benchmark does not run `metals_auto`). Measured on J0103-1305 raw with the code of master after #747 (November 2026; `edit.set_properties` z_em = 4.07, R = 45000, `continuum.estimate_auto`, `doublets_auto`: 65 components, then `metals_auto` on the six default ions, through `recipes.result.run`): 320 trials built (64 redshifts), 81 not tried for their lines outside the spectrum (as before), 239 fitted, **82 kept** (CII 12, CIV 5, NV 17, OVI 18, SiIV 30; against 192 with the old criterion, 67 of them at b = 50 km/s; none now), 157 not kept: b at its bound 108, logN below 12 29, AIC change above -5 7, b below 2 km/s 7, logN at its bound (19) 6. Time: the trials 386 s (6.4 min) and the final `refit_all` 121 s, 507.5 s the recipe, against 26.7 min for the 239 trials of the old criterion; the whole chain 8.9 min; 147 components at the end. The run interrupted at 70 per cent with the rules of F121 kept 60 of 182 tried (33 per cent), the complete one 82 of 239 (34 per cent); the rest: phase 7 (Guido, 13 November 2026) |
| F148 | `optimize_system` (window) | The window of the residuals and of the AIC is centred on the first line of the series of the seed (`lam_target_nm`): for a multiplet (CIV) the other lines are out of it (CIV 1550 is 500 km/s from CIV 1548, with a window of ±100 km/s), so a component is tried and judged on one line only, while the fits use them all. Found in PR 10-bis (phase 6-quater), not measured | numerical | – | open: phase 7 (components; changing it changes the results), registered only (Guido) |
| F149 | `optimize_system` (failed fits) | A fit that does not converge within `max_nfev` (`success` False) gives an infinite AIC: its candidate is rejected without the reason (the `tried` of the report says "AIC changes by inf"), and if the starting fit fails, no candidate can be added (inf - inf is NaN, never below `-aic_penalty`). `max_nfev` was fixed at 1000; since PR 10-bis it is a parameter. Found in PR 10-bis (phase 6-quater) | numerical, interface | `test_a_fit_that_reaches_max_nfev_adds_nothing` (characterization) | open: phase 7 (Guido: registered only); `max_nfev` documented; the reason in the report **done in phase 7-bis, PR B9** (a candidate whose fit does not converge is rejected as before, with `outcome` "rejected: the fit of the candidate did not converge within max_nfev = N", `converged: False` in its entry of `tried`, and `start_fit` in the report when the starting fit fails; test `test_a_candidate_whose_fit_does_not_converge_says_so`), the criterion in phase 7, PR 7d.3 (Guido, 13 November 2026) |
| F152 | `update_component(s)`, `update_constraint` (model not redrawn) | These recipes change the parameters (or the links, freedom) of components but run no fit and do not recompute the `model` column: after `update_component(logN=14.5)` the model of the session is identical to the one before (checked on the mock of `tests/full_chain.py`; same for `update_constraint`), until the next fit; the components table shows the new value while the plot and `spectrum_read` show the old model. Found while writing the workflows of the instructions of the MCP server (phase 6-quater, PR 12), which now say that these tools do not fit and must be followed by `fit_component`. Not changed: it may be by design (the GUI edits then fits); to decide with Guido whether the model should be redrawn | behaviour | — | open: phase 7-bis (Guido, 13 November 2026): to improve; the model redrawn from the new parameters without a fit, if it costs little, or the warning turned on again. The GUI behaves as the server: editing a table runs only `update_component`, and a dialog ("please refit the components") says so, but `_suppress_refit_warning` is True by default (`gui/main_window.py`), so the new value shows and the model does not change until the next fit; fixed in 7-bis B2 (16 November 2026): the model redrawn without a fit (Guido's choice). Side note: a component with an absurd `resol` (e.g. R=2) now exhausts the memory in `update_component`, as it already did in a fit: not guarded (the profile kernel scales with FWHM/pixel), to be considered with the validation of `resol` |
| F153 | z_em (no estimator) | No recipe estimates the emission redshift: in trial 2 of PR 7 (6-ter) the agent set z_em = 4.07 on J0103-1305 from the Ly-a peak by eye, and declared it as a gap; every pipeline depends on z_em (the forest, the region beyond the emission, the proximity zone of F55). Registered at the planning of phase 7 from the trials (sections 4.2, 4.3) | capability | — | open: phase 7, PR 7b.3 (13 November 2026) |
| F155 | tellurics (no model) | No telluric model is used by the identification or the fit (F54 is about the spurious doublets of the O2 A band); the agents of the trials asked for one (section 4.3). Telluric data in the pre-release `data-telluric-2026`. Registered at the planning of phase 7 | capability | — | open: phase 7, PR 7c.5 (13 November 2026) |
| F159 | x axis in velocity (recipes) | Most recipes fail on an axis in velocity, with a clean `RecipeFailed` (no crash): `rebin` always (the new grid is taken in nm for the auxiliary columns, `x_final.to_value(au.nm)` in `spectrum_combine.py`, even with no auxiliary column), `resample`, `split`, `estimate_auto` and `find_absorbed` (a comparison with the Lyman-alpha in nm), `fit_powerlaw` (no point in its regions in nm); the chi2 of the forest and of the red side in the session info compares the axis with a wavelength. What works: `x_convert`, the smoothing, `calculate_running_std`, `smooth_column`, `stitch`, `coadd`, `equalize` (axes with the same z_ref, B6). With the z_ref kept (B6) they could convert the axis to nm and back. Found in phase 7-bis, PR B6 | design | `test_rebin_of_an_axis_in_velocity_fails` (characterization) | open: to be reviewed with Guido (16 November 2026; the user docs say to convert the axis back first) |
| F160 | `estimate_auto` (BAL troughs) | Across a BAL trough the automatic continuum follows the absorption: median ratio to the true continuum 0.22 on the trough pixels of the grid `robustness`, and the 5th percentile of the ratio <= 0 in 3 of 72 mocks (a continuum at or below zero, so a normalised flux infinite or negative there). Found by the metrics of PR 7a.2 | numerical | `validate_mocks.py --grid robustness` (`phase7.continuum.bal`) | open: phase 7, 7b (16 November 2026) |
| F161 | `rebin` | The integer columns (e.g. the ids of the absorbers, `abs_ids`) are interpolated as numbers: after a rebin they are floats with values between two ids (an id that does not exist), and the same for any column of codes. A column of identifiers has no meaning when averaged; it should follow the new pixel as the masks do (e.g. the id of the old pixel with the largest overlap) or be dropped with a warning. `resample_on_grid` interpolates them too. Found in PR B7 (F72), characterized by `test_rebin_interpolates_the_integer_columns` | behaviour | `test_rebin_interpolates_the_integer_columns` | open (16 November 2026): the rule to choose with Guido; the pipelines do not call `rebin` |
| F162 | `identify_lines`, `lya_auto`, `forest_auto` (`z_em_margin_kms`) | `z_em_margin_kms` (F55) applies only to the metal doublets: the single Ly-a lines are looked for only in the forest map of `identify_lines` (`core/spectrum_lines.py`, from the Lyman limit to the Lyman-alpha emission), and the regions of `lya_auto` (`lya_forest`) and `forest_auto` (`all_ly_forest`) stop there too. So no Ly-a beyond z_em is ever found, and the parameter of these two pipelines has no effect, while its description says "How far beyond z_em a candidate system can lie" (associated absorbers). Found in phase 7-bis, PR B8 (F102) | behaviour, interface | — | open (16 November 2026, Guido: recorded, not changed in B8): the choice between letting single Ly-a lines up to the margin (the forest map and the regions widened by it) and saying in the descriptions that the margin is for the doublets only |
| F163 | velocity plot (System Inspector) | The velocity plot of the System Inspector (`gui/velocity_plot.py`) and the plots of the MCP tools (`astrocook/plotting.py`, B11) draw the same panel (flux, error, model, ticks of the components, residuals in sigma) with two pieces of code. The formulas that must agree (velocity of a line, residuals in sigma, the colour of the flags) are in `plotting.py` and a test compares the Inspector's formula with them (`test_the_inspector_ticks_agree_with_the_shared_formula`, `test_flag_colours_agree_with_the_inspector`), but the Inspector does not call them: it would change pixels and layout of the GUI. Found in PR B11 (F158) | design | `test_the_inspector_ticks_agree_with_the_shared_formula` | open (16 November 2026, Guido: agreed to share only the pure helpers and not to touch the Inspector in B11): the Inspector could draw a panel with the functions of `plotting.py`; to be done with the screenshots of the tutorials |
| F164 | credibility of the alternatives (no calibration metric) | The goal of section 5 is a collection of models whose alternative identifications carry a credibility; nothing in the benchmark checks that a credibility means what it says (of the hypotheses given credibility 0.8, about 80% right on the mocks). Completeness and purity do not measure it, and the reliability reported today is weak: the flags mark 7% of the bad components, and 56% of the unflagged ones are bad (PR 7a.2). Proposed: a calibration metric in `validate_mocks.py` for the credibility of 7c (a reliability diagram over bins of credibility against the truth of the mocks, its expected calibration error and Brier score), as also for the flags of the components (7d); since the credibility rests on chi2-based criteria (AIC, BIC, SpIC of 7a.5), it inherits any miscalibration of the error spectrum (correlated pixels of rebinned reductions), which the metric would expose on the twins and the development spectra. Raised in a design conversation with Guido (16 November 2026) | measurement | — | open: phase 7; agreed with the design document of 7c.2 (Guido, 18 November 2026: a criterion of "better" of 7c.8, measured by 7c.4, `design/identification.md` section 11; the weights tempered for a chi2 that is not calibrated, section 3.3); PR 7c.4c: the calibration in `validate_mocks.py` (`phase7["calibration"]`: reliability diagram, ECE, Brier, by kind, S/N and R): the prototype ECE 0.022, Brier 0.038 on the full grid, 0.060 / 0.079 on robustness (0.096 at R 8900); without the refinement 0.18 (F170); PR 7c.4c-bis: ECE 0.038, Brier 0.060 on the full grid, 0.112 / 0.150 on robustness (0.135 at R 45000), worse than 7c.4c with the new false candidates on the tellurics (F172); a refined "no line" and "all default" can converge to the same model and share the weight (0.5 each), which the metric counts as half wrong; closing of 7c (30 November 2026): carried to 7e, where it measures again the threshold T of the near-ties decided by the evidence (row 7e.1) and calibrates the incidence of its priors on the twins (F182) |
| F166 | fine grid of the model (`fitting/lsf.py`, `B_SAMPLES`) | The model of a narrow, strongly saturated line depends on where the samples of the fine grid fall: the grid has a fixed step (a third of the narrowest b, half the instrumental sigma) but its origin follows the pixels given (`PixelLSF`, the median of their wavelengths and the margin of the kernel), so the same line on the whole spectrum and on a cut of it is computed at another phase of the samples. A CIV at logN 16.8, b 6.6 km/s at R 8900 (step 2.2 km/s, b / 3) changed by up to 0.055 sigma per pixel at S/N 100 (5e-4 of the continuum, 17 pixels above 1e-3 sigma; chi2 644.4 against 646.1), against the 1e-5 of the continuum that the comment of `B_SAMPLES` states also for saturated lines. Neither of the two is more right; the error of the discretization is larger than stated for these lines (the comment was measured on less saturated ones?). Effects: the statistics of `EvaluationWindow` and of the whole spectrum differ for such lines (37 of 2400 hypotheses of the experiment of 7c.2 by more than 1e-4 of the chi2, at most 0.45%), and a fit or a comparison of hypotheses depends at that level on the extent of the spectrum. Found in PR 7c.4a (Guido: a finding, 18 November 2026) | numerical | — | open: to measure the error of the fine grid against a dense grid by logN, b and R (the saturated and the damped lines), then decide whether the step must follow the saturation (e.g. a finer step where tau0 is large) |
| F168 | matched filters on the continuum of `estimate_auto` (`core/line_detection.py`) | The one-sided bias of the continuum (F60) is summed by the broad filter: with the continuum of `estimate_auto` (GUI defaults) high by about 0.06-0.2% in the median on the red side (about 0.06 sigma per pixel), the median S of the b = 40 km/s filter is +0.2 to +0.7 instead of 0, and the regions (S > 1 with a seed above 3) cover 19-21% of the red-side pixels against 7% with the true continuum on the same mocks (S/N 100 R 45000, S/N 30 R 140000; at S/N 10 R 8900 4.6% in both). On the benchmark grids most false regions of the lines alone (4.1 per 1e4 km/s on the red side, against 0.8-3 on pure noise) come from it. Found in PR 7c.4b | behaviour | `benchmarks/validate_detection.py` | open: to decide in 7b (Guido, 19 November 2026), among the continuum of 7b (unbiased), a local baseline of S subtracted (e.g. a running median of S over a few thousand km/s), or a higher extent threshold for the broadest filter |
| F170 | identification and fit (the refinement of the hypotheses, `_refine`) | The components of a hypothesis are the peaks of the de-blending, fewer than the true ones in a saturated or blended system: then a metal hypothesis cannot fit both lines with one ratio and loses against the free lines of the default labels, which fit any profile. The refinement by the residuals (up to 3 components added to each finalist) makes the comparison fair, but it is modeling inside the identification. Without it (`--max-added 0`) the completeness falls (grid full: CIV 0.62, SiIV 0.55, MgII 0.60, against 0.80, 0.80, 0.85 with it and 0.87, 0.86, 0.91 with `doublets`; robustness: 0.55, 0.48, 0.55 against 0.68, 0.73, 0.73 and 0.81, 0.78, 0.81), the fit after it finds fewer true components (full 846 against 1494 and 1242; robustness 1175, 2068, 1831) and the credibility is not calibrated (ECE 0.18 and 0.20 against 0.02 and 0.06: the hypotheses of weight 0.9-1 right in 69% of the cases against 98%); the refinement costs about a third of the time (full 2047 s against 3069 s; robustness 4875 s against 6707 s), and on robustness it makes part of the false SiIV (purity 0.80 without, 0.74 with). The general question (Guido, 20 November 2026): should the identification and the fit be separate at all? The comparison of identifications needs fitted models, the fit after the prototype is much better (pull widths 1.6-2.1 against 3.9-5.2), the automatic fitters of the literature (7c.2) identify and fit together, and the goal of v3 is fitted models with alternative identifications; the separation comes from the V1 chain. Guido's leaning: a joint recipe (identification and fit), with these requirements, so that it does not take flexibility from the agents of the MCP server (a recipe validated on the statistics of the mocks need not be the best for one spectrum): (1) a pipeline of atomic recipes, each exposed and logged (the detection of 7c.4b, the groups and alternatives, the evaluation and short fit of an alternative, the acceptance), as `doublets_auto` and `components_auto` are now; the current recipes kept; (2) its output all the alternatives with their weights (the structure of 7c.3, F164 calibrating them), and a recipe to accept another alternative of a group; (3) the same yardstick for an agent's own models (`evaluate_model` on fixed pixels); (4) the MCP descriptions present the two ways with their trade-offs, no preferred one (the default of 7c.8 is that of the GUI pipeline). `doublets_auto` (and maybe `lya_auto`) would then be superseded, kept for the replay of the logs. Open to an alternative proposer of the hypotheses by machine learning (a classifier trained on the mocks, as the classifiers of DLAs and MgII of 7c.2), judged by the same comparison. Found in PR 7c.4c | behaviour | `benchmarks/validate_mocks.py --max-added` | decided (Guido, 20 November 2026, planning of 7c): the identification and the fit joined, in a pipeline of atomic recipes with the four requirements above (PR 7c.4e); the refinement an explicit option, on by default, beyond 3 components when the residuals ask (PR 7c.4c-bis); done in PR 7c.4c-bis: the option `refine` of `identify_lines`, on by default, at most 3 components (Guido, 21 November 2026): with no fixed number (within F171) the grid robustness had the same completeness, a lower purity (CIV 0.78, SiIV 0.71, MgII 0.70 against 0.79, 0.75, 0.76), 505 spurious components in the fit against 441, and 2.6 times the time of the identification (8929 s against 3406); on the grid full the two alike (1404 s against 836) |
| F172 | the regions split at their gaps on the tellurics (`fitting/hypotheses.py`, `SPLIT_GAPS`) | The split of the regions of the matched filters at their gaps (F169), which makes the Ly-a/Ly-b pairs of the forest work, also splits the bands of the tellurics into single lines, and two telluric lines at the lag of CIV or MgII with a compatible ratio become a pair with a high score: on 18 mocks of the grid robustness with tellurics (cases telluric and combined, z_em 4.5, R 45000) the false candidates on the tellurics are 71 CIV and 63 MgII with the split, 25 and 10 without; on the whole grid 88 CIV, 60 MgII, 19 SiIV (7c.4c: 111 in all, `doublets` 172), and the purity of MgII 0.76 against 0.92 of 7c.4c. Kept (Guido, 21 November 2026): the identification does not know where the tellurics are; no metal hypothesis should be anchored on telluric pixels. Found in PR 7c.4c-bis | behaviour | `benchmarks/validate_mocks.py --grid robustness --no-split-gaps` | open: 7c.5 (the tellurics in the identification, with the model of 7b.6 or the column `telluric` of 7-ter) |
| F173 | the standard multiplets `CII` and `SiII` (`core/atomic_data.py`, `STANDARD_MULTIPLETS`) | The multiplet `CII` holds CII_1334 and the excited fine-structure line CII*_1335, and `SiII` holds SiII*_1264 among its ground-state lines; a component of the series has one column for all its lines, so a model of `CII` or `SiII` puts the excited level at the column of the ground state (SiII*_1264 with f = 1.05, as strong as SiII_1260), where it is usually orders of magnitude weaker (it is populated only in dense or strongly irradiated gas). Used by `ANCHOR_PAIRS` (the anchors of `SiII` in `"all"`, `fitting/hypotheses.py`), by the mocks of a `SiII` or `CII` series and by any user who adds a `CII` or `SiII` system. Found in PR 7c.4d, whose sweep writes these two species as custom series of their ground-state lines (`SWEEP_SPECIES`), leaving the standard multiplets unchanged (a change of them changes the numbers of the fits) | behaviour | `tests/test_identification_sweep.py::test_the_species_of_the_sweep_are_known` | decided (Guido, 24 November 2026): the excited lines out of the multiplets, as series of their own, PR 7c.4d-ter; done in PR #838 (26 November 2026: `CII` = CII_1334, CII_1036; `SiII` without SiII*_1264; `CII*`, `SiII*`) |
| F174 | the sweep of the anchored systems (`fitting/hypotheses_sweep.py`) | The sweep tests one ion at a time, each against a null hypothesis of its own, with the redshifts of its components free within the profile of the anchor and no prior; an expert reads the whole system at once (CII 1334, SiII 1260, OI 1302, AlII 1670 with one velocity structure, each weak alone, decisive together), ties the ions to one kinematics read on the cleanest line, and weighs a single line by the odds of a chance coincidence. Measured in PR 7c.4d (36 mocks of `benchmarks/validate_sweep.py`, the low ions with the kinematics of the CIV and fixed ratios, so easier than real systems): the ions of the rich systems found 0.23-0.70 (SiII 0.23, OI 0.23, SiIII 0.26, AlII 0.45, CII 0.57, MgI 0.70); a single line replacing a single default line gives the same model and the same chi2, decided only by the tie of `SWEEP_TIE` (weight about 0.5), and the weights are not calibrated (ECE 0.29, Brier 0.26); false species where the regions of the forest are under-modelled (12 NV, none in the mocks; an H I where the mock has none won by 5330 in the SpIC before the null hypothesis got as many free lines as the species, `_fit_labels`); the comparisons above 8 lines left out for their cost (`SWEEP_MAX_K`; a SiII test of 15 free lines took 5 minutes, the Jacobian by finite differences, F167, F171), the median time to identify 48 s per spectrum against 4 s without the sweep. On the grid full of `validate_mocks.py` (135 mocks, no ion but CIV, SiIV, MgII and the H I) the rarer species accepted were 380, all false (SiIII 84, CII 78, OI 75, NV 68, SiII 39, SiIV 17, FeII 13; 314 with every line in the forest, 132 ties and 248 clear wins of the criterion), they replaced 212 assumed Ly-a that were right, the purity of SiIV fell from 0.96 to 0.88, and the median time to identify rose to 110 s (the largest 1553 s); the H I 162 accepted, purity 0.96. Hence the sweep of the H I alone by default (`sweep="HI"`, Guido, 24 November 2026), the rarer species with `sweep="all"` until directions 1 and 2. Directions (Guido, 23 November 2026, to decide): (1) one joint hypothesis per system and phase, the low ions (CII, SiII, OI, AlII, FeII, ...) and the high ions (CIV, SiIV, NV) each with one shared kinematics (z linked across the ions, b linked), instead of one ion at a time; (2) a prior for the single lines: the rate of a chance coincidence measured on the spectrum itself (the local density of the regions times the window) and the relative incidence of the ions, in place of the tie; it revisits decision 2 of `design/identification.md` (no prior in the prototype, section 3.4); (3) the analytic Jacobian (F167, F171) before the sweep can take the large systems. (4) (Guido, 24 November 2026) the sweep on the de-absorbed spectrum: the forest first fitted as all H I (with the Lyman series of each H I, so that the Ly-b forest is not read as Ly-a), the lines too narrow for an H I kept as candidates of metals, the rest divided out, and the coincidences of the rarer species sought only among the narrow lines, on the residual (on the red side the same, dividing out the metal systems already identified); the decision still by a joint fit with the neighbours free, as now (a test on the residual with the H I model fixed is overconfident). It uses the width, the strongest physical evidence missing today (b is free in the sweep, so CII with b = 6 km/s and a Ly-a with b = 6 km/s are the same model): a concrete form of the prior of direction 2, fewer candidates for the chance coincidences, cleaner windows with fewer free parameters (less of `SWEEP_MAX_K`, less time, AOD guesses that mean something). The default lines of the first pass are already fitted as assumed Ly-a with their b, so the narrow ones can be marked without a new fit. Limits: at R 8900 (FWHM about 34 km/s) the narrow lines are not resolved and the width does not discriminate; a metal line inside a saturated or broad H I is taken by the H I fit, and where the model goes to zero the de-absorbed pixels are undefined (masked); the threshold better a prior from the b distribution of the forest weighed by the error of b than a cut (narrow H I from blends and noise, broad CIV and OVI); the mocks separate the widths more than real spectra do (forest b lognormal with median 25 km/s and a floor at 10 km/s, metals 4-15 km/s, `mocks/populations.py`), so the benchmark would be optimistic and the twins and the development spectra are the real test. A cheap first measure before any design: `sweep="all"` restricted to the species with a line on a narrow default line (b below 12-15 km/s, resolved), on the grid full at R >= 45000, against the 380 false rarer species of `sweep="all"` and the ions found on the rich mocks. Directions 1 and 4 combine: the joint hypothesis uses the coherence across the lines, the width the shape of each line. Raised in a conversation with Guido during PR 7c.4d | behaviour | `benchmarks/validate_sweep.py` | decided (Guido, 24 November 2026, planning of 7c): direction 3 first, PR 7c.4d-bis (moved from 7d); direction 4 its measure, PR 7c.4d-quater; direction 1 described by the design of 7c.4e, its code PR 7c.4f; direction 2 with the width, PR 7c.4g (decision 2 revised for the sweep only); PR 7c.4d-quater: the evidence with priors of population resolves the ties (79 of 108 false) but not the clear wins (202 of 261 false kept), the false rarer species of the grid full 369 -> 366; direction 4 measured (the b of the default lines of the forest, almost all AOD: a filter at R >= 45000, not a decision; `validate_widths.py`); closing of 7c (Guido, 30 November 2026): carried to 7e, direction 1 by the design of 7e.1 (7c.4f), direction 2 material of 7e (row 7c.4g: the prior of coincidence in `evidence.py`, its incidence F182), direction 4 the filter of the candidates (step 3 of the expert); the ties decided by the evidence on |ΔSpIC_H| <= 2 (row 7e.1) |
| F176 | fit at low resolution (system column) | On the grid `full` at R 8900 the metal systems whose fitted components carry no flag `saturated` or `unresolved` have their total column biased low (median -0.105 dex, sigma 0.210, 115 systems), while those with a flagged component are not (median -0.017, sigma 0.180, 140): the residual of F59 is not only in the components the flags of 7d.2 recognise. Found in PR 7d.2 | numerical | `benchmarks/validate_mocks.py` (the flags of each system, `measurement_flags`) | cause measured in PR 7d.6 (`benchmarks/f59_resolution.py`): a saturated blend of narrow components fitted by one broad component, whose fitted tau_0 is below the threshold of `saturated` (the unflagged systems saturated in the truth -0.326 dex, 54; the others -0.025, 61); the apparent columns of the two lines of the doublet catch 45 of the 54. The flag `hidden_saturation` added in PR 7d.6 (Guido, 3 December 2026): the unflagged systems left at -0.031, sigma 0.101 (67); the remedy, the decomposition where the data and the model disagree, in block 7e (F58, F118) |
| F177 | `VoigtFitter.fit` (the reduced chi2 of a fit without errors) | When the uncertainties of a fit cannot be computed (`_scaled_errors` raises), the fitted components get `chi2` = 0, the initial value of `red_chi2`: a reduced chi2 of 0 reads as a perfect fit, while the components carry `nan_errors`. The record of the fit of 7d.9 stores None there (the panel shows "n/a"); the components keep 0 (no number changed in 7d.9). Found in PR 7d.9 | cosmetic (a misleading number) | `fitting/voigt_fitter.py`, `fit` | open: for 7-bis (store NaN or None) |
| F178 | the velocity plot of the System Inspector (`gui/velocity_plot.py`) | The scrollbar of the plot does not scroll: with more transitions than `PAGE_SIZE` it chooses which panels are drawn, and each step redraws the figure; and any change of the height of the plot (a splitter, a panel opened below it) squeezes the panels and redraws them. A real scroll (a canvas as tall as all the panels, in a scroll area) would show less of the plot instead. Found in PR 7d.9 (Guido, 27 November 2026): the Details panel went below the table for this; to move it below the plot is to be reconsidered once the plot scrolls | GUI (ergonomics) | `gui/velocity_plot.py`, `_update_scrollbar_range`, `_on_scroll` | open: for 7-bis |
| F179 | the opening of a spectrum with its error in a file of its own (`gui/main_sessions.py`, `_load_session`; `session/session.py`, `load_session_from_file(error_file=)`) | The pairing of `X.fits` and `Xe.fits` (PR #845) is recorded only in `meta['ERRFILE']`, not in the session log: a replay of the log that opens the flux file alone would read it with a zero error. Found in PR #845 (Guido, 30 November 2026) | Log / I/O | `session/session.py`, `gui/main_sessions.py`, `io/loaders.py` | open: to decide with the work on the log replay |
| F180 | the wavelength scale of the 1D images (`io/loaders.py`, `_image_wavelength`) | The scale is logarithmic with `DC-FLAG = 1` or, without `CUNIT1`, when all the values lie between 2.5 and 6, a rule that fits the XSHOOTER_REDUCE files of the report and nothing else was seen; a linear scale in microns without `CUNIT1` below 2.5 is refused (an error, not a guess). Other pipelines (UVES POPLER, IRAF `.ms`, other X-Shooter products) may need other clues and other suffixes of the error file (`ERROR_SUFFIXES`). Found in PR #845 | I/O | `io/loaders.py`, `io/error_companion.py` | open: waits for sample files from Guido |
| F182 | the priors of the evidence (`fitting/evidence.py`) | The populations of the Laplace evidence of PR 7c.4d-quater (#844) are from the literature, but some values are marked "to verify" in the module: they were taken as quoted by later papers and reviews, because arXiv was not reachable from the session (the incidence of the H I of Kim et al. 2002, against the gamma 2.19 of Kim, Cristiani & D'Odorico 2001; the slope beta 1.8 of the CIV of Songaila 2001, against 1.44 of Ellison et al. 2000; the SiIV a third of the CIV, and the b of the other ions, against Boksenberg & Sargent 2015; the slope and b of MgII); the 0.5 of a species at a known system is a choice, and the rate of the free lines of the other metals a placeholder. The incidence is the lever of the evidence (it adds 16.6 in -2 ln Z for two Ly-a against a CIV in the controlled pairs), so its values decide the chance coincidences of the forest; the mocks, built from similar literature, are an optimistic test. Recorded at the closing of block 7c (Guido, 30 November 2026) | numerical (option, off) | `tests/test_evidence.py` | open until 7e and 7a.3: the values verified on the articles (a session with arXiv); the incidence calibrated on the twins (F164) before the evidence decides the near-ties of 7e.1. PR 7e.1-bis (4 December 2026, `design/whole_model.md` section 8, each value with its source and the page of the arXiv PDF): verified, kept: the H I (Kim et al. 2002 Table 3; the gamma 2.19 of Kim et al. 2001 is a fit to log N 13.64-16 that agrees within 1 per cent at z 3 and 6 at z 4.07; beyond z 4 an extrapolation, stated), beta 1.5, the b of the forest (Hu et al. 1995, the primary source), the CIV without evolution, its beta 1.8 (right for the components of log N 12.5-14, 1.78 from the tables of Boksenberg & Sargent 2015; the 1.8 of Songaila 2001 and the 1.44 of Ellison et al. 2000 are slopes of systems), the SiIV a third (0.26-0.57), the incidence of MgII, the median b of the CIV. Wrong: the incidence of the CIV, low by a factor 2-6 (about 20 systems and 35-65 components per unit z above log N 12.5, against 10; the "5-10 per unit z" of `design/identification.md` 3.4 was too low); the b of SiIV (0.83 of the CIV) and of the low ions and MgII (medians 5-7 km/s, against 10); the slope of MgII (1.59, against 1.8); the dispersion of the b of the CIV (0.53, against 0.4). A fact of the blindness: the CIV incidence was cited from D'Odorico et al. (2010), the paper of the sample of the real spectra of the benchmark; the proposal takes it from Songaila (2001) and Boksenberg & Sargent (2015), D'Odorico et al. a check only. Proposed to Guido, not applied (no number of the module changed; the comments of `evidence.py` corrected): the CIV 40 components per unit z (the SiIV a third of it), the dispersion of the b of the metals 0.5, the medians of b by species (SiIV 8, the low ions and MgII 6 km/s), beta of MgII 1.6. Sources of the priors changed (for 7a.1-bis): Hu et al. 1995 cited directly; added Boksenberg & Sargent 2015 (Tables 2-10), Songaila 2001 (Table 1), Churchill, Vogt & Charlton 2003; D'Odorico et al. 2010 to a check. Applied (Guido, 9 December 2026, every proposal accepted; the second PR of 7e.1-bis, branch `claude/7e1-bis-evidence-corrections`): the CIV 40, the SiIV 40/3, MgII beta 1.6, the b of the metals by species (`doppler_prior`: SiIV median 8, the low ions and MgII 6, the CIV, high and intermediate ions 10, the dispersion 0.5), in `free_line` and `at_system`; the evidence off by default, no default result changed; the controlled pairs (`identification_hypotheses.py --evidence --trials 100`, the fraction of the evidence that picks the truth after the fit at 3-5 / 5-10 / >10 sigma, before -> after; master reproduces the numbers of #844): CIV doublet against two Ly-a 0.33/0.51/0.91 -> 0.51/0.66/0.93, with the Ly-b 0.65/0.91/1.00 -> 0.74/0.96/1.00, the alias 0.68 -> 0.76 at 3-5 sigma, the chance coincidences 1.00/1.00/1.00 -> 0.96/0.98/0.99, the detection unchanged (SpIC_H 0.98/0.97/0.99, 1.00, 0.82/0.87/0.97, 1.00): the evidence still loses to SpIC_H on the doublets at low significance, as decided its role is the near-ties only. Open: the calibration of the incidence on the twins (F164) |
| F186 | the tabulated LSF of a combined spectrum (`core/spectrum_combine.py`) | A spectrum made by `coadd`, `stitch` or `equalize_and_stitch` keeps the metadata of the first one, and so its tabulated LSF (7d.8), whatever the profiles of the others; the profile of a combined spectrum is a mixture of those of its parts (and of the barycentric shifts), which one table interpolated in wavelength cannot describe in general. Said in `docs/lsf.md`. Found in PR 7d.8 | the model of a combined spectrum | `core/spectrum_combine.py` | open: with the fit of several spectra at once (a direction after phase 7), or a warning at the combination |
| F190 | the column `telluric` of a co-added spectrum (`core/spectrum_combine.py`, `coadd`) | *Co-add* carries no column but `resol` (with a warning; phase 7-bis, B7, after F72): a spectrum co-added in Astrocook loses its telluric transmission, and the user must make it again on the result (a fit of the tellurics to the co-added spectrum, imported with *Import Model*). A fit on the co-added spectrum has one line profile and cannot follow the clipping of the combination, so its residuals grow in the cores of the deep lines (F189: on the mocks, the mean of the transmissions with the nominal weights differs from the combined flux by 10-30 per cent there). *Proposal* (Guido, 9 December 2026, at the review of F188 and F189): `coadd` carries the column `telluric`, the transmissions of the inputs (each on the new grid) combined with the weights and the rejection of the flux, pixel by pixel, the rule of the mocks since F189; an input without the column, or with the flux corrected, to decide (transmission 1, or no column on the result). Found in the PR F188 | proposal | `astrocook/mocks/generate.py` (`_combine_exposures`, the rule of F189) | open: a proposal, after the PR F188; it changes the decision of B7 for one column; the telluric model of 7b.6 / 7e.3 may make the column on the result instead |
| F191 | `fitting/evidence.py` (the populations as a density of free lines) | Used as the density of the lines along the spectrum (the stop of 5.3, PR 7e.2), the populations expect on the red side a density of weak lines (log N 11.5-12 as a Ly-a) a quarter of that of the forest at z 4: the placeholder of the metals without a population (`free_line`: the incidence and slope of the SiIV for every other ion; AlII 1670 and MgI 2852, whose strong lines put a weak free line at a low column, above all) adds twice the CIV, SiIV and MgII, and every f(N) is continued below the columns where its slope was measured. A weak line on the red side then costs about 8 in the Laplace evidence, and noise peaks pass (0.19-0.42 spurious lines against 0-0.02 under BIC, `design/whole_model.md` 9.3-9.5) | The stop by the density, not chosen; the same populations are the priors of the evidence on the near-ties (decision 1), where a placeholder metal is compared at a known system (`at_system`), not as a free line | PR 7e.2 | open: the density of the weak metal lines below log N 12 to be measured, not extrapolated (the real spectra, 7a.3, 7a.4), before the density is reconsidered |
| F192 | the mean transmission of the forest of the realistic mocks (`mocks/igm.py`, `realistic_benchmark.py`) | The realistic mocks calibrate the forest alone (the H I below log N 17.2) to Becker et al. 2013 and add the metals and the strong H I on it: over the forest of the development set (the pixels of the prior of 7e.2-bis) the true mean transmission is 2-15 per cent below Becker et al. (0.777 against 0.858 at z_em 2.5, 0.59 against 0.633 at 3.5, 0.344 against 0.399 at 4.5, 0.54 against 0.633 for `r8900`; 0.618 against 0.633 for `control`, without metals and strong H I). The metals take 3-6 per cent of the flux of the forest, the strong H I up to 10; at z 2.2 the forest alone is already 5 per cent below (0.814 against 0.858; `test_inoue_forest_mean_transmission` checks z 3-4.5). Becker et al. include the metals in tau_eff, so the metals are counted twice if those of the forest of the mocks are realistic; whether the LLS are in their measure to be read in the article (`design/whole_model.md` 10.2) | A prior on the mean transmission centred on the literature pulls the continuum of these mocks down by the difference (7e.2-bis); the metrics of the transmission of 7a.1-ter (`t_forest` against `t_ref`) already compare the forest alone | PR 7e.2-bis | open: for Guido, whether the forest of the mocks is to be calibrated with the metals (and the LLS) to Becker et al., or the metals of the forest are to be checked against the literature (the share of tau_eff from metals at z 2-4) |
| F193 | identification (aliases between ions) | Pairs of lines of two different ions whose wavelengths have the ratio of a doublet, within the tolerance of a fitted position at R 45000 (3 sigma with sigma_v <= 5 km/s, decision 10 of `design/whole_model.md`): OI 1302 + SiII 1304 as CIV (+8.5 km/s), SII 1250 + 1253 as MgII (+4.1 km/s); less common SIII 1190 + SiII 1193 and MnII 1197 + NI 1200 as MgII, ZnII 2062 + CrII 2066 and SnII 1400 + SiIV 1402 as CIV (from `atomic_data.ecsv`, all pairs within 15 km/s of CIV, SiIV, MgII and NV). The position does not separate them; the test of N (by f lambda) and b of decision 10 does only when the ratio of the columns is off, and the R^2 of `doublets` likewise. Neither `design/` nor the benchmark considers them; the realistic mocks have OI and SiII in the damped systems, so the case can occur (the OI 1302 is outside the forest only for z_abs above about 0.934 (1 + z_em) - 1). Found reading PILOT (arXiv:2612.11632, `design/identification.md` section 2), which corrects the first two by hand; not measured | behaviour | — | open: phase 7, 7e.5 (proposed: for each doublet candidate the alias as an alternative hypothesis of its group, judged by SpIC_H and the evidence, as the others) |
| F195 | the loaders of the Molecfit products ([#885](https://github.com/DAS-OATs/astrocook/issues/885)) and the axis without a unit (`io/loaders.py`, `io/tables.py`) | Reported by users (December 2026). (a) The 1D ESPRESSO product corrected for the tellurics (`*_SCIENCE_TELLURIC_CORR*.fits`, `espdr` 3.3.10: `wavelength`, `flux_cal`, `error_cal`, `WAVE_TV` in the first extension, `BEST_FIT_PARAMETERS`, `TELLURIC_DATA`) was recognized by no format: the generic loader took the first table with a `FLUX`, `TELLURIC_DATA`, so the wavelength was its `lambda` in micron read as Å (0.38-0.79), in the frame of the tellurics, the flux not corrected and the error zero, without a message; the generic loader read no `TUNIT` of the axis. (b) A text table without units (the Molecfit table `# wave flux error telluric corrected_flux`, in Å) had its axis in nm whatever its values: ten times too red. On the real file, `flux_cal` is exactly `cflux` of `TELLURIC_DATA`, its `flux` divided by `mtrans`: the flux of this product is corrected (evidence for FT4, ESPRESSO only); `wavelength` is `WAVE_TV` times 0.999972 (8.4 km/s, the barycentric correction presumably). Not done: the `corrected_flux` of the text table is an auxiliary column without the unit of the flux; the `qual` of `TELLURIC_DATA` (1 on 87 per cent of the pixels of the real file, its meaning not established) is not read; the ESPRESSO S1D products not corrected (column `wavelength`, not among the names of the generic loader) not checked, no sample | bug (data read wrong without a message) | — | PR F195: a loader `espresso_telluric_corr` (the first extension, in nm, `mtrans` to `telluric`, the flag `TELLURIC_CORRECTED`), the `TUNIT` of the axis in the generic loader, and for the text files the rule of the FITS (`tables.default_axis_unit`: Å above 3000, nm below; converted to nm). A dialog to check the columns and units of a file not recognized: proposed by the users, to be planned (GUI, Opus) |
| F196 | the fits of `doublets_auto` on the real spectra (components at the bounds) | On the 7 development spectra of the real benchmark (7a.4), 8 of the 204 fitted components are at a bound: 5 CIV with b = 50 km/s (the upper bound) and log N 13.1-15.1, 3 with log N >= 15.6 (up to 17.4); in two absorbers the broad component absorbs where the flux is at the continuum, a misfit the fit window does not see (the objects and redshifts in `astrocook-data`, not here: "Data and blindness"). The same as the components that reach `max_logN` (F121, 7d.5), more evident on the real spectra than on the mocks. Found at the closing of block 7a (15 December 2026) | numerical | the comparison script of the planning conversation (private, `astrocook-data`) | open: block 7e, 7e.5 (the decomposition where data and model disagree; F58, F118, F121) |
| FT4 | telluric columns of the loaders | The X-Shooter loader writes the Molecfit transmission in `telluric_transmission`, the ESPRESSO S2D loader the `TELLURIC_CORRECTION` extension in `telluric_corr`, the PypeIt telluric model its `TELLURIC` as the flux: none enters the normalization (`telluric_model`). Whether the flux of those products is already corrected is not established (the comment of the X-Shooter loader takes `FLUX_REDUCED` as the uncorrected flux), nor whether `telluric_corr` is a transmission or its inverse. Found at the planning of 7-ter. T1: the X-Shooter `mtrans` and the PypeIt `TELLURIC` go to `telluric`; the X-Shooter flux taken as corrected (the flag `TELLURIC_CORRECTED` set, so that its normalization does not change), which is not established: the ESO pages were not reachable from the session of T1, the searches gave only that the older X-Shooter Phase 3 releases are not corrected (and carry no model) and that some later ones are corrected with Molecfit; to check on a sample file (a product with `TELLURIC_DATA`: is `FLUX` divided by `mtrans`?) | behaviour | — | open: X-Shooter flux to verify (Guido, a sample file); ESPRESSO `telluric_corr` when a file is checked |
| FT5 | `Spectrum.sanitize_legacy_tellurics` (`core/spectrum.py`) | Never called (no caller in the package or in its history): a V1 archive saved after V1's `import_telluric` with `merge_cont` (`cont` = intrinsic continuum × transmission, `cont_no_telluric` the intrinsic one, `telluric_model` the transmission) opens with a normalization `cont × telluric` that counts the tellurics twice. Calling it at the load (or in the migration of `core/telluric.py`) changes the numbers of those archives: not done in T1. Found in phase 7-ter, T1 | bug | — | open: deferred by Guido at T2 (20 November 2026) to R or later, to decide on a real V1 archive of that kind |
| FT6 | the auxiliary column of the main plot (`pyside_plot.py`) | A dimensionless column (`telluric`, `snr`, `resol`, ...) is drawn on the axis of the flux: with a flux not normalized it is out of scale (e.g. the transmission, 0-1, under a flux of 1e-16). Found by Guido at the test of T2 with the Molecfit models of the request | GUI | — | open: Guido (20 November 2026), option (a): the dimensionless auxiliary columns on a y axis of their own, on the right, with their scale (not rescaled for the plot); a PR of its own after T2 |
| FT7 | the redshift cursor (`pyside_plot.py`) | Opening the cursor shrinks the area of the plot: the label of the cursor ("z = ...") is a text not clipped, placed at the first line of the cursor; when that line is outside the view, the text is outside the axes and the constrained layout makes room for it (hypothesis, Guido: it happens with the line out of view). Found by Guido at the test of T2 | GUI | — | open: Guido (20 November 2026): the cursor must never change the area of the plot (the label out of the layout, `set_in_layout(False)`, and kept inside the axes); the PR FT7 of the plan of 7-ter, after T4 (Sonnet, 1-2 h) ; fixed in PR FT7 (20 November 2026): the label is out of the layout (`set_in_layout(False)`) and clipped to the axes; test that the axes keep their position when the cursor opens |

Closed findings (fixed, documented or accepted: all the others, F1 to F152 not listed above, and the closed ones of F153 and later, moved at the compaction of B14, 10 December 2026) are in `ROADMAP_HISTORY.md`, "3.2 Findings register", one row each, to be found by number (`grep "^| F52 "`).

### 3.3 Phase 1-bis: findings and urgent issues
Review of the findings register with Guido (October 2026): the proposals agreed in general, each item a small PR with its strict xfail turned into a passing test and its numerical effect stated. Done (October 2026, release 2.0.2 with #534): F1, F2, F5, F10 (minimal), F11, F16, F19, F20, F23-F27, F29, F32, F33, #480, #442; F3 accepted; deferred to phase 4 as issues: #526 (F8, F22, rest of F10, F9, F14), #465 (F30, F17), #517 (F21), #518 (F4); F15 waits for data. Full text: `ROADMAP_HISTORY.md`, "3.3 Phase 1-bis: findings and urgent issues".

### Rough estimates
The first estimate (October 2026) was 10–20 work sessions, 2–5 calendar weeks, with human review and test data as the bottleneck; superseded by the phases above. Full text: `ROADMAP_HISTORY.md`, "Rough estimates".

### Decisions reserved to Guido
- License: GPLv3 or later (decided); copyright holder: INAF (confirmed by Guido, 26 November 2026); the LICENSE file, `CITATION.cff` and the DOI badge are in the repository since 26 November 2026; first PyPI publication: release 2.9.1, done on 26 November 2026 (see "Releases"; #549 can be closed). The INAF DOI was requested by Guido on 26 November 2026: pending.
- Citation (Guido, 26 November 2026): the paper to cite is Cupani et al. 2026 (Proc. SPIE 14155, 141551X, doi:10.1117/12.3101756); the software has the Zenodo concept DOI 10.5281/zenodo.1346736 (checked by Guido). An INAF DOI (`10.20371/INAF/SW/...`) was asked of the ICT office: pending, not decided whether to keep both. In the methods text the software is cited by its Zenodo DOI (`SOFTWARE_REFERENCE = 'Astrocook'`: "Astrocook 2.9.0 (doi:10.5281/zenodo.1346736)"; the concept DOI resolves to the record, where every version can be downloaded), the algorithms as Cupani et al. 2026 (`C26`); Cupani et al. 2020 is no longer cited; the "Cite on ADS" button of the About dialog opens Cupani et al. 2026.
- Questionable behaviours found by characterization tests (bug or intended?).
- Approach to the continuum spike sensitivity (#465).
- Scientific validation of results.
- Releases (see "Releases" above): timing of 2.1.0 and 2.2.0, macOS app
  signing and notarization. PyPI publication: decided, with the first
  release after INAF answers on the LICENSE.

---

## 4. Direction: Astrocook for agents

Do not embed an LLM inside Astrocook; make Astrocook easy to use for any
LLM.

1. **MCP server:** each recipe as a tool with a name, a description and
   typed parameters (recipes already have structured parameters).
2. **Clean, documented Python API** with structured outputs (JSON:
   parameters with errors, χ², quality flags).
3. **Reliable natural-language log**, ready to paste into a text (e.g. the
   methods section of a paper). Also record the fit *decisions* (components
   added/rejected and the criterion used), not only the results.
4. **GUI as a review bench:** the agent does the repetitive work, the human
   inspects, corrects and approves.

When (agreed with Guido, October 2026):
- **Pilot, right after 2.1.0** (before phase 4): MCP server with 3–4
  recipes (open a spectrum, continuum, identification, fit), as a separate
  module that does not touch the existing code. It installs with `pip`
  from GitHub, without waiting for PyPI; it shows which structured outputs
  and error messages an agent needs, so that phases 4 and 6 can take them
  into account. Scope in section 4.1; done (October 2026), report in
  section 4.2.
- **Full server: phase 6-ter, after phase 6-bis and 2.5.0 (done, release 2.6.0; trials in 4.3):** all the recipes, structured outputs,
  natural-language log, and a headless Docker image to distribute it. An
  agent working on its own needs correct and measured results (phase 4),
  clean error handling (phase 6) and a stable recipe API (phase 6-bis).
  The tools are generated from the recipe registry (the schemas the GUI
  already builds its menus and dialogs from), not written by hand: a
  recipe added or changed later reaches the server with no server code,
  and a test checks that every recipe is a tool or is explicitly
  excluded (interactive recipes such as `update_from_knots`). This is
  why the server can come before phase 7: its new and improved recipes
  reach the agents as they reach the GUI. Guido (phase 6-bis, PR 6): the
  server offers as many recipes as possible, also the basic ones that
  today only other recipes call, as blocks for new ones; one day it can
  say which recipes would be worth implementing, from how the agents
  combine the blocks (e.g. the sequences of recipes they run often, and
  what they compute by themselves without a recipe).

### 4.1 MCP pilot: scope
Agreed with Guido (October 2026), done in PRs #595-#600. A thin layer over the recipes, in a subpackage `astrocook/mcp_server/` (optional `[mcp]` extra, `astrocook-mcp`, the official `mcp` SDK, installed from GitHub): five tools (`session_open`, `session_save`, `continuum_estimate_auto`, `absorbers_identify_lines`, `absorbers_doublets_auto`), defaults read from the recipe schemas, a docs page. The goal was to learn what a full server needs. Full text: `ROADMAP_HISTORY.md`, "4.1 MCP pilot: scope".

### 4.2 MCP pilot: report
Two trials with fresh agents (Claude, no knowledge of the code) and Guido's own trial with Claude Code (October 2026, PR #600). Outcome: an agent can carry out an analysis from a request in plain words; found F46-F55 (phases 4, 6-bis, 7); the lessons for the full server are in "Rules and decisions in force", the answers to the questions of 4.1 and the trials in the archive. Full text: `ROADMAP_HISTORY.md`, "4.2 MCP pilot: report".

### 4.3 Full server: trials with fresh agents (PR 7)
November 2026, after PRs #726-#742 (64 tools): three trials with fresh agents (Claude, no knowledge of the code) through a minimal MCP client (`benchmarks/mcp_trials/`), on the full-chain mock in the Docker image, on a real spectrum and on the editing tools with undo. The chain works at the first try; with undo, redo and the constraints an agent reached the true model of a blend, step by step in the log; what it missed was a measure (residuals, fit statistics on fixed pixels) and two descriptions that work (F117, F120); the automatic steps fell short (F118, F119). The trials confirm the direction of phase 7: the agents met the limits of the recipes, not of the interface (F54, F58, F111, F116, no upper limits, no z_em estimator, no telluric model). Full text of the trials: `ROADMAP_HISTORY.md`, "4.3 Full server: trials with fresh agents".

## 5. v3 vision (horizon, after v2 consolidation)

**Goal:** given a spectrum, produce in less than one hour **a collection of
complete models**, with uncertainties and a reliability map, which also
report the possible alternative identifications of the same feature, each
with a parameter quantifying its credibility.

### A collector of recipes, not an automatic fitter (principle)
Agreed with Guido in phase 6-ter, PR 0 (November 2026), on his question:
with a whole spectrum fitted in a single pass, does Astrocook risk turning
from a collector of recipes into an automatic fitter? The risk is a
monolithic module that takes a spectrum and returns a model: opaque (why
this continuum, these components?), and absorbing the work while the
recipes wither. Three rules keep the single pass a composition of
recipes:
1. every automatic step is a recipe, also offered on its own (in the
   GUI, the scripts and the MCP server), as the pipelines of today
   (`doublets_auto`, `forest_auto`) are made of recipes;
2. every automatic decision goes into the log with its reason (which
   alternative, by which criterion), so that the single pass opens step
   by step in the GUI, replays, and can be corrected at any step;
3. the automatic result is a starting point to review, not a final
   answer: a collection of alternative models with their credibility
   (the goal above), from which the astronomer chooses.
The workflow of the final pass is not one for all spectra (Guido): it
can differ from spectrum to spectrum, optimized for the object and for
the observational parameters as the final spectrum reflects them
(resolution, S/N, wavelength coverage, z_em and the extent of the forest,
DLAs and BALs, tellurics). Whether it is chosen by rules from the
spectrum or by an agent combining the recipes, the choice itself is
logged with its reasons, so the result stays reproducible: the workflow
of a spectrum is its log, and replays as such. A sequence of recipes
that agents or users run again and again on similar spectra becomes a
recipe of its own; the gaps the agents meet (phase 6-ter, decision 6, in
`ROADMAP_HISTORY.md`) say which recipes are missing.

### Iterative loop (deterministic and reproducible)
1. Initial continuum with uncertainty.
2. Detection of absorbed regions and decomposition into independent blocks
   (regions linked by multiplets = one block).
3. Identification as hypothesis testing: metals, then the Lyman series,
   Lyα as the fallback hypothesis.
4. Parallel Voigt fitting per block, with a free local continuum and
   addition of components driven by residuals and an information criterion.
5. Refinement of the continuum using the model.
6. Repeat until convergence.
7. Output: collection of models, components with uncertainties, reliability
   map (local χ², rejected alternatives and their margin, warnings).

### Model credibility
- Akaike/Schwarz weights (AIC/BIC) as a quick estimate; Bayesian evidence
  (dynesty) for important cases.
- Alternatives defined **per block**, not over the whole spectrum, to avoid
  combinatorial explosion.

### Known difficulties
χ² ≈ 1 is necessary but not sufficient: continuum/absorption degeneracy in
the forest; wrong identifications with a perfect χ²; overfitting; unreliable
error spectrum (correlated pixels); pathological cases (DLAs, BALs,
tellurics, artefacts).

### Validation
Mocks with known ground truth: completeness, purity, bias on N/b/z as a
function of S/N and resolution, misidentification rate.

### Path
First the robust components (phase 7: emission model and identification,
measured on the benchmark of phase 4), then the loop.
Pilot on metals outside the forest, then extension to the Lyα forest. The
LLM agent stays at the margins (strategy in stuck cases, guidance during
review); each of its decisions goes into the log. Revised in phase 6-ter,
PR 0 (Guido): the agent may also choose the workflow of a spectrum (the
principle above); the steps it runs stay recipes, logged with their
reasons.
After phase 7 (Guido, 26 November 2026, at the planning of block 7d): a fit of several spectra at once (the orders not merged, the exposures of a combined spectrum), each with its tabulated LSF (7d.8) and its tellurics, a change of the fitter (F186).

### Implications for the v2 work
- The mock generator from phase 1 is the first core of the v3 test bench.
- When refactoring, do not introduce the assumption "one model per session".
- The log must record the fit decisions.

---

## 6. Papers

Agreed with Guido (October-November 2026). The plan of the papers (which
papers, journals, order, the structure and method of the reference paper)
is in the private repository `DAS-OATs/astrocook-data`,
`papers/plan.md`; here only what drives the development.

**Reference paper (A, after phase 7).** Validation on mocks and an
automatic re-analysis of the sample of D'Odorico et al. (2010) where SQUAD DR1 has the spectrum (22 objects, phase 7, "Data and blindness"),
in the reductions of SQUAD DR1, assisted by an agent through MCP,
compared with the published analysis and with *synthetic twins* of the
spectra where it gives a model (a mock with the published components, on
the grid, with the error spectrum, resolution and continuum of the real
one). Guido, 13 November 2026; before, the UVES Deep Spectrum of
HE0940–1050 alone, compared with D'Odorico et al. (2016).

**Rule: the test part of the sample stays blind** (15 spectra, among
them HE0940–1050; the split in phase 7, "Data and blindness") until the
version of the paper is frozen (after phase 7). Astrocook is developed
and measured only on the mocks, the development part and the twins,
never on the test spectra, so that it is not tuned on them; the analysis
plan is written before the first run on them.

**What the development owes to the paper:**

| What | When |
|---|---|
| Twins: a mock from an arbitrary component list, on a given pixel grid, with a given error spectrum, resolution and continuum (`astrocook/mocks` has a uniform velocity grid, a power-law continuum and an error from the S/N today) | small, when the material of the published analysis arrives |
| Import of a VPFIT model (fort.26 or the tables of a paper) into a `SystemListV2`, and its evaluation on a spectrum without fitting (chi2, residuals, AIC/BIC per system) | new, small |
| Full MCP server, with the log of the decisions of the agent | phase 6-ter |
| Emission model with an uncertainty; identification with alternatives and credibility | phase 7 |
| Mock benchmark rerun with the frozen version | after phase 7 |

The twins of the development part also give phase 7 realistic
development cases, which the mocks of phase 4 do not cover.

**Software paper (B, JOSS)**: the LICENSE is in the repository since 26
November 2026 (GPLv3 or later, copyright INAF; release 2.9.1, on PyPI); the
recipe API is stable after phase 6-bis.

---

## 7. Progress

One line per concluded phase; the long rows are in `ROADMAP_HISTORY.md`, "7. Progress".

| Phase | Status |
|---|---|
| Initial analysis and roadmap | done (October 2026) |
| 0 – Environment | done (October 2026) |
| 1 – Safety net | done (October 2026; log replay, V1 `.acs` and loader tests wait for data) |
| 1-bis – Findings and urgent issues (section 3.3) | done (October 2026): see 3.3; F3 accepted; F15 waits for data |
| 2 – Cleanup and packaging | done (October 2026), release 2.0.3; LICENSE added and first publication on PyPI on 26 November 2026 (release 2.9.1) |
| 2-bis – Leftovers of phase 2 (F34, Ruff, Sphinx, `[bayes]`) | done (October 2026) |
| 3 – Decoupling from legacy | done (October 2026), PRs #565-#584 |
| 3-bis – Small fixes before 2.1.0 | done (October 2026), PRs #587-#592; release 2.1.0 |
| MCP pilot (sections 4.1, 4.2) | done (October 2026), PRs #595-#600 |
| 4 – Scientific correctness | done (October 2026), PRs #601-#631; release 2.2.0 |
| 5 – Splitting large files (and GUI performance) | done (October 2026), PRs #634-#662 |
| 5-bis – GUI look and ergonomics | done (November 2026), PRs #664-#688; release 2.3.0 with phase 5 |
| 6 – Error handling | done (November 2026), PRs #691-#701; release 2.4.0 |
| 6-bis – Recipe API | done (November 2026), PRs #705-#723; release 2.5.0 |
| 6-ter – Full MCP server | done (November 2026), PRs #726-#747 and the closing PRs; release 2.6.0 published on GitHub on 10 November 2026 (PR 9, #751): 65 tools, sessions with undo, the GUI following a session, the Docker image; F106-F121 found. The long row: `ROADMAP_HISTORY.md`, "7. Progress" |
| 6-quater – Review of the recipe parameters | done (November 2026), PRs #752-#768 and the closing PR 13; released as 2.7.0 on 13 November 2026 (PR 14): ruff `B`, aliases of renamed names, mypy at zero errors, `Session` in `astrocook/session/`, no `V2` suffixes, the review of file, flux, edit and the manual fits, one set of column names, the units of the flux, the menus from the registry, the shorter MCP descriptions; F122-F152 found, 27 closed. The long row: `ROADMAP_HISTORY.md`, "7. Progress" |
| 7 – Robust components | in progress: plan agreed (13 November 2026), four blocks 7a-7d, then block 7e (the whole model, 26 November 2026) in place of the rest of 7b and 7c; block 7c closed on 30 November 2026 (7c.Z), block 7d on 3 December 2026 (flags, fit records and the Details panel, upper limits, tabulated LSF, F59 measured) |
| 7-bis – Small fixes | done (16 November 2026), interleaved with phase 7: PRs B1-B11 (#772, #774-#776, #778-#780, #786, #788, #790, #791); F101, F114, F30, F72, F84, F102, F112 (the immediate fix), F115 (the mechanical part), F128, F149 (the reason), F151, F152, F157 and F158 closed; F159, F161, F162 and F163 found |
| 7-ter – External models | done (21 November 2026): PRs T1-T4, FT7, FT8 and R, release 2.8.0 from `release/2.7.x` (the tag by Guido) |
| 7-quater – Software update | in progress (25 November 2026), parallel to phase 7: PRs U1 (done), U2 (*Settings...*, done) and U3 (corrections to it: font scale, settings applied at once, done) and R2 (release 2.9.0 from `release/2.8.x` with U1-U3, done except the tag, by Guido), the check of the version and the dialog (download of the `.dmg` on macOS, the command to copy for pip installs); no automatic update (Sparkle dropped) |
| Side PR – Flux and error in two files | done (30 November 2026), PR #845 (`claude/nifty-bohr-v2nfb6`), outside phase 7, reported by Valentina D'Odorico (XSHOOTER_REDUCE: `X.fits` and `Xe.fits`): loader `fits_image_1d` (1D image, linear or log10 WCS), `error_file=`, the companion proposed by the name with a confirmation in the window and on the command line, paired without a question when both files are given; zero errors masked (infinite); no number changes; F179 and F180 registered |
| Side PR – Message boxes of the opening of files | done (30 November 2026, branch `claude/nifty-bohr-v2nfb6`), after #845, reported by Guido: the question about the error file (window and command line) and the failures of opening a file use the box with the logo (`gui/message_box.py`); the other 17 plain boxes of `gui/` too (F181, same PR); no number changes |
