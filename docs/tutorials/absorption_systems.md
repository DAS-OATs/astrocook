# Absorption Systems

Detecting and fitting absorption lines is the core mission of Astrocook. The software provides a tiered approach: fully automated pipelines for initial detection, and a dedicated **System Inspector** for detailed Voigt profile analysis and manual refinement.

## 1. Automated Detection Pipelines

For most science cases, you should start with one of the automated pipelines in the **Absorbers** menu. These recipes scan the spectrum, identify features, and perform an initial fit.

:::{important}
**Normalization:** All fitting recipes calculate absorption depth relative to the continuum. Astrocook uses the `cont` column (multiplied by the telluric transmission, the `telluric` column, if present and if the flux is not already corrected: see **Edit > Set Properties**) as the reference. The column was called `telluric_model` before 2.8.0: it is renamed when a spectrum is opened.
* If no continuum exists and the flux `F` is already normalized (median $\approx$ 1), the continuum is taken as 1.
* Otherwise the identification and the fits need a continuum first: a recipe that needs it asks how to provide it, **Estimate** (with the defaults of **Auto-estimate Continuum**), **Open Auto-estimate Continuum...** (to choose its parameters), or **Cancel**; the recipe then runs. The estimate is a step of its own in the session log, before the recipe.
* To use an alternative continuum (e.g., a power-law `cont_pl`), you must first copy it into the main `cont` column using **Edit > Apply Expression...** (`cont = cont_pl`).
:::

:::{note}
This recipe requires **Emission Redshift ($z_{em}$)**, **Resolution ($R$)** and a continuum. If missing, Astrocook will automatically prompt you to set them via the [Set Properties](#editing-properties) dialog, and to estimate the continuum, before proceeding.
:::

### Ly-alpha Forest
If you are analyzing a high-redshift quasar ($z > 2$):
1.  Ensure your [Emission Redshift is set](#editing-properties) correctly.
2.  Go to **Absorbers > Auto-fit Ly-alpha Forest...**.
3.  **Threshold:** The default score (`0.1`) is usually fine.
4.  **Min b:** The minimum Doppler parameter (e.g., `10` km/s) helps filter out noise spikes or unphysically narrow lines (interlopers). The Ly-alpha lines narrower than this are removed after the fit and the rest is fitted again; the lines that the last fit leaves below **Min b** are removed too, so none is left in the result. These refits, like the pipeline, touch only the components in the forest: those outside it (e.g. metal doublets already fitted on the red side) keep their values; to fit everything again, use **Refit All** from the table menu of the System Inspector.
5.  Click **Run**.

This pipeline focuses on the region between the Ly$\beta$ and Ly$\alpha$ emission lines.

All the automatic pipelines remove the components that end at the lower bound of the column density (logN = 10): they absorb nothing measurable. The components that end at another bound of the fit are kept, with a warning (see the flags of the components).

### Metal Doublets
For finding distinct metal systems (CIV, SiIV, MgII) redward of the Ly$\alpha$ emission:
1.  Go to **Absorbers > Auto-detect Doublets...**.
2.  **Multiplets:** You can customize the list (e.g., `CIV, SiIV, MgII`).
3.  Click **Run**.

This recipe searches for pairs of lines with the correct velocity separation and optical depth ratios. Each doublet gives one candidate system, from its stronger line; candidates beyond the emission redshift by more than **Margin on z_em** (`z_em_margin_kms`, 3000 km/s by default: a margin for absorbers associated with the quasar and for the uncertainty of z_em) are not considered. The absorbed regions are found on a new mask, made with the defaults of **Find Absorbed Regions**; to use the mask already in the session instead (e.g. that of **Auto-estimate Continuum** with other parameters), set **Mask** to `session`.

:::{note}
This recipe requires **Emission Redshift ($z_{em}$)**, **Resolution ($R$)** and a continuum. If missing, Astrocook will automatically prompt you to set them via the [Set Properties](#editing-properties) dialog, and to estimate the continuum, before proceeding.
:::

### General Detection
For a more generic search (or if you are looking for specific ions):
1.  Go to **Absorbers > Identify Absorption Lines...**.
2.  This generates a list of candidate regions but *does not* fit them immediately.
3.  You can then visualize these regions by selecting `abs_ids` in the **Auxiliary column** dropdown of the Plot Controls.

(identification-hypotheses)=
:::{note}
**Identification as a comparison between hypotheses (prototype).** The recipe, *Auto-detect Doublets* and the general pipeline (`components_auto`) have a **Method**: `doublets` (the default) finds the absorbed regions from the mask of the continuum and accepts a doublet when the profiles of its two lines correlate (R² above **Score threshold**); `hypotheses` is the prototype of a new identification, still being measured:
- the lines are found by filters matched to their width, also the weak ones that the mask of the continuum misses;
- two regions at the separation of the lines of a species (the doublets, two pairs of FeII and of SiII, Ly-α and Ly-β in the forest) are a *candidate* when the R² of their profiles is above **Prefilter**; the regions linked by candidates form a group (at most **Max group** regions);
- for each group the alternative identifications (each candidate, the regions left unidentified, or no line at all) are fitted and compared by an information criterion (**Criterion**: the SpIC of Webb et al. 2021 by default, or BIC, AIC), each with a weight, its credibility; the one with the highest weight is accepted. Each alternative gets up to three more components where its model leaves the deepest residuals, so that a system with more components than the lines found is not lost to free lines; a group whose alternatives would have more than 120 free parameters (e.g. the trough of a damped line) is not compared and keeps its regions unidentified. **Screen** (optional) drops before their fit the alternatives far behind;
- the Ly-α of the forest only when `Ly_a` or `Ly_ab` is among the **Multiplets** (assumed when no Ly-β supports it); a Ly-α with its Ly-β is a `Ly_ab` system; `all` searches every species with a pair;
- every region found is in `abs_ids`, the unidentified ones too, and the alternatives with their weights are kept with the session (saved in the archive).
- it is slower: about 15 s per spectrum on the mocks of the benchmark, a few minutes for a long spectrum at high resolution.

The fit of the components that follows starts from the parameters of the fit of the accepted alternative.
:::

:::{note}
This recipe requires **Emission Redshift ($z_{em}$)**, **Resolution ($R$)** and a continuum. If missing, Astrocook will automatically prompt you to set them via the [Set Properties](#editing-properties) dialog, and to estimate the continuum, before proceeding.
:::

```{image} ../_static/absorbers_auto_pipeline.png
:alt: The Auto-fit Ly-alpha Forest dialog
:align: center
```

(absorbers-b-bound)=
:::{important}
**Upper bound on b in the pipelines.** The automated pipelines (Ly-alpha forest, doublets, general component detection, Lyman series, associated metals) fit with an upper bound on the Doppler parameter, **Max b** (default `50` km/s). Without it, components in crowded regions such as the forest tend to broaden into their neighbours: the fits become several times slower and produce spurious broad lines.

A component that ends exactly at the bound (e.g. `b = 50` km/s) may be broader in reality. Select it in the System Inspector and use **Refit Selected**: manual fits use only the physical limit (`300` km/s), so the line can reach its true width. **Refit All** also takes a **Max b** parameter (default `300` km/s).

**Upper bound on logN in the pipelines.** The same pipelines also fit with an upper bound on the column density, **Max logN** (default `19`). In a saturated trough that the detected lines do not fill, a single component can otherwise fill it with its damping wings and grow to logN 20-23, blacking out the model for hundreds of km/s around it. With `19` the Lyman-limit systems are still within reach; damped Ly-alpha systems and sub-DLAs are to be fitted by hand, where the physical limit (`23`) applies: add the component in the System Inspector and use **Refit Selected**, or **Refit All**, whose **Max logN** defaults to `23`. A component that ends at the bound (logN = 19) may be stronger in reality, or may stand for several weaker lines that the pipeline did not detect.
:::

(system-inspector)=
## 2. The System Inspector

Once you have systems (either from a pipeline or added manually), the **System Inspector** is your cockpit for detailed analysis.

To open it: **View > View System Inspector**, or right-click over a component in the main window to display the context menu.

### Left Panel: System List
This table lists every component in the model.
* **Edit:** Double-click any cell (`z`, `logN`, `b`) to modify its value directly.
* **Sort:** Click any column header to sort the list (e.g., by Redshift or Series).
* **Keys:** The arrows move the selection, and the plot follows it. `Return` refits the selected components (**Refit Selected**), `Delete` (or `Backspace`) deletes them; while a value is being edited in a cell, `Return` only confirms it and `Backspace` only edits the text; `Ctrl+Z` (`Cmd+Z` on Mac) and `Ctrl+Shift+Z` undo and redo, also in this window. The keys are shown next to the entries of the right-click menu.
* **Status line:** At the bottom of the inspector, how the last recipe went (e.g. a refit) and, on the right, the position of the mouse in the velocity plot.
* **Tooltips:** Hover over a cell to see, in one line, the reason of its warning (⚠ or colour) or the state of the parameter (free, frozen, linked and its formula). The rest is in the **Details** panel.
* **Resolution:** Right-click a component to set a specific **Resolution ($R$)** for that line, overriding the global session default.
* **Only group:** Check the box above the table to show only the group of the selected components: the components linked to them, blended with them or close in velocity, which are fitted together with them. Right-clicking a component in the main plot and choosing **Inspect ... (its group)** (e.g. *Inspect CIV (its group)*) opens the inspector this way.

#### The Details panel
Below the table, the **Details** panel shows the selected component (it follows the selection of the table, not the mouse). Check or uncheck **Details** above the table to show or hide it (the inspector remembers it), and drag the line above it to change its height: the table scrolls, so the panel only hides some of its rows. It has up to three parts, each shown only when it has something to say; when the panel is wide they stand in two columns (the group on the left, the component and the parameter on the right), otherwise one below the other:

* **Group fit**: the statistics of the last fit of the group of the component: the reduced $\chi^2_\nu$ (the one that scales the uncertainties, on the pixels that constrain the parameters), $\chi^2$ and the number of pixels of the fit, AIC $= \chi^2 + 2k$ and BIC $= \chi^2 + k \ln n$ ($k$ free parameters, $n$ pixels; the same definitions as **Evaluate Model**), whether the fit converged and in how many evaluations of the model (a fit that stops at the maximum may not be at the minimum), the recipe that ran it and when. Below, the components fitted together: click one to select it. After **Refit All** the statistics are computed again at the final values, once the neighbours were fitted (as the uncertainties). A component edited by hand has no statistics until it is fitted again; a session saved by an earlier version has only the reduced $\chi^2_\nu$.
* **Component**: its values with their uncertainties ($\delta z$ also as a redshift), its resolution, and the quantities behind its warnings, so that each can be checked: $R$ and $b_\mathrm{inst}$ at the strongest line of the series (**Unresolved**), the optical depth at the centre of the weakest line (**Saturated**), the apparent columns of the strongest and the weakest line of a doublet over the components of the series that lie with it (**Hidden saturation**), the deepest telluric absorption within the reach of its lines (**On a telluric absorption**, with a `telluric` column). They are computed on the lines of the series in the spectrum; the fit takes those with pixels in the fit, so for a series with a line outside the fit they can differ. Then each warning, in one line.
* **Parameter**: when the current cell is a parameter (`z`, `logN`, `b`, `btur`), its state, the formula of its link with the names of the components, and its bounds in the last fit (for `z`, the window of the fit).

```{image} ../_static/absorbers_details.png
:alt: The System Inspector with the Details panel below the table: on the left the group fit of the selected CIV component (reduced chi2, AIC, BIC, convergence, recipe, the components fitted together); on the right the component, the criteria of its flags and its logN, the current cell
:align: center
```

The same statistics are in `components_list` of the MCP server (`fits`, one entry for the components fitted together), and in the `fit` of each component for a script, saved in the archive with the session.

#### Understanding Resolution Priority
Astrocook handles instrumental resolution ($R$) flexibly to support both constant-resolution survey spectra and variable-resolution echelle data. The resolution of a spectrum lives in its `resol` column (visible in the Data Inspector): resolving power $R$ if dimensionless, FWHM if in km/s. The Voigt fitting engine and the velocity plots use it according to this hierarchy:
1. **Component-Specific Resolution (Highest Priority):** If you manually assign a resolution to a specific component (via the right-click menu in the System List), Astrocook will *always* use this value for that specific line, ignoring the column. It is always a resolving power $R$; setting it to `0` removes it, and the component follows the spectrum again.
2. **The `resol` Column:** Otherwise each pixel takes its own resolution. The fit computes the model on a grid finer than the pixels (uniform in velocity, with a step set by the instrumental width and by the narrowest line), convolves it for each pixel with a Gaussian of the resolution of that pixel, and averages it over the pixel. This models exactly spectra where $R$ changes with wavelength, and lines narrower than a pixel.
3. **Setting the resolution:** **Edit > Set Properties...** writes a flat `resol` column across the entire spectrum. It asks before replacing a column that varies with wavelength.

Without any resolution the model is only averaged over each pixel.

:::{note}
The fit does not write the resolution it used into the components: changing the resolution of the spectrum applies to all components without their own value. Sessions saved by earlier versions, where every fit recorded its resolution in the components, are cleaned when opened.
:::

### Right Panel: Velocity Plot
A zoomed-in view of the selected system in velocity space.
The boxes above the plot are in three groups, separated by thin lines: what the plot shows (**Trans.**, **z**, **Δv**), the starting values and fit window of a new component (**logN**, **b**, **Fit ±**), and the residuals (**Resid.**). Each box has a tooltip.
* **Navigation:** The plot centers on the selected component. You can manually edit the **Redshift (z)** and **Velocity Range ($\pm v$)** using the text boxes above the plot.
* **Scroll:** If a system has many transitions (e.g., Lyman series), use the scrollbar on the right to page through them.
* **Displayed Lines:** The text box at the top shows which transitions are plotted (e.g., `CIV, SiIV`). You can type new ions here (comma-separated) to inspect other species at the same redshift.
* **Test Component:** The `logN` and `b` boxes above the plot control the shape of the "ghost" profile attached to your mouse cursor, useful for visually estimating parameters before adding a component; they are also the starting values of a component added from the menu of the plot (right click).
* **Residuals:** Check the **Resid.** box to show a residual plot below each transition panel.

```{image} ../_static/absorbers_system_inspector.png
:alt: The System Inspector showing a metal doublet, with the Details panel of the selected component below the table
:align: center
```

### Before the first system
The velocity plot shows the flux divided by the continuum, and the fits need it. Without a continuum the plot shows a message instead, with a button that opens **Auto-estimate Continuum...**; **Refit Selected**, **Refit All**, the Bayesian fit and the entries that add a component are disabled, with a tooltip that says why. With a continuum but no systems yet, the message says how to start: type transitions and a redshift above the plot to look at the spectrum (also before any component exists), then add components from the menu of the plot (right click), or run an automatic pipeline.

```{image} ../_static/absorbers_no_continuum.png
:alt: The System Inspector of a session without continuum
:align: center
```

### Components with warnings of the fit
Each fit leaves a warning on the components whose result is not reliable:

* **A parameter at a bound of the fit:** z at the edge of the fit window, logN or b at their lower or upper bound. The automatic pipelines fit with tighter upper bounds (**Max b** = 50 km/s, **Max logN** = 19) than the manual fits (300 km/s, 23), so a component at one of those bounds may be broader or stronger in reality. The cell of the parameter is highlighted.
* **No uncertainties:** the fit could not compute the errors of the component (the value is not constrained). Its **ID** is highlighted in red.
* **Not fitted:** the fit of its group failed during **Refit All**; the component keeps the values it had before. Its **ID** is highlighted in red.

Other warnings say that a value is there but is not a measurement (phase 7). The fit sets them on the components it fits, from the fitted values, and changes no number; nothing drops or treats differently a component because of them. A ⚠ in the cell of the parameter concerned marks them, without a colour:

* **Unresolved** (on b): b is below half the b of the instrumental profile, b_inst = c / (1.665 R) (4.0 km/s at R = 45000), R being the resolution at the strongest line of the series. The line is narrower than the resolution: b is not measured.
* **Saturated** (on logN): the optical depth at the centre of the weakest line of the series in the fit is above 3 (a transmission below 5% at the centre), on the profile before the convolution, so that a saturation hidden by a low resolution is seen too. logN is not measured: the line is on the flat part of the curve of growth. A doublet whose weaker line is not saturated is not flagged, nor is a damped H I (logN ≥ 19), whose wings constrain logN.
* **Hidden saturation** (on logN): the apparent column (Savage & Sembach 1991) of the weaker line of a doublet is larger than that of the stronger one by more than 2 sigma, over the pixels of the components of the series that lie together (within two resolution elements of each other), widened by two resolution elements. For lines that are not saturated the two are equal. A saturation that the resolution hides lowers the apparent column of the stronger line more. The fitted components need not be saturated themselves: at low resolution a blend of narrow saturated components can be fitted with one broad component that is not. Then logN, and the column of the system, may be underestimated: read it as a lower limit. Measured on the mocks at R = 8900, such systems had their column low by about 0.3 dex. The flag is set on every component of the group that is not already **Saturated**. It is never set for H I, whose higher lines lie in the forest. An unrelated absorption on the weaker line raises its apparent column as well, so check the two lines in the velocity plot.
* **Large errors** (on the parameter whose error is too large): the error of logN above 1 dex, the error of b above b, or the error of z in velocity above the width of the line (the larger of b and b_inst). The errors have no meaning. Only for finite errors (otherwise **No uncertainties**).
* **On a telluric absorption** (on the ID): a line of the series falls where the `telluric` column of the spectrum (see [External models](external_models.md)) is deeper than 5%, within twice the width of the line. The errors of the component are not to be trusted. Never set without the column.

The thresholds are judgement calls, measured on the mocks of the benchmark: the methods text names the flags, the scripts read them in the `flags` of each component, and an agent filters by one with `components_list(flag=...)`.

A ⚠ before the ID marks every component with a warning, and its tooltip (on the cell, or on its tick in the velocity plot, drawn dashed) says what happened and what to do. Check **Only flagged** to list only these components, and click **Select Flagged** to select them all, e.g. to refit them with **Refit Selected** (table menu), which uses the wide bounds of the manual fits. Editing a parameter of a component clears its warnings; a new fit sets them again.

```{image} ../_static/absorbers_flags.png
:alt: The System Inspector with Only flagged checked and the tooltip of a component at the upper bound of b
:align: center
```

## 3. Interactive Fitting & Editing

The System Inspector allows you to modify the model dynamically.

:::{note}
Just like in the main window, if the **Zoom** or **Pan** tools are active in the plot toolbar, you must hold `Ctrl` (or `Cmd`) while right-clicking to access the context menu.
:::

### Adding Components

If the auto-finder missed a line:

1. In the Velocity Plot (right panel), **Right-click** on the background where the line should be.
2. The menu offers smart options based on the transition you clicked:
   - **Add [Ion] (Single Line):** Adds only the specific line under the cursor.
   - **Add [Ion] (Standard):** Adds the full standard multiplet (e.g., both members of the CIV doublet).
   - **Add [List] (Subset):** Adds exactly the set of transitions currently visible in the Inspector.
3. A new component is added and fitted immediately.

:::{note}
This recipe requires **Resolution ($R$)** to be defined. If missing, Astrocook will automatically prompt you to set them via the [Set Properties](#editing-properties) dialog before proceeding.
:::

:::{tip}
If you see multiple transitions in the menu (e.g., `Add CIV-SiIV`), this will add linked components for both ions at that redshift.
:::

### Constraints (Fix/Free)

To fix a parameter during fitting:

1. Select the component(s) in the table.
2. **Right-click** to open the context menu.
3. Select **Freeze 'b'** (or `z`, `logN`).
4. The value will turn *italic* and the uncertainty display ($\pm$) will disappear, indicating it is fixed.

### Parameter Linking

Astrocook supports physical linking of parameters, which is essential for fitting doublets or multiphase systems.

1.  Select **two** components in the table (hold `Ctrl` or `Cmd`).
2.  Right-click on the parameter you want to link (e.g., the `z` column).
3.  Select **Link z to [Other Component] (Value)**.
4.  The value will turn **bold**, indicating it is dynamically calculated from the other component.

**Doppler Parameter Linking:** When linking the Doppler parameter `b`, you have two physical options:
- **Link (Value):** Assumes the broadening is dominated by **turbulence** (or the ions have similar mass). The `b` values are forced to be identical.
- **Link (Thermal):** Assumes the broadening is **thermal**. The `b` value is scaled according to the atomic mass ratio of the two ions ($b \propto m^{-1/2}$).

:::{note}
Astrocook also tracks a turbulent broadening parameter `btur` separately. It is **frozen (italic)** at 0 by default, and its column is hidden while no component uses it (all at 0 and none linked); it appears by itself when a component does. Right-click the header of the table to show or hide any column (**btur** included); **Default Columns** goes back to this behaviour. To model mixed thermal/turbulent broadening explicitly, select the components and choose **Unfreeze 'btur'** in the right-click menu of the table: it is there also while the column is hidden, and it shows the column; then refit them.
:::

### Linking in Scripts and for Agents

The menu of the table builds the link for you. In a script, or from an AI agent, a link is made with `update_constraint`: the parameter, its `expression` (e.g. `p['<uuid of the other component>'].z`, or `p['<uuid>'].b * 0.7`) and, optionally, `target_uuid`, the component it is linked to. The fits put the target in the group of the linked component; when `target_uuid` is left out it is the first component the expression names (until version 2.6.0 it was left out, and the target was not fitted with it). A linked parameter is frozen: `is_free=True` removes the link, and the two cannot be given together. Refused before anything is stored, with a message that says why: an expression that cannot be evaluated, one that names the component itself, a `target_uuid` that the expression does not name, and a call that asks for nothing (neither `is_free` nor an expression).

All the recipes of this section that name components (`update_component`, `update_components`, `delete_component`, `fit_component`, `update_constraint`) refuse a component that is not in the session, and those that take a series (`add_component`, `update_component(s)`, `add_linked_system`) refuse one that is not in the [atomic data](../atomic_data.md): until version 2.6.0 they recorded a step that changed nothing, or stored a component without lines. `add_component` takes one series, a transition or a multiplet (`CIV`), or a multiplet of its own written as its transitions (`FeII_2586,FeII_2600`); several series at the same redshift, with their redshifts linked, are added with `add_linked_system` (`CIV,SiIV`, each once). The redshift of `add_component` and `add_linked_system` has no default.

### Doublet Anchor Across Two Sessions

**Absorbers > Detect doublet anchor redshift** finds the redshift at which a transition in this session and another in a second session (e.g. the two lines of a doublet, extracted into two sessions) overlap best: the product of their absorption depths, on the flux normalized by the continuum (until version 2.6.0 the flux was taken as normalized, so a spectrum in physical units gave a wrong redshift). The two transitions must cover a range of redshift in common: otherwise the recipe stops (it returned 0).

### Uncertainties
In the table, the uncertainty of `z` is shown as a velocity, $c\,\delta z/(1+z)$ in km/s, which compares directly with `b`; the **Details** panel gives it also as $\delta z$. The exported tables keep $\delta z$.

The uncertainties of the fitted parameters are the square roots of the diagonal of the covariance matrix, scaled by $\sqrt{\chi^2_\nu}$ of the fit (as in Astrocook v1): they stay correct when the error spectrum is off by a constant factor. The reduced $\chi^2_\nu$ is stored with each component and computed only on the pixels that constrain the fitted parameters; after the automatic pipelines it refers to the final model. A large $\chi^2_\nu$ (and large uncertainties) means that the model does not describe the data well, e.g. an unresolved blend: such components are worth inspecting and refitting by hand. If the uncertainties cannot be computed (an ill-conditioned fit), they are shown as NaN and the log names the components.

A linked parameter is computed from its target, so its uncertainty is propagated from the target through the expression of the link: a `z` linked by value has the same uncertainty as the `z` of its target, a `b` linked thermally the uncertainty of the target's `b` scaled by the same mass ratio. The two uncertainties are therefore fully correlated, which matters when a list of components is used for statistics (count them once). A frozen parameter has uncertainty 0, as does a parameter linked to a frozen one.

### Importing a Line List
**File > Import Systems from ASCII...** reads absorption components from a table with a header, in CSV or whitespace-separated format: columns `series` and `z` (required) and optionally `logN` (default 13.0), `b` (default 10 km/s), `btur`, `dz`, `dlogN`, `db`. The `_systems.csv` written by **File > Export to ASCII...** can be read back this way. Components outside the spectral range are skipped; the imported components are added to the existing ones and can then be refitted with **Refit All**.

### Refitting

After manual edits, you often need to re-optimize the fit:

- **Refit Selected:** Select one **or more** components in the table, right-click, and choose "Refit Selected". This will optimize all highlighted lines (and their physical neighbors) in a batch process.
- **Refit All:** Go to **Absorbers > Refit All Systems...** (in the main window) to re-optimize the entire spectrum, handling blends automatically.

**Fit window.** In every fit the redshift of a component can move only within a window around its starting value: by default ±20 km/s when a component is added, ±100 km/s in **Refit Selected** and **Refit All**. A starting value farther from the true one cannot reach it. The **Fit ±** field of the System Inspector, after **logN** and **b** above the velocity plot, sets the window (in km/s) of the fits run from the inspector: adding a component in the velocity plot, **Refit Selected** and **Refit All** from the table menu. Left empty (`def.`), it keeps the values above. Widen it when a component was placed by eye far from its line.

Manual fits (fit after adding a component, **Refit Selected**, **Refit All** with its defaults) bound `b` and logN only at their physical limits (`300` km/s, `23`), while the automated pipelines use tighter bounds ([see above](#absorbers-b-bound)). Components that end at a pipeline bound are marked with a warning, and are good candidates for a manual refit.

```{image} ../_static/absorbers_linking.png
:alt: Linking parameters via the context menu
:align: center
```

### Bayesian Fitting (Experimental)

Astrocook v2 introduces a prototype Bayesian fitting engine, allowing you to rigorously explore parameter space using MCMC (`emcee`). This is particularly useful for analyzing highly blended systems or determining robust parameter uncertainties.

To run a Bayesian fit:
1. Select the component(s) you wish to fit in the System List.
2. **Right-click** to open the context menu and locate the **Bayesian Fitting** section.
3. Select **Refit Bayesian (MCMC)**. 
4. The sampling will run as a batch process, with progress tracked in the main window's progress bar. The first steps of the chain (up to 200, and at most half of the chain) are discarded as burn-in; use enough steps (the default is 500) for the chain to converge.

The prior is flat: the redshift within ±20 km/s of its current value, $\log N$ and $b$ within the bounds of the fits (10–23 and 1–300 km/s). The components get the medians of the posterior, and its standard deviations as errors. The MCMC runs 32 walkers, or twice the free parameters when these are more than 16 (emcee needs at least that many).

In scripts and for agents, `fit_bayesian` also offers nested sampling (`engine='nested'`, with dynesty): `nlive` live points (default 250, at least 10 per free parameter). Its time varies a lot from run to run (from a few seconds to a minute on one component). `seed` makes either sampling repeatable:

```python
session = session.absorbers.fit_bayesian([uuid], engine='nested', nlive=250, seed=1)
```

**Visualizing Posteriors (Corner Plots)**
Once a Bayesian fit completes, Astrocook stores the posterior samples in the session metadata, and saves them in the `.acs2` archive with the session (the archives saved by 2.7 and earlier versions kept only the fitted values and their errors). You can visualize these directly:
* Right-click a Bayesian-fitted component and select **Show Corner Plot**.
* This opens a dedicated, scrollable window displaying the 1D histograms and 2D contours for all free parameters ($z$, $\log N$, $b$).
* The plot title explicitly shows the median values along with their **asymmetrical $1\sigma$ uncertainties** (e.g., $14.500^{+0.123}_{-0.154}$).
* **Auto-Refresh:** You can leave the Corner Plot window open on a second monitor. As you click through different Bayesian-fitted systems in the table, or run new fits, the plot will automatically update to reflect the active system.

:::{note}
While the corner plot displays the full asymmetric uncertainties, the main System List table simplifies these into a single, symmetric $1\sigma$ equivalent (derived from the standard deviation of the samples) to maintain compatibility with legacy data structures.
:::

### Cleaning Results
After running automated pipelines or performing manual fits, your model might contain artifacts such as noise spikes fitted as narrow lines, or continuum undulations fitted as broad, shallow features ("ghosts").

Astrocook provides a dedicated tool to filter these out:

1.  Go to **Absorbers > Clean Negligible Components...**.
2.  **Min logN:** Components weaker than this threshold (default `11.5`) are removed.
3.  **Min/Max b:** Components narrower than `min_b` (default `3.0` km/s) are removed; those broader than `max_b` (default `80.0` km/s) are removed too if they are also weak (logN < 13), unless the combined check is turned off, which removes them all.
4.  **Combined Check:** By default (`True`), broad lines are only removed if they are *also* very weak (`logN < 13.0`). This protects genuine broad features like DLA wings or OVI absorbers from being deleted.
### Evaluating a Model

**Absorbers > Evaluate Model...** measures the current model on a fixed set of pixels, without fitting, so that two alternative models (e.g. two identifications of the same lines, or a model before and after a component is added) can be compared on the same pixels. The pixels are given as wavelength ranges in nm (`x_ranges`, e.g. `403.5-407.5, 448.5-450.5`), as a mask column (`mask_col`, True for the pixels to use), or both (their intersection); with neither, the whole spectrum. Pixels without a valid flux or error are left out.

The model is always the whole list of components. A selection (by series, by a redshift range, or, in scripts and for agents, by `uuids`) decides only which components are *counted*: their free parameters and their terms of the SpIC. The free parameters `k` are those a fit would vary: frozen parameters and parameters linked to another one do not count.

Of the selection (all the components, without one), only those that influence the pixels are counted: a component counts if $\sum_i ((1 - I_i)/\sigma_i)^2$ of its own profile $I$ on the pixels reaches **Min influence** (`min_influence`, default 1). For a weak, isolated component this is about the increase of $\chi^2$ if it were removed, so 1 means that the pixels see it at the level of 1σ. Without this, the components far from the pixels would inflate `k` (and the AICc and the reduced $\chi^2$); a rule on the centres of the lines would miss the wings that do absorb in the pixels (e.g. the damped wings of a strong H I line), making a component at the edge of a window free. `0` counts them all; the components given by `uuids` are always counted. The log says how many were left out (`n_not_counted`).

The result, in the log and (in scripts and for agents) in `extra['evaluation']` of the result:

| Field | Meaning |
|---|---|
| `chi2`, `n_pixels` | $\chi^2 = \sum_i ((F_i - M_i)/\sigma_i)^2$ on the pixels, and their number $n$ |
| `k`, `dof`, `chi2_reduced` | free parameters of the counted components, $n - k$, $\chi^2/(n-k)$ |
| `aic`, `aicc`, `bic` | $\chi^2 + 2k$; $\mathrm{AIC} + 2k(k+1)/(n-k-1)$; $\chi^2 + k\ln n$ |
| `spic`, `spic_a`, `spic_b` | the SpIC of Webb et al. (2021) with $f = 1/2$, $1$, $0$ |
| `resid_mean`, `frac_beyond_3sigma` | mean of the normalized residuals, fraction of them beyond 3 |
| `velocity_components` | the components grouped for the SpIC, with their $k_a$ and $R_a$ |

$\chi^2$ stands for $-2\ln L$: its constant is the same for models on the same pixels, so the differences of the criteria between two models are what matters, not their values.

**SpIC** (Webb, Lee, Carswell & Milaković 2021, MNRAS 501, 2268): AICc and BIC penalize every parameter with the total number of pixels, while a narrow, weak line constrains its parameters only on a few pixels. The SpIC replaces that number, for each velocity component $a$, with

$$R_a = \sum_i \frac{1 - I^a_i}{\sigma_i},$$

the depth of its own profile $I^a$ (convolved with the resolution) over the error of the normalized flux, summed over the pixels; then

$$\mathrm{SpIC} = \chi^2 + \sum_a \left[\frac{2 f k_a R_a}{R_a - k_a - 1} + (1 - f)\, k_a \ln R_a\right],$$

with $k_a$ the free parameters of $a$ and $R_a$ bounded from below by $k_a + 2$. $f = 1$ (`spic_a`) is the analogue of AICc, $f = 0$ (`spic_b`) of BIC; the paper finds their hybrid, $f = 1/2$ (`spic`), the best compromise. A velocity component of the paper is a redshift shared by several ions: here, the components whose redshifts are linked to each other (Parameter Linking, above), or a component alone. It is not the group of a fit, which also joins the blended components.

With **Residuals column** set, the normalized residuals $(F - M)/\sigma$ are written in a column of the spectrum (NaN out of the pixels), to be plotted or used as a mask.

```python
from astrocook.recipes.result import run

result = run(session, "absorbers.evaluate_model", x_ranges="403.5-407.5, 448.5-450.5")
print(result.extra["evaluation"]["spic"])
```

### Upper Limits

When a species is not detected at a redshift (e.g. Si IV at the redshift of a C IV system), **Absorbers > Upper Limit...** gives the column density below which it lies: $\log N < \log N_\mathrm{lim}$ at a confidence of **sigma** (default 3). In the System Inspector, right-click a component and choose **Upper Limit at This Redshift...** to open it with the redshift of the component; in scripts and for agents, `uuid` takes the redshift of a component instead of `z`.

The **series** is a species (all its lines, e.g. `SiIV`) or a single transition (`SiIV_1402`). Its lines outside the spectrum, or without valid pixels, are left out (the log names them). The line is assumed to have a fixed Doppler parameter **b**. Left empty, it is the b of the component when the redshift is taken from one (`uuid`, or the context menu of the Inspector; b and b_tur in quadrature, the width of its lines), else 10 km/s, of the order of the metal lines. A narrower b gives a lower limit: on the mocks of the benchmark, the instrumental b (4 km/s at $R = 45000$) gave limits below the true column of most of the systems not detected at high resolution, while the b of the system covered them (F183). Give b when the species is expected to be broader or narrower than that (e.g. thermally, $b \propto 1/\sqrt{m}$).

Two methods:

- **profile** (the default): the profile likelihood on fixed pixels. A component of the species, with z and b fixed, is added with its $\log N$ fixed at each step; the components that have a line on the pixels are refitted at each step (from their values in the list), so that a blend absorbs what it can; $\chi^2$ is measured on the same pixels each time. The limit is the $\log N$ above the minimum of $\chi^2$ where it rises by sigma² (9 for 3σ). The pixels are those within $\pm(3\,\mathrm{FWHM} + 5\,b)$ of each line, with the pixels the fit of the refitted components takes from the data.
- **ew**: a quick estimate from the noise alone. The error of the equivalent width on the pixels within one FWHM of each line ($b$ and $b_\mathrm{inst}$ in quadrature), converted to a column on the linear part of the curve of growth, $N = 1.13\times10^{20}\, W_r / (f \lambda^2)$ ($W_r$ and $\lambda$ in Å), the lines combined by inverse variance; the limit is sigma times the error of the column. It ignores what absorbs there: where the pixels absorb (a blend, the wing of another line), it is a sensitivity, not a limit, and the recipe says so.

If the minimum of $\chi^2$ is far below no absorption (more than sigma, in σ), the species is detected and the limit is not meaningful: the recipe warns, and a component describes it better.

A limit is not a component: it is never part of the model, and it is not fitted. The System Inspector shows it as a row of its own after the components (ID `UL`, $\log N$ as "< 12.34", grey, without errors); selected, it shows its lines in the velocity plot and its details in the Details panel (the method, the lines, the pixels, how far from a detection, the components refitted). The Details panel of a component lists the limits at its redshift. A limit of the same series at the same redshift (within 1 km/s) replaces the earlier one; **Delete** (or the context menu) removes a selected limit.

A limit describes the data and the model on its pixels when it was computed: it is **removed** (with a warning that says why) when they change, not recomputed: a new continuum or flux, a component edited, refitted, added or deleted with a line on its pixels, or the component whose redshift it took deleted. Compute the limits last, on the final model. They are saved in the `.acs2` archive (a file of their own, `<name>_upper_limits.json`), and listed by `components_list` of the MCP server.

```python
from astrocook.recipes.result import run

result = run(session, "absorbers.upper_limit", series="SiIV", z=2.34122)
print(result.extra["upper_limit"]["logN_lim"])
```
