# Getting Started

Welcome to Astrocook V2! This guide will walk you through the basics of the interface: loading data, exploring your spectra, and managing your analysis sessions.

## 1. Loading a Spectrum

Let's begin by loading some data. Astrocook supports various formats, including standard FITS files and its own archive formats (`.acs`, `.acs2`). A `.csv` file written by **File > Export to ASCII...** is read back with its columns and units (see [below](#getting-started-export)); any other `.csv` file is read as three columns, by position: wavelength, flux and its error, with or without a line of names on top, and further columns are ignored. A text table with other separators (spaces, tabs) is read by the names of its columns, from a line on top, also commented (`# x xmin xmax y dy`; the names `lam`, `F`, `dF` and `wave`, `flux`, `err` are understood too), the further columns kept; without names, by position as a `.csv` file. A wavelength without a unit in the file (any text table but those of **Export to ASCII...**) is taken in Å if its values are above 3000, in nm below: a spectrum in Å bluer than 300 nm needs the unit in its file (an ECSV header) to be read right. Some pipelines (e.g. XSHOOTER_REDUCE) write the flux and its error as two 1D FITS images with the same header, `X.fits` and `Xe.fits`: nothing in the files says which one is the error. Open `X.fits` and, if `Xe.fits` (or `X_e`, `X_err`, `X_error`, `X_sig`, `X_sigma`) is beside it with the same size and wavelength scale, Astrocook asks whether to read it as the error of the spectrum; select both files in the dialog (or give both on the command line) and they are paired without a question. The wavelength is read from the linear WCS of the header: logarithmic (log10 of the wavelength in Angstrom) with `DC-FLAG = 1` or, with no `CUNIT1`, when the values lie between 2.5 and 6; otherwise linear, in the unit of `CUNIT1` (or Angstrom or nm, by the magnitude). The pixels where the error is zero or not finite are not valid: their error is set to infinity. In a script: `load_session_from_file(path, name, None, "auto", error_file=path_of_the_error)`. A 1D product of the ESPRESSO pipeline (`*_S1D_*.fits`, e.g. `S1D_SKYSUB_FLUXCAL_A`) is read from its first extension: the wavelength `wavelength` and the flux `flux_cal` with its error `error_cal` (`flux` and `error` if the file has no calibrated flux), in the units of the file; the pixels where the pipeline has no data (flux and error 0) get an infinite error. The product corrected for the tellurics (`*_SCIENCE_TELLURIC_CORR*.fits`) has a reader of its own (below, *The telluric transmission*). A telluric model saved in the layout of an S1D product (the transmission in `flux_cal`) is not a spectrum: open the spectrum, then bring the model into it with **File > Import Model...**, naming the column `flux_cal`. A combined spectrum of UVES_popler (the format of the SQUAD DR1 spectra, Murphy et al. 2019) is recognised by its log-linear grid and the names of its rows: the flux and the error are read in the units of its continuum, which goes into the column `cont`; the pixels it marks as not valid (clipped, or with no error) are dropped; the resolving power measured on the arc lines (table `CombinedSpecInfo`) goes into the column `resol`, and the emission redshift is that of the header (`UP_ZEM`).

(getting-started-flux-unit)=
:::{note}
**The unit of the flux.** A spectrum gets a physical unit of the flux only when the file says it: the `BUNIT` or `TUNIT` keyword of a FITS file (e.g. `erg cm**(-2) s**(-1) angstrom**(-1)` in an ESO X-Shooter product, unless its `FLUXCAL` is `UNCALIBRATED`), the units of an exported CSV file, or the archives. Otherwise the flux is in **arbitrary units**, the unit `arb_flux` of Astrocook: the plot says "arbitrary units", the iso-magnitude grid is not drawn, and `y_convert` refuses to convert it. If you know the unit, declare it with **Edit > Set Properties...** (the field *yunit*, e.g. `1e-17 erg/(Angstrom s cm^2)`): the values are not changed. **Flux > Calibrate from Magnitudes** gives the flux a physical unit by calibrating it. The archives of Astrocook 1 and the archives whose flux has no unit open in arbitrary units; an archive with a unit keeps it.
:::

(getting-started-telluric)=
:::{note}
**The telluric transmission.** A spectrum may carry a model of the telluric absorption, the transmission (1 where there is none), in the column `telluric`: the fits normalize the flux by the continuum times this column, unless the flux is already corrected (**Edit > Set Properties...**, the field *telluric_corrected*). It comes from the file: the Molecfit model (`mtrans` of the `TELLURIC_DATA` extension) of an ESO X-Shooter product, whose flux is taken as already corrected, and of a 1D ESPRESSO product corrected for the tellurics (`*_SCIENCE_TELLURIC_CORR*.fits`: the spectrum is `wavelength`, `flux_cal`, `error_cal` of its first extension, already corrected); the `TELLURIC` column of a PypeIt telluric model; the `trans_molecfit` or `mtrans` column of a text table with the columns of a spectrum (e.g. `wave flux error trans_molecfit`). A model made elsewhere, such as a Molecfit fit, is brought into a spectrum with **File > Import Model...** (see [External Models](external_models.md)). The column called `telluric_model` (in the archives saved before 2.8.0) is renamed `telluric` when a spectrum is opened; the boolean `telluric` column of the archives of Astrocook 1 (the mask of the telluric bands) becomes `telluric_mask`. The `telluric_corr` of an ESPRESSO S2D file is kept as it is, outside the normalization.
:::

1.  Launch Astrocook. The window opens with the size and position you left it with, and shows the welcome screen, with the buttons **Open Session...** and **Open Recent** (a drop-down menu of the files you opened last).
2.  Click **Open Session...**, or select **File > Open Session...** in the menu bar (or press `Ctrl+O` / `Cmd+O`). **File > Open Recent** lists the files opened last; you can also drop files on the window.
3.  Select your spectrum file. You can select multiple files at once if you want to load several observations simultaneously: they are loaded in the background, with a window that shows the progress and can cancel the files not yet opened; the status bar then says how many were opened, and the files that could not be opened are listed together.

Once loaded, the interface will come alive. The central area displays your spectrum, while two sidebars provide control over your data and visualization.

```{image} ../_static/getting_started_main_view.png
:alt: The main Astrocook interface with a spectrum loaded
:align: center
```

(getting-started-navigating)=
## 2. Navigating the Plot

The central plot is interactive. You can explore the details of your spectrum using the toolbar in the bottom left corner of the graph. Like the side panels, it floats over the plot, which takes the whole height of the window, fades while the mouse is on the plot (it comes back when you move the mouse over it), and has a tab at its right edge that hides it and shows it again. The tool that is on (Pan, Zoom or Select) is highlighted in blue; Back and Forward are grey when there is no view to go to. The keys in brackets act after a click on the plot:

- **Home** (`H`): reset the view to the full range.
- **Back** and **Forward** (`←`, `→`): the previous and next views.
- **Pan** (`P`): drag the spectrum; drag with the right button to zoom.
- **Zoom** (`Z`): draw a rectangle to zoom into a specific feature.
- **Select** (`X`): the "Range" icon (a double arrow between two bars); drag along the wavelength axis to select a region. When you release the mouse, a menu offers what to do with it: **Split region** (a new session with the region only), **Mask region...**, **Rebin region...** (each opens its recipe dialog with the region filled in, so you can check it before running) and **Zoom to region**. Press `Esc` or click elsewhere to discard the region. The tool stays on until you click its icon again or choose Pan or Zoom; it is not available when the x axis is in velocity.
- **Save**: save the figure to an image file.

`Esc` switches off the tool that is on. The position of the mouse (wavelength, flux and rest-frame wavelength) is shown at the right end of the status bar, at the bottom of the window; its left end says how the last recipe went (e.g. *Auto-fit Ly-alpha forest: done in 12.3 s, 44 → 977 components*, and how many warnings it gave). **View > Show Toolbar** hides the toolbar (and shows it again), to give the plot more room; its keys still work, the position of the mouse stays in the status bar, and the choice is remembered.

:::{tip}
Hover your mouse over any data point or absorption line. A tooltip will appear displaying the precise Wavelength, Flux, and information about identified components or regions!
:::

```{image} ../_static/getting_started_region_select.png
:alt: A region of the spectrum selected with the Select tool, and the menu of the actions on it
:align: center
```

(data-inspector)=
### The Data Inspector

For precise pixel-level analysis, you can open the **Data Inspector**.

1.  **Right-click** on any point in the spectrum plot.
2.  Select **Inspect Data (near ...)** from the context menu.

TThis opens a floating window displaying the raw values centered on the pixel you clicked. The table headers use scientific notation for clarity:
* **λ**: Central wavelength of the pixel.
* **λmin / λmax**: The lower and upper boundaries of the pixel bin.
* **F**: Flux density.
* **dF**: 1-sigma error estimate.
* **Other columns**, containing the continuum and additional information, when present (such as the resolution column `resol`, mentioned below).

The table supports infinite scrolling, automatically loading more data as you move up or down.

(getting-started-customizing)=
## 3. Customizing the View (Right Sidebar)

Click the cog icon at the top right of the plot to open the **Plot Controls** panel (click it again to close it). Here you can tweak how the data is displayed without altering the data itself.

The panel floats over the plot, so that opening it does not change the aspect of the spectrum. To cover as little as possible, it is only as tall as its contents, and it fades out while the mouse is on the plot: you can see the effect of a change through it. It comes back as soon as the mouse returns to it. Its sections (**Plot Elements**, **View Controls**, **Axis Limits**, **Redshift Cursor**, **Edit Continuum**) open and close with a click on their title, and Astrocook remembers which ones you left open.

### Plot Elements

You can show or hide specific layers of the plot. Next to each one, a short sample of the line shows how it is drawn: these samples are the legend of the plot, which has none of its own. The auxiliary column chosen in **Auxiliary column** has its sample inside the menu, and each other session shown (see below) next to its name in the list of the sessions.

- **1-sigma error**: Shows or hides the error of the flux (grey).
- **Show error as line**: Checked by default: the error array ($dy$) is drawn as a line of its own, useful for inspecting the noise structure in high-resolution spectra. Unchecked, the error is drawn as a band around the flux.
- **Normalization**: Hides the continuum level (dashed black line).
- **Absorption model**: Hides the Voigt profile fits (solid green line).
- **Systems**: Hides the tick marks of the fitted components at the bottom of the plot, in two rows: HI (red) below, metals (grey) above.
- **Auxiliary column**: Select an additional data column (e.g., `abs_mask`, `running_std`) to overlay on the plot.
- **Strong emission lines only**: Shows only the major emission lines (e.g., Lyα, C IV), named in spectroscopic notation; unchecked, all the lines of the atomic data, fainter. 
  :::{note}
  This requires defining the emission redshift first (see [Setting Session Properties](#editing-properties)).
  :::
- **Show iso-magnitude grid**: Overlays curves of constant AB magnitude. 
  :::{note} 
  This requires flux calibration (see [Flux Calibration](#flux-calibration)).
  :::

### Axis Controls

- **Units**: You can switch the X-axis display between `nm`, `Angstrom`, and `micron` on the fly.
- **Normalize F**: Plots the flux relative to the continuum (showing $f = F / F_\mathrm{cont}$) (this control becomes active only when a `cont` column is present).
- **Show S/N**: Plots the signal-to-noise ratio instead of flux.
    * **Error column**: When showing the S/N, you can select which column to use as the noise estimate (default is `dF`).
- **Logarithmic $\lambda$**: Switches the X-axis to a logarithmic scale.
- **Logarithmic F**: Switches the Y-axis to a logarithmic scale, e.g. to see the continuum and the emission lines over several orders of magnitude, or the **iso-magnitude grid** as straight lines. Pixels with $F \le 0$ (saturated absorption, noise) are drawn at the bottom of the plot. In the normalized view the axis starts from 0.01, so saturated lines are shown down to 1% of the continuum. A non-positive **F Min** is not applied while the scale is logarithmic.

### Axis Limits

You can manually set the precise bounds of the plot view. Enter values for **$\lambda$ Min/Max** and **F Min/Max** and press Enter to apply them. These boxes automatically update when you zoom or pan interactively.

### The Redshift Cursor

This is a handy tool for quick visual inspection.

1. In the **Redshift Cursor** section, enter a transition name (e.g., `Ly_a`, `CIV`, `MgII`) and a redshift `z`.
2. Check the **Show cursor** box.
3. Vertical dashed lines will appear on the plot indicating where that transition should be found, with their redshift written at the top of the first one. The cursor follows the mouse over the plot; you can also type the `z` value to place it.

```{image} ../_static/getting_started_plot_controls.png
:alt: The Plot Controls sidebar
:align: center
```

**Interactive Setting:** You can **Right-click** directly on the plot background to open a context menu. Select **Set Emission Redshift to z=...** to instantly update the session's $z_{em}$ based on the cursor's current position.

:::{note}
If the **Zoom** or **Pan** tools are active in the toolbar, the right-click shortcut is overridden. In this case, hold `Ctrl` (or `Cmd` on Mac) while right-clicking to access the context menu.
:::

### Dark Mode and Plot Colours

By default Astrocook follows the light or dark appearance of your system (on macOS, *System Settings > Appearance*), and switches with it while it is open. **View > Appearance** chooses *Light* or *Dark* for Astrocook alone, or *System* to follow the system again; the choice is remembered. The plots stay white in both, like the figures of a paper, so that the colours of the lines are always the same.

```{image} ../_static/getting_started_dark_mode.png
:alt: The main window in dark mode, with the plot white
:align: center
```

**View > Plot Colours** chooses the colours of the plots, in the main window and in the System Inspector, also remembered. *Standard* draws the spectrum in blue and the model in green. *Colour-blind Safe* uses the palette of Okabe and Ito: the spectrum in dark grey, the model in blue, the residuals and the ticks of the HI components in vermilion, a component at a bound of the fit in reddish purple; the selection stays amber. Its colours stay apart for every common type of colour blindness, while in the standard colours the model, the selected component and the residuals of the System Inspector look alike to a deuteranope.

```{image} ../_static/getting_started_plot_colours.png
:alt: The System Inspector with the colour-blind safe colours: a blue model over a dark grey spectrum, the selected component in amber
:align: center
```

### The Continuum Editor

Located at the bottom of the sidebar, this panel allows you to interactively refine the continuum shape using spline knots. See the [Interactive Manual Editing](#continuum-manual) in the Continuum Fitting tutorial for a detailed guide on using the slider, spacing box, and editing tools.

## 4. Session Management (Left Sidebar)

Click the list icon at the top left of the plot to open the **Session List**. Each file you load becomes a "Session". Like the Plot Controls, the list floats over the plot, is as tall as the sessions it holds and fades out while the mouse is on the plot. Long names are shortened in the middle; hover over a name to read it in full.

### Switching Sessions

If you loaded multiple spectra, click on their names in this list to switch the main view instantly.

### Visualizing Multiple Spectra (Ghost Overlay)

You can easily compare multiple spectra simultaneously directly in the main plot window:

* **How to use:** Hold `Ctrl` (or `Cmd` on macOS) and click on multiple sessions in the left-hand Session List. You can also use `Shift+Click` to select a continuous range.
* **What you'll see:** Your primary active session remains fully featured (showing models, continuums, and system markers). The additional selected sessions will appear underneath as "ghost" spectra, plotted in distinct, colorblind-friendly colors with semi-transparent flux and error bands. A sample of its colour appears next to the name of each of them in the session list, to help you identify them.
* **Smart Scaling:** The ghost spectra are fully integrated with your View Controls! If you toggle **Normalize F**, all visible spectra will automatically rescale to match the active view.

```{image} ../_static/getting_started_ghost_spectra.png
:alt: Overlay of multiple ghost spectra in the main plot window
:align: center
```

### Session Info & Properties

Right-click on any session in the list to open the context menu. This menu offers several powerful tools:

- **View Info**: Opens the *Session Info* dialog. Here you can see (and edit) critical metadata:
  - **Object**
  - **Emission Redshift ($z_\mathrm{em}$)**: Crucial for many recipes like the Ly-$\alpha$ forest analysis.
  - **Resolution ($R$)**: Essential for accurate Voigt profile fitting.
  :::{note}
  Setting a global resolution here will automatically generate a pixel-by-pixel `resol` column across your entire spectrum, which you can verify in the Data Inspector.
  :::

- **Duplicate**: Creates a complete copy of the current session. This allows you to branch your analysis (e.g., to test two different continuum fits on the same data).

### The Session Log

Astrocook automatically records every operation you perform (smoothing, fitting, editing). Right-click a session and select **View Log** to open the **Session Log**.

This dialog allows you to:
* **Review History:** See a readable list of every recipe run on this session.
* **Undo/Redo:** Step back through your analysis history.
  :::{tip}
  You can access Undo/Redo also from the **Edit** menu (see [Editing Data](editing_data.md)) or using the standard key combinations `Ctrl+Z`/`Ctrl+Y` (`Cmd+Z`/`Cmd+Shift+Z` on Mac).
  :::
* **Run All:** Re-run the analysis of this session from its starting point (the data as opened).
* **Save Script:** Export your workflow as a Python-compatible JSON script for reproducibility.

To describe the analysis in a paper, use **File > Export Log as Text...**
(see "Export Log as Text" below).

### View Menu Tools

The **View** menu also provides access to specialized analysis windows:

* **View Session Log**: Opens the Session Log (see above).
* **View System Inspector**: Opens the advanced interface for analyzing absorption lines. *See the [Absorption Systems](#system-inspector) tutorial for a full guide.*
* **View Identifications**: Opens a table of the identifications made by *Identify Absorption Lines* or by the automatic pipelines, as they are made: one row per doublet found (e.g. CIV), i.e. per pair of absorbed regions whose separation matches the doublet and whose optical depths agree with it (the score, the $R^2$ of the comparison). Its redshift range is that of the two regions, its redshift the middle of it. A region can be in more than one pair: the other pairs of its regions are its *Alternatives* (doublet, redshift, regions and score). The regions of the Lyman-α forest that no doublet identified are listed as *Ly_a (assumed)*, without a score: the recipe assigns them to Lyα, it does not identify them. Click a column header to sort, and a row to show its regions together in the main plot, with the flux axis fitted to them.
* **View Script Console**: Opens a Python console for running custom scripts on the current session data.

### Saving and Closing

When you have finished your analysis (or if you want to save your progress):

1. **Save**: Go to **File > Save Session...** or right-click the session in the list. This saves your work as an `.acs2` file, preserving all your continuum fits, line lists and the session log (the operations shown in the Log Scripter).

   :::{note}
   **Each saved session is a step of the analysis.** The archive holds the data as the session started (the original spectrum, for a session opened from a FITS file), the data as saved, and the log of the operations from the first to the second. When you open an archive again, its data *as saved* are the new starting point, and the log starts empty: the log of the archive is shown at the top of the Session Log, as comments starting with `##`, for reading only. *Run All* does not run it again, and saving the session does not save it again: the new archive holds only the operations done since it was opened. To keep the whole path of an analysis done in several sittings, keep the archives of each sitting (or export the log as text before you save again).
   :::
2. **Close**: You can close a specific session via the right-click menu, or close the active session via **File > Close Session**.

```{image} ../_static/getting_started_session_list.png
:alt: The Session List with context menu
:align: center
```

(getting-started-export)=
## 5. Exporting and Importing Data

Astrocook allows you to easily exchange data with external tools (like spreadsheet managers, Topcat, or custom Python scripts) using standard CSV files.

### Export to ASCII
To save your current data in a human-readable format, go to **File > Export to ASCII...**. 
A dialog will appear allowing you to select exactly what to export:
* **Spectrum (spec)**: Saves the wavelength (`lam`), its pixel edges (`lammin`, `lammax`), the flux (`F`), its error (`dF`), the continuum (`cont`) and any other column of the spectrum into a `_spec.csv` file. The wavelength is always written; the other columns can be chosen one by one.
* **System List (systems)**: Saves your identified absorption lines (including Redshift, Column Density, Doppler Parameter, etc.) into a `_systems.csv` file.

The `_spec.csv` file is in [ECSV](https://docs.astropy.org/en/stable/io/ascii/ecsv.html), the CSV format of astropy: a header of lines starting with `#` gives the unit of each column and the emission redshift, then come the names of the columns and the values, separated by commas. Opened again in Astrocook (**File > Open Session...**), it gives back the columns, their units and $z_\mathrm{em}$; astropy reads it with `Table.read(path, format="ascii.ecsv")`, pandas with `pandas.read_csv(path, comment="#")`. The files written by earlier versions (columns `x`, `y`, `dy`, ..., no units) are read by the names of their columns, with the flux in arbitrary units.

You can choose to export entire structures or pick individual columns. The suggested filename will automatically adjust based on your selection, and Astrocook will warn you if you are about to overwrite existing files. An item that is neither a column nor `spec` or `systems` (e.g. `cont` before a continuum is estimated) is skipped, and a warning in the log names it.

### Export Log as Text
**File > Export Log as Text...** writes the session log as the text of a
methods section, in English, ready to paste in a paper: a first paragraph on
the spectrum and the version of Astrocook, then one paragraph per recipe
(the reason given for it, if any, e.g. by an AI agent; what it did, with its
parameters and the works it relies on; what it changed, e.g. the components
added and the largest changes of a refit; the notes written at that point),
then the Voigt fit and the sources of the atomic data of the transitions
fitted (see [Atomic Data](../atomic_data.md)), and the references. The
recipes undone are left out. Each recipe is followed by its menu in
parentheses, to rerun it in the GUI; uncheck **Name the menus of the
recipes** for a paper. **Copy** puts the text in the clipboard, **Save...**
writes it to a text file. The text is a draft to edit: it says what was
done, not why it is right.

For a session just opened from an archive, the log says which recipes were
run and with which parameters, but not what each one changed: the text says
so for those steps.

### Import from ASCII
If you have manipulated your exported `_spec.csv` data externally, you can bring it back into Astrocook by going to **File > Import from ASCII...**.
* Astrocook will match the column headers in your CSV to the columns in the active session and overwrite them; the names of the GUI (`F`, `dF`, ...) and those of the data (`y`, `dy`, ...) are both understood. The wavelength (`lam`, `lammin`, `lammax`, or `x`, `xmin`, `xmax`) is not imported: the grid of the spectrum is kept. A column with a unit in the file keeps it; a flux or an error in a unit different from that of the session is refused.
* **Safety first:** The imported file must have the exact same number of rows (pixels) as your current spectrum, and its wavelength, if it has one, must be that of the spectrum (within a tenth of a pixel): a table on another grid is refused (to bring a model onto the grid of the spectrum, use **File > Import Model...**, see [External Models](external_models.md)). The log names the columns of the spectrum that the file replaced. Because this operates through the recipe pipeline, the import is fully undoable via the Log Scripter or `Ctrl+Z` (`Cmd+Z`).

## 6. The Dialog of a Recipe

Every entry of the menus *Edit*, *Flux*, *Continuum* and *Absorbers* that ends in `...` opens the dialog of a recipe, titled with the label of the entry (*Absorbers > Auto-detect Doublets...* opens *Recipe: Auto-detect Doublets*). The dialog describes the recipe and its parameters; the **Help** button opens the page of this documentation that explains it (the section of the tutorial for the recipe, e.g. *Masking Data* for *Mask by Expression*). The session log and the text of the methods (*File > Export Log as Text...*) name the recipe by the same label.

## 7. When Something Goes Wrong

A recipe that cannot run says why: in the status bar, in a dialog, and in the log written to the terminal (or to the window of the long recipes). A recipe that gives a result but has something to say about it (a parameter at a bound, a step done with its defaults) lists its warnings at the end.

An error that Astrocook does not expect is a bug. It is shown in an **Unexpected Error** dialog with the message; **Show Details...** opens the traceback, which you can copy and attach to an issue on [GitHub](https://github.com/DAS-OATs/astrocook/issues). Astrocook goes on after it, but the action that failed was not completed.

## What's Next?

Now that you are comfortable with the interface, you are ready to manipulate your data. Check out the [Editing Data](editing_data.md) tutorial to learn how to clean up your spectra.