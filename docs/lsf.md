# Tabulated Instrumental Profile

By default Astrocook convolves the Voigt model with a Gaussian
instrumental profile (line spread function, LSF), whose FWHM is $c/R$ with
the resolving power $R$ of the `resol` column of the spectrum
([](voigt_model.md)). The LSF of some spectrographs is not a Gaussian, and
changes along the spectrum: a Gaussian fitted to it biases the Doppler
parameter, the column density and the position of narrow lines. A
*tabulated* LSF replaces the Gaussian with the kernels of the instrument.

## The table

A tabulated LSF holds kernels $L(u)$, the response at the velocity $u$ of
the observed light from the line (km/s; $u = 0$ is the line on the
wavelength scale of the spectrum), at some *reference wavelengths*:

- every kernel is sampled on the same velocities and normalised to unit
  area; between its samples it is taken as linear, and beyond them it is 0;
- the kernel at a wavelength between two references is the linear
  interpolation, at each $u$, of the two; beyond the first or the last
  reference it is the kernel of the nearest one;
- each pixel of the fit is convolved with the kernel at its own wavelength
  and averaged over its width, as with the Gaussian
  ([](voigt_model.md), "Instrumental profile and pixels"): $K_i(v) =
  C_i(v_{\mathrm{hi},i} - v) - C_i(v_{\mathrm{lo},i} - v)$, with $C_i$ the
  cumulative distribution of the kernel, exact for a kernel linear between
  its samples. The fine grid of the model extends beyond the pixels by the
  reach of the kernels, and its step resolves the narrowest of them (half
  the sigma of the Gaussian of the same FWHM).

The table belongs to the spectrum: it is saved in the archive (a file
`<name>_lsf_table.json` in the `.acs2`), follows the undo, and is kept by
the recipes that cut, convert or smooth the spectrum. A spectrum combined
from others (*Coadd*, *Stitch*) keeps the table of the first one, if any:
replace it, or remove it, when the others had another profile. A kernel that is not centred on 0 shifts
the lines: the table says where the line is on the wavelength scale of the
spectrum, as the calibration that made both.

## Attaching a table

*File > Import LSF* (the recipe `import_lsf`) reads a table from a file and
attaches it to the spectrum, replacing one already there; with *remove* it
takes the table away, and the fits go back to the Gaussian. The file is
read by the names of its columns, as the other tables of Astrocook (a text
table with a header, also commented, an ECSV, a FITS table), one row per
sample of a kernel:

| Column | Names | Unit without one in the file |
|---|---|---|
| reference wavelength | `x`, `lam`, `lambda`, `wave`, `wavelength` | nm |
| velocity | `v`, `u`, `velocity`, `dv` | km/s |
| response | `response`, `lsf`, `kernel`, `y` | (any scale) |

```text
# wave v response
612.0 -6.95 1.06e-04
612.0 -6.90 1.20e-04
...
618.0  6.95 1.12e-04
```

The rows of one wavelength make its kernel. Kernels sampled at different
velocities are brought onto one grid (the range of all of them, the finest
step). The JSON file of the table in an archive is read as well (the table
of another session). In a script:

```python
session = session.file.import_lsf(file_path="espresso_lsf.dat")
session.spec.lsf_table.resolving_power_at(615.0)   # R of the Gaussian of the same FWHM
```

## What uses it

- The fits and the models of the components (`VoigtFitter`: every recipe
  that fits or draws the model), with its analytic Jacobian.
- The profiles of the System Inspector (the selected component and the
  cursor), and the *Details* panel: for the selected component, the kernel
  at its strongest line over the Gaussian of the same FWHM, with its source
  and the $R$ and $b_\mathrm{inst}$ of that Gaussian.
- The criteria of the flags of the components (an unresolved line) and the
  windows around the lines of the identification take the $R$ of the
  Gaussian of the same FWHM at each pixel (linear between the references),
  and the reach of the kernels: they need one width, and the FWHM is the
  width that a Gaussian of that $R$ would have. The flags shown in the
  *Details* panel and in the results say that $R$ ("R at CIV_1548"), not
  the `resol` column.

A component with a resolving power of its own (*Update Component*, `resol`)
keeps its Gaussian. The `resol` column is not changed by a table, and the
uses of the resolution that need no model (the detection of the lines, the
smoothing of the continuum) read it as before.

## Sources

Astrocook ships no table of an instrument: the user brings the one of the
data.

- **ESPRESSO.** The LSF is asymmetric, not Gaussian, and different across
  the detector; its shape matters for the wavelength calibration and for
  the fits of narrow lines (Schmidt & Bouchy 2024,
  [arXiv:2404.05283](https://arxiv.org/abs/2404.05283), from the laser
  frequency comb; Schmidt et al. 2026,
  [arXiv:2603.17908](https://arxiv.org/abs/2603.17908), with an
  electro-optic comb over a wider range of the profile). Kernels per order
  or per range of wavelength from these characterisations, or measured on
  the lines of a comb or an arc of the same night, are the content of a
  table.
- **UVES.** The profile is usually taken as a Gaussian, its width measured
  on the lines of the arc lamp or of the sky of the observation; it depends
  on the slit and, when the seeing is smaller than the slit, on the seeing
  (an object narrower than the slit gives a narrower profile than the arc).
  A table measured on the arc or the sky lines, at several wavelengths, can
  replace the Gaussian of one $R$.

The `astrocook.mocks` package has a model of a non-Gaussian LSF for the
tests and the measurement below (`espresso_like_lsf`: a top hat convolved
with a Gaussian, a shoulder to the red, its width 15% larger at the red
end, $R = 140000$ by its FWHM at the centre). It is a model, chosen to be
visibly far from a Gaussian, not a measurement of ESPRESSO.

## Accuracy and the bias of a Gaussian

A table of Gaussians gives the Gaussian model within $5 \times 10^{-7}$ of
the continuum when sampled every 0.03 km/s at $R = 45000$ (the error of
the linear kernel goes with the square of the step: $7 \times 10^{-5}$
every 0.28 km/s). The model of the fitter with the table of the mocks is
their noiseless flux within $4 \times 10^{-5}$ (two C IV components with
$b$ = 3 and 6 km/s); with the Gaussian of the same $R$ it is off by 0.07.

The bias on the mocks with the ESPRESSO-like LSF (phase 7, PR 7d.8;
`benchmarks/lsf_bias.py`, results in `benchmarks/results/lsf_bias.json`):
one C IV doublet, pixels of 0.5 km/s, S/N 50, 200 realisations for each
$b$ and $\log N$, fitted from the same start with the Gaussian of
$R = 140000$ and with the table. The median error (true value subtracted):

| $b$ (km/s) | $\log N$ | $\Delta b$, Gaussian | $\Delta b$, table | $\Delta \log N$, Gaussian | $\Delta \log N$, table | $\Delta v$ (km/s), Gaussian | $\Delta v$, table |
|---|---|---|---|---|---|---|---|
| 1.5 | 12.8 | +0.13 | 0.00 | −0.030 | +0.001 | +0.23 | 0.00 |
| 1.5 | 13.8 | +0.21 | 0.00 | −0.226 | +0.003 | +0.26 | 0.00 |
| 3 | 12.8 | +0.10 | −0.01 | −0.006 | 0.000 | +0.30 | 0.00 |
| 3 | 13.8 | +0.13 | 0.00 | −0.054 | +0.001 | +0.30 | 0.00 |
| 6 | 12.8 | +0.06 | −0.01 | −0.002 | −0.001 | +0.32 | −0.01 |
| 6 | 13.8 | +0.06 | 0.00 | −0.009 | 0.000 | +0.33 | 0.00 |
| 12 | 12.8 | 0.00 | −0.04 | 0.000 | 0.000 | +0.33 | −0.01 |
| 12 | 13.8 | +0.03 | 0.00 | −0.001 | 0.000 | +0.34 | 0.00 |

With the table every bias is zero within its error (at most 0.01 km/s,
0.006 dex, 0.03 km/s for the broad weak line). With the Gaussian, the lines
narrower than the kernel come out broader (+0.1 to +0.2 km/s) and, when
saturated, with a column too low by up to 0.23 dex; every line is shifted
by about the centroid of the kernel (+0.35 km/s, its shoulder), whatever
its width. These numbers are those of the model of the mocks: the bias of
a real instrument follows its own shape.
