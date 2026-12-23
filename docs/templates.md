# The quasar template

Astrocook ships one quasar template, `astrocook/data/qso_composite.dat`
(the same file as V1), read by `astrocook.core.templates.qso_composite`.
*Fit Continuum* uses it with `template=True` to trace the emission lines:
the flux is divided by the template at the redshift of the quasar, and
the continuum is fitted to the ratio.

The template was assembled by Guido Cupani from four composite spectra,
each over its own range of rest-frame wavelength:

| range (rest frame) | source | data |
|---|---|---|
| below 1200 A | Stevans et al. (2014) | HST/COS, 159 AGN; H I partly corrected |
| 1130-2500 A | Harris et al. (2016) | SDSS-III/BOSS, 102,150 quasars at z 2.1-3.5; H I corrected on average |
| 2500-3900 A | Vanden Berk et al. (2001) | SDSS, over 2200 quasars |
| above 3600 A | Glikman et al. (2006) | SDSS and IRTF, 27 quasars |

The pieces were rescaled to join and rebinned to 100 km/s by Astrocook. The
template covers 473-8554 A in the rest frame, in arbitrary units of flux.

## The absorption of the H I

The two blue pieces are corrected for the absorption of the H I, each in its
own way, so the template below the Lyman-alpha emission is an estimate of the
unabsorbed continuum, not the mean absorbed flux:

- *Stevans et al. (2014)*: the lines of the Lyman-alpha forest are masked, and
  the flux below the Lyman limit of the strong absorbers (Lyman-limit and
  partial Lyman-limit systems) is corrected for their continuum absorption,
  with the column densities measured on the first Lyman lines.
- *Harris et al. (2016)*: each spectrum is divided by the mean effective
  transmission of the Lyman series (and of the Lyman continuum) at its
  redshift. The authors made the composite both with and without this
  correction, and call it poorly constrained below 912 A.

Below about 1200 A the file is a step function (steps of 3-5 A, coarser than
its 100 km/s sampling), and at 1130-1200 A it has a residual structure of 1-2
per cent. *Fit Continuum* uses the file as it is; the continuum on a template
of the prototype of the automatic model (`fitting/continuum_template.py`)
interpolates it smoothly.

## References

- Stevans M. L., Shull J. M., Danforth C. W., Tilton E. M., 2014, "HST-COS
  Observations of AGNs. II. Extended Survey of Ultraviolet Composite Spectra
  from 159 Active Galactic Nuclei", ApJ, 794, 75
  ([arXiv:1408.5900](https://arxiv.org/abs/1408.5900))
- Harris D. W. et al., 2016, "The Composite Spectrum of BOSS Quasars Selected
  for Studies of the Lyman-alpha Forest", AJ, 151, 155
  ([doi:10.3847/0004-6256/151/6/155](https://doi.org/10.3847/0004-6256/151/6/155),
  [arXiv:1603.08626](https://arxiv.org/abs/1603.08626))
- Vanden Berk D. E. et al., 2001, "Composite Quasar Spectra from the Sloan
  Digital Sky Survey", AJ, 122, 549
  ([arXiv:astro-ph/0105231](https://arxiv.org/abs/astro-ph/0105231))
- Glikman E., Helfand D. J., White R. L., 2006, "A Near-Infrared Spectral
  Template for Quasars", ApJ, 640, 579
  ([doi:10.1086/500098](https://doi.org/10.1086/500098),
  [arXiv:astro-ph/0511640](https://arxiv.org/abs/astro-ph/0511640))
