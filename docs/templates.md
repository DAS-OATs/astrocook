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
| below 1200 A | Stevans et al. (2014) | HST/COS, corrected for the H I absorption |
| 1130-2500 A | Harris et al. (2016) | SDSS-III/BOSS, corrected for the H I absorption |
| 2500-3900 A | Vanden Berk et al. (2001) | SDSS |
| above 3600 A | Glikman et al. (2006) | SDSS |

The pieces were rescaled to join and rebinned to 100 km/s by Astrocook. The
template covers 473-8554 A in the rest frame, in arbitrary units of flux.
Since both blue pieces are corrected for the absorption of the H I, the
template below the Lyman-alpha emission is an estimate of the unabsorbed
continuum, not the mean absorbed flux.
