# The whole model

Design document of block 7e of phase 7 (`ROADMAP.md`, phase 7, "7e – The
whole model"): one model of the emission and the absorption together, the
procedure of an expert as its backbone. It starts from "What the prototype
taught" at the end of `design/identification.md` (the closing of block 7c,
30 November 2026). Its first section is the report of the experiment of
PR 7e.0, which measured step 1 of the holistic flow before any design, the
second that of PR 7e.0-bis (the same with the removal of lines and b
bounded); the design itself (7e.1) follows them.

## 1. The experiment on step 1 (PR 7e.0, 3 December 2026)

Step 1 of the holistic flow (`ROADMAP.md`, "The holistic flow"): a first
pass that models the continuum and the absorption together, a spline and
free lines with no species assumed and a minimal telluric model, until the
model explains the spectrum. The question of 7e.0, before any design: does
it hold? If it does, it is the backbone of 7e.1; if not, what fails is
measured and stated before the design. The plan of the experiment, with
its thresholds of success, is row 7e.0 of `ROADMAP.md` (agreed with Guido
at the planning of 7e, 3 December 2026).

The script is `benchmarks/holistic_step1.py` (no change to the package);
its aggregate is `benchmarks/results/holistic_step1.json` (the path of every
run with its metrics at each step, no pixels), and
`python benchmarks/holistic_step1.py --report benchmarks/results/holistic_step1.json`
prints the tables of this section. The run: 2112 s of wall time on 4 cores
(9 mocks, 84 runs), the times below on one core each.

### 1.1 What was run

*Mocks*: grid `robustness`, z_em 4.5, case `telluric` (the forest and the
metal systems of every case, the tellurics of the template of 7a.1 at a
random airmass 1-2, PWV 0.5-10 mm and shift +-2 km/s; no DLA, BAL or
richer emission lines). The core: R 45000, S/N 30 and 100, seeds 0-2; a
look at R 8900, S/N 30, seeds 0-2. The continuum of the mocks is a power
law with Gaussian emission lines (Ly-a, NV, CIV).

*Windows*: the forest at 610-622 nm (Ly-a at z 4.02-4.12, 5800 km/s, only
Ly-a there: 290 true lines detectable at 3 sigma per window at R 45000,
one every 20 km/s); on the red side, a window of 8000 km/s per mock chosen
on the truth (among the windows that touch a telluric band, B, A or the
H2O bands at 715-735 and 810-835 nm, the one with most whole doublets):
the identification is not measured here, the choice from the truth is
stated. The nine red windows hold 2-4 doublet systems (5-8 components);
four touch the A or B band of O2, five the H2O bands.

*The model of a window*: `M = S(v) * LSF @ exp(-sum tau_lines - tau_tell)`.
S is a cubic B-spline in velocity (knots every 2000 km/s on the red side,
7 coefficients; every 4000 km/s in the forest, which on 5800 km/s is one
interval, 4 coefficients); each line is a Ly-a at its own z (z, log N, b
free: the species is assigned later, step 2); the telluric optical depth
is the template of the mocks split into O2 and H2O, each with a free depth,
both shifted by a free velocity (3 parameters: exact for these mocks, an
optimistic test; the tellurics of a combined spectrum come with 7a.1-bis);
the LSF is the exact one of #526 (`PixelLSF`). Every fit is of all the
parameters together (trf, analytic Jacobian: the derivatives of the
optical depth of PR 7c.4d-bis for the lines, the linear columns of the
spline, the telluric depths and shift).

*The models*: A, the true continuum fixed (the ceiling); B, the continuum
of `estimate_auto` fixed (today: on the whole spectrum, the perturbed z_em
of the benchmark); C, step 1 (the spline); D, C with a prior on the
continuum in the forest; E, C without the telluric model (red side). A and
B keep the telluric model, so that A, B and C differ only in the continuum.

*The prior of D*: an extra residual (mean(y / S) - F) / sigma_F on the
pixels of the window, F the mean transmission of Faucher-Giguère et al.
(2008) over the window, 0.353, and sigma_F = 0.048 the scatter of the true
mean transmission of the window between 60 mocks (the truths of the grid
at z_em 4.5, seeds 0-9). The mean of those 60 is 0.398: the mocks are
0.045 above FG08 at z 4.07 (13 per cent), not within 0.03 as the plan
assumed (the test of the forest, `test_forest_mean_transmission`, checks
z 3 and 3.8 within 0.06). Finding F187. The prior was left on FG08, as
planned: the offset is about one sigma_F, and it is part of what D
measures.

*The procedure*: the starting continuum (the spline fitted to the flux,
clipping below 2 sigma and above 3 sigma; or the fixed one) and the
starting telluric depths (fitted with the continuum, the absorption below
3 sigma clipped); the lines seeded at the peaks of the matched filters of
7c.4b (three widths, no multiplet) above 3 sigma on the flux normalised by
both. Then, step by step, a fit of everything and the moves from the
residuals over the continuum, the most significant first, one per step on
the red side and up to five in the forest:
- a line added at a peak of absorption above 2 sigma (none where the
  model is below 5 per cent of the continuum: it cannot go deeper);
- the line that absorbs most at a peak of excess (the data above the model)
  above 4 sigma split in two, at -+0.8 b, each half not narrower than the
  instrumental profile and not saturated at the start (tau_0 <= 2).

The splits are not in the plan: the first run showed that without them a
wide line on a blend in the forest kept the model too deep between two
lines for 10 steps (a +19 sigma excess that no added line fixes), and that
splitting saturated lines into saturated halves made a comb of narrow black
lines that kept a trough with 10 per cent transmission black (chi2_nu 5
after 41 steps on one mock; 1.02 after the fix). A line whose column falls
to its lower bound (log N 10) is dropped. The path is run past the stop
(until chi2_nu < 0.9, every stop rule has been passed by 6 steps on the red
side or 4 in the forest, or 40 steps; when no peak of absorption is left
above 2 sigma, the path goes on with those above 1) and recorded; the stop
rules are applied on it afterwards: SpIC_H (its minimum along the path; the
spline and the telluric depths enter as one velocity component with R the
number of pixels, the same at every step), the reduced chi2 (the first
model with chi2_nu <= 1 + 2 sqrt(2/nu)), the same on chi2 / N (added: see
1.5), AIC and BIC. On S/N 100 the same path with the errors scaled by 0.8
and 1.25 (F29).

*The metrics*, at each step: the continuum against the true one, the median
per pixel in per cent and in sigma of the pixel, on the window less 300
km/s at each edge (the spline of a lone window is free at its edges: in the
figures of the forest it is off by up to 10 per cent in the outer 0.5 nm;
the windows of 7e will overlap); the fitted lines against the true ones
within `MATCH_KMS` (20 km/s), the completeness of the true lines detectable
at 3 sigma (the significance of the equivalent width of each line, as
`is_detectable` of the benchmark), the spurious lines (no true line above
1 sigma within 20 km/s) and their classes (seeds, broad with b >= 80 km/s,
narrow with b <= 2 km/s, on a telluric line with T < 0.9); the doublets
from the fitted wavelengths (a pair of fitted lines whose wavelengths have
the ratio of CIV, SiIV or MgII, the redshifts of its lines within 3 sigma
of their errors from the Jacobian): the true doublets with both lines
fitted that are found as a pair, and the false pairs (no true component of
the species within 20 km/s); the time (CPU of one process).

### 1.2 The red side

At the SpIC_H stop (R, S/N: the bias of the continuum, median per pixel,
and per mock; the completeness of the metal lines detectable at 3 sigma;
the spurious lines and their classes, seeds, broad, narrow, on tellurics;
the doublets found of those with both lines fitted; the false pairs per
mock; the median CPU time to the stop and of the whole path):

| R, S/N | model | bias % | bias in sigma | completeness | spurious: seeds, broad, narrow, tellurics | doublets | false pairs | time (s) |
|---|---|---|---|---|---|---|---|---|
| 45000, 30 | A | 0 | 0 | 42/42 | 8/42 = 0.19: 5, 0, 0, 1 | 19/21 | 1, 0, 0 | 1 / 4 |
| 45000, 30 | B | -0.22 (-0.21, -0.20, -0.45) | -0.068 | 42/42 | 11/49 = 0.22: 11, 5, 2, 0 | 19/21 | 76, 0, 17 | 1 / 9 |
| 45000, 30 | C | -0.06 (-0.06, -0.08, +0.53) | -0.019 (-0.019, -0.025, +0.177) | 42/42 | 32/66 = 0.48: 17, 10, 2, 2 | 18/21 | 1, 1, 38 | 2 / 10 |
| 45000, 30 | E | -0.20 (-0.20, -0.20, -0.63) | -0.060 | 41/42 | 53/87 = 0.61: 27, 1, 4, 32 | 16/21 | 3, 1, 13 | 1 / 6 |
| 45000, 100 | A | 0 | 0 | 40/40 | 9/41 = 0.22: 4, 0, 1, 5 | 20/20 | 0, 0, 2 | 1 / 8 |
| 45000, 100 | B | -1.16 (-0.69, -1.16, -1.62) | -1.18 | 40/40 | 102/131 = 0.78: 63, 1, 31, 99 | 20/20 | 4, 7363, 2 | 3 / 28 |
| 45000, 100 | C | +0.04 (+0.04, +0.01, +0.37) | +0.038 (+0.038, +0.017, +0.402) | 40/40 | 48/80 = 0.60: 19, 16, 7, 13 | 20/20 | 2, 2, 67 | 1 / 10 |
| 45000, 100 | E | -0.43 (-0.43, -0.26, -2.29) | -0.44 | 38/40 | 233/260 = 0.90: 109, 9, 10, 209 | 5/18 | 28, 55, 6 | 31 / 44 |
| 8900, 30 | A | 0 | 0 | 28/30 | 4/25 = 0.16: 2, 0, 1, 0 | 12/14 | 0, 0, 1 | 1 / 1 |
| 8900, 30 | B | -1.66 (-0.13, -3.72, -1.66) | -0.50 | 27/30 | 10/30 = 0.33: 10, 0, 1, 8 | 13/13 | 0, 0, 4 | 1 / 8 |
| 8900, 30 | C | +0.15 (+0.25, -0.39, +0.15) | +0.053 (+0.076, -0.119, +0.053) | 28/30 | 3/24 = 0.12: 1, 0, 1, 0 | 12/14 | 0, 0, 1 | 1 / 3 |
| 8900, 30 | E | -0.24 (-0.24, -1.99, +0.76) | -0.077 | 28/30 | 59/80 = 0.74: 37, 0, 11, 40 | 13/13 | 0, 19, 18 | 3 / 9 |

(The classes of the spurious lines overlap: a seed can be broad.)

![Model C on the red window of seed 0, R 45000, S/N 30](whole_model/red_C_sn30_s0.png)

*The continuum.* Step 1 finds the continuum of the red side to a few
hundredths of a per cent where `estimate_auto` is off by 0.2-1.7 per cent
(one-sided, F168): C against B 0.28 of its bias at S/N 30, 0.03 at S/N
100, 0.11 at R 8900, within the threshold of a third everywhere. The
threshold in sigma (|bias| <= 0.02 sigma) is met at S/N 30 (-0.019) and
missed at S/N 100 (+0.038) and R 8900 (+0.053). It is below what a spline
can do on its own pixels: a fit with 7 coefficients on 3000 pixels has a
statistical error of about sigma sqrt(7/3000) = 0.05 sigma per pixel, so a
median of 0.02-0.05 sigma is the noise of the spline, not a bias (the
true continuum, A, has none by construction). The two outliers, +0.18 and
+0.40 sigma, are the third windows: at S/N 30 the window at 674-692 nm,
on the red wing of the Ly-a and NV emission (NV at 681 nm, FWHM 3000 km/s),
which a spline with knots every 2000 km/s does not follow (with knots every
1000 km/s +0.15 per cent, every 4000 km/s +2.8 per cent, against +0.53);
at S/N 100 the window at 716-735 nm, the H2O band, with 16 broad spurious
lines (below). Read: the knots must follow the emission lines (7e.1: knots
denser on the emission lines, or the emission lines as components of their
own, chapter 1 of 7e.1).

*The lines.* The completeness of the metal lines is 1.00 at R 45000 and
0.93 at R 8900, the same as the ceiling A (threshold 0.9: passed). The
spurious lines are far above the threshold of 5 per cent, 0.48 and 0.60,
and the ceiling itself has 0.16-0.22: the excess is the procedure, not the
continuum. Their classes say where it fails:
- *the seeds*: noise peaks above 3 sigma of the matched filters (three
  widths on 3000 pixels: a few per window on pure noise), never removed,
  because step 1 as planned only adds lines. SpIC_H rejects such a line if
  it is asked (a weak line costs about 17 in SpIC_H, its R at the lower
  bound, against a chi2 gain of a few), but no move asks: step 1 needs a
  move that removes a line and keeps the removal if the criterion
  improves;
- *the broad lines* (b at the upper bound of 100 km/s, log N about 12):
  lines that do the work of the continuum, the degeneracy of a broad
  shallow line with the spline; 10 of 32 at S/N 30, 16 of 48 at S/N 100,
  most in the windows of the outliers above. A bound on b well below the
  knot spacing (the forest lines of the mocks have b <= 60 km/s, the
  metals much less) or a prior on b removes them;
- *the narrow lines on tellurics*: lines with b at 1 km/s on saturated
  telluric lines, where the template with one depth per molecule does not
  fit (2 at S/N 30, 13 at S/N 100).

*The tellurics.* With the telluric model, the lines on tellurics fall from
32 to 2 (S/N 30), 209 to 13 (S/N 100) and 40 to 0 (R 8900), and the
doublets on the A band survive (E: 5 of 18 at S/N 100, the metals of the
window at 749-770 nm lost under free lines; the continuum of E dragged down
by 15 per cent within the band, figure below). The fitted parameters at
R 45000: the O2 depth within 0.01-0.03 of the truth when a band is in the
window (1.82/1.81, 1.63/1.62, 1.43/1.44, 1.04/1.05; 1.92/1.69 when the
window only grazes the A band), the shift within 0.3 km/s; the H2O depth
off in three of six (0.0/5.0 in a window with few H2O lines, 8.3/5.4,
0.63/0.74), the O2 depth wandering to its bound (20) where the window has
no O2 band (a parameter with no pixel, harmless but to be frozen). At R
8900 the H2O depth and the shift are not recovered (1.93/0.85 and +3.6/
+0.2 km/s). This is the optimistic case (the template exact, one exposure):
step 1 can carry a telluric model, and its H2O part needs templates per
molecule and its unconstrained parameters frozen (7b.1, 7a.1-bis).

![Model E on the red window of seed 1, R 45000, S/N 100: the A band fitted with free lines](whole_model/red_E_sn100_s1.png)

*The doublets from the fitted wavelengths.* 50 of the 55 true doublets
with both lines fitted are found as a pair by the ratio of their
wavelengths (0.86, 1.00, 0.86 by point; 0.91 pooled: threshold 0.9,
passed on the pool). The false pairs are 0-2 per window, except where the
spurious lines are many (38 and 67 in the two outlier windows of C; 7363 in
one window of B, whose lines on the A band have errors of the redshift so
large that any ratio is within 3 sigma). The test of the ratio needs a cap
on the errors (or the ratio of the strengths, as `rate_doublet_candidate`),
and its false pairs follow the spurious lines: they are the work of steps
2-3, not of the continuum.

### 1.3 The forest

At the SpIC_H stop (the bias of the continuum, median and per mock, and its
scatter between the mocks; the fitted lines against the true detectable
ones; the fraction of the true lines with log N >= 13 found within 20
km/s; the spurious lines; the time):

| R, S/N | model | bias % | scatter % | N_fit / N_true | log N >= 13 found | spurious | time (s) |
|---|---|---|---|---|---|---|---|
| 45000, 30 | A | 0 | 0 | 308/872 = 0.35 | 0.82 | 9/308 | 36 / 62 |
| 45000, 30 | B | -12.1 (-9.4, -12.1, -12.6) | 1.7 | 259/872 = 0.30 | 0.83 | 6/259 | 24 / 276 |
| 45000, 30 | C | -1.6 (-0.9, -1.6, -5.5) | 2.5 | 297/872 = 0.34 | 0.83 | 8/297 | 27 / 46 |
| 45000, 30 | D | -1.7 (-0.6, -1.7, -5.2) | 2.4 | 298/872 = 0.34 | 0.86 | 7/298 | 30 / 52 |
| 45000, 100 | A | 0 | 0 | 335/885 = 0.38 | 0.83 | 12/335 | 68 / 180 |
| 45000, 100 | B | -4.1 (-1.9, -4.1, -4.2) | 1.3 | 340/885 = 0.38 | 0.86 | 21/340 | 65 / 328 |
| 45000, 100 | C | -0.4 (+1.1, -0.4, -0.6) | 1.0 | 324/885 = 0.37 | 0.84 | 12/324 | 63 / 151 |
| 45000, 100 | D | +0.3 (+0.3, -0.1, +0.7) | 0.4 | 329/885 = 0.37 | 0.85 | 9/329 | 91 / 164 |
| 8900, 30 | A | 0 | 0 | 183/527 = 0.35 | 0.67 | 3/183 | 10 / 21 |
| 8900, 30 | B | -12.8 (-7.7, -12.9, -12.8) | 3.0 | 178/527 = 0.34 | 0.66 | 4/178 | 11 / 83 |
| 8900, 30 | C | -0.6 (+1.8, -0.6, -5.5) | 3.7 | 173/527 = 0.33 | 0.65 | 2/173 | 15 / 23 |
| 8900, 30 | D | -4.8 (+2.0, -9.5, -4.8) | 5.8 | 181/527 = 0.34 | 0.69 | 2/181 | 10 / 23 |

![Model C on the forest window of seed 0, R 45000, S/N 30](whole_model/forest_C_sn30_s0.png)

![Model D (with the prior) on the same window](whole_model/forest_D_sn30_s0.png)

*The continuum.* The surprise of the experiment: at R 45000 the forest at
z 4 (a mean transmission of 0.35-0.40) fixes its own continuum without a
prior, -1.6 per cent with a scatter of 2.5 at S/N 30 and -0.4 with a
scatter of 1.0 at S/N 100, where `estimate_auto` is off by -12 and -4 per
cent. The spikes of transmission that reach 0.8-0.95 of the continuum
(figures) carry it: a joint fit uses them all, with the lines that shape
their sides. The thresholds of D (|median| <= 3 per cent, scatter <= 3 per
cent) are met at R 45000 by D and by C alike. At R 8900 they are not: C
-0.6 with a scatter of 3.7, D -4.8 with a scatter of 5.8; the third
window, -5.5 per cent at every resolution and in every model, is a window
with fewer spikes.

The prior adds little where the data are good (S/N 100: the scatter 1.0
-> 0.4) and harms where they are not (R 8900, seed 1: -0.6 -> -9.5 per
cent). It cannot do better: the true mean transmission of a window of 5800
km/s scatters by 0.048 between mocks, 13 per cent of its value, so the
prior constrains the continuum of one window to 13 per cent, worse than
the data at R 45000; and it is centred 0.045 below the mocks (F187), about
one sigma_F. A prior that helps the forest of one window has to be on the
shape of the continuum (its extrapolation from the red side, a PCA, the
neighbouring windows), not on the mean transmission of the window. The
knots: in a window of 5800 km/s 4000 km/s and 8000 km/s are the same
spline (one interval, 4 coefficients); 2000 km/s (6 coefficients) is worse
(-2.0, -2.5, -4.4 against -0.6, -1.7, -5.2): the forest wants a stiff
continuum.

*The lines.* At R 45000 the fit uses about a third of the detectable true
lines (0.34-0.38: at z 4 a detectable line every 20 km/s, blended), with
2-4 per cent spurious lines; the lines with log N >= 13 are found within
20 km/s in 0.82-0.86, the ceiling A 0.82-0.83 (threshold 0.9: missed by
every model, the ceiling included). The threshold measures the decomposition
of blends, not the continuum: a fitted line on a blend of two true ones is
more than 20 km/s from one of them. Whether the free lines of the forest are
the right input for steps 2-3 (the H I of the forest is not identified by
positions, but by the Lyman series and the metals at the same z) is a
question for 7e.1, not for this metric.

### 1.4 The stop

| window, S/N | rule | lines per mock | chi2_nu | completeness | spurious | bias % |
|---|---|---|---|---|---|---|
| red C, 30 | SpIC_H | 17, 16, 33 | 1.012, 1.036, 1.002 | 42/42 | 32/66 | -0.06, -0.08, +0.53 |
| red C, 30 | chi2 | 15, 13, 22 | 1.039, 1.044, 1.051 | 42/42 | 17/50 | -0.08, -0.17, +0.38 |
| red C, 30 | chi2 / N | 15, 12, 20 | 1.039, 1.066, 1.064 | 40/42 | 17/47 | -0.08, -0.18, +0.36 |
| red C, 30 | AIC | 33, 34, 45 | 0.990, 1.011, 0.984 | 42/42 | 78/112 | +0.11, +0.12, +0.80 |
| red C, 30 | BIC | 16, 13, 21 | 1.015, 1.044, 1.055 | 42/42 | 17/50 | -0.08, -0.17, +0.36 |
| red C, 100 | SpIC_H | 16, 14, 50 | 1.037, 0.979, 0.994 | 40/40 | 48/80 | +0.04, +0.01, +0.37 |
| red C, 100 | chi2 | 13, 11, 32 | 1.051, 0.985, 1.051 | 40/40 | 27/56 | +0.03, -0.01, +0.25 |
| red C, 100 | chi2 / N | 13, 11, 28 | 1.051, 0.985, 1.084 | 40/40 | 23/52 | +0.03, -0.01, +0.19 |
| red C, 100 | AIC | 47, 24, 61 | 0.988, 0.963, 0.974 | 40/40 | 99/131 | +0.13, +0.02, +0.44 |
| red C, 100 | BIC | 14, 11, 30 | 1.043, 0.985, 1.061 | 40/40 | 25/55 | +0.03, -0.01, +0.23 |
| forest D, 30 | SpIC_H | 105, 96, 100 | 0.994, 1.063, 1.081 | 648/872 | 7/298 | -0.64, -1.65, -5.16 |
| forest D, 30 | chi2 | 95, 96, 110 | 1.046, 1.063, 1.063 | 644/872 | 5/298 | -0.53, -1.65, -4.72 |
| forest D, 30 | chi2 / N | 85, 83, 83 | 1.180, 1.158, 1.193 | 598/872 | 3/248 | -2.34, -4.14, -5.90 |
| forest D, 30 | AIC | 110, 106, 110 | 0.977, 1.044, 1.063 | 665/872 | 6/323 | +0.04, -0.18, -4.72 |
| forest D, 30 | BIC | 95, 88, 83 | 1.046, 1.106, 1.193 | 618/872 | 2/263 | -0.53, -3.07, -5.90 |
| forest D, 100 | SpIC_H | 113, 104, 119 | 1.014, 1.062, 1.116 | 667/885 | 9/329 | +0.31, -0.09, +0.68 |
| forest D, 100 | chi2 | 105, 104, (not reached) | 1.059, 1.062 | 427/580 | 4/204 | +0.63, -0.09 |
| forest D, 100 | chi2 / N | 95, 99, 104 | 1.205, 1.101, 1.210 | 626/885 | 7/291 | +0.16, -0.74, +0.46 |
| forest D, 100 | AIC | 128, 109, 119 | 0.983, 1.048, 1.116 | 682/885 | 12/349 | +0.57, +0.27, +0.68 |
| forest D, 100 | BIC | 105, 99, 104 | 1.059, 1.101, 1.210 | 633/885 | 8/301 | +0.63, -0.74, +0.46 |

*Where SpIC_H stops.* Within chi2_nu 1 +- 3 sqrt(2/nu) on the red side in
9 of 9 windows (C), in the forest in 6 of 9 (C and D; A 7 of 9): 15 of 18,
0.83, on the pool (threshold 0.8: passed on the pool, missed in the
forest). The windows of the forest outside the band are those where nu =
N - k counts every parameter of 100-120 blended or saturated lines as
free: their chi2 / N at the same step is below 1 (for example 2113 on 2192
pixels, chi2_nu 1.128 with k = 319). For that reason the rule on chi2 / N
was added: in the forest it stops earlier (83-104 lines) with a lower
completeness and a worse continuum, so it is no better; the forest has no
reliable count of its degrees of freedom, and the chi2 rule of the plan
there is a check, not a stop.

*Against the other rules.* On the red side SpIC_H keeps more lines than
the reduced chi2 and BIC at the same completeness, and so more spurious
lines (32 against 17 at S/N 30, 48 against 25-27 at S/N 100): the
threshold "no more spurious than the chi2 stop at the same completeness" is
missed. The reason is in the form of the criterion: per line SpIC_H costs
2 f k R/(R - k - 1) + (1 - f) k ln R, about 9-12 for a line with R of
50-500 (its depth over the noise, summed over its pixels), BIC costs k ln N
= 24 with N = 3000 pixels. On a group of a few dozen pixels, where SpIC
was designed and measured (Webb et al. 2021, the groups of 7c), the two are
alike; on a window of thousands of pixels SpIC_H is the more permissive,
and the lines it admits beyond BIC are the broad and weak ones above. AIC
is the worst everywhere. In the forest SpIC_H and AIC stop at about the
same place, with the best completeness and continuum, and BIC stops earlier
with fewer lines and a worse continuum at S/N 30. This touches decision 1 of
30 November 2026 (SpIC_H at the centre of the comparison): it holds for the
comparison of hypotheses on the same pixels (the use of 7c), it is not
shown to hold as the stop of a whole window, where on the red side BIC (or
SpIC_H with R counted on the window) is the stricter. With a move that
removes lines (above) the comparison of the criteria must be measured again:
most of the excess of SpIC_H is lines that nobody asked it to remove.

*F29: the errors.* With the errors scaled by 0.8 (underestimated by 20 per
cent) the SpIC_H stop of the red side keeps 10-31 lines more (C: +31, +10,
+11 per window, all spurious; A: +9, +9, +10), with 1.25 (overestimated)
2-18 fewer (C: -2, -3, -18, the last losing a component); in the forest
0-10 more and 0-10 fewer. The stop of step 1 depends on the error spectrum
as F29 feared: an error 20 per cent low doubles the lines of a red window.
Step 1 needs the errors checked before it stops (the chi2 / N of the
unabsorbed pixels of the red side is a direct measure of their scale) or a
stop that does not lean on their scale.

### 1.5 The cost

The median CPU time of one core, to the SpIC_H stop and of the whole path
run past it: on the red side 1-3 s and 3-10 s (C, R 45000; E 31-44 s when
it fits the A band with free lines); in the forest 27-30 s and 46-52 s at
S/N 30, 63-91 s and 151-164 s at S/N 100 (C, D), 10-15 s and 23 s at R
8900. Thresholds (30 s per red window, 3 minutes per forest window at R
45000): met. A whole spectrum at z_em 4.5 in 26 windows (the plan; 13 of
the forest and 13 of the red side, with overlap), at the time of the whole
path: 13 x 10 s + 13 x 164 s = 38 minutes at S/N 100, 13 x 10 s + 13 x 52 s
= 13 minutes at S/N 30, on one core (threshold one hour: met). The fits
converge: the analytic Jacobian and the warm start (each step from the
previous solution) keep a step of the forest with 100 lines at a few tens
of evaluations.

### 1.6 Against the thresholds of the plan

| measure | threshold | result | |
|---|---|---|---|
| red: bias of the continuum (C) | \|bias\| <= 0.02 sigma | -0.019 (S/N 30), +0.038 (S/N 100), +0.053 (R 8900) sigma; the noise of the spline is about 0.05 sigma | missed at S/N 100 and R 8900, at the statistical floor |
| red: C against B | <= 1/3 | 0.28, 0.03, 0.11 | passed |
| forest: bias with the prior (D) | \|median\| <= 3 %, scatter <= 3 % | -1.7 / 2.4, +0.3 / 0.4 at R 45000; -4.8 / 5.8 at R 8900 | passed at R 45000, missed at R 8900 |
| forest: bias without the prior (C) | stated | -1.6 / 2.5, -0.4 / 1.0 at R 45000; -0.6 / 3.7 at R 8900 | as good as D |
| red: completeness of the metal lines | >= 0.9 | 1.00, 1.00, 0.93 | passed |
| red: spurious | <= 5 % | 0.48, 0.60, 0.12 (the ceiling A 0.19, 0.22, 0.16) | missed: seeds never removed, broad lines |
| forest: N_fit / N_true det. | stated | 0.34-0.38 (R 45000), 0.33-0.34 (R 8900) | |
| forest: log N >= 13 found | >= 0.9 | 0.83-0.86 (A 0.82-0.83) | missed by the ceiling too: the blends |
| stop: SpIC_H within 1 +- 3 sqrt(2/nu) | >= 80 % | 9/9 red, 6/9 forest (0.83 pooled) | passed on the pool; nu ill-defined in the forest |
| stop: SpIC_H spurious against chi2 | no more | 32 vs 17, 48 vs 27 (red) | missed: SpIC_H more permissive than BIC on a window |
| stop: errors +-20 % (F29) | stated | +10 to +31 lines (0.8), -2 to -18 (1.25) on the red side | strong dependence |
| doublets from the fitted wavelengths | >= 0.9 | 50/55 = 0.91 (0.86, 1.00, 0.86) | passed on the pool |
| false pairs, with (C) and without (E) the tellurics | counted | C 0-2 per window, 38 and 67 in the two outlier windows; E 1-55 | follow the spurious lines |
| time | 30 s red, 3 min forest, 1 h a spectrum | 3-10 s, 46-164 s, 13-38 min | passed |

### 1.7 Reading

By the readings of the plan: the red side passes (the continuum at the
floor of the spline and a third of `estimate_auto` or better, the metal
lines all found, the doublets recovered from the fitted wavelengths, the
tellurics carried by three parameters), and the forest passes at R 45000
*without* the prior, which the plan did not expect: **step 1 holds as the
backbone of 7e.1**, with the forest in the same flow at R 45000. What it
needs before it is the backbone, for 7e.1:

1. *A move that removes lines* under the criterion (a forward-backward
   path), and the seeds not trusted until it has run: the spurious lines of
   the red side are a half of the fitted ones, and three quarters of them
   seeds and broad lines that no move put to the test.
2. *The degeneracy of the broad lines and the spline*: a bound on b below
   the knot spacing, or a prior on b by population (the forest of the
   mocks b <= 60 km/s, the metals narrower), and the knots denser on the
   emission lines (or the emission lines as components of the model: the
   outlier at 674-692 nm).
3. *The criterion of the stop*: SpIC_H stops within the chi2 band, but on a
   whole red window it admits more lines than BIC at the same completeness;
   decision 1 of 30 November 2026 holds for the comparison on the same
   pixels and is not shown for the stop of a window. To be measured again
   with the removal move (1) before 7e.1 fixes it; in the forest the
   reduced chi2 is not a stop (nu not defined).
4. *The errors* (F29): a 20 per cent error on the error spectrum moves the
   stop by 10-30 lines on the red side; their scale must be measured first
   (the unabsorbed pixels of the red side).
5. *The forest at low resolution*: at R 8900 the continuum of a window is
   not fixed to 3 per cent, and the prior on the mean transmission does not
   help (its scatter between windows is 13 per cent, and it is offset from
   the mocks, F187); a prior on the shape (the extrapolation from the red
   side, a PCA, the neighbouring windows) is the candidate. The same holds
   for the windows with few spikes at any resolution (the -5.5 per cent of
   the third forest window).
6. *The tellurics*: the O2 of the template recovered within a few per cent
   and the shift within 0.3 km/s; the H2O depth not (templates per
   molecule, 7b.1), the parameters with no pixel frozen; all on exact
   templates and one exposure (the combined spectra of 7a.1-bis are the
   real test).
7. *The test of the doublet ratio*: a cap on the errors of the redshifts
   (or the ratio of the strengths), for steps 2-3.

*Decided* (Guido, 3 December 2026, after reading this section): points 1-3
are measured before 7e.1, in PR 7e.0-bis (the removal move and b bounded,
the criteria of the stop compared again: section 2 of this document); F187
goes to the realistic mocks of 7a.1-bis, not fixed in the mocks of now.

What this experiment does not say: the continua of the mocks are a power
law with Gaussians and the tellurics exact (both optimistic, 7a.1-bis);
the windows are alone (their edges free; the overlap of 7e not tried); the
red windows were chosen on the truth; no DLA, BAL or proximity zone; one
z_em; three mocks per point. The steps 2 and 3 of the flow are not touched.

## 2. The removal of lines and b bounded (PR 7e.0-bis, 3 December 2026)

The experiment of section 1 again, with the two moves it lacked (row
7e.0-bis of `ROADMAP.md`, decided by Guido after reading section 1): a move
that removes lines, so that the path goes forward and backward and every
line, the seeds included, is put to the test of the criterion; and b
bounded well below the knot spacing, against the broad lines that do the
work of the continuum. The question: with them, are the spurious lines of
the red side brought near 5 per cent, which criterion stops a window
(decision 1 of 30 November 2026, SpIC_H, confirmed or revised), and is the
continuum unchanged or better? The same mocks, windows and models as
section 1; the script is the same (`benchmarks/holistic_step1.py`, the
forward path of 7e.0 kept as it was, `--experiment 7e.0`), the aggregate
`benchmarks/results/holistic_step1_bis.json`, and
`python benchmarks/holistic_step1.py --report benchmarks/results/holistic_step1_bis.json`
prints the tables below. The run: 2497 s of wall time on 4 cores (9 mocks,
120 runs).

### 2.1 What changed

*The removal.* After the fit of each step, every line is tested: taken out,
its neighbours (the lines whose profiles, 3 b plus one instrumental FWHM
on each side, overlap its own) refitted on the pixels they reach, the rest
of the model fixed; the removal is kept if the chi2 of those pixels rises
by less than what the line costs in the criterion of the path. For BIC a
line costs 3 ln N (24 on the 3000 pixels of a red window); for SpIC_H
2 f k R/(R - k - 1) + (1 - f) k ln R with k = 3, f = 1/2 and R the R_a of
the line (9-12 for the weak lines). The removals that improve the criterion
are kept, the most favourable first, none whose neighbours a kept removal
has already moved (those are tested at the next step); then a fit of
everything, recorded on the path; then the moves of section 1 (lines added
at the peaks of absorption, lines split at the peaks of excess), but no line
added within two instrumental FWHM of a line removed before (without this
the path adds and removes the same noise peak for ever). The local refit
does not move the continuum and the far lines, so its chi2 is an upper
bound of that of the full refit: a removal it accepts the full fit accepts
too. The path ends when its criterion has not improved by more than 0.1
for three steps (red) or two (forest), when nothing is left to add, or at
40 steps. Each path has its own criterion: the removal decides which lines
are on the path, so the comparison of SpIC_H and BIC needs two paths, not
two rules on one path.

*b bounded* at 60 km/s on both windows (it was 100): a FWHM of 100 km/s, a
twentieth of the knot spacing of the red side; above 99 per cent of the b
of the forest of the mocks (log-normal, median 25 km/s, 0.15 dex) and all
those of their metals (at most 35 km/s). The seeds are bounded the same.

*The runs*: every model of section 1 (A, B, C, E on the red side; A, B,
C, D in the forest) with the removal under SpIC_H and b bounded; C with the
removal under BIC; C with the removal under SpIC_H and b up to 100 km/s
(the two moves apart); on the red side at S/N 100 C with the errors scaled
by 0.8 and 1.25, each scale its own path under each criterion (F29: the
removal depends on the errors, so the same path with the errors scaled, as
in section 1, is no longer the right test). The variations of the knots of
section 1 were not run again. Each run is read at the stop of its own
criterion (the minimum of it along the path).

### 2.2 The red side

At the stop of the criterion of the removal (the columns as in 1.2; the
removed lines, with the seeds among them in brackets; C/spic/b60 is C with
the removal under SpIC_H and b <= 60 km/s, and so on):

| R, S/N | run | bias % | bias in sigma | completeness | spurious: seeds, broad, narrow, tellurics | removed (seeds) | doublets | false pairs |
|---|---|---|---|---|---|---|---|---|
| 45000, 30 | A/spic/b60 | 0 | 0 | 42/42 | 8/42 = 0.19: 5, 0, 1, 1 | 10 (0) | 18/21 | 1, 0, 0 |
| 45000, 30 | B/spic/b60 | -0.21 | -0.068 | 40/42 | 12/38 = 0.32: 11, 0, 3, 0 | 11 (0) | 15/20 | 0, 0, 11 |
| 45000, 30 | C/spic/b60 | +0.00 (-0.06, +0.00, +0.56) | +0.001 (-0.019, +0.001, +0.176) | 42/42 | 25/59 = 0.42: 13, 0, 1, 0 | 30 (4) | 18/21 | 1, 0, 13 |
| 45000, 30 | C/spic/b100 | -0.03 (-0.06, -0.03, +0.55) | -0.008 | 42/42 | 18/52 = 0.35: 11, 8, 1, 1 | 45 (6) | 18/21 | 1, 0, 17 |
| 45000, 30 | C/bic/b60 | -0.03 (-0.10, -0.03, +0.02) | -0.009 (-0.030, -0.009, +0.006) | 42/42 | 2/35 = 0.06: 2, 0, 0, 0 | 53 (15) | 18/21 | 0, 0, 1 |
| 45000, 30 | E/spic/b60 | -0.21 | -0.065 | 41/42 | 47/81 = 0.58: 19, 0, 2, 32 | 9 (6) | 16/21 | 3, 1, 7 |
| 45000, 100 | A/spic/b60 | 0 | 0 | 40/40 | 8/40 = 0.20: 3, 0, 0, 6 | 19 (2) | 20/20 | 0, 1, 3 |
| 45000, 100 | B/spic/b60 | -1.16 | -1.181 | 36/40 | 66/92 = 0.72: 64, 0, 4, 65 | 33 (6) | 17/18 | 1, 8, 2 |
| 45000, 100 | C/spic/b60 | +0.03 (+0.03, +0.02, +0.20) | +0.029 (+0.029, +0.024, +0.214) | 40/40 | 34/67 = 0.51: 14, 0, 2, 11 | 33 (6) | 20/20 | 2, 5, 37 |
| 45000, 100 | C/spic/b100 | +0.03 (+0.03, +0.02, +0.36) | +0.035 (..., +0.385) | 40/40 | 29/62 = 0.47: 11, 16, 3, 7 | 38 (9) | 20/20 | 2, 5, 28 |
| 45000, 100 | C/bic/b60 | +0.01 (+0.02, -0.01, +0.01) | +0.006 (+0.020, -0.013, +0.006) | 40/40 | 3/33 = 0.09: 2, 0, 0, 0 | 55 (17) | 20/20 | 0, 0, 1 |
| 45000, 100 | E/spic/b60 | -0.48 | -0.497 | 36/40 | 214/239 = 0.90: 98, 0, 10, 196 | 14 (8) | 7/18 | 12, 2, 4 |
| 8900, 30 | A/spic/b60 | 0 | 0 | 28/30 | 1/22 = 0.05 | 14 (1) | 12/14 | 0, 0, 0 |
| 8900, 30 | C/spic/b60 | -0.14 (+0.26, -0.48, -0.14) | -0.042 | 28/30 | 1/22 = 0.05 | 19 (0) | 12/14 | 0, 0, 0 |
| 8900, 30 | C/bic/b60 | -0.14 (+0.26, -0.54, -0.14) | -0.042 (+0.080, -0.166, -0.042) | 28/30 | 0/21 = 0 | 16 (1) | 12/14 | 0, 0, 0 |

(Section 1, model C at the SpIC_H stop: spurious 0.48, 0.60, 0.12; bias
-0.019, +0.038, +0.053 sigma. The rest of the table, B and E at R 8900, in
the output of `--report`.)

![C with the removal under SpIC_H, the red window of seed 0, R 45000, S/N 30](whole_model/bis_red_C_spic_b60_sn30_s0.png)

*Under BIC the red side is clean.* With the removal under BIC the spurious
lines fall to 2, 3 and 0 in the nine windows (0.06, 0.09 and 0 of the
fitted lines; pooled 5/89 = 0.056, against 0.48-0.60 in section 1 and the
threshold of 5 per cent, met within one line), at a completeness of 1.00,
1.00 and 0.93 (the same as the ceiling), with the doublets as before (50
of 55 with both lines fitted, 0.91) and at most one false pair per window
(13 and 37 under SpIC_H in the outlier windows). The removal put 53 and 55
lines to the test and took them away, 15 and 17 of them seeds. The
continuum is the best of the experiment: -0.009 and +0.006 sigma at R
45000 (the threshold 0.02 sigma met, both points; section 1 -0.019 and
+0.038), and the outlier windows of section 1 are gone (+0.02 and +0.01 per
cent against +0.53 and +0.37): in the window on the NV emission and in the
H2O band the outliers were the spurious lines, not the knots.

*Under SpIC_H it is not.* The removal under SpIC_H removes 30-33 lines but
leaves 25 and 34 spurious (0.42, 0.51): the lines it keeps are noise and
telluric residuals of 3-4 sigma, whose chi2 gain is above the 9-12 that a
weak line costs in SpIC_H and below the 24 of BIC. In the H2O window at S/N
100 (figure below) many are on the H2O lines, the weak ones too (T > 0.9,
not counted in the class of the tellurics), where the template with one depth for H2O does not
fit to the noise. SpIC_H at the scale of a window charges a weak line
about half of BIC, and that is the difference: the excess of section 1 was
not only lines that no move put to the test.

![C with the removal under SpIC_H in the H2O band, seed 2, R 45000, S/N 100](whole_model/bis_red_C_spic_b60_sn100_s2.png)

*b bounded.* With b <= 60 km/s the broad spurious lines are gone (8 and 16
under SpIC_H with b up to 100, 0 with the bound) and the continuum of the
H2O window moves from +0.36 to +0.20 per cent; but under SpIC_H their place
is taken by narrower lines (18 -> 25 and 29 -> 34 spurious lines in all):
the bound removes the degeneracy with the spline, the criterion decides how
many lines stay. No true line was lost by the bound (the completeness the
same).

*The ceiling and B.* A (the true continuum) under SpIC_H keeps 0.19-0.20
spurious lines, as in section 1: the excess under SpIC_H is the criterion,
not the continuum. B (`estimate_auto`) loses completeness with the removal
(0.95, 0.90): with a continuum off by 0.2-1.2 per cent the removal takes
away weak true lines too; its bias is that of section 1, the continuum
being fixed.

### 2.3 The forest

| R, S/N | run | bias % | scatter % | N_fit / N_true det. | log N >= 13 found | spurious | removed (seeds) | time (s) |
|---|---|---|---|---|---|---|---|---|
| 45000, 30 | A/spic/b60 | 0 | 0 | 260/872 = 0.30 | 0.78 | 4/260 | 88 (6) | 89 / 94 |
| 45000, 30 | C/spic/b60 | -1.75 (-1.8, -0.8, -6.0) | 2.77 | 254/872 = 0.29 | 0.76 | 3/254 | 80 (5) | 69 / 74 |
| 45000, 30 | D/spic/b60 | -1.72 (-1.7, -1.7, -4.9) | 1.88 | 253/872 = 0.29 | 0.75 | 3/253 | 68 (6) | 69 / 77 |
| 45000, 30 | C/bic/b60 | -5.50 (-2.2, -5.5, -5.9) | 2.04 | 224/872 = 0.26 | 0.75 | 1/224 | 110 (5) | 66 / 66 |
| 45000, 30 | C/spic/b100 | -1.91 (-1.9, -1.8, -5.6) | 2.14 | 253/872 = 0.29 | 0.74 | 2/253 | 50 (3) | 59 / 66 |
| 45000, 100 | A/spic/b60 | 0 | 0 | 289/885 = 0.33 | 0.82 | 5/289 | 111 (8) | 142 / 151 |
| 45000, 100 | C/spic/b60 | +0.37 (+0.4, +5.4, -0.7) | 3.24 | 287/885 = 0.32 | 0.79 | 4/287 | 80 (4) | 160 / 172 |
| 45000, 100 | D/spic/b60 | +0.13 (+0.4, +0.1, -0.7) | 0.59 | 286/885 = 0.32 | 0.78 | 5/286 | 77 (4) | 139 / 147 |
| 45000, 100 | C/bic/b60 | -0.18 (+0.4, -0.2, -1.1) | 0.75 | 264/885 = 0.30 | 0.75 | 2/264 | 69 (5) | 115 / 128 |
| 8900, 30 | C/spic/b60 | -2.52 (+0.8, -2.5, -6.5) | 3.63 | 174/527 = 0.33 | 0.71 | 1/174 | 43 (3) | 33 / 33 |
| 8900, 30 | D/spic/b60 | +0.37 (+15.9, -1.3, +0.4) | 9.51 | 166/527 = 0.31 | 0.68 | 2/166 | 41 (2) | 32 / 32 |
| 8900, 30 | C/bic/b60 | -5.39 (+0.8, -5.4, -10.5) | 5.65 | 146/527 = 0.28 | 0.65 | 1/146 | 39 (2) | 29 / 29 |

(B as in section 1: -12.1, -4.1, -12.8 per cent.)

![C with the removal under SpIC_H, the forest window of seed 0, R 45000, S/N 30](whole_model/bis_forest_C_spic_b60_sn30_s0.png)

*The forest wants the lines that BIC removes.* In the forest the removal
takes away 70-110 lines per three windows, and the fits keep fewer (0.29-
0.33 of the detectable true lines against 0.34-0.38 in section 1; the
lines of log N >= 13 found 0.74-0.82 against 0.82-0.86), with fewer
spurious ones (1-2 per cent against 2-4). Under SpIC_H the continuum is as
in section 1 at S/N 30 (-1.75 per cent, scatter 2.8; section 1 -1.6, 2.5),
and at S/N 100 good in two windows of three (+0.4, -0.7) and +5.4 per cent
in the third (section 1 -0.4): with fewer lines the continuum of that
window rises over a group of blends, and the prior D brings it back
(+0.13, scatter 0.6). Under BIC the forest stops early (chi2_nu 1.04-1.18,
3 windows of 9 within 1 +- 3 sqrt(2/nu), against 7 of 9 under SpIC_H) and the
continuum goes down where the lines are missing: -5.5 per cent at S/N 30,
-5.4 at R 8900 (one window -10.5); at S/N 100 it holds (-0.2, scatter
0.75). A line in a blend of the forest at S/N 30 is worth less than the
ln N = 7.7 of BIC per parameter, and the continuum pays for it.

The prior D at R 8900 harms again: +15.9 per cent on seed 0 (the prior on
the mean transmission, centred 0.045 below the mocks, F187, pulls the
continuum where the data do not hold it).

### 2.4 The stop

The rules applied afterwards on each path (C, b <= 60 km/s, R 45000; the
lines per window, the spurious ones pooled):

| window, S/N | path | rule | lines | chi2_nu | completeness | spurious | bias % |
|---|---|---|---|---|---|---|---|
| red, 30 | SpIC_H | SpIC_H | 17, 14, 28 | 1.012, 1.039, 1.031 | 42/42 | 25/59 | -0.06, +0.00, +0.56 |
| red, 30 | SpIC_H | BIC | 16, 14, 20 | 1.015, 1.039, 1.062 | 42/42 | 17/50 | -0.08, +0.00, +0.27 |
| red, 30 | SpIC_H | chi2 | 15, 13, 23 | 1.039, 1.047, 1.048 | 42/42 | 18/51 | -0.08, -0.09, +0.42 |
| red, 30 | BIC | BIC | 14, 10, 11 | 1.020, 1.043, 1.093 | 42/42 | 2/35 | -0.10, -0.03, +0.02 |
| red, 30 | BIC | SpIC_H | 15, 10, 13 | 1.018, 1.043, 1.085 | 42/42 | 4/38 | -0.09, -0.03, +0.08 |
| red, 30 | BIC | chi2 | 13, 10, (not reached) | 1.045, 1.049 | 30/30 | 0/23 | -0.10, -0.09 |
| red, 100 | SpIC_H | SpIC_H | 16, 15, 36 | 1.041, 0.977, 1.010 | 40/40 | 34/67 | +0.03, +0.02, +0.20 |
| red, 100 | SpIC_H | BIC | 13, 11, 24 | 1.049, 0.985, 1.066 | 40/40 | 18/48 | +0.03, -0.01, +0.11 |
| red, 100 | BIC | BIC | 11, 10, 12 | 1.060, 0.988, 1.040 | 40/40 | 3/33 | +0.02, -0.01, +0.01 |
| red, 100 | BIC | chi2 | (not reached), 10, 12 | 0.988, 1.052 | 26/26 | 3/22 | -0.01, -0.00 |
| forest, 30 | SpIC_H | SpIC_H | 81, 91, 85 | 1.010, 1.043, 1.107 | 585/872 | 3/254 | -1.75, -0.84, -6.03 |
| forest, 30 | SpIC_H | BIC | 80, 81, 81 | 1.014, 1.131, 1.126 | 578/872 | 3/239 | -1.76, -4.54, -5.82 |
| forest, 30 | BIC | BIC | 75, 77, 75 | 1.043, 1.135, 1.167 | 562/872 | 1/224 | -2.20, -5.50, -5.94 |
| forest, 100 | SpIC_H | SpIC_H | 96, 93, 101 | 1.032, 1.041, 1.141 | 620/885 | 4/287 | +0.37, +5.37, -0.71 |
| forest, 100 | BIC | BIC | 88, 84, 95 | 1.079, 1.179, 1.182 | 590/885 | 2/264 | +0.41, -0.18, -1.09 |

(AIC stops with SpIC_H or one or two lines later on both paths; the rule
on chi2 / N stops earliest, as in section 1. All the rules and R 8900 in
the output of `--report`.)

*The path matters more than the rule.* On the path of SpIC_H the rule of
BIC (or of the reduced chi2) stops earlier, but with 17-18 spurious lines
of 50 at S/N 30, three times those of the path of BIC (2 of 35): the
lines that the removal under SpIC_H has let stay shape the rest of the
path, and no rule applied afterwards takes them away. The criterion of the
stop of a window is the criterion of its removal. The reduced chi2 is not
reached on the path of BIC in 1-2 of the red windows (BIC stops there at
chi2_nu 1.04-1.09, above 1 + 2 sqrt(2/nu) = 1.05): BIC stops where the reduced chi2 is a little above 1, and the
reduced chi2 asks for the lines that BIC refuses.

*Where the stop of SpIC_H falls.* Within chi2_nu 1 +- 3 sqrt(2/nu): on the
red side 9 of 9 (SpIC_H) and 8 of 9 (BIC); in the forest 7 of 9 (SpIC_H)
and 3 of 9 (BIC).

*F29, each scale its own path* (the red side, S/N 100; lines at the stop
per window, against the true errors):

| criterion | errors x 0.8 | errors x 1.25 |
|---|---|---|
| SpIC_H | +14, +8, +10 lines; spurious 66 (34 with the true errors) | -4, -5, -19; spurious 8 |
| BIC | +1, +1, +30; spurious 34 (3) | -1, 0, -4; spurious 0 |

The completeness is 1.00 in every case. BIC is robust to errors
overestimated and, where the model fits, to errors underestimated (+1
line); in the H2O window it is not (+30 lines, the telluric residuals made
significant by the errors 20 per cent low). The errors must still be
checked before the stop (point 4 of 1.7).

### 2.5 The cost and the paths

The time to the stop on one core: 2-5 s per red window (E 39 s at S/N
100), 66-172 s per forest window at R 45000, 29-41 s at R 8900: within the
thresholds of section 1; a spectrum of 26 windows at S/N 100, 13 x 5 s + 13
x 172 s = 39 minutes. The removal costs little: the local refits are on a
few lines and a few hundred pixels.

10 of the 120 paths reached the cap of 40 steps, all in two red windows
(the H2O window of seed 2 at S/N 100, every run of it, and the window of
seed 1 at S/N 30 under BIC and with b up to 100), 9 of them with the
criterion still falling slowly at the cap: a line added and another removed
in turn on the telluric residuals, each step a gain of a few tenths. The
numbers at their stop would move little with more steps; a stop of 7e.1
needs a rule for this cycle (a gain per step below a threshold, or the
tabu of section 2.1 extended to the lines added and removed in turn).

### 2.6 Reading

1. *The removal works, and it decides.* With a move that removes lines the
   red side reaches the spurious lines of the threshold (0.06 pooled
   against 5 per cent) at a completeness of 1 and with the best continuum
   of the experiment, but only under BIC.
2. *Decision 1 of 30 November 2026, for the stop of a window: revised on
   the red side.* SpIC_H, even with the removal, keeps 0.42-0.51 spurious
   lines on a red window (the ceiling A 0.19-0.20), BIC 0.06-0.09. On a
   window of thousands of pixels SpIC_H charges a weak line about half
   what BIC does (its R is the line's own, not the window's), and the lines
   between the two are noise and telluric residuals. SpIC_H stays the
   measure for the comparison of hypotheses on the same pixels (the use of
   7c, where it was measured); for the stop of a red window the measure
   says BIC (the cost of a line k ln N with N the pixels of the window).
3. *In the forest the measure says the opposite.* BIC stops the forest
   early (chi2_nu up to 1.18) and the continuum goes down by 5 per cent at
   S/N 30 and at R 8900; SpIC_H keeps the continuum of section 1 with
   fewer spurious lines (1 per cent). A single criterion for the stop of
   every window is not supported: the lines of a blend are each worth
   little and all needed. For 7e.1: the stop by the kind of window (BIC
   outside the forest, SpIC_H in it), or one criterion whose cost of a line
   depends on what the line explains (the R of SpIC_H counted on the
   pixels that the line shares with its neighbours, or the evidence of
   7c.4d-quater for the near-ties); to be decided by Guido.
4. *b bounded at 60 km/s* removes the broad lines and the degeneracy with
   the spline, loses no true line, and helps the continuum of the H2O
   window; it does not reduce the number of spurious lines by itself. To
   keep in 7e.1 (or a prior on b by population).
5. *The continuum of the red side* is unchanged or better: under BIC at
   the statistical floor (-0.009, +0.006, -0.042 sigma), the outliers of
   section 1 gone. *In the forest* under SpIC_H as in section 1 at S/N 30,
   one window of three off by 5 per cent at S/N 100 (the prior fixes it);
   the prior still harms at R 8900 (F187).
6. *The errors* (F29): under BIC the stop is robust to errors 25 per cent
   high and, outside the tellurics, to errors 20 per cent low; with the
   telluric residuals it is not. Point 4 of 1.7 stands.
7. *The paths that cycle* (10 of 120, on telluric residuals) need a rule
   of their own in 7e.1.

*A physical reading of the difference* (an interpretation of the numbers
above, not measured by them; written after a discussion with Guido, 4
December 2026). Outside the forest and in it the two criteria answer two
different questions, and a fixed cost of a line cannot serve both.

- *What each criterion charges.* BIC charges every line k ln N, N the
  pixels of the window: the same price for every line, set by how much of
  the spectrum is looked at. SpIC_H charges a line by its own R_a (its
  depth over the noise summed over its pixels), whatever else was looked
  at.
- *The red side is a problem of detection.* The absorption is rare: the
  window is mostly continuum and noise, the true lines few and isolated.
  Finding lines asks "is there a line here?" at each of about 600
  independent resolution elements, and among 600 trials a few noise peaks
  of 3-3.5 sigma are expected (the look-elsewhere effect). The ln N of BIC
  acts as a trial factor; SpIC_H counts no trials, and the lines it keeps
  beyond BIC are those peaks and the residuals of an imperfect telluric
  template: a lenient criterion spends lines on the errors of the model,
  which on real data (the shape of the continuum, the LSF) will be more
  than in the mocks. The costly error here is the false positive: a
  spurious line is a false candidate for steps 2-3.
- *The forest is a problem of description.* At z 4 the absorption is
  everywhere; that there is absorption is known, the question is how many
  components describe it. A component of a blend explains little on its
  own (its neighbours take part of its chi2) and all of them shape the
  flux. And a weak diffuse absorption (the sum of the weak unresolved
  lines) is degenerate with a lower continuum: a criterion that refuses
  the weak lines moves their absorption into the continuum (BIC: -5.5 per
  cent at S/N 30 and R 8900; at S/N 100 each weak line gains enough chi2
  to pass). The costly error here is the false negative: a missing line
  moves the continuum, and with it every later measure.
- *The number of lines of the forest is not a physical observable.* Even
  in the mocks, discrete by construction, a third of the true lines is
  found: blends do not decompose uniquely. In real data the forest is a
  continuous field of the density of the intergalactic medium, and Voigt
  lines describe it, they do not count it. In the forest the robust output
  is the transmitted flux with its continuum; outside it, the list of the
  lines (the systems).
- *What both criteria lack is the expected density of the lines.* In an
  approximation of the evidence, the cost of a line is the Occam factor of
  its parameters plus the log of the prior improbability of a line in its
  resolution element, and that prior is physics, dN/dz: a few metal
  systems per unit z on the red side (a line anywhere is improbable, a high
  cost, as BIC), hundreds of H I lines per unit z in the forest at z 4 (a
  line is almost certain, a low cost, as SpIC_H). Read so, BIC and SpIC_H
  differ by an implicit prior on the density of the lines, and each works
  where its implicit prior happens to resemble the right one.

For 7e.1 this suggests one criterion rather than two joined by the kind of
window: the cost of a line with a prior on the density of the lines that
varies along the spectrum (high in the forest, low outside it, in between
at its edges, in the Ly-b region and in the proximity zone), the same idea
as the priors of the evidence of 7c.4d-quater (F182), which would also
cover the cases that a stop by the kind of window leaves out (the sparse
forest at low z, the Ly-b region, the DLAs). Not tried in 7e.0-bis; the
density to be taken from the literature, not from the truth of the mocks
(which would make the measure optimistic).

What this does not say, beyond 1.7: the removal is greedy and local (a
line and its neighbours, one removal per group per step); A and B were not
run under BIC, so the ceiling under BIC is not measured; the windows are
the same nine, three mocks per point.
