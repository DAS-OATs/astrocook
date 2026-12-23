# The whole model

Design document of block 7e of phase 7 (`ROADMAP.md`, phase 7, "7e – The
whole model"): one model of the emission and the absorption together, the
procedure of an expert as its backbone. It starts from "What the prototype
taught" at the end of `design/identification.md` (the closing of block 7c,
30 November 2026). Its first section is the report of the experiment of
PR 7e.0, which measured step 1 of the holistic flow before any design, the
second that of PR 7e.0-bis (the same with the removal of lines and b
bounded); the design itself (7e.1) follows them, in sections 3-7: what it
starts from (3), chapter 1, the likelihood and the emission components (4),
chapter 2, the absorption (5), the prototypes proposed for the block (6),
and the questions for Guido (7).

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

## 3. The design: what it starts from (PR 7e.1, 4 December 2026)

The design of the whole model, in two chapters: the likelihood and the
emission components (section 4, what 7b.1 was), and the absorption, the
holistic flow with the eight steps of the expert on the fitted lines
(section 5). Section 6 proposes the prototypes of the block to its
planning conversation, section 7 lists what Guido decides at the reading.
No code; no number of this section is measured unless it cites sections
1-2 or a PR.

*What it starts from.* "What the prototype taught" of
`design/identification.md` (the local comparison by groups cannot fix the
background, the coherence across groups, the continuum, the incidence and
the caps: hence one model of the whole spectrum); step 1 measured twice
(sections 1 and 2: it holds as the backbone, the forest included at R
45000; the removal of lines decides; the criterion of the removal is the
criterion of the stop; the forest and the red side want different costs of
a line); and the rows that 7e.1 takes up (row 7e.1 of `ROADMAP.md`): 7b.1,
7b.4, 7b.6 (the approach to the tellurics), 7c.4e (the chain of atomic
recipes, F170), 7c.4f, 7c.4g, 7c.5, 7c.6, 7c.7, 7c.8, 7b.5, 7d.3-7d.5.

*Decisions in force that the design keeps.*
1. The comparison of hypotheses on the same pixels by SpIC_H, the evidence
   of 7c.4d-quater deciding only the near-ties, |ΔSpIC_H| <= T, T
   provisionally 2, to be measured again on the twins with the calibration
   of F164 (Guido, 30 November 2026, decision 1 of the closing of 7c).
2. *The stop of a window* (Guido, 4 December 2026, after section 2.6): one
   criterion is proposed, whose cost of a line depends on a prior on the
   density of the lines, dN/dz from the literature, varying along the
   spectrum; its link with F182 (the priors of the evidence) is stated.
   The stop by the kind of window (BIC outside the forest, SpIC_H in it,
   measured in 7e.0-bis) is the reference and the fallback. The two rules
   are compared in the first prototype of step 1, at the checkpoint with
   Guido, with no new experiment before it (section 5.3).
3. b <= 60 km/s for the free lines of step 1 (section 2.6, point 4).
4. A rule for the paths that cycle on telluric residuals (section 2.5;
   section 5.2 here).
5. F29: the scale of the errors checked before any stop (sections 1.4,
   2.4; section 4.2 here).
6. The common decisions with 7b (`design/identification.md`, "Common
   decisions with 7b"): one vocabulary of the regions; the column
   `telluric`, the model transmission, written or imported, read by the
   identification and the fit.
7. The chain of 7c.4e: (a) the state between the atomic steps in the
   structure of 7c.3 (the `Identification` of the metadata, in the
   archive); (b) the model is that of the joint recipe; (d) the names of
   the recipes decided by Guido at the reading (section 5.7 proposes
   them); (e) the procedure of the expert, organic and global.
8. The benchmark in development (block 7e, "Benchmark in development"):
   the development set of 7a.1-bis for a PR, the full benchmark at the
   milestones.

## 4. Chapter 1: the likelihood and the emission components

### 4.1 The model

The model of the flux of the whole spectrum:

    M(lambda) = LSF @ [ C(lambda) * T(lambda) * exp(-tau_abs(lambda)) ] + Z(lambda)

- C, the emission: the continuum and the emission lines (4.3, 4.4);
- T, the telluric transmission (4.7): the column `telluric` when the
  data bring it, otherwise a model; 1 where there is none;
- tau_abs, the astrophysical optical depth: the Voigt components (free
  lines, then systems: chapter 2), the damped H I (4.5), the BAL troughs
  (4.6), the Lyman limit of an optically thick system (4.5);
- LSF, the line spread function of the spectrum (the exact convolution of
  #526, the tabulated LSF of 7d.8 when there is one), applied to the
  product: the tellurics and the astrophysical lines are convolved
  together, as in 7e.0;
- Z, a zero level, free only in a window that has saturated pixels (the
  cores of DLAs, the black troughs of the forest at z > 4): the residual
  of the sky subtraction, which a fixed zero turns into a bias of the
  columns of the saturated lines. A constant per window, with a Gaussian
  prior of width the error of the pixels in the trough; where no pixel is
  saturated it is frozen at 0 (a parameter with no pixel, as the O2 depth
  of 7e.0, is frozen, not left to wander).

The likelihood is Gaussian on the pixels with the error spectrum dy
scaled by one factor s per spectrum (4.2); the masked pixels (bad pixels,
the gaps of the orders) are out of it. Every fit is of all the parameters
of a window together, with the analytic Jacobian of 7c.4d-bis and the
linear columns of the continuum (as in 7e.0); the uncertainties of the
lines include those of the continuum, because the coefficients of the
spline are in the same Jacobian (7b.4: the continuum marginalised in the
Laplace sense, no separate propagation).

### 4.2 The errors (F29)

Sections 1.4 and 2.4: with the errors 20 per cent low a red window keeps
+10 to +31 lines under SpIC_H, +1 under BIC where the model fits and +30
in the H2O window; any criterion that counts chi2 against a cost leans on
the scale of dy, and the prior on the density of section 5.3 does too
(its cost of a line is in the units of chi2). So the scale is measured
before the first stop, in two moves:

1. *Before step 1*, from the data alone: the robust scatter of the
   differences of adjacent pixels of the flux over dy, MAD / 0.6745 /
   sqrt(2), on the red side outside the telluric bands, in windows where
   the starting continuum sees no absorption. Insensitive to the shape of
   the continuum and to broad features. Its value is s_0. A spectrum
   rebinned with correlated pixels gives a s_0 below the true scale (the
   differences of correlated pixels are smaller): the same measure on
   pixels two and three apart gives the correlation length, and with it
   the effective number of pixels of F164.
2. *After step 1 on the red side*: the chi2 / N of the pixels where the
   model is within 1 per cent of the continuum (unabsorbed, not telluric),
   s_1^2. It checks s_0 with the model in place.

*Decided* (Guido, 4 December 2026, at the reading): if s_1 differs from 1 by more than its statistical scatter
(sqrt(2/N)) plus 5 per cent, the criterion of the stop uses dy * s_1, and
the result and the log say so (`error_scale`, with s_0 and s_1); the
data are not changed. The errors of the fitted parameters are already
scaled by sqrt(chi2_nu) (F29, phase 1-bis, #534). This changes the
numbers of the stop on a spectrum whose dy is off; Guido chose it over
measuring s and only reporting it (section 7.1). In the forest there is no unabsorbed pixel: it uses the s of
the red side (one per spectrum; a spectrum stitched from arms with their
own error spectra has one s per arm).

### 4.3 The continuum

*One global spline.* C is a cubic B-spline in velocity over the whole
spectrum, its knots denser where the emission changes fast: every 2000
km/s on the red side, every 4000 km/s in the forest (the forest wants a
stiff continuum: 2000 km/s was worse in section 1.3), every 1000 km/s
within one FWHM of an emission line (section 1.2: on the NV emission
+0.15 per cent with 1000 km/s against +0.53 with 2000; with the removal
under BIC the outlier was gone anyway, section 2.2, so the denser knots
are a safety, not a need shown). The windows of the fits (5.2) free the
coefficients whose support touches them and freeze the others: the
continuum is continuous across the windows by construction, and its free
edges, which made the edges of a lone window off by up to 10 per cent
(section 1.1), are gone.

*The emission lines as components* (the alternative): Gaussians (or a
template) for Ly-a, NV, SiIV+OIV], CIV, CIII], MgII on top of a smoother
spline. Their parameters give z_em (4.4), and they are what a PCA of the
continuum predicts. Proposed for the first prototype: the denser knots
(simple, measured); the emission lines as components when z_em (7b.3) and
the forest prior (below) need them.

*The prior in the forest.* Measured: at R 45000 the forest at z 4 fixes
its own continuum without a prior (-1.6 / +0.3 per cent, scatter 2.4 /
0.4, section 1.3; under SpIC_H with the removal -1.75 / +0.37, one window
+5.4 at S/N 100, section 2.3); at R 8900 and in windows with few spikes
it does not (scatter 3.7-5.8, -5.5 in the third window), and the prior on
the mean transmission of one window harms (+15.9 per cent on one mock at R
8900: its scatter between windows is 13 per cent, and it is offset from
the mocks, F187). A prior on the continuum of the forest must constrain
its *shape* over many windows, not its level in one. Proposed, in order:
1. *The global spline itself*: the coefficients shared across windows
   already tie a window with few spikes to its neighbours; measured first,
   with no other prior (the cheapest, and it may be enough at R 45000).
2. *The mean transmission over the whole forest*, not per window: one
   residual (mean of y / C over all the forest pixels - F(z)) / sigma_F,
   with sigma_F the scatter of the mean over the length of the forest
   (about 13 per cent / sqrt(number of independent windows), a few per
   cent over a forest of 13 windows); F(z) from the literature (FG08 or
   Becker et al. 2013, the value to take from the paper; the slope with z
   free), not from the mocks (F187).
3. *The extrapolation from the red side*: a power law (with the emission
   lines) fitted to the red side and continued under the forest, or a PCA
   prediction of the blue side from the red one, as a Gaussian prior on
   the coefficients of the spline of the forest with the error of the
   prediction (from the paper of the PCA chosen). Needs realistic continua
   (the mocks have a power law with Gaussians: 7a.1-bis) to be measured.
   A candidate predictor besides a PCA: the autoencoder of Pistis et al.
   (2025, A&A 698, A292, arXiv:2505.10976; weights on Zenodo,
   doi:10.5281/zenodo.24500565), trained on WEAVE-like mocks whose continua
   are drawn from the BOSS PCA of Paris et al., fine-tuned on DESI DR1
   (PILOT, arXiv:2612.11632, read on 10 December 2026). What that paper
   gives of it: input the flux normalised at 1450 A in the rest frame;
   the error of the continuum level against a reference, eps, from 3 per
   cent at S/N 0.5 per pixel to 0.5 per cent above S/N 13; on the stack of
   DESI a median bias of 0.3 per cent, with peaks on the emission lines.
   Whether that eps holds in the forest, at z 4 and on spectra
   resampled from R 45000, is not said there (the paper of 2025 not read:
   arXiv not reachable from the session). A continuum is smooth, so a
   predictor trained at R 5000 transfers to UVES better than a line
   detector does; it would be an optional extra (a trained network is a
   heavy dependency), measured on the twins and the development spectra,
   not on our mocks (a power law is what it predicts trivially).
The prior is an option of the model with its sources, off by default
until a measure shows it helps where the data do not hold the continuum
(R 8900, low S/N). Item 2 measured in PR 7e.2-bis (section 10): not enough (its
sigma is the size of the bias, it acts on the level and the error is in
the shape, and the literature F(z) is 2-15 per cent off the mocks, F192).
Item 3 *as a trained predictor* (a PCA, the autoencoder) is not pursued
(Guido, 22 December 2026): the training it needs is not feasible at high
resolution, the primary target of Astrocook. The shape comes instead from
a template, section 14.

*The starting continuum* (7b.2, reduced): only to seed step 1. The spline
fitted to the flux with an asymmetric clipping (below 2 sigma, above 3
sigma: section 1.1), the telluric model fitted with it; in the forest the
extrapolation of the red side (item 3 above) or the clipped spline,
whichever is above the other. Not `estimate_auto`, whose one-sided bias
makes false regions (F168) and seeds; `estimate_auto` stays as a recipe
for who does not want the whole model (7b.2) and for the replay of the
logs. F53, F56, F60 (the forest continuum of `estimate_auto`): their cure
is the joint fit; they stay open for `estimate_auto` until the default
changes (7b.5, section 5.8).

*The uncertainty* (7b.4): the covariance of the coefficients of the spline
from the joint fit, as a band of the continuum (the column `cont` and its
error, a new column `dcont`), and in the errors of the lines through the
joint Jacobian.

### 4.4 z_em (F153, 7b.3)

z_em sets where the zones of the spectrum begin (the forest, the Ly-b
region, the proximity zone), and through them the prior on the density of
the lines (5.3). An estimator as a recipe (7b.3, standing alone): from the
emission lines that are least shifted (the low ionisation lines, MgII,
CIII] where covered; Ly-a and CIV are blueshifted and absorbed), and from
the onset of the forest (the reddest wavelength where the density of the
fitted lines of step 1 jumps). Its uncertainty sigma_z_em is part of the
result; the zones of 5.3 change over +-2 sigma_z_em as a smooth ramp, not
a step. In the model z_em is not a parameter of the likelihood (unless
the emission lines are components, 4.3): it is fixed from the recipe, and
the user can set it.

### 4.5 DLAs, sub-DLAs and Lyman-limit systems

Components of the model, not masks. A damped H I (log N >= 19, with its
wings over thousands of km/s) is a Voigt component like the others, but
its wings are degenerate with the continuum: a spline with knots inside
the wings follows them. Proposed:
- *Found first* (a preliminary step, before step 1, as a recipe): the
  saturated troughs wider than a few hundred km/s, which no free line
  with b <= 60 km/s makes, seeded by a matched filter with the damped profile
  (log N 19, 20, 21), confirmed by the fit of the trough and its wings
  with the zero level free (4.1), and by the Ly-b and the low ions at the
  same z when covered (the low ions give z to a few km/s: their sweep is
  step 2 of the expert, 5.5).
- *The continuum across it*: no knots inside the core and the wings (the
  span where the wing absorbs more than 1 per cent), the spline
  interpolating across with its stiffness, and the prior on the shape of
  4.3 (item 3) when the DLA is in the forest.
- *The forest on top of it*: the free lines of step 1 are fitted on the
  wings as anywhere else (the transmission of the DLA times that of the
  forest), and in the core nothing (the model is zero; no line is added
  where the model is below 5 per cent of the continuum, as in 7e.0).
- *Lyman-limit systems* (log N 17-19): the continuum optical depth below
  91.2 (1 + z) nm, tau = N sigma_LL (lambda / 91.2 (1 + z))^3, a component
  of the system's H I; needed for the Ly-b forest of the quasars at z >
  4, not for the first prototype.
- The cap `max_logN` = 19 of the forest fits (7d.5) is then a property of
  the free lines (a free line above 19 is a DLA to be found by the
  preliminary step, and is flagged), not of the model.
The damped H I with its wings is the case where the mocks (7a.1-bis: DLAs
with their metals) and the SQUAD catalogue of DLAs (7a.4) measure it.

### 4.6 BALs

The troughs of a BAL are not Voigt components: smooth, wide (thousands of
km/s), partially covering. Proposed, in two levels:
1. *For the first prototypes, a region*: the troughs found by the
   classical criterion (absorption below 0.9 of the continuum over more
   than 2000 km/s, the "balnicity" of Weymann et al. 1991, from 3000 km/s
   blueward of the emission), marked `bal` in the vocabulary of the
   regions, the continuum across them as across a DLA (no knots inside),
   and the free lines of step 1 not added inside (they would fit the
   trough with tens of lines). The identification does not anchor a
   system there (a region it reads, as decided with 7b).
2. *Later, a component*: an optical depth tau_BAL(v) as a spline with
   knots every 500-1000 km/s in the region, positive, under the narrow
   lines (which are then fitted on top of it). The degeneracy with the
   continuum is the same as that of the wings of a DLA, and it is broken
   the same way (no continuum knots in the region).
BALs are in the grid `robustness` (case `bal`); they were out of 7e.0.

### 4.7 The tellurics (7b.6, 7c.5: the approach decided here)

What was measured (section 1.2): a template split into O2 and H2O, a depth
each and one shift, fitted with everything, takes the lines on the
tellurics from 32 to 2 (S/N 30) and 209 to 13 (S/N 100), the O2 depth
within a few per cent and the shift within 0.3 km/s; the H2O depth not
(three windows of six off), and the paths that cycle in 7e.0-bis are on
the H2O residuals. All on an exact template and one exposure. A combined
spectrum is not a template times a depth (block 7e, "Tellurics in a
combined spectrum", Cristiani): each exposure has its own barycentric
shift and depth, and the clipping of the combination makes the combined
absorption not a true sum. Guido: a usable model, not a physical one.

Proposed, three layers, each used when the data allow it:
1. *A correction made before the combination* (Molecfit per exposure, or
   the pipeline): the flux comes corrected and the column `telluric` holds
   the transmission (phase 7-ter, T1-T4). Then T is that column, and only
   layer 3 is fitted, for the residuals of the correction.
2. *The template model* (7b.6, in-house): the transmission of the SkyCalc
   templates per molecule (O2, H2O, and the minor ones where they matter),
   a depth per molecule and a shift per exposure group, at the resolution
   of the spectrum; for a combined spectrum, the sum over the exposures of
   the template shifted by the barycentric correction of each (from the
   headers when they are there; the keyword depends on the pipeline) with
   their weights of the combination, only the depths free (the two levels
   of the proposal of phase 7-ter: the tellurics global, fitted on the
   regions without absorbers, then fixed in the windows with a free scale
   at most). The parameters with no pixel frozen.
3. *Telluric nuisance components* (Guido and Cristiani): on top of 1 or 2,
   components that are not Voigt (a Gaussian in optical depth, of width
   not below the instrumental one), allowed only at the positions of the
   lines of the template within the range of the barycentric shifts of the
   exposures (plus the instrumental FWHM), with a depth loosely tied to the
   template line times the depth of its molecule (a log-normal prior,
   width to be set in the prototype). They take the telluric residuals
   that layer 2 leaves (the clipping, the shape of the H2O lines). In the
   prior on the density of 5.3 they have their own density (that of the
   lines of the template), so on a telluric pixel a residual is cheaper as
   a nuisance component than as a free astrophysical line, and the
   evidence decides between the two only when they are close (|Δ| <= T).
What follows for the absorption:
- An astrophysical component that overlaps a telluric line (1 - T > 0.05
  within +-2 max(b, b_inst)) is flagged `telluric_overlap` (7d.2, exists)
  and its errors are not trusted.
- No metal hypothesis is anchored on telluric pixels (F172): a doublet of
  step 1 of the expert whose two lines are both on telluric pixels is not a
  candidate unless it beats the telluric explanation (the nuisance
  components) by more than T; one line on a telluric is allowed (the other
  anchors it). This closes F54 and F172 by construction, to be measured.
- Molecfit itself stays an external option (layer 1); the in-house model
  is layer 2, the recipe of 7b.6 (it writes the column `telluric`, so the
  other recipes read it the same way).

### 4.8 The regions

The vocabulary decided with 7b (`design/identification.md`, "Common
decisions with 7b"), with the zones of 5.3 added: the *zones* of the
spectrum by z_em (red side, Ly-a forest, Ly-b region and below, proximity
zone, beyond the emission), which set the prior on the density; and the
*regions* of the model (`dla`, `bal`, `telluric`, and from chapter 2
`metal`, `forest` assumed or identified, `unidentified`). Chapter 1 writes
the zones, `dla`, `bal` and the column `telluric`; chapter 2 writes the
rest, in the structure of 7c.3 and in `abs_ids`.

## 5. Chapter 2: the absorption

### 5.1 The flow

0. *The preliminaries* (chapter 1): the scale of the errors s_0 (4.2);
   z_em (4.4); the DLAs and the BAL regions (4.5, 4.6); the global
   telluric model on the regions without absorbers (4.7, layer 2); the
   starting continuum (4.3).
1. *Step 1, the first pass* (5.2): the continuum, the free lines and the
   telluric residuals together, window by window, the red side first
   (it gives s_1, the systems, the extrapolation of the continuum), then
   the forest from the Ly-a emission blueward; the stop by the criterion of
   5.3.
2. *Step 2, the candidate systems* from the fitted lines, by the eight
   steps of the expert (5.5), each a comparison of hypotheses on the same
   pixels (5.4).
3. *Step 3, the fit with the identifications* (5.6): each system accepted
   replaces its free lines, the windows refitted, the moves of step 1 run
   again on the residuals (components added to the systems, F58, F118).
   Steps 2 and 3 alternate until no identification changes (at most two
   rounds in the first prototype, the number measured).

### 5.2 Step 1, the first pass

As 7e.0-bis (section 2.1), with what it taught:
- *The windows*: 8000 km/s on the red side, 6000 km/s in the forest, with
  an overlap of 2000 km/s (one interval of the knots of the red side; more
  than the reach of a line, +-(3 FWHM + 5 b)); a line belongs to the
  window whose core (the window less half the overlap at each side) holds
  its centre; the lines of the overlap are free in both windows, and the
  next window starts from the solution of the previous one (warm start).
  The local fits are those of the evaluation window of 7c.4a, the lines
  outside it frozen components of the model. The cost (section 2.5: a
  spectrum at z_em 4.5 in 39 minutes at S/N 100 on one core) is about
  right; the windows of the forest are independent once the red side is
  done, and run in parallel.
- *The moves*, at each step after the fit of the window: (a) every line
  tested for its removal (taken out, its neighbours refitted on the pixels
  they reach, kept out if the criterion improves), the seeds included;
  (b) lines added at the peaks of absorption above 2 sigma (one per step
  on the red side, up to five in the forest); (c) the line that absorbs
  most at a peak of excess above 4 sigma split in two; no line where the
  model is below 5 per cent of the continuum; a line whose column falls to
  its lower bound dropped.
- *b <= 60 km/s* for the free lines (section 2.6, point 4: a FWHM of 100
  km/s, a twentieth of the knots of the red side; above 99 per cent of the
  b of the forest of the mocks and every b of their metals; it removes the
  broad lines that do the work of the continuum and loses no true line).
  The purpose written next to the bound in the code (`CLAUDE.md`,
  heuristics). Broader absorption is a component of chapter 1 (the wings
  of a DLA, a BAL, the continuum), not a free line; a real H I broader
  than 60 km/s (rare at z > 2) is fitted as two, and step 3 may join them.
- *The cycles on telluric residuals* (section 2.5: 10 of 120 paths at the
  cap of 40 steps, a line added and another removed in turn, each step a
  gain of a few tenths). Proposed rule, three parts: (1) on a pixel with
  1 - T > 0.05 a residual is offered first to the telluric nuisance
  components (4.7, layer 3), and a free line is added there only if it
  beats the nuisance component by more than T (2); (2) the tabu of 7e.0-bis
  extended: a position (two instrumental FWHM) where a line has been added
  and removed is closed for the rest of the path, whatever line removed it;
  (3) the path ends when the criterion has improved by less than T over
  the last three steps (a gain below T is a tie, not evidence: the same
  threshold as the near-ties of decision 1). The cap of steps stays as a
  guard, and a window that reaches it is reported (`cap_reached` in the
  result), not silent.
- *The errors*: the stop uses dy scaled as decided in 4.2.

### 5.3 The criterion of the stop: the cost of a line with a prior on the density

*The decision* (Guido, 4 December 2026): one criterion, whose cost of a
line depends on a prior on the density of the lines, dN/dz from the
literature, varying along the spectrum; the stop by the kind of window
(BIC outside the forest, SpIC_H in it, section 2.6) as the reference and
the fallback; the two compared in the first prototype of step 1, at the
checkpoint with Guido, with no new experiment before it.

*The form.* The Laplace evidence of a model with n free lines, the lines a
Poisson process along the spectrum with intensity lambda(v, log N) (lines
per km/s per dex), is, up to terms that do not depend on the lines,

    -2 ln Z = chi2_min + sum over the lines of c_i,
    c_i = -2 ln[ lambda(v_i, log N_i) g(b_i) ] - ln det(2 pi Sigma_i)

with g the prior of b and Sigma_i the posterior covariance of the three
parameters of line i (from the Jacobian, 7c.4d-quater; the continuum
coefficients share one term that does not change with n). So the cost of
a line is its Occam factor (the volume its parameters are fixed to, against
the prior) plus the prior improbability of a line *there*: -2 ln of the
expected number of lines within its posterior width. A line in the forest
at z 4, where one is expected every few tens of km/s, costs little; a line
on the red side, where the metals give one per several thousand km/s,
costs a lot. This is the reading of section 2.6 made into a rule: BIC and
SpIC_H differ by an implicit density, and each works where its implicit
density resembles the true one.

*An order of magnitude* (from the populations of `fitting/evidence.py`,
not measured): the H I at z 4.07 above log N 12.5 (Kim et al. 2002, beta
1.5) about 1250 lines per unit z, 0.021 per km/s; the red side at 720 nm
(CIV, SiIV, MgII of the populations, above log N 12.5 and 12) about 2.5e-4
per km/s, 85 times fewer. With a posterior width of the position of 2
km/s, the term of the position is 4.5 in the forest and 13.4 on the red
side; the Occam terms of log N and b add the same few units to both. So
the forest costs about 10 and the red side about 20 per weak line, which
brackets the 9-12 of SpIC_H and the 24 of BIC on a red window (section
2.6): the form gives the right order where each of the two works, from
the literature and not from the mocks. The cost depends on ln lambda: a
density off by a factor 2 moves it by 1.4, less than T; the prior need not
be precise, only of the right order along the spectrum.

*The density along the spectrum.* lambda at an observed wavelength is the
sum over the species that can be there, each at its own z = lambda_obs /
lambda_s - 1, of its incidence (`Population.log_rate`, with its f(N)) times
dz/dv = (1 + z) / c:
- the red side: the metals (CIV, SiIV, MgII, and the others at the rate
  of the placeholder of `evidence.py`), and the unidentified lines at a
  rate measured on the spectrum itself (`region_rates`; a free parameter of
  the prototype, so that what is not in the literature is not forced);
- the Ly-a forest: the H I (Ly-a) plus the metals;
- the Ly-b region and below: the H I Ly-a at its z, plus the Ly-b (and
  higher orders) of the H I at the z where they fall, plus the metals;
- the proximity zone: the H I density lowered towards z_em (the proximity
  effect), a ramp over a length from the literature, its form a parameter;
- the telluric lines: the density of the lines of the template within the
  shifts of the exposures, for the nuisance components only (4.7);
- the edges of the zones smoothed over +-2 sigma_z_em (4.4).
The species of a free line is not known in step 1: the density is a
function of where the line is and of its strength, not of a species. The
f(N) of each species is converted to the column of a Ly-a with the same
optical depth (N_Lya = N_s f_s lambda_s / (f_Lya lambda_Lya)), so that the
prior is on the strength of the free line as it is fitted (each line a Ly-a
at its own z, as in 7e.0). The b prior of a free line is the mixture of
the b of the forest and of the metals (`B_FOREST`, `B_METAL`) weighted by
their share of the density there.

*What it covers that the stop by window does not*: the sparse forest at
low z (the density of the H I falls as (1 + z)^2.47: at z 2 about a quarter
of that at z 4), the Ly-b region (two densities summed), the proximity zone, the
DLAs (their wings have the forest on top), the metals inside the forest
(their density adds to the H I), the edges between zones. The fallback
has to choose a side at each of these.

*Its link with F182* (stated, as decided). The densities are the
incidences of the populations of `evidence.py`, the same as the priors of
the evidence that decides the near-ties of decision 1: one source of the
populations, one place to verify them. So F182 (the values marked "to
verify", the H I incidence of Kim et al. 2002 against Kim, Cristiani &
D'Odorico 2001, the slopes of CIV and MgII, the SiIV, the placeholder of
the other metals) now touches the stop of every window, not only the ties;
and the incidence of the H I is calibrated on 1.5 < z < 4, extrapolated to
the forest at z 4-5 of the benchmark. Before the checkpoint: the values
verified on the articles (a session that reaches arXiv), the extrapolation
stated. Two facts limit what the mocks can say: they are built from
similar literature (an optimistic test: the density of the prior and that
of the mocks agree by construction where both come from Kim et al.), and
their forest at z 4 is off (F187, 7a.1-bis); the twins and the real
spectra (7a.3, 7a.4, F164) are the measure that the mocks cannot be.

*The comparison at the checkpoint* (no experiment before it; in the first
prototype of step 1, section 6). Each rule on its own path (section 2.4:
the criterion of the stop is that of the removal, so two paths, not two
rules on one path): the density criterion, and the fallback (BIC on the
red side, SpIC_H in the forest, the zones of 5.3 deciding which). Measured
on the development set of 7a.1-bis and on the nine windows of sections 1-2
(the comparison with 7e.0-bis): the spurious lines of the red side at a
completeness >= 0.9 (the threshold 5 per cent, met by BIC); the continuum
of the forest (bias and scatter, the -5.5 per cent of BIC at S/N 30
against the -1.75 of SpIC_H); the chi2_nu band; the errors off by +-20 per
cent, each its own path; and the cases that only the density rule covers
(the Ly-b region, a DLA in the forest, the proximity zone, the forest at z
2-3). Guido chooses at the checkpoint; the rule not chosen stays as an
option of the recipe, for comparison.

*What the form does not settle*: the term ln det Sigma_i of a line in a
blend is ill-defined when two lines are degenerate (their posterior is a
ridge); the weak curvature of `evidence.py` (`WEAK_WIDTHS`) bounds it, and
the prototype must check that the cost of a line of a blend is not driven
by it. And the evidence leans on the scale of the errors like any chi2
rule (4.2).

### 5.4 The comparison of hypotheses, and where each criterion acts

Two kinds of decisions, two criteria:
- *How many lines* (the moves of step 1, and the components added from the
  residuals in step 3): the criterion of the stop (5.3).
- *Which explanation of the same absorption* (two Ly-a or a CIV doublet; a
  free line or the SiII of a known system; a telluric or an astrophysical
  line; one system or two): the comparison of hypotheses on the same
  pixels, by SpIC_H, the evidence of 7c.4d-quater on the near-ties
  (|ΔSpIC_H| <= T), as decided on 30 November 2026.
A constrained system has fewer parameters than its free lines with the
same chi2, so both criteria prefer it (the problem of the same chi2 of 7c,
"What the prototype taught", solved by the flow: the comparison is now
against the fitted free lines of a model that explains the spectrum, not
against an under-modelled background).

A remark for Guido, not a proposal: if the density criterion is chosen at
the checkpoint, the comparison of hypotheses can use the same form (the
evidence with the incidences of the species is what decides the ties
already), and SpIC_H plus the evidence on the ties becomes a special case
of one evidence. Not proposed now: decision 1 of 30 November 2026 holds,
and the question belongs to the checkpoint (section 7, question 2).

### 5.5 The eight steps of the expert, on the fitted lines

The steps of row 7c.4e (e), each an atomic recipe of the chain (5.7),
reading and writing the structure of 7c.3. The input of each is the fitted
lines of step 1 (with their z, log N, b and errors from the joint
Jacobian), not the regions of `abs_mask`.

*Outside the forest:*
1. *The doublets found and fitted.* A pair of fitted lines whose
   wavelengths have the ratio of a doublet (CIV, SiIV, MgII, NV, and the
   standard multiplets of #455: SiII, FeII, ... as soon as two lines are
   there) within 3 sigma of their errors of z, with a cap on those errors
   (section 1.7, point 7: 7363 false pairs in one window of B where the
   errors were huge; decided: sigma_v <= 5 km/s, section 7.1). For a
   pair of the same ion the free lines also say more than their positions:
   the two columns converted by f lambda must agree, and the two b must
   agree, within the errors (a test of three numbers, stronger than the R^2
   of F93, which it replaces for the fitted lines). The doublets are
   grouped into velocity structures (the components of one system within a
   few hundred km/s, F170: the structures compared, not single components),
   and each structure becomes one hypothesis per phase (7c.4f, F174
   direction 1): the high ions (CIV, SiIV, NV) with one kinematics (z
   linked, b linked or by the mass), and likewise the low ions. The
   hypothesis is compared with the free lines it replaces (5.4); the
   accepted one replaces them in the model (step 3).
2. *The isolated lines correlated with the doublets found.* At the z of
   each accepted system, the ions with single lines (CII 1334, SiII 1260 and
   1526, OI 1302, AlII 1670, FeII 2382 and 2600, ...): the sweep of the
   anchored systems (`hypotheses_sweep.py`), now joint per phase (the low
   ions with one kinematics, 7c.4f) and with the prior `at_system` of
   `evidence.py`; a single line at the known z against the free line it
   replaces is a near-tie by construction (the same model, F174), decided
   by the evidence, with T as decided (no `SWEEP_TIE`).

*In the Ly-a forest:*
3. *Everything fitted as Ly-a*, which step 1 already did. The lines too
   narrow for an H I (at R >= 45000, b below about 12 km/s: the width as a
   filter of candidates, `validate_widths.py`, decision 2 of 30 November
   2026, not a prior of the decision) are marked as candidates for steps 4
   and 5, not removed: they stay Ly-a until a metal explains them better.
   At R 8900 the width does not separate (section 3.6 of
   `design/identification.md`), and the steps run on the positions alone.
4. *The narrow lines left, correlated with the doublets found*: the metals
   of the systems of step 1 that fall in the forest (the CIV of a system
   whose SiIV is on the red side, the SiIV 1393 under the forest), and new
   doublets with both lines among the narrow ones (step 1 of the expert in
   the forest, with the density of the H I as the background of the chance
   coincidence: the evidence of 5.4).
5. *At the redshifts of the strongest systems* (the H I with log N above
   about 15, from the depth of their Ly-a and their Ly-b, and the DLAs):
   the lines that a metal of that system would have and that step 1
   fitted as Ly-a (CIII 977, SiIII 1206, SiII 1193 and 1190, CII 1036, OVI
   1031 and 1037, NII, ...), each a hypothesis against the free line, joint
   per phase as in 2. The sweep `"HI"` of 7c.4d (the H I of the metal
   systems, purity 0.96) is the other direction of the same step: the H I
   at the z of a metal system.

*In the rest of the forest (the Ly-b region and below):*
6. *The Ly-b of each Ly-a* added in its range of redshifts (the model, not
   a hypothesis: an H I fitted in the Ly-a forest has its Ly-b where it
   has), with the same z, N, b; the absorption that is left filled with
   other Ly-a (the free lines of step 1 in the Ly-b region, now fitted
   with the Ly-b of the Ly-a forest in the model).
7. *Step 6 extended to as many Lyman transitions as possible* (Ly-g, Ly-d,
   ... down to the limit or the Lyman-limit break of 4.5), order by order,
   each order a refit of the windows it touches; the higher orders are in
   the model of the forest (revising decision 7 of
   `design/identification.md`, as row 7c.4e says).
8. *The narrow lines removed and compared with the strongest systems*, as
   in 3-5 for the Ly-a forest.

The order of the steps is that of the expert: the red side gives the
systems, the systems give the lines to look for in the forest, the Ly-a
forest gives the Lyman series of the Ly-b region. Each step reads the
model left by the previous ones, so the decisions are made against a
background that is already a model of the whole spectrum (the failure of
the local comparison of 7c).

### 5.6 Step 3: the fit with the identifications

Each accepted hypothesis replaces its free lines with a constrained system
(the structure of 7c.3 records which free lines it replaced, with the
score). Then the windows touched are refitted (all the parameters, the
bounds of the pipelines, the flags of 7d), and the moves of step 1 run
again on the residuals, now adding components *to the systems* where a
residual is at a line of a system (the kinematics of the system: a
component added to the CIV is added to its SiIV too, linked) and free
lines elsewhere, under the criterion of 5.3. This is what 7d.3-7d.5 asked
of `optimize_system` and `doublets_auto`, in the model rather than in a
pipeline:
- F58 (components from the residuals) and F176 (the hidden saturation at
  R 8900: a saturated blend fitted by one broad component, the remedy "the
  decomposition where the data and the model disagree"): the split move
  of step 1 on a component of a system whose two lines disagree, measured
  by the flag `hidden_saturation` (7d.6);
- F118 (a misfit spread over many pixels): the criterion sees the chi2 of
  every pixel of the window, not the deepest residual;
- F148 (the window on one line of a multiplet): the model holds every line
  of a system by construction, and its window is the union of their
  windows;
- F149 (fits that do not converge): a move whose fit does not converge is
  rejected with the reason in the result (as B9), and the path goes on
  from the previous solution;
- F121 (the acceptance of an ion): the comparison of 5.4, and no ion kept
  at a bound of the fit (as 7-quater).
The coefficients of the continuum are among the parameters refitted (22
December 2026, after section 13.6): the identifications, the Lyman series
above all (7e.7: the Ly-a and Ly-b of one absorber must agree), constrain
the continuum of the forest more than the free lines of step 1 do.
The current recipes (`optimize_system`, `doublets_auto`, `metals_auto`)
are kept as they are, for the replay of the logs and for who wants them.

### 5.7 The chain of atomic recipes (7c.4e)

Each step of 5.1 and 5.5 is an atomic recipe, exposed in the GUI and over
MCP, logged; the state between them is the structure of 7c.3 (the
`Identification` in the metadata, in the archive), so a chain replays from
the log, undoes with the history, and an agent can stop halfway and
resume (decision (a) of 7c.4e). The joint recipe is the chain run with its
defaults. Names proposed and accepted by Guido at the reading (decision
(d) of 7c.4e; section 7.1):

| recipe | step | what it does |
|---|---|---|
| `flux.estimate_error_scale` | 0 (4.2) | s_0 and the correlation of the pixels; with a model, s_1 |
| `edit.estimate_z_em` | 0 (4.4, 7b.3) | z_em and its error from the emission lines and the onset of the forest |
| `absorbers.find_damped` | 0 (4.5) | the DLAs (and sub-DLAs), fitted with their wings and the zero level |
| `continuum.find_bal` | 0 (4.6) | the BAL regions |
| `continuum.fit_tellurics` | 0 (4.7, 7b.6) | the template model, the column `telluric` |
| `absorbers.first_pass` | 1 (5.2) | the continuum, the free lines and the telluric residuals, window by window, with the criterion of 5.3 |
| `absorbers.find_systems` | 2: 1, 4 | the doublets and multiplets from the fitted lines, joint per phase |
| `absorbers.sweep_systems` | 2: 2, 5, 8 | the ions (and the H I) at the z of the known systems |
| `absorbers.add_lyman_series` | 2: 6, 7 | the Lyman orders of the H I in the model |
| `absorbers.refine_model` | 3 (5.6) | the refit with the identifications and the components from the residuals |
| `absorbers.accept_alternative` | any | another alternative of a group accepted (7c.4e, requirement 2) |
| `absorbers.model_auto` | all | the chain with its defaults |

`absorbers.evaluate_model` (7a.5) is the yardstick of an agent's own model
(requirement 3), extended to report the criterion of 5.3 next to AIC,
BIC and SpIC_H. The MCP descriptions present the two ways (the joint
recipe, the atomic recipes by hand), none preferred (requirement 4).
`identify_lines(method="hypotheses")` stays as the reference of 7c and an
option for the agents.

### 5.8 The outputs, the GUI, the default

- *The outputs* (7c.6, F119, F112): the result of each recipe of the chain
  carries what it accepted, its alternatives with their scores (SpIC_H,
  the evidence where it decided), the dropped ones with the reason, the
  path of step 1 (the lines added, removed, split, with the criterion at
  each step), the error scale, the windows at the cap; read from the
  structure of 7c.3 (the uuids checked against the system list, a stale
  one reported as such).
- *The GUI* (7c.7): the alternatives and their credibility in the
  Identifications window and in the System Inspector (from the edges of the
  structure); the continuum with its band (`dcont`); the zones and the
  regions on the plot; the telluric model and the nuisance components as
  a layer of their own. Screenshots agreed with Guido.
- *The credibility* (F164): the weights of the alternatives, calibrated by
  the reliability diagram of 7c.4c on the mocks, then on the twins (7a.3).
- *The default* (7c.8, 7b.5): the chain becomes the default of the GUI
  pipeline, and the joint continuum the default continuum, only if the full
  benchmark on both grids and the development spectra show it better, by
  the criterion of "better" of section 11 of `design/identification.md`
  (completeness and purity per species, the pulls, the calibration, the
  continuum bias, the time); the release notes. `estimate_auto`,
  `doublets_auto` and the others stay, for the replay of the logs.
- *The measure in development*: each PR runs the development set of
  7a.1-bis with the numbers of its question; the full benchmark at the
  milestones (the end of a prototype, before a default changes, the
  closing). The truth map cached.

## 6. The prototypes of the block (a proposal for the planning conversation)

The planning conversation of block 7e writes the PRs; this is the
material, in the order the design implies, with the model and the
estimate as `CLAUDE.md` asks (the calibration of 6-quater: about 2 h for
a mechanical PR with tests and documentation, 2-4 h for a PR of
judgement; the prototypes longer).

| PR | content | depends on | model | estimate |
|---|---|---|---|---|
| 7a.1-bis | the realistic mocks and the development set (already in the plan) | — | Opus | 1 day |
| — | F182: the values of the priors verified on the articles (a session that reaches arXiv) | — | Opus | 2 h |
| 7e.2 | the prototype of step 1 in the package: the global spline, the windows with overlap, the error scale, the moves, b <= 60, the cycle rule, the two stop rules (5.3), on the red side and the Ly-a forest; measured on the development set and the windows of 7e.0 | 7a.1-bis, F182 | Opus | 2 days |
| — | *checkpoint with Guido*: the criterion of the stop chosen | 7e.2 | | |
| 7b.6 / 7e.3 | the telluric model (layer 2) and the nuisance components (layer 3), the column `telluric` | 7e.2 | Opus | 1-2 days |
| 7b.3 | z_em (stands alone) | — | Opus | half a day |
| 7e.4 | the DLAs (and the BAL regions) as parts of the model | 7e.2 | Opus | 1 day |
| 7e.5 | steps 1-2 of the expert (outside the forest), joint per phase (7c.4f); step 3 of the flow on them | 7e.2 | Opus | 1-2 days |
| 7e.6 | steps 3-5 (the Ly-a forest) | 7e.5 | Opus | 1 day |
| 7e.7 | steps 6-8 (the Lyman series, the Ly-b region) | 7e.6 | Opus | 1 day |
| 7e.8 | the outputs (7c.6) | 7e.5 | Sonnet | 2 h |
| 7e.9 | the GUI (7c.7), screenshots | 7e.8 | Opus | half a day |
| 7e.10 | the default (7c.8, 7b.5), the release notes, the full benchmark | all | Sonnet | 2 h |

The prior on the shape of the continuum of the forest (4.3, items 2-3)
goes into 7e.2 if the global spline alone is not enough at R 8900, or into
a PR of its own after 7a.1-bis brings realistic continua.

## 7. For Guido at the reading

The questions as they were put (the answers in 7.1):


1. *The two chapters as a whole*: the model of 4.1 (the zero level free
   only in the windows with saturated pixels), the global spline with the
   windows that free its local coefficients (4.3, 5.2), the three layers of
   the tellurics (4.7), the DLAs as components and the BALs first as
   regions (4.5, 4.6).
2. *The criterion* (5.3): the form (the Laplace evidence with a Poisson
   prior on the lines, the density from the incidences of `evidence.py`),
   its comparison with the fallback at the checkpoint, and whether the
   checkpoint also asks if the comparison of hypotheses moves to the same
   form (5.4, the remark).
3. *The errors* (4.2): the scale s_1 used by the stop when it is off by
   more than 5 per cent plus its scatter (it changes the numbers on a
   spectrum with a wrong dy), or only measured and reported.
4. *The cycle rule* (5.2): the gain per step below T as the end of a path,
   the tabu extended, the nuisance components first on telluric pixels.
5. *The test of the doublets from the fitted lines* (5.5, step 1): the cap
   on the error of the position (5 km/s, or half the FWHM) and the test of
   the columns and of b in place of the R^2.
6. *The names of the recipes* (5.7).
7. *The plan of section 6*, to the planning conversation of the block.

### 7.1 Decisions (Guido, 4 December 2026, at the reading)

Put to Guido as a questionnaire of twelve questions; every proposal of the
document accepted, the first option of each:
1. *The model* (4.1, 4.3): `LSF @ [C T exp(-tau)] + Z`, the zero level free
   only in the windows with saturated pixels, one global spline in velocity
   whose local coefficients the windows free: as written.
2. *The prior of the forest* (4.3): in the first prototype no prior beyond
   the global spline; then, only if R 8900 needs it, the mean transmission
   over the whole forest, and after it the extrapolation from the red side
   or a PCA.
3. *DLAs and BALs* (4.5, 4.6): the DLAs components found first, with no
   knots in their wings; the BALs regions for now, components (tau_BAL as a
   spline) later.
4. *The tellurics* (4.7; the approach of 7b.6): the three layers (the
   column `telluric`, the template per molecule summed over the barycentric
   shifts of the exposures, the nuisance components that are not Voigt),
   with the two rules (no doublet with both lines on telluric pixels unless
   it beats the telluric explanation by more than T; the flag
   `telluric_overlap`).
5. *The scale of the errors* (4.2, F29): used by the stop (dy * s_1 when
   s_1 is off by more than its scatter plus 5 per cent), reported as
   `error_scale` in the result and the log; the data unchanged.
6. *The criterion of the stop* (5.3): the Laplace evidence with a Poisson
   prior on the lines, the density from the incidences of `evidence.py` by
   zone, to the prototype 7e.2, compared with the fallback (BIC outside the
   forest, SpIC_H in it), each rule on its own path.
7. *F182*: the values marked "to verify" verified on the articles before
   7e.2, in a short session of its own that reaches arXiv.
8. *The comparison of hypotheses* (5.4): asked again at the checkpoint, if
   the density criterion is chosen there; until then decision 1 of 30
   November 2026 holds.
9. *The cycle rule* (5.2): all three parts (the nuisance components first
   on telluric pixels, the tabu extended, a gain below T over three steps
   ends a path), the cap of steps as a guard with `cap_reached`.
10. *The test of the doublets from the fitted lines* (5.5): the cap on the
    error of the position sigma_v <= 5 km/s, the columns (by f lambda) and
    the b of the two lines compared in place of the R^2.
11. *The names of the recipes* (5.7): as proposed.
12. *The plan of the block* (section 6): passed as it is to the planning
    conversation of block 7e.

## 8. The priors of the evidence verified on the articles (PR 7e.1-bis, F182)

Decision 7 of 7.1: the values of the populations of
`astrocook/fitting/evidence.py` marked "to verify" (PR #844 collected them
in a session without arXiv, as quoted by later papers) checked on the
articles, before 7e.2, because the incidences of the module are now the
density of the criterion of the stop (5.3) as well as the priors of the
near-ties. Read on arXiv (4 December 2026), the sources of the TeX and the
PDF; the pages are those of the arXiv PDF (the journal pages were not
reachable), with the section, table or equation. Only the populations were
checked: the form of the evidence is not in question here.

*No number of the module is changed by this PR* (`CLAUDE.md`: a change of
the numbers waits for Guido's agreement). Where a value is wrong, the
correction is proposed below (8.3), to be applied, with its tests, after
Guido's answer.

### 8.1 What was checked, value by value

| Value in `evidence.py` | Source checked (arXiv, page) | What the article says | Verdict |
|---|---|---|---|
| H I: dn/dz = 6.1 (1 + z)^2.47 above log N 13.64, 1.5 < z < 4 (`rate` 6.1 x 4^2.47 = 187 at z 3) | Kim, Carswell, Cristiani, D'Odorico & Giallongo 2002, MNRAS 335, 555 (astro-ph/0205237): abstract p. 1; Sect. 3.1, Table 3, p. 8 | dn/dz = 6.1 (1 + z)^(2.47 +- 0.18) for log N 13.64-17 (Table 3, the row of median log N 14.0); 1.5 < z < 4 | verified |
| ... against gamma 2.19 of Kim, Cristiani & D'Odorico 2001 | Kim, Cristiani & D'Odorico 2001, A&A 373, 757 (astro-ph/0101005): Sect. 4.2, p. 8 | dn/dz = (9.06 +- 0.40) (1 + z)^(2.19 +- 0.27) for log N 13.64-16, z > 1.5 | not a conflict: the two fits agree at z 3 (187 and 189 per unit z), 6 per cent apart at z 4.07 (336 and 317) and 8 per cent at 4.5; Kim et al. 2002 extends the same data (the upper limit 17, more sightlines). Kept |
| H I: beta 1.5 | Kim et al. 2002, abstract p. 1 ("beta ~ 1.5 for 1.5 < z < 4"); Kim et al. 2001, Sect. 4.1, Table 3, p. 7-8; Hu, Kim, Cowie, Songaila & Rauch 1995, AJ 110, 1526 (astro-ph/9507047), Sect. 3, p. 5 | Kim 2001: 1.54-1.57 for log N 12.5-16 at z ~ 2, 1.35-1.41 for 12.5-14 (not corrected for incompleteness); Hu 1995: 1.46 (95 per cent 1.37-1.51) for 2e12-3e14, corrected, z ~ 2.8 | verified |
| H I: b a Gaussian of mean 28 and dispersion 10 km/s (cited through Rauch 1998) | Hu et al. 1995, Sect. 3, p. 5 (the simulations) and p. 7 (the result) | "a Gaussian with mean b = 28 km/s and sigma(b) = 10 km/s truncated below b = 20 km/s at all measured column densities" | verified on the primary source; the cutoff left out on purpose, as the module says |
| H I: the extrapolation to z 4-5 of the benchmark | Kim et al. 2002, Sect. 3.1 and the caption of Fig. 8, p. 12 | the fit is over 1.5 < z < 4; the stronger lines (log N 14.5-17) evolve faster above z 2.5 (gamma 4.24 +- 0.88 there, against 1.55 +- 1.49 below) | stated: the H I of the forest at z 4-4.6 is an extrapolation of a fit that ends at z 4; the two fits above differ by 6-8 per cent there, the uncertainty of gamma (0.18) makes 15 per cent at z 4.5 |
| CIV: about 10 components per unit z above log N 12.5 at z 2-3 ("5-10 systems per unit z, about two components each", D'Odorico et al. 2010) | D'Odorico, Calura, Cristiani & Viel 2010, MNRAS 401, 2715 (0910.2126): Sect. 2, p. 2, Table 1 p. 2-3; Songaila 2001, ApJ 561, L153 (astro-ph/0110123): Sect. 3, p. 3 and Table 1, p. 5; Boksenberg & Sargent 2015, ApJS 218, 7 (1410.3784): Sect. 5, p. 10, Tables 2-10, p. 54 on | D'Odorico 2010: 1023 components and 508 systems (log N 12-15) in the UVES sample (the 25 quasars of Table 1 without the note a, a path of Delta z = 18.3, summed from Table 1): 56 components and 28 systems per unit z above log N ~12 (incomplete below 12.6: 0.60 detected at 12.0, 0.82 at 12.3, Table 3 p. 3). Songaila 2001: f(N) normalized to log f = -12.4 at N = 1e13 per unit X (q0 = 0.5): 9.3 systems per unit z above log N 13 at z 2.5, 18-23 above 12.5 (with the slope 1.55-1.8 below 13); her Table 1 counts 15-18 systems per unit z (log N 12-15, incomplete below 13) at 2 < z < 3.5. Boksenberg & Sargent 2015: 1099 components in 201 systems; from their tables (parsed, 986 CIV components between the Ly-a emission and 3000 km/s from z_em of their nine quasars, a path of 8.16): 65 components per unit z above log N 12.5, 26 above 13 (their decomposition is finer: 5.5 components per system against 2.0 of D'Odorico 2010) | **wrong by a factor 2-6**: about 20 systems and 35-65 components per unit z above log N 12.5 at z 2-3.5, against 10. A correction is proposed (8.3) |
| CIV: no evolution over 1.5 < z < 4 (gamma 0) | Boksenberg & Sargent 2015, Sect. 6.3, p. 11-12; D'Odorico et al. 2010, Sect. 3.2, p. 4 | B&S 2015: "consistent with no evolution in number density" for CIV and SiIV over 1.6 < z < 4.4; D'Odorico 2010: the weak lines (log N 12-13) consistent with no evolution, the strong ones (13-15) fewer at higher z | verified |
| CIV: beta 1.8 (Songaila 2001; Ellison et al. 2000 find 1.44) | Songaila 2001, Fig. 1 caption and Sect. 3, p. 2-3; Ellison, Songaila, Schaye & Pettini 2000, AJ 120, 1175 (astro-ph/0005448), Sect. 4.1, p. 9; D'Odorico et al. 2010, Sect. 3.1, p. 3-4; Boksenberg & Sargent 2015, Sect. 6.8, p. 14-15 | every slope quoted is of *systems* (the components within 50 km/s summed), except one of B&S 2015: systems 1.8 +- 0.1 above log N 13 (Songaila), 1.44 +- 0.05 above 12.3 in one sightline (Ellison), 1.71-1.8 above 13 and 1.53-1.61 above 12.6 (D'Odorico), 1.68 +- 0.09 (B&S); *components* 2.36 +- 0.10 above the completeness limit (B&S 2015, p. 14). From the tables of B&S 2015, a maximum likelihood fit of the components: 1.78 +- 0.05 over log N 12.5-14 (563 components), 2.18 +- 0.12 over 13-14, 2.34 over 13-15: the slope of the components steepens with N | the value is right for the components of log N 12.5-14 (the weak lines the prior decides on), but not the source: Songaila's 1.8 is of systems above 1e13. Kept, the source corrected |
| SiIV: a third of the CIV | Boksenberg & Sargent 2015, Tables 2-10; Songaila 2001, Table 1, p. 5 | B&S 2015 (where SiIV is covered): 109 SiIV components above log N 12.5 against 423 CIV, 0.26; 248 against 622 above 12.0, 0.40. Songaila 2001, systems per unit X, SiIV over CIV: 0.43, 0.31, 0.56, 0.57, 0.57 in the bins of 2.0-4.5 | verified: 0.26-0.57 (components and systems), a third in the middle. Kept (as a ratio to the CIV) |
| SiIV and the other ions: b that of the CIV (`B_METAL`, median 10 km/s) | Boksenberg & Sargent 2015, Sect. 3, p. 6-8 and Tables 2-10 | b(C) is shared by CIV and CII by construction (linked); b(Si) follows from the thermal and turbulent decomposition (447 of the 484 SiIV components have b(Si) derived, in brackets, 37 fitted freely). From the tables: b(Si) / b(C) median 0.83 (quartiles 0.80-0.90); SiIV median b 7.0 km/s; the CII components (b(C)) median 7.4 km/s; the SiII components (b(Si)) median 5.5 km/s | partly: the SiIV and the low ions are narrower than the CIV, by 0.83 (SiIV) to about 0.55 (SiII); a correction is proposed (8.3) |
| CIV: b a lognormal of median 10 km/s and dispersion 0.4 in ln b (Rauch et al. 1996: fewer than 8 per cent below 6 km/s above log N 12.5) | Rauch, Sargent, Womble & Barlow 1996, ApJ 467, L5 (astro-ph/9606041): abstract p. 2, p. 5; Boksenberg & Sargent 2015, Tables 2-10 | Rauch 1996: mean 9.3 +- 0.7, median 10.6 km/s; 15 per cent below 6 km/s, 8 per cent above log N 12.5; 81 per cent below 16 km/s (three quasars). B&S 2015 (nine quasars), CIV above log N 12.5: median 9.9 km/s, dispersion of ln b 0.53, 14 per cent below 6 km/s, 11 per cent above 20 | the median verified; the dispersion 0.4 matches Rauch (10 per cent below 6), B&S 2015 is broader (0.53). A correction to 0.5 is proposed (8.3) |
| MgII: about 3 systems per unit z above W 0.02 A at z ~ 1 (Churchill et al. 1999, 1.74 for 0.02-0.3 A; Nestor et al. 2005, about 0.8 above 0.3 A) | Churchill, Rigby, Charlton & Vogt 1999, ApJS 120, 51 (astro-ph/9807131): abstract p. 1, "Redshift Number Density", p. 20; Nestor, Turnshek & Rao 2005, ApJ 628, 637 (astro-ph/0410493): abstract p. 1 | Churchill 1999: dN/dz = 1.74 +- 0.10 for 0.02 <= W < 0.3 A at <z> = 0.9, 2.65 +- 0.15 with the strong ones; Nestor 2005: dN/dz = N* exp(-W/W*), N* = 1.001 (1 + z)^0.226, W* = 0.443 (1 + z)^0.634 A, so 0.76 above 0.3 A at z 1 | verified (2.5-2.65 systems per unit z) |
| MgII: about 5 components above log N 12 | Churchill, Vogt & Charlton 2003, AJ 125, 98 (astro-ph/0210196): Fig. 3 caption, p. 15 | 7.7 clouds per strong absorber (23 systems, W >= 0.3 A); the weak absorbers are mostly single clouds (Churchill et al. 1999) | of the right order: 0.76 x 7.7 + 1.74 x (1-2) = 8-9 clouds per unit z at all columns, about 5 above log N 12. Kept |
| MgII: beta and b those of the CIV (1.8, median 10 km/s) | Churchill, Vogt & Charlton 2003: Sect. 4.3, eq. 3, p. 5; Sect. 4.4, p. 6 | the clouds of MgII: f(N) ~ N^-delta, delta = 1.59 +- 0.05 (FeII 1.69, MgI 2.02); median b 5.4 km/s (standard deviation 4.3; FeII 5.1, MgI 7.7), the true distribution likely peaked at 3-4 km/s | **wrong**: beta 1.6 and median b about 5 km/s. A correction is proposed (8.3) |
| A species at a known system: 0.5 (a choice) | Boksenberg & Sargent 2015, Tables 2-10 (by system) | of the 201 systems, those with a CIV component above log N 12.5 and the ion covered: SiIV detected above log N 12 in 51 of 101 (0.50), CII in 25 of 77 (0.32), SiII in 16 of 37 (0.43), NV in 8 of 23 (0.35) | a choice, now with a measure: 0.3-0.5 for a system found by its CIV. Kept |
| The free lines of the other metals: the incidence of the SiIV (a placeholder) | none | not looked for: a free line of NV, OVI, CII... has no incidence of its own here | still a placeholder; it matters for the density of the stop (5.3) only through the red side, where the CIV, SiIV and MgII dominate |

How the tables of Boksenberg & Sargent 2015 were read: the text of the
arXiv PDF (`pdftotext -layout`), each row of Tables 2-10 a component (z,
b(C), b(Si), the columns of CIV, SiIV, CII, SiII, NV); 1079 of the 1099
components parsed, all 201 systems; a column "..." (not covered) told apart
from an upper limit. The path of the incidence from the z_em of the tables
(the CIV between the Ly-a emission and 3000 km/s from z_em, the gaps of the
coverage not subtracted, so the incidence is a lower limit). The script is
not in the repository (it reads a PDF that is not ours); its numbers are
those above.

### 8.2 A fact of the blindness

The incidence of the CIV is cited from D'Odorico et al. (2010), whose
UVES sample is the sample of the real spectra of the benchmark (`ROADMAP.md`,
phase 7, "Data and blindness": the 28 UVES quasars of that paper, 20 of them
the blind test). A prior taken from the counts of the same spectra on which
the test measures the agreement with the published CIV is circular (mildly:
an aggregate, and the cost moves by 1.4 per factor 2 of the density). The
proposal below takes the incidence from Songaila (2001) and Boksenberg &
Sargent (2015), which observed other quasars with HIRES and ESI, and keeps
D'Odorico et al. (2010) as a check only. The overlap is not nil: B1422+231
is in all three, and Q2237-0607 of Boksenberg & Sargent is in the test
(Q2237-0608); Songaila's list of 32 quasars was not checked object by object.

### 8.3 The corrections proposed (for Guido)

1. *The incidence of the CIV*: 10 -> 40 components per unit z above log N
   12.5, no evolution over 1.5 < z < 4.4: about 20 systems (Songaila 2001,
   its normalization and Table 1) times about 2 components per system (the
   decomposition with the fewest components, D'Odorico et al. 2010, closer
   to what the fits of Astrocook do than the 5.5 of Boksenberg & Sargent
   2015, which give 65). The density of the components, not of the
   systems, because the marginal density of a component at a given z is
   that of the components, clustered or not (the prior of one component,
   the case of the chance coincidences, is exact; a system of several
   components is still penalized, as the module says). The SiIV stays a
   third (13). Effect: -2 ln 4 = -2.8 in -2 ln Z per CIV component; the 16.6
   that the incidence adds to two Ly-a against a CIV doublet in the
   controlled pairs (7c.4d-quater) becomes about 19.4; the red side of the
   order of magnitude of 5.3 costs about 18 per weak line instead of 20.
2. *The b of the CIV*: the dispersion 0.4 -> 0.5 in ln b (14 per cent
   below 6 km/s in Boksenberg & Sargent 2015, the larger sample; 8 per cent
   in Rauch et al. 1996). A small effect.
3. *The b of the other metals*: in place of one `B_METAL` for all, the
   median scaled by species: SiIV 0.83 of the CIV (8 km/s), the low ions
   (CII, SiII, OI, AlII, FeII, MgII, MgI) 6 km/s (CII 7.4, SiII 5.5 in
   Boksenberg & Sargent 2015; MgII 5.4, FeII 5.1 in Churchill et al. 2003),
   the high ions (NV, OVI) that of the CIV, the dispersion 0.5; the same in
   `at_system`. This is what separates a CII of b 6 km/s from a Ly-a of the
   same b (F174) a little more, in the right direction.
4. *MgII*: beta 1.8 -> 1.6 (Churchill et al. 2003) and b median 6 km/s
   (point 3); the incidence kept.
5. *The sources in the module*: Hu et al. 1995 cited directly for the b of
   the forest; the slope of the CIV cited as that of the components of
   Boksenberg & Sargent 2015 (log N 12.5-14), Songaila's 1.8 as a slope of
   systems; the extrapolation of the H I beyond z 4 stated.

*Applied* (Guido, 9 December 2026: every proposal accepted; the second PR
of 7e.1-bis): `POPULATIONS` CIV 40, SiIV 40/3 with `B_SIIV` (median 8,
dispersion 0.5), MgII beta 1.6 with `B_LOW` (median 6, dispersion 0.5),
`B_METAL` dispersion 0.5; `doppler_prior(species)` gives the b of a metal
by species, in `free_line` (a species without a population of its own keeps
the incidence and slope of the SiIV, with its own b) and in `at_system`.
The low ions of `LOW_IONS` are those of point 3 and the ions of the damped
systems (NI, SII, NiII, CrII, ZnII, MnII); the intermediate ions (CIII,
SiIII, AlIII), on which point 3 said nothing, keep the b of the CIV, a
choice. The evidence is off by default (`identify_hypotheses(evidence=None)`),
so no default result changes; its effect on the controlled pairs is in the
row 7e.1-bis of `ROADMAP.md`.

Kept as they are: the H I (incidence, slope, b), the evolution of the CIV,
the slope of the CIV, the SiIV a third, the incidence of MgII, the 0.5 at a
known system, the placeholder of the other metals.

Where these sources meet those of the mocks (7a.1-bis, which must keep them
apart or state the overlap): `astrocook/mocks/populations.py` today draws the
forest from beta 1.5 and an incidence calibrated on the mean transmission
of Faucher-Giguere et al. (2008), not from Kim et al.; the b of the forest
a lognormal around 25 km/s, not Hu et al. The sources added here
(Boksenberg & Sargent 2015, Songaila 2001 Table 1, Churchill et al. 2003)
are new to the priors; if 7a.1-bis takes its column ratios or its b from
Boksenberg & Sargent 2015, the overlap is that paper.

## 9. The prototype of step 1 (PR 7e.2, 9-10 December 2026)

The first pass of 5.2 in the package, `astrocook/fitting/first_pass.py`
(`first_pass(spec, rule=...)`, `first_pass_arrays(...)`), with the two
rules of the stop of 5.3, each on its own path; measured by
`benchmarks/first_pass_step1.py` on the nine windows of 7e.0 and on the
development set of 7a.1-ter (16 realistic mocks, whole spectra). A
prototype: nothing of the package calls it, no recipe, no number of the
pipelines changed (the recipe `absorbers.first_pass` is in the chain of
7e.5). `python benchmarks/first_pass_step1.py --report FILE` prints the
tables below; the aggregate is `benchmarks/results/first_pass_step1.json`.

### 9.1 What is in it, and what was learnt building it

As written in 4.1-4.3 and 5.2, with these choices and corrections (each
found on the first runs, each with its reason next to the code):

- *The tellurics*: only layer 1 of 4.7, the column `telluric` when the
  spectrum has one, applied *after* the LSF (the column is the observed
  transmission, already at the resolution of the spectrum: interpolated on
  the fine grid and convolved again it left residuals of 50 sigma in the B
  band). Layers 2 and 3 are 7e.3; on telluric pixels a line costs T = 2
  more, the stand-in of part (1) of the cycle rule. On the windows of 7e.0
  the transmission of the mock is given as the column (exact, as the
  template of 7e.0 was).
- *The starting continuum* divides the flux by the telluric column and
  holds the intervals without pixels (a gap, a clipped trough) by a weak
  smoothing of the second differences of the coefficients: without it the
  coefficients under the B band oscillated by 50 per cent.
- *Lines in the whole window*: the seeds and the added lines are placed
  anywhere in the window, not only in its core; an absorption of the
  overlap left without a line was taken by the continuum and by lines at
  b = 60 km/s (the continuum 8 per cent off over 4 nm). Every line born on
  the path of a window is tested for its removal wherever it is (the seeds
  in the overlap with a window already done were never tested: 7 spurious
  seeds out of 21 lines on one red window at S/N 30).
- *The settling sweep and the polish*: a window frees the coefficients
  with their peak inside it (their support is four knot intervals, 16000
  km/s in the forest) and the lines of its overlap, which reach the core of
  the window before it. Each window stopped at chi2_nu 0.5 but the cores
  of the forest ended at chi2 / N 4-39 under the final model. After each
  zone every window is fitted once more, without moves, with its
  neighbours in place, and the whole spline is refitted with the lines
  fixed (a linear least squares); the two red windows next to the Ly-a
  emission, which share the coefficients of its peak with the forest, are
  settled again after it. With both the cores of the forest are at 0.5-0.8
  (the errors of that mock 25 per cent high). A rule that kept free only
  the lines whose whole profile is on the pixels of the window was tried
  and was worse (chi2 / N up to 230): reverted.
- *s_1* is the median over the cores of the red windows of the median of
  the squared residuals of their unabsorbed pixels (over 0.455): the mean
  of the squares, and even one median over all the pixels, was driven by
  the window at the peak of the Ly-a emission (1.21 on a mock whose true
  scale is 0.8).
- *The density of 5.3 as written* (`rule="density"`): the populations of
  `evidence.py` at the position of the line, both lines of each doublet,
  the Lyman series to Ly-e, the other metals of the placeholder at the rate
  of the SiIV, the unidentified lines at 10 per unit z (a free parameter),
  the proximity zone a linear ramp to 0.3 over 3000 km/s (a placeholder),
  the edge at z_em smoothed by 500 km/s. The cost of a line is -2 ln(1 -
  exp(-mu)), mu the expected number of lines within its posterior volume
  (lambda g(b) sqrt(det 2 pi Sigma)): -2 ln mu, the form of 5.3, when mu is
  small, and 0 when a line there is certain (the Laplace form alone goes
  negative for a poorly constrained line in a dense zone, and then any
  line is free). Sigma is the marginal posterior covariance of the line,
  with the weak curvature of `WEAK_WIDTHS`.
- *The order of magnitude of 5.3 was wrong on the red side.* Computed with
  the populations as they are after 7e.1-bis, the density of the lines at
  720 nm (z_em 4.5) at the column of a weak line (log N 12.5 as Ly-a) is
  4 times below that of the forest at z 4, not 85: the incidence of the CIV
  was raised by 4 in 7e.1-bis (F182), both lines of a doublet count, and
  the placeholder metals (AlII and MgI above all, whose strong lines put a
  weak free line at a low column, where a slope of 1.8 is steep) add twice
  the CIV, SiIV and MgII together. A weak line on the red side costs about
  8, not 20. Hence a third variant, measured next to the two of the plan:
  `density_lit` (`literature_density`), the H I, CIV, SiIV and MgII only,
  their f(N) flat below the columns where the slopes were measured
  (`LOGN_MEASURED`: the H I from 12.3, the metals from about 12; to be
  verified on the articles).

### 9.2 The windows of 7e.0

The nine windows (red and forest, R 45000 at S/N 30 and 100, R 8900 at
S/N 30, seeds 0-2), each run as a spectrum of its own (the spline and the
windows of the prototype on its pixels: one or two windows), the telluric
transmission of the mock as the column. Pooled by point (the medians of
the continuum over the three seeds, its scatter between them, the spurious
lines over the lines fitted):

| window | R | S/N | rule | continuum % | scatter % | spurious | completeness min | log N >= 13 found |
|---|---|---|---|---|---|---|---|---|
| red | 45000 | 30 | fallback | +0.02 | 0.06 | 0/33 | 1.00 | |
| red | 45000 | 30 | density | +0.08 | 0.08 | 0.42 | 1.00 | |
| red | 45000 | 30 | density_lit | +0.02 | 0.05 | 0.11 | 1.00 | |
| red | 45000 | 100 | fallback | -0.01 | 0.01 | 0/30 | 1.00 | |
| red | 45000 | 100 | density | +0.02 | 0.03 | 0.42 | 1.00 | |
| red | 45000 | 100 | density_lit | -0.00 | 0.01 | 0.09 | 1.00 | |
| red | 8900 | 30 | fallback | -0.11 | 0.06 | 0/21 | 0.83 | |
| red | 8900 | 30 | density | -0.03 | 0.10 | 0.25 | 0.83 | |
| red | 8900 | 30 | density_lit | -0.09 | 0.11 | 0.19 | 0.83 | |
| forest | 45000 | 30 | fallback | +0.15 | 2.04 | 0.012 | 0.67 | 0.77 |
| forest | 45000 | 30 | density | -1.92 | 2.13 | 0.012 | 0.67 | 0.77 |
| forest | 45000 | 30 | density_lit | -0.91 | 0.63 | 0.016 | 0.66 | 0.77 |
| forest | 45000 | 100 | fallback | +1.32 | 1.35 | 0.031 | 0.67 | 0.82 |
| forest | 45000 | 100 | density | +0.68 | 1.77 | 0.017 | 0.69 | 0.81 |
| forest | 45000 | 100 | density_lit | +1.14 | 2.35 | 0.027 | 0.66 | 0.81 |
| forest | 8900 | 30 | fallback | -8.72 | 8.01 | 0.006 | 0.54 | 0.66 |
| forest | 8900 | 30 | density | -7.86 | 7.63 | 0.006 | 0.54 | 0.65 |
| forest | 8900 | 30 | density_lit | -8.04 | 7.78 | 0.006 | 0.54 | 0.66 |

Against 7e.0-bis (section 2): on the red side the fallback (BIC) has no
spurious line at all (0.06, 0.09, 0 there) at a completeness of 1, the
continuum at the floor (|bias| <= 0.03 per cent at R 45000); the doublets
from the fitted wavelengths (the test of 7e.0) 43 of the 54 true doublets
with both lines fitted (0.80; 0.91 in 7e.0), no false pair. In the forest at R 45000 the
continuum is as in 7e.0-bis under SpIC_H (-1.75 / +0.37 there), one window
of three at S/N 100 off by 4 per cent as there; at R 8900 it fails as it
did (-8.7 per cent, scatter 8). *The errors* (F29), each window at S/N 100
with dy times 0.8 and 1.25: on the red side s_1 finds 1.23-1.29 and
0.78-0.82 (the truth 1.25 and 0.8) and the stop uses it: the lines are the
same as with the right errors under the fallback (no spurious line either
way; in 7e.0-bis +30 lines in the H2O window at 0.8); the forest windows
alone have no red side and no s_1 (in a whole spectrum they take that of
the red side: 9.3).

### 9.3 The development set

The 16 mocks of 7a.1-ter, whole spectra (441-765 nm at z_em 3.5), the z_em
perturbed by 500 km/s as the benchmark; 48 runs, 4.1 hours on 4 cores.
Per mock, the red side (the completeness of the detectable metal lines,
>= 3 sigma, and the spurious lines: fitted with no true line of >= 1 sigma
within 20 km/s), the forest (the median of the continuum over the true one
and half its 16-84 interval; the Ly-a of 13 <= log N < 17.2 found), the
Ly-b region, the scale found against the true one (the inverse of the
injected `error_scale`):

| mock | rule | red: metals | red: spurious | forest: cont % (scatter) | Ly-a >= 13 | Ly-b: cont % | s (true) | min |
|---|---|---|---|---|---|---|---|---|
| base_z2.5 | fallback | 0.88 | 6/238 | +0.22 (1.6) | 0.98 | -1.0 | 1.00 (1.00) | 11 |
| base_z2.5 | density | 0.90 | 53/309 | +0.07 (2.1) | 0.96 | -1.1 | 1.00 | 11 |
| base_z2.5 | density_lit | 0.89 | 19/264 | +0.26 (1.8) | 0.97 | -1.3 | 1.00 | 14 |
| base_z3.5_snr100 | fallback | 0.95 | 13/464 | +0.00 (2.0) | 0.92 | -1.1 | 0.80 (0.80) | 51 |
| base_z3.5_snr100 | density | 0.95 | 89/564 | +0.56 (4.0) | 0.93 | -0.8 | 0.79 | 37 |
| base_z3.5_snr100 | density_lit | 0.95 | 44/502 | +0.25 (1.7) | 0.92 | -1.1 | 0.79 | 35 |
| base_z4.5 | fallback | 0.91 | 10/428 | -6.1 (4.8) | 0.74 | -10.1 | 1.00 | 24 |
| base_z4.5 | density | 0.92 | 42/509 | -7.1 (6.6) | 0.73 | -5.9 | 1.00 | 28 |
| r8900 | fallback | 0.67 | 4/119 | -4.5 (5.4) | 0.74 | -3.4 | 1.00 | 5 |
| r8900 | density | 0.72 | 19/149 | -4.4 (5.4) | 0.73 | -4.7 | 1.00 | 4 |
| snr10 | fallback | 0.78 | 1/142 | -3.3 (2.9) | 0.84 | -2.1 | 1.00 | 7 |
| snr10 | density | 0.86 | 40/222 | -3.5 (3.3) | 0.82 | -4.6 | 1.00 | 7 |
| dla | fallback | 0.84 | 1/270 | -1.4 (7.7) | 0.88 | -2.2 | 1.00 | 17 |
| subdla_lls | fallback | 0.91 | 10/433 | -10.4 (6.1) | 0.73 | -17.4 | 1.00 | 20 |
| crowded_r45000 | fallback | 0.84 | 1/303 | -0.7 (3.5) | 0.89 | -2.0 | 1.00 | 17 |
| crowded_r8900 | fallback | 0.63 | 6/141 | -6.0 (5.5) | 0.75 | -4.0 | 1.00 | 5 |
| forest_metals | fallback | 0.83 | 1/279 | -0.5 (4.2) | 0.90 | -1.7 | 1.00 | 17 |
| telluric | fallback | 0.88 | 252/704 | -6.7 (6.4) | 0.72 | -14.0 | 1.13 (1.00) | 22 |
| telluric_column | fallback | 0.84 | 10/411 | -6.5 (6.5) | 0.74 | -12.6 | 1.00 | 21 |
| proximity | fallback | 0.84 | 6/274 | -1.3 (1.8) | 0.90 | -2.3 | 1.00 | 25 |
| bal | fallback | 0.77 | 64/314 | -1.4 (9.3) | 0.89 | -1.7 | 1.00 | 17 |
| emission | fallback | 0.87 | 5/237 | +0.3 (3.4) | 0.96 | -0.9 | 1.00 | 12 |
| control | fallback | 1.00 | 2/45 | +0.2 (4.2) | 0.90 | -1.4 | 1.00 | 11 |
| control | density | 1.00 | 71/114 | -0.1 (2.2) | 0.90 | -0.8 | 1.00 | 11 |
| control | density_lit | 1.00 | 33/76 | -0.8 (1.4) | 0.90 | -1.3 | 1.00 | 11 |

(The rows of every rule for every mock: `--report`.) Pooled over the 16
mocks:

| rule | red: spurious | metals: median (min) | forest: bias, scatter (medians) | cores in the chi2 band | windows at the cap | time (median) |
|---|---|---|---|---|---|---|
| fallback | 392/4802 = 0.082 | 0.84 (0.63) | -1.4 %, 4.5 % | 0.60 | 1/542 | 17 min |
| density | 1178/6108 = 0.193 | 0.88 (0.72) | -1.4 %, 4.6 % | 0.68 | 3/542 | 18 min |
| density_lit | 672/5416 = 0.124 | 0.87 (0.67) | -1.6 %, 4.1 % | 0.71 | 0/542 | 18 min |

Without the two cases that step 1 does not yet cover (`telluric`, a
combined spectrum with no column: layers 2 and 3 of 4.7, 7e.3; `bal`, the
trough fitted with free lines: 7e.4), the fallback leaves 76/3784 = 0.020
spurious lines on the red side, the density 0.13, the literature 0.07. The
spurious lines of the density are noise and not tellurics (5 of 1178 on
telluric pixels): the `control` mock, isolated metals on a clean red side,
gets 71 spurious lines out of 114 under the density, 2 out of 45 under
the fallback.

### 9.4 Against the thresholds

- *The spurious lines of the red side at a completeness >= 0.9* (5 per
  cent, met by BIC in 7e.0-bis): met by the fallback (0 on the windows, 2
  per cent on the development set without the cases of 7e.3 and 7e.4);
  not by the density (0.42 and 0.19) nor by its literature variant (0.09-
  0.19 and 0.07-0.12). The completeness of the metals: 1.00 on the windows
  at R 45000 for every rule; on the development set 0.84 under the
  fallback against 0.88 under the density (the density keeps the weakest
  true lines too, with five times the spurious ones), below 0.9 in most
  mocks for every rule (the realistic mocks count every line of >= 3 sigma
  of the equivalent width, the blends and the lines in the gaps and at the
  edges included; at R 8900 0.63-0.72).
- *The continuum of the forest* (the -5.5 per cent of BIC at S/N 30 in
  7e.0-bis against the -1.75 of SpIC_H): the three rules alike, the
  fallback +0.15 / +1.32 per cent at R 45000 on the windows, -1.4 per cent
  (scatter 4.5) on the development set. Not met at R 8900 (-4 to -9 per
  cent, every rule) and at z_em 4.5 (-6 to -10 per cent): the forest of the
  mocks at z 4 (F187, recalibrated in 7a.1-bis) is the hard case of 7e.0
  again. Decision 2: the prior on the shape of the continuum of the forest
  is needed at R 8900; it was not added here (a PR of its own, the plan
  allows it, after this checkpoint).
- *The chi2 band* (cores within 1 +- 3 sqrt(2 / N)): 0.60-0.71 of the cores.
  Two thirds of those outside are below (146 against 69 under the
  fallback: the free lines describe some noise exactly; the band is
  narrow, +-0.08 on a core of 3000 pixels); the median chi2 / N of the
  cores is 0.93-1.04 in every mock but `telluric` (0.82, its errors scaled
  by 1.13).
- *The errors* (F29): found within 0.01-0.04 of the truth on the windows
  and on the mock with the errors 25 per cent high (0.79-0.80 for 0.80),
  used by the stop, and the lines then the same as with the right errors.
  The `telluric` mock (no column) gives 1.11-1.13: its telluric residuals
  on the red side, which the 5 per cent margin does not absorb; with the
  column, 1.00. s_0 is reported but not used: on the rebinned noise of the
  realistic mocks it is 0.78-0.89 at lag 1 and close to s_1 at lags 2-3, the
  correlation of the pixels predicted in 4.2.
- *The cycle rule*: 1 window of 542 at the cap under the fallback, 3 under
  the density (7e.0-bis: 10 of 120 paths, on telluric residuals).
- *The time*: 17-18 minutes per spectrum on one core (median; 5 minutes at
  R 8900, 50 at S/N 100), 34 windows; under an hour as asked.

### 9.5 Reading, for the checkpoint with Guido

1. *The stop of a window: the fallback.* BIC outside the forest and SpIC_H
   in it, each on its own path, meets every threshold that the density
   rule meets and the one that decides, the spurious lines of the red side
   (0-2 per cent against 13-42). In the forest the three rules give the
   same continuum and the same lines: the choice there costs nothing.
2. *The density rule of 5.3 does not hold on the red side, and the reason
   is the prior, not the form.* With the populations of `evidence.py` as
   they are after 7e.1-bis, the density of weak lines (log N 11.5-12 as a
   Ly-a) on the red side is a quarter of that of the forest at z 4 (9.1),
   not 1/85 as 5.3 estimated: a weak line costs about 8 and noise peaks of
   3-3.5 sigma pass. Even with the populations of the literature only and
   their f(N) not continued below the measured columns, a weak line costs
   about 11-12 (the SpIC_H of 7e.0-bis, with the same excess). The Laplace
   form is right if the prior is: the prior says that a red side has tens
   of weak metal lines per window below log N 12, which the mocks do not
   have (their metals start at log N 12: the measure on the mocks counts
   those lines as spurious by construction, and a real spectrum may well
   have them). So the question the mocks cannot answer is whether the
   weak lines that the density keeps on a real red side are real; the
   twins and the development spectra (7a.3, 7a.4) can. What the density
   would need to compete: a density of the weak metal lines measured below
   log N 12 (not extrapolated), or a cost for the trials (the
   look-elsewhere of 2.6) that a density per km/s does not carry.
3. *Decision 8* (the comparison of hypotheses in the same form): follows
   from 1. With the fallback chosen, decision 1 of 30 November 2026 stays:
   SpIC_H with the evidence on the near-ties; the density stays an option
   of the prototype (`rule="density"`, and `literature_density`), for the
   real spectra.
4. *What step 1 leaves to the next PRs*: the forest at R 8900 and at z 4.5
   (the prior on the shape, decision 2, its own PR); the Ly-b region (-1 to
   -17 per cent: its density of lines is that of two series and its
   continuum is the extrapolation of the forest, 4.3 item 3); a combined
   spectrum without the column (36 per cent spurious lines on the red
   side: 7e.3); the BAL trough (20 per cent, the scatter of the forest 9:
   7e.4); the DLA and the sub-DLA (the forest -1 to -10 per cent: 7e.4).
   The fixes of 9.1 (the settling sweep, the polish, the seeds tested in
   the overlap) belong in the design of 5.2.

What this does not say: the development set is one seed per case; the
density was measured with the placeholder of the unidentified lines (10
per unit z) and of the proximity zone as they are; `LOGN_MEASURED`
approximate. The real spectra are the measure that decides point 2.

### 9.6 Decided at the checkpoint (Guido, 10 December 2026)

- *The stop of a window*: the fallback, BIC outside the forest and SpIC_H
  in it, each on its own path (the default of `first_pass`). The density
  of 5.3 stays an option of the prototype (`rule="density"`,
  `literature_density`), to be measured again on the real spectra (F191).
- *Decision 8*: unchanged. The comparison of hypotheses stays SpIC_H with
  the evidence of 7c.4d-quater on the near-ties (decision 1 of 30 November
  2026).

## 10. The prior on the continuum of the forest (PR 7e.2-bis, 10 December 2026)

Asked by 9.4-9.5: the forest continuum of step 1 is -4 to -9 per cent at
R 8900 and -6 to -10 at z_em 4.5 under every rule, within about 1 per cent
at R 45000. Decision 2 of 7.1: first the mean transmission over the whole
forest (4.3, item 2), then, only if it is not enough, the extrapolation
from the red side or a PCA (item 3). The answer of the measure: *the mean
transmission is not enough*, for two reasons independent of each other
(10.3, 10.4); the option stays in the prototype, off.

### 10.1 What is in it

`first_pass(..., forest_prior=ForestPrior(...))` (None, the default: off,
and no number of `first_pass` changes). One residual

    (sum y / sum C T over the pixels of the forest - mean of F(z)) / sigma

on the pixels between the Ly-b emission plus 3000 km/s and the Ly-a
emission less 3000 km/s (the proximity zone and the blue end left out),
with:

- *F(z)* from the literature, in `fitting/` (which does not import from
  `mocks/`): Becker, Hewett, Worseck & Prochaska (2013, MNRAS 430, 2067),
  eq. 5 p. 10, tau_eff = 0.751 ((1 + z) / 4.5)^2.90 - 0.132, metals
  included (the default, `"becker13"`), or Faucher-Giguere et al. (2008),
  tau_eff = 0.0018 (1 + z)^3.92 (`"fg08"`; the page of the fit in the body
  to verify: arXiv was not reachable from this session). The realistic
  mocks are checked against Becker et al. (`mocks/igm.py`): a measure with
  it was expected to be optimistic. It turned out not to be (10.3).
- *sigma* (absolute) sqrt(sigma_lit^2 + sigma_stretch^2 / n): sigma_lit
  0.02 (the uncertainty of F(z): Becker and FG08 differ by 0.045 at z 4,
  F187), sigma_stretch 0.05 the scatter of the mean over a stretch of 4000
  km/s (0.048 measured on windows of 5800 km/s at z 4 of the mocks, F187:
  a placeholder from the mocks), n the stretches included. Over a whole
  forest (45000 km/s between the edges at any z_em: 11 stretches) sigma
  is 0.025, 4 per cent of F at z_em 3.5 and 7 at 4.5.
- *Where it acts*: in the fits of the windows of the forest (the residual
  appended to those of the pixels, its derivatives by the free coefficients
  of the spline), and in the polish of the whole spline with the lines
  fixed (Gauss-Newton). The sum is over the pixels of the forest already
  fitted and those of the window, sigma from the length included: with all
  the pixels of the forest counted, the starting continuum of the windows
  not yet done entered the mean, and it sits at the level of the mean flux
  (10.2), so the first windows compensated for the whole forest (+40 to
  +120 per cent on the windows of 7e.0 with sigma / 4, in the first run).
- *The ratio of the sums*, not the mean of y / C pixel by pixel: the latter
  was tried first and is driven by the pixels where the spline is low and
  poorly held (a gap, a trough): on `base_z4.5` it took the forest from
  -6.1 to -10.3 per cent and its scatter from 4.8 to 16, with the mean of
  y / C above its target.

### 10.2 Two facts found on the way

- *The starting continuum of the forest is at the level of the mean flux.*
  The asymmetric clipping of 4.3 (below 2 sigma and above 3 sigma rejected,
  from a first fit to all the pixels) converges on the mean flux of a
  dense forest, not on its envelope: -66 to -83 per cent on the windows
  of 7e.0. It does not matter for the result: the same windows started
  from the true continuum (an oracle) end where they end from the clipped
  one at R 8900 (+8.07 / -8.49 / -9.09 per cent against +8.07 / -8.72 /
  -9.09); at R 45000 and S/N 30 the two paths part by up to 6.5 per cent
  on one window (-3.2 against +3.3), on the others by 0.3 and 2.5, the
  oracle not better. *The bias of the forest at R 8900 is not a matter of
  the path*: the fits of the windows prefer that continuum, and a prior
  must act in them.
- *The mocks are 2 to 15 per cent below Becker et al. in the forest* (F192).
  The realistic mocks calibrate the forest alone (the H I below log N 17.2)
  to Becker et al. 2013 (`test_inoue_forest_mean_transmission`, z 3-4.5),
  and add the metals and the strong H I on it. Over the pixels of the
  prior of the development set, the truth map gives (true mean
  transmission / Becker): 0.777 / 0.858 at z_em 2.5, 0.59 / 0.633 at 3.5,
  0.344 / 0.399 at 4.5, 0.54 / 0.633 for `r8900` and `crowded_r8900`
  (another draw), 0.618 / 0.633 for `control` (no metals, no strong H I).
  The metals take 3-6 per cent of the flux of the forest (the category
  `metal` of the map, 0.94-0.97), the strong H I up to 10 (0.90-0.99), and
  at z 2.2 the forest alone is already 5 per cent below (0.814 / 0.858;
  the test checks z >= 3). Becker et al. include the metals in tau_eff,
  so the mocks count them twice, if their metals of the forest are
  realistic; whether the LLS are in the measure of Becker et al. is to be
  read in the article. A prior centred on Becker et al. pulls the
  continuum of these mocks down, where the bias of step 1 already is.

### 10.3 The development set

The 16 mocks, the fallback with and without the prior, the prior centred
on Becker et al. (`fallback_prior`) and on the true mean transmission of
each mock over the pixels of the prior (`fallback_prior_true`, an oracle:
the best F(z) any literature could give, the measure of the strength of the
form apart from F(z)); on four mocks also the oracle with sigma / 4
(`fallback_prior_true_x4`). The forest continuum, median bias (half the
16-84 interval):

| mock | fallback | prior (Becker) | prior (true T) | true T, sigma / 4 | true T | Becker |
|---|---|---|---|---|---|---|
| base_z2.5 | +0.2 (1.6) | +0.0 (1.8) | +0.4 (1.4) | - | 0.778 | 0.858 |
| base_z3.5_snr100 | +0.0 (2.0) | +0.5 (1.8) | +0.4 (1.7) | - | 0.589 | 0.634 |
| base_z4.5 | -6.1 (4.8) | -8.9 (6.2) | -7.5 (6.7) | - | 0.343 | 0.398 |
| r8900 | -4.5 (5.4) | -4.4 (5.7) | -4.8 (5.4) | -4.4 (7.8) | 0.539 | 0.636 |
| snr10 | -3.3 (2.9) | -3.1 (2.8) | -2.9 (3.0) | - | 0.588 | 0.632 |
| dla | -1.4 (7.7) | -1.6 (6.8) | -1.7 (7.1) | - | 0.556 | 0.635 |
| subdla_lls | -10.4 (6.1) | -8.2 (6.3) | -10.8 (6.2) | - | 0.329 | 0.398 |
| crowded_r45000 | -0.7 (3.5) | -0.6 (3.6) | -0.7 (3.3) | - | 0.583 | 0.635 |
| crowded_r8900 | -6.0 (5.5) | -4.8 (5.5) | -5.3 (5.2) | -3.1 (5.6) | 0.533 | 0.636 |
| forest_metals | -0.5 (4.2) | -0.8 (1.9) | -0.8 (3.1) | - | 0.589 | 0.635 |
| telluric | -6.7 (6.4) | -4.1 (5.7) | -5.4 (6.5) | - | 0.342 | 0.398 |
| telluric_column | -6.5 (6.5) | -4.9 (6.0) | -4.7 (6.1) | - | 0.342 | 0.398 |
| proximity | -1.3 (1.8) | -1.0 (1.3) | -1.4 (1.5) | - | 0.595 | 0.635 |
| bal | -1.4 (9.3) | -1.1 (9.7) | -1.2 (10.4) | - | 0.556 | 0.635 |
| emission | +0.3 (3.3) | +0.2 (3.4) | +0.7 (3.6) | - | 0.778 | 0.858 |
| control | +0.2 (4.2) | -0.2 (3.3) | -0.2 (3.2) | - | 0.621 | 0.635 |

(true T: the true mean transmission over the pixels of the prior, every
category of the truth map; Becker: the target of the prior with Becker et
al., its sigma 0.025 at every z_em; the fallback rows
are those of 7e.2, the code without the prior being unchanged and the runs
deterministic: six runs repeated gave the same numbers to the last digit.)

Against the fallback on the same mocks (medians over the mocks):

| variant | mocks | forest bias % | |bias| % | scatter % | Ly-a >= 13 | red: spurious |
|---|---|---|---|---|---|---|
| fallback | 16 | -1.36 | 1.36 | 4.50 | 0.885 | 392/4802 |
| prior (Becker) | 16 | -1.38 | 1.38 | 4.58 | 0.885 | 392/4798 |
| prior (true T) | 16 | -1.52 | 1.52 | 4.41 | 0.885 | 390/4800 |
| fallback | 2 (R 8900) | -5.22 | 5.22 | 5.44 | 0.742 | 10/260 |
| true T, sigma / 4 | 2 (R 8900) | -3.72 | 3.72 | 6.73 | 0.749 | 11/261 |

What the table says:
- *Nothing changes on the whole.* The median of the forest is -1.36 per
  cent without the prior, -1.38 with Becker et al., -1.52 with the true
  mean transmission of each mock as its target; the scatter 4.5 in all
  three; the lines of the forest and of the red side the same.
- *Per mock the continuum moves by 1-3 per cent either way, and not
  towards its target.* The prior on Becker et al. wants the continuum
  lower than the truth on every mock (the target is 0.014-0.10 above the
  true transmission, 10.2), and the oracle wants it higher where the bias
  is negative; yet both move `crowded_r8900` up by 0.7-1.2, both move
  `base_z4.5` down (-8.9 and -7.5 from -6.1), and Becker et al. moves
  `telluric` up by 2.6 where the oracle moves it by 1.3. Changes of this
  size and sign, the same for two targets 0.05-0.10 apart, are changes of the
  path of the windows (a line more or less in a window, a different
  minimum), not the pull of the prior.
- *At its width the prior is too weak against a bias of 4-6 per cent, as
  feared.* Over a whole forest sigma is 0.025, 4 per cent of F; a bias of 5
  per cent of the continuum is then 1.2 sigma, a chi2 of 1.5 shared among
  the 12-13 windows of the forest. Each window feels about 1/12 of the
  derivative, an effective sigma of some 50 per cent on its own
  continuum: the data of the window win. The final mean (the ratio of the
  sums) sits where the fallback leaves it (`r8900` 0.565 with Becker,
  0.566 with the oracle, true 0.539; `base_z4.5` 0.383 and 0.375, true
  0.343).
- *Narrowed to sigma / 4 (0.006) on the true transmission*, the mean comes
  closer (`r8900` 0.553) and the median bias of the two mocks at R 8900
  goes from -5.2 to -3.7, its scatter from 5.4 to 6.7: the level moves a
  little, the shape gets worse. The error of the forest at R 8900 is in
  the shape of the continuum from window to window (half its 16-84
  interval is 5.4 per cent against a median of -4.5), which one number,
  the mean over the forest, cannot fix even when it is exact.
- *A probe of the shape* (by hand, not in the measure: `KNOTS_KMS` of the
  forest and of the Ly-b region at 8000 km/s instead of 4000, the fallback
  without the prior, the two mocks at R 8900): the median bias goes to
  zero (-4.5 to +0.9, -6.0 to 0.0), but the scatter doubles (5.4 to 11.7,
  5.5 to 8.2) and the Ly-b region goes to +25 per cent. A stiffer spline
  trades the bias for the scatter; it says that the level is held on the
  scale of 8000 km/s and the shape is what the windows get wrong.

### 10.4 The windows of 7e.0

The nine forest windows (and the six at S/N 100 with the errors scaled),
each a spectrum of its own: there the prior is one stretch of the forest,
sigma 0.046 (0.011 with sigma / 4); the robustness mocks of 7e.0 at z 4.07
are at 0.398, Becker et al. at 0.396 (F187), the windows themselves 0.35-
0.47 (the scatter between stretches). The continuum (median bias, per cent):

| R | S/N | seed | true T | fallback | prior (Becker) | sigma / 4 | FG08 |
|---|---|---|---|---|---|---|---|
| 8900 | 30 | 0 | 0.371 | +8.07 | -3.32 | -4.04 | +8.26 |
| 8900 | 30 | 1 | 0.390 | -8.72 | -8.77 | -7.49 | -8.67 |
| 8900 | 30 | 2 | 0.467 | -9.09 | -8.89 | -0.29 | -8.87 |
| 45000 | 30 | 0 | 0.461 | -1.67 | -2.41 | -2.01 | -1.49 |
| 45000 | 30 | 1 | 0.447 | +0.15 | +0.82 | -0.61 | +6.09 |
| 45000 | 30 | 2 | 0.359 | +3.28 | -5.52 | -5.12 | -4.62 |
| 45000 | 100 | 0 | 0.345 | +1.32 | +0.29 | +0.23 | +1.85 |
| 45000 | 100 | 1 | 0.382 | +2.61 | +2.97 | +3.77 | +3.37 |
| 45000 | 100 | 2 | 0.415 | -0.67 | -0.27 | +0.21 | -0.73 |

(true T: the mean of y over the true continuum on the window.) With the
errors scaled by 0.8 and 1.25 at S/N 100 the prior moves the continuum by
-1.0 to +1.5 per cent from the run without it (`--report`). At R 8900 the prior of
one window moves one window of three (+8.1 to -3.3) and leaves the two at
-9; at sigma / 4 two of three come within 4 per cent, but at R 45000 and
S/N 30 the window whose own transmission is 0.037 below F(z) is pulled
from +3.3 to -5.5 per cent, as the prior of one window did in 7e.0-bis
(+15.9, F187): the level of one stretch is not known to better than its
scatter, 12 per cent.

### 10.5 Reading

1. *The mean transmission over the whole forest is not enough* (decision
   2, first step), and the measure says why: its sigma, set by the
   literature and the scatter between stretches, is 4 per cent of F, the
   same size as the bias; one residual spread over 13 windows does not
   move any of them; and the bias at R 8900 is in the shape of the
   continuum, which a mean does not see (with the exact mean and sigma / 4
   the median moves by 1.5 per cent and the scatter grows). R 8900 and
   z_em 4.5 do not improve; R 45000 does not worsen on the development set
   (the mocks at z_em 2.5-3.5 within 0.5 per cent of the fallback, either
   way), on one window of 7e.0 at S/N 30 it does (+3.3 to -5.5, the window
   0.037 below F(z)).
2. *The F(z) of the literature is off the mocks by more than the sigma of
   the prior* (F192): the realistic mocks are 2-15 per cent below Becker et
   al. once their metals and strong H I are in, so a measure with the F(z)
   of the mocks was not optimistic but pessimistic, and it would be so on
   real spectra too unless the strong H I (the DLAs and LLS found first,
   7e.4) and the metals are divided out before the mean is taken.
3. *The option stays in the prototype, off* (`forest_prior=None`, the
   default): no number of `first_pass` changes. It is cheap to keep, and
   it is the place where a prior on the shape would act (the residual and
   its derivatives in the fits of the windows, the polish).
4. *Next, by decision 2: the extrapolation from the red side or a PCA*
   (4.3, item 3), a prior on the shape: one residual per knot of the
   forest, each with the error of the prediction, so that every window
   feels its own. On the mocks a power law with Gaussian emission lines
   (7a.1-bis) is what the red side predicts exactly: such a measure is
   optimistic, and needs either continua that a power law does not
   predict (a PCA library, Paris et al. 2011 or similar, as the mocks of
   7a.1-bis allow) or the real spectra (7a.3, 7a.4). A cheaper step to try
   first: the prior on the second differences of the coefficients of the
   forest (a stiffness tuned between 4000 and 8000 km/s, the probe above),
   which needs nothing from outside. Both are for Guido to choose.
5. *Found on the way*: the starting continuum of the forest is at the
   level of the mean flux (10.2), harmless to the result; the mean of y /
   C pixel by pixel is a poor statistic for a prior (10.1); the resume of
   `first_pass_step1.py` never skipped a point of the development set (its
   key held fields that only the records have): fixed.

## 11. The stiffness of the continuum of the forest (PR 7e.2-ter, 10 December 2026)

Asked by 10.5, item 4: the cheaper prior on the shape, which needs nothing
from outside. *Result: no s helps; the option stays in the prototype, off.*

### 11.1 What is in it

`first_pass(..., forest_stiffness=s)` (None, the default: off, and no number
changes; checked by a test and by the `fallback` records, deterministic).
For each coefficient j of the spline with its peak in the forest or in the
Ly-b region, one residual

    (c[j-1] - 2 c[j] + c[j+1]) / (s c[j])

(s the fractional curvature allowed per knot; the knots stay at 4000 km/s),
with the derivatives by the three coefficients (checked against finite
differences). In the fits of the windows the rows that touch a free
coefficient, the others being constants (the frozen coefficients at their
value); it enters the criterion of the path as the prior of 7e.2-bis does.
In the polish, Gauss-Newton beside its weak smoothing (if the prior of
7e.2-bis is also on, the polish does not add its term to the stiffness
solve: the two are not combined in any variant). Variants of
`benchmarks/first_pass_step1.py`: `fallback_stiff_<s>` (the design of the
row), `fallback_stiffdone_<s>` (11.3, a diagnostic).

### 11.2 The grid as designed

`r8900` and `crowded_r8900` (forest continuum, median bias and scatter
(half the 16-84 interval), per cent; Ly-b region in brackets):

| variant | r8900 | crowded_r8900 |
|---|---|---|
| fallback | -4.5 / 5.4 (-3.4 / 4.1) | -6.0 / 5.5 (-4.0 / 3.3) |
| s 0.05 | -4.9 / 26.4 (+43 / 26) | -10.7 / 29.1 (+47 / 27) |
| s 0.02 | LinAlgError (SVD did not converge) | -22.6 / 17.7 (-6.0 / 10.8) |
| s 0.01 | -28.4 / 17.8 (+0.5 / 32) | -28.9 / 18.8 (+0.3 / 32) |
| s 0.005 | -32.2 / 28.9 (-27.5 / 45) | -33.1 / 13.4 (-26.7 / 20) |

Every s is worse than the fallback, the stiffer the worse: the bias goes
to -30 per cent, the scatter to 18-29, the Ly-b region is not spared; the
runs also take longer (the grid, with the number of lines in the forest
falling from 434 to 114-186 at the smallest s). The one run at s 0.02 on
`r8900` failed in the fit of a window (a LinAlgError of `least_squares`,
not caught: a finding of this PR, the window's Jacobian with the
penalty rows).

*Why (the diagnosis)*: the rows that touch a free coefficient also touch
its neighbours in the windows not yet fitted, which sit at the starting
continuum, at the level of the mean flux (10.2: -66 to -83 per cent). The
first window blueward of the Ly-a is pulled towards it, then the next
towards that. The rule of the row ("the others fixed") is the cause, not
s.

### 11.3 The diagnostic: only rows with every coefficient free or fitted

`stiffness_fitted_only=True` drops the rows with a coefficient not yet
fitted (the windows go blueward from the Ly-a emission, so one row at the
blue edge of each window). `r8900` alone:

| variant | forest bias / scatter | Ly-b region | lines in the forest |
|---|---|---|---|
| fallback | -4.5 / 5.4 | -3.4 / 4.1 | 434 |
| s 0.05 | -2.7 / 12.8 | +3.4 / 5.7 | 454 |
| s 0.02 | +26.1 / 80.8 | +12.2 / 9.3 | 478 |
| s 0.01 | +15.0 / 12.2 | +28.6 / 6.8 | 462 |

The diagnosis is confirmed in part: the pull to -30 per cent is gone. What
is left is the trade of the probe of 10.3: at s 0.05 the median bias goes
from -4.5 to -2.7 and the scatter more than doubles (5.4 to 12.8); tighter,
the bias changes sign (+15, +26) and the scatter grows (up to 81), the
extra spurious lines of the forest (32, 28 against 11) among them. A
stiffer spline of 4000 km/s knots does not hold the shape that the
windows get wrong: it moves the error from the level to the scatter.

### 11.4 Reading

1. *No s helps*, as designed (11.2) and with the diagnostic (11.3): none
   brings the median bias at R 8900 down without a larger scatter, so the
   full development set, the windows of 7e.0 and R 45000 were not run (the
   criterion fails on the two mocks where the effect was to appear).
2. The error of the forest at R 8900 is not an excess of curvature of the
   fitted continuum that a penalty on the second differences removes: with
   the same knots, penalising the curvature trades the bias for the scatter
   as the 8000 km/s knots did.
3. What 10.5 item 4 leaves: the prior on the shape from outside (the
   extrapolation from the red side, a PCA library), chosen by Guido. The
   option stays, off, as the place where a penalty on the shape acts.
4. Open for Guido: whether the rule of the row ("rows that touch a free
   coefficient") should become the one of 11.3 (a change of the design,
   not made here); the numbers say it would not change the conclusion.
5. Found on the way: the `LinAlgError` of 11.2 (an uncaught exception of
   `least_squares` in a window with the stiffness rows), in the findings
   register as F197.

## 12. The tellurics as parts of the model (PR 7e.3, 15 December 2026)

Layers 2 and 3 of 4.7 (decision 4 of 7.1) in the prototype of step 1, with
the two rules; what 9.5 item 4 left to this PR (a combined spectrum without
the column: 36 per cent spurious lines on the red side). *Result: the
template model with the barycentric shifts of the exposures and the
clipping emulated takes the spurious lines of the red side from 31 to 7.5
per cent and the false doublets on telluric pixels from 404 to 30; the
nuisance components add little; everything an option of `first_pass`, off.*

### 12.1 What is in it

`astrocook/fitting/tellurics.py` and the option `tellurics` of
`first_pass` (a `TelluricOptions`; None, the default: off, and no number
changes, checked by the tests of 7e.2 and by the `fallback` records, which
are those of 7e.2). The SkyCalc template of the mocks is now read by the
core (`core/telluric.py`, `telluric_template`; the file moved to
`astrocook/data`, unchanged), so that the mocks and the fit read it without
importing each other. The template is the same as the mocks' (one SkyCalc
run, its optical depth split into O2 and H2O by wavelength): the measure is
optimistic on the shape of the lines, not on the combination (below).

- *Layer 2, the template model* (`TelluricTemplate`): for each exposure the
  template shifted by its barycentric shift (given: `shifts_kms`, in the
  frame of the spectrum; from the truth of the mocks, as from the headers
  of a real spectrum), its O2 and H2O optical depths times a depth each
  (relative to the template: airmass 1.1, PWV 2.5 mm), convolved with the
  LSF of the spectrum on its pixels; the exposures combined with their
  weights. Free: the depths (one per molecule and exposure, `per_exposure`)
  and a common shift (within 5 km/s with the shifts given, 40 without).
  Fitted once, before the windows, on the red side, with the starting
  continuum fixed, an iterative rejection of the astrophysical lines (below
  -3 sigma, grown by 15 km/s) and a robust loss in the first fit; the depths
  of the exposures in two stages (one per molecule first, then those of the
  exposures tied to it by a log-normal prior of width 0.5: the exposures
  closer than the instrumental profile are degenerate, and alone the fit
  wandered to depths of 0-5). The starting continuum and the template are
  fitted in turn (`TELLURIC_PASSES` = 2), the first starting continuum with
  the template at its nominal depths: fitted to the flux alone, the spline
  follows the A band down (7000 km/s wide, knots of 2000) and the template
  fitted on it found no O2 at all (depth 1e-5, in the first run). Then T is
  fixed and the first pass runs as with a column (layer 1).
- *The clipping of the combination* (`clip_sigma`, the point of Cristiani):
  each exposure weighs w_e Phi(clip - |d_e|), d_e the distance of its flux C
  T_e from the median of the exposures in units of its error (that of the
  combined pixel times sqrt(sum w / w_e)): the probability that the
  clipping keeps it, the noise of the median ignored; the weights of the
  exposures computed again after each fit (three times). On the mock
  `telluric` (five exposures, shifts within +-30 km/s, airmass 1.0-1.8, PWV
  1-6 mm), with the true continuum and only the pixels without astrophysical
  absorption, the chi2 / N on the telluric pixels (1 - T > 0.05) is 15.8
  for one exposure with a free shift, 10.7 with the shifts and one depth per
  molecule, 22 with a depth per exposure (degenerate), 2.7-4.2 with a depth
  per exposure and the clipping emulated, the depths then within 10-30 per
  cent of the true ones (O2 1.49, 1.06, 1.35, 1.78, 0.68 against 1.55,
  1.23, 1.41, 1.39, 0.92). The inverse-variance weights of a noise that
  follows the flux are not emulated.
- *Layer 3, the nuisance components* (`nuisance`): Gaussians in optical
  depth on the pixels (v0, a, sigma; after the LSF, as T), at the places of
  the template lines whose optical depth in T exceeds 0.02 (one per
  instrumental sigma), v0 within the range of the shifts plus the FWHM,
  sigma from the instrumental one to twice it plus half the spread of the
  shifts, a signed (a residual deeper or shallower than T) and tied by a
  Gaussian prior of sigma half the optical depth of the line (at least
  0.05; a placeholder). In the windows they are parameters beside the free
  coefficients of the spline, free in the window that holds their centre
  and fixed in its neighbours, as the lines. On a telluric pixel a peak of
  the residuals gets a nuisance component first (the cycle rule, part 1),
  absorption or excess; each costs as a free line in the window (BIC on the
  red side, SpIC_H in the forest) without the surcharge T of a free line on
  a telluric pixel, plus its prior; a removal move for them. *The swap*:
  each absorbing component is also tested against a free line at its place
  (fitted on the pixels it reaches, the rest fixed), kept when the line
  beats it by more than T: without it the components, tried first, took
  true metal lines on the telluric pixels (on the mock `telluric`, 680-800
  nm, the metal lines >= 3 sigma on telluric pixels found: 76 of 104 with
  layer 2, 62 with layer 3 without the swap, 72 with it).
- *The rules*: the flag of the fitted lines on a telluric absorption
  (`FirstPassResult.on_telluric`, the criterion of `telluric_overlap`, 1 - T
  > 0.05 within 2 max(b, b_inst), with the constants of
  `component_flags.py`), and `tellurics.doublet_allowed` (a doublet with
  both lines on telluric pixels not a candidate unless it beats the
  telluric explanation by more than T). Step 1 has no doublet hypothesis to
  compare with the nuisance components, so the measure below applies the
  rule without its exception; the gain comes with the test of the doublets
  of 7e.5.

### 12.2 The measure

`benchmarks/first_pass_step1.py`, variants `fallback_tell2` (layer 2, the
shifts and the clipping), `fallback_tell23` (with layer 3 and the swap;
`tell23_noswap` the first run, before the swap), `fallback_tell3` (layer 3
on the column), `fallback_tell2_noclip`, `fallback_tell2_noshift`; on the
telluric mocks of the grid `realistic` (cases `telluric` and
`telluric_column`, R 8900 and 45000, z_em 3.5 and 4.5, seeds 0 and 1; the
two of the development set are those at R 45000, z_em 4.5, seed 0), the
spurious lines of the red side counted on the true telluric pixels (the
truth map, also without the column), the chi2 / N of the final model on the
telluric pixels of the red side without astrophysical absorption, and the
doublets (CIV, SiIV, MgII) from the fitted wavelengths on the red side, as
in 7e.0 (the false pairs, those with both lines on true telluric pixels,
the true ones found, and the same after the rule). The aggregate is
`benchmarks/results/first_pass_step1_tellurics.json` (`--report` prints the
tables). Pooled over the 8 mocks of each case (metals: the completeness of
the metal lines >= 3 sigma, pooled):

| case | variant | red: spurious / lines | on tellurics | metals | chi2/N tell. | doublets: false (on tell.) / true | after the rule | error scale |
|---|---|---|---|---|---|---|---|---|
| no column | fallback | 926/2995 = 0.309 | 863 | 0.821 | 2.21 | 950 (404) / 378 | 950 / 378 | 1.07 |
| no column | tell2 | 158/2115 = 0.075 | 118 | 0.809 | 2.31 | 389 (30) / 347 | 327 / 320 | 1.00 |
| no column | tell23 | 146/2092 = 0.070 | 105 | 0.797 | 2.01 | 388 (27) / 343 | 330 / 318 | 1.00 |
| no column | tell23_noswap | 142/2070 = 0.069 | 101 | 0.790 | 2.01 | 377 (24) / 340 | 324 / 317 | 1.00 |
| column | fallback | 38/1995 = 0.019 | 1 | 0.807 | 1.06 | 362 (8) / 364 | 321 / 317 | 1.00 |
| column | tell3 | 37/1947 = 0.019 | 1 | 0.787 | 1.06 | 328 (5) / 336 | 292 / 301 | 1.00 |

On the mock of the development set (R 45000, z_em 4.5): the fallback 252
spurious of 704 (241 on tellurics), layer 2 36 of 439 (26), without the
clipping emulated 79 of 474 (69), without the shifts (one exposure, its
shift free) 98 of 522 (90), layers 2 and 3 33 of 428 (23); with the column
10 of 411. Per mock (`--report`): at R 8900 layer 2 leaves 3-26 spurious
lines, 0-16 on tellurics; at R 45000 12-36, most of them on tellurics.
The control: `fallback_tell23` on `base_z4.5` and `control` (no tellurics in
the mocks) leaves 11 of 426 and 2 of 45 spurious lines (the fallback of 7e.2:
10 of 428, 2 of 45). The forest is not changed (its continuum -4.5 per cent
in the median under both). The time is the same (median 10 minutes).

### 12.3 Reading

1. *Layer 2 does most of the work, if the shifts of the exposures are
   known and the clipping is emulated.* The spurious lines of the red side
   fall by four (31 to 7.5 per cent), those on tellurics by seven, the false
   doublets with both lines on tellurics by thirteen (404 to 30), and the
   scale of the errors goes back to 1 (the telluric residuals had made it
   1.07-1.13, 9.4). Without the clipping, or without the shifts, half of
   the gain is lost: the combination of the exposures is what a template
   times a depth misses (Cristiani's point, measured).
2. *It does not reach the column.* With the column the spurious lines are
   1.9 per cent and none on tellurics, the chi2 / N on the telluric pixels
   1.06; with layer 2, 7.5 per cent and 2.3 (the depths of single
   exposures, the inverse-variance weights, the noise of the clipping). At
   R 45000 most of the spurious lines left are telluric residuals.
3. *Layer 3 adds little and costs a little.* On top of layer 2 it takes 13
   more spurious lines (118 to 105 on tellurics) and the chi2 / N from 2.31
   to 2.01, at 1 per cent of the metal completeness (0.809 to 0.797), with
   the swap; on top of the column it changes nothing on the red side and
   costs 2 per cent of the metals and 28 true doublets (one mock at R 45000,
   z_em 4.5, where the components take metal lines in the bands). Its prior
   (half the optical depth of the line) is a placeholder: a tighter one, or
   the components only where layer 2 leaves residuals above a threshold, to
   be measured if layer 3 is wanted.
4. *The metals.* The completeness of the metal lines is the same with
   layer 2 as with the column (0.81); the 0.82 of the fallback without a
   telluric model includes lines matched by chance by its spurious lines on
   the bands. The true doublets found go from 378 to 347 (the column: 364).
5. *The rule on the doublets, without its exception*, removes 62 false
   pairs and 27 true ones under layer 2 (and 41 and 47 with the column): most
   false doublets left are not on tellurics (ordinary coincidences of the
   red side), and the true ones on the bands are lost. The rule needs the
   comparison with the telluric explanation (the gain) that 7e.5 gives; as
   a hard veto it costs as much as it saves.
6. *For real spectra*: the shifts of the exposures from the headers (the
   keyword depends on the pipeline; not read here), and templates per
   molecule from SkyCalc runs (one run split by wavelength, as the mocks:
   the measure is optimistic on the shape of the lines). The development
   spectra (`astrocook-data`) were not attached to this session: not run.

*Proposed* (for Guido): in the chain of 7e.5, layer 2 (with the shifts and
the clipping) when a spectrum has no column and the shifts are known,
layer 1 when it has the column, layer 3 off until its prior is measured;
the rule on the doublets with its exception, in the test of the doublets of
7e.5. F54 and F172 measured on step 1 (the false doublets on tellurics from
the fitted lines, 404 to 30); they stay open until the chain uses it. F155:
the telluric model exists as a prototype. F190 (the column of a co-added
spectrum): layer 2 could make the column on the result, given the shifts
and the weights of the exposures.

## 13. The DLAs and the BALs found first (PR 7e.4, 16 December 2026)

4.5 and 4.6 (decision 3 of 7.1) in the prototype of step 1, with what 9.5
item 4 left to this PR (the forest under the DLAs and sub-DLAs, the BAL
trough) and 10.5 item 2 (the mean of the forest with the strong H I divided
out). *Result: the search finds 68 of the 71 DLAs of the grid `realistic`
with 3 false components in 134 mocks; with them the continuum under the
wings of the DLAs of the development set at z_em 3-3.5 goes from -1 to -8
per cent to -0.6 to +2.6; at z_em 4.5 it holds with the true components but
runs away in the Ly-b region with the components found (one of two mocks).
The BAL regions take the spurious lines of the red side of the mock `bal`
from 64 of 314 to 0 of 210 and its continuum under the trough from -44 to
-3 per cent, at the cost of the metal lines inside the regions. Everything
is an option of `first_pass`, off.*

### 13.1 What is in it

`astrocook/fitting/strong_absorbers.py` and the options `damped`
(`DampedOptions`) and `bal` (`BALOptions`) of `first_pass` (None, the
defaults: off; no number changes without them, checked by the tests of 7e.2
and by the `fallback` records, those of 7e.2).

- *The damped components* (`find_damped`), after the starting continuum
  (and the tellurics, 7e.3): seeded at the black runs of the spectrum
  (below max(2.5 sigma, 5 per cent) of the starting continuum, gaps of up
  to 3 pixels bridged, wider than 200 km/s, blueward of the Ly-a emission
  plus 3000 km/s), the widest first; each fitted on +-8000 km/s with a
  quadratic local continuum times the LSF of exp(-tau) of its Ly-a, the
  pixels below the model rejected iteratively (the forest absorbs on the
  wings: the fit is to their upper envelope), log N started from the width
  of the run. Accepted if log N >= `logn_min` (19.5), the chi2 / N of the
  wing pixels kept (outside the core and 3 FWHM) <= `wings_chi2_n` (2.0),
  and the Ly-b black at the same z where it is covered. Not the matched
  filter of 4.5 (a fit per black run is as cheap and gives log N), not the
  zero level free (4.1; the mocks have none), not the low ions (5.5).
- *In the model*: the damped transmission (the whole Lyman series) is a
  factor of the model of every window and of the polish; the spline is
  built again with no knot where a component absorbs more than 1 per cent
  (`knots_depth`, as 4.5) but within 3000 km/s of an emission line (no wing
  constrains the shape of an emission line: two DLAs merged at z_em 4.5
  left 19000 km/s without knots over the Ly-a emission, and the continuum
  went off by tens of per cent), and started again with the damped
  transmission divided out. A coefficient of the spline is not fitted
  where its basis function lies mostly (weight of the damped transmission
  under 0.2) under a black core.
- *The refit* (`refit`, on): after the forest and the red side, each
  component's z (+-100 km/s), log N (18.5-22.5) and b (5-60) with the
  coefficients of the spline that peak in its span, on the pixels where its
  Ly-a absorbs more than 1 per cent (at least +-3000 km/s), the free lines
  fixed; then the forest windows over the spans settled again. Its errors
  from the Jacobian.
- *The BAL regions* (`find_bal_regions`, level 1 of 4.6): the troughs by
  the criterion of Weymann et al. (1991) (the flux, smoothed over 500 km/s,
  below 0.9 of a stiff continuum, knots every 8000 km/s, over more than
  2000 km/s, from 3000 to 25000 km/s blueward of the emission) in the frames
  of CIV and SiIV on the red side, the edges extended to where the flux is
  back to 0.97 (at most 1500 km/s); the same velocities masked for CIV,
  SiIV, NV, Ly-a and OVI. The pixels of a region are out of every fit (y
  nan, a stronger form of "no free lines inside" of 4.6) and the spline has
  no knot inside. Level 2 (tau_BAL as a spline) is not done.
- *Outputs*: `FirstPassResult.damped` (z, log N, b) and `damped_errors`,
  `regions` (kind `dla` or `bal`, lam_lo, lam_hi; the `dla` regions the 1
  per cent spans), `strong` (the record of the searches and of the refit),
  `n_at_cap` (the free lines at the cap of the column).
- *10.5 item 2*: the pixels of the regions are out of the mean of the
  forest prior (`ForestPrior`), and the damped transmission is part of its
  model.
- *Lyman-limit systems* (log N 17-19, the continuum optical depth below the
  limit): not done, as 4.5 said for the first prototype.

### 13.2 The search on the grid `realistic`

`benchmarks/strong_search.py` (the searches alone, on the 134 mocks;
`benchmarks/results/strong_search.json`, `--report`), the true damped
components those of the truth with log N >= 19, matched within 500 km/s:

| class of log N | R | true | found (19.5) | median dlogN |
|---|---|---|---|---|
| >= 20.3 | 8900 | 47 | 44 | +0.00 |
| >= 20.3 | 45000 | 21 | 21 | +0.10 |
| >= 20.3 | 140000 | 3 | 3 | +0.02 |
| 19-20.3 | all | 74 | 29 | +0.05 |

The threshold: at 19.0 the search accepted 55 false components in 28 mocks
(all of log N 19.0-19.8: blends of forest lines, two Lyman-limit systems
together; 43 at R 8900), at 19.3 11, at 19.5 3 (in 3 mocks, log N 19.5-19.8), while the
DLAs were found the same (68 of 71) and the sub-DLAs went from 45 to 32 to
29 of 74. 19.5 is the default: a component of 19-19.5 left to the free
lines costs little (they reach 19), a false one costs the knots over
thousands of km/s. The missed sub-DLAs: wings above the chi2 limit (the
quadratic local continuum, near an emission line), no black run (at R 8900,
or blended), the Ly-b not black. The BAL troughs: 16 of 16 mocks with a
trough found, one false trough in the 118 without (base, R 8900, z_em 2.5,
4200-8700 km/s); the regions found are wider than the true troughs by
500-1500 km/s on each side (the edges extended to 0.97).

### 13.3 The development set

`benchmarks/first_pass_step1.py`, the fallback rule of 7e.2 and the
variants `fallback_dla` (the search), `fallback_dla_true` (the true
components given, `known`: the treatment apart from the search),
`fallback_bal`, `fallback_bal_true` (the true troughs, in the frame of the
perturbed z_em), on the mocks with a damped component of log N >= 19 or a
BAL; `benchmarks/results/first_pass_step1_strong.json`, `--report` (the
section "The strong absorbers"; `--dump` saves the arrays of a run). The
continuum on the true damped wings (the pixels where the true components
absorb 1-90 per cent, outside the red side), median bias and half the 16-84
range, in per cent; for the fallback, on the 1 per cent span (on the
wings alone, computed later: -1.0, -6.2, -6.4, -9.9, -15.2). The numbers of
`r8900`, `crowded_r8900` and `bal` are those with the knots of the Ly-b /
OVI emission kept (13.5):

| mock | fallback | found | dlogN | wings | true given | wings | lines at cap |
|---|---|---|---|---|---|---|---|
| dla (z_em 3.5, R 45000) | -1.4 (14.6) | 1/1 | +0.05 | -0.6 (2.3) | 1/1 | -0.6 (2.8) | 2 -> 0 |
| r8900 | -7.2 (9.9) | 1/1 | -0.15 | +0.6 (5.6) | 1/1 | +1.5 (6.7) | 8 -> 0 |
| crowded_r8900 | -7.9 (10.3) | 1/1 | -0.15 | -0.1 (7.8) | 1/1 | -0.2 (8.6) | 4 -> 0 |
| base_z4.5 | -9.9 (35) | 2/3 | +0.04, -0.05 | +31 (855) | 3/3 | -7.3 (9.7) | 2 -> 1 |
| subdla_lls (z_em 4.5) | -15.8 (7.4) | 2/4 | +0.13, +0.04 | +5 (525) | 4/4 | -1.7 (19.9) | 2 -> 2 |

The forest outside the spans: within 1-2 per cent of the fallback (dla
-1.3 -> -0.3, r8900 -3.5 -> -3.0, crowded -5.6 -> -5.7, base_z4.5 -5.9 ->
-4.5, subdla_lls -5.7 -> -5.8). The red side unchanged (spurious lines
92/1714 against 95/1705 pooled, the metals the same). No false damped
component on the 6 mocks. The time is the same at z_em 3.5 and R 8900;
+40 per cent at z_em 4.5 with the components found (41 against 29
minutes). The errors of log N from the Jacobian (0.00-0.01) are much
smaller than the errors (0.04-0.13): they hold the continuum and the
lines fixed.

The fallback without the damped option is slow on a DLA: on the small mock
of the tests (480-520 nm, a DLA of 20.4) 1300 s against 71 s with it, the
free lines piling up on the wings (the SVD of the fit dominates).

The BAL mock (`bal`, z_em 3.5, R 45000, the true trough 5300-10900 km/s):

| variant | region (km/s) | true px masked | other px masked | cont on the trough, red | red outside: spurious / lines | metals | forest outside the regions | Ly-b outside |
|---|---|---|---|---|---|---|---|---|
| fallback | - | 0 | 0 | -43.5 (31.6) | 60/306 | 0.78 | -1.4 (9.3) | -1.7 |
| bal | 4300-11300 | 1.00 | 3576 | -2.9 (3.8) | 0/210 | 0.62 | -0.0 (3.4) | -1.7 (12) |
| bal_true | 4900-10500 | 1.00 | 1522 | -2.1 (3.2) | 0/222 | 0.66 | -0.7 (5.6) | +0.6 (11) |

On the 5 mocks without a BAL the variants `fallback_bal` find no region and
change nothing.

### 13.4 Reading

1. *The DLAs at z_em 3-3.5 are done, at R 45000; at R 8900 the column is
   0.15 dex low.* Found, the continuum under the wings within 1 per cent in
   the median (it was 1-8 per cent low, the spline following the wings), no
   line at the cap of the column left; the search is as good as the truth.
   At R 8900 the knots kept at the Ly-b / OVI emission (13.5), inside the
   wing, trade with it: the continuum is better (+-5 instead of +-15 per
   cent) and the column 0.15 dex low (it was +0.06), with the true
   components given too.
2. *At z_em 4.5 the Ly-b region under a DLA is not determined.* With the
   true components the continuum of the wings is -7 and -2 per cent; with
   those found (the proximate sub-DLA of 19.46 missed, the others within
   0.13 dex) a DLA at the blue edge of the spectrum, in the Ly-b region,
   leaves 10000 km/s without knots over a forest of transmission 0.1-0.3,
   and the continuum there runs to 10-19 times the true one (the lines of
   the windows absorb it all). Holding the coefficients under the black
   core fixed did not change it (the stretch is the wings, not the core);
   dropping the knots only where the DLA absorbs more than 10 per cent in
   the Ly-b region took the run found to +12 per cent and the run with the
   true components from -7 to +53 (not kept). The continuum of the Ly-b
   region at z_em 4.5 needs what holds it elsewhere: the prior on the shape
   (4.3 item 3, the red side or a PCA) or a bound on the continuum against
   the forest; with a knot-free stretch it is free. A finding (F207).
3. *The sub-DLAs*: 29 of 74 found at 19.5 on the grid. A component missed
   stays as free lines (at the cap) and the spline follows its wings, as in
   7e.2; it is the price of 3 false components instead of 55.
4. *The BALs, level 1*: the mask does what it should on the red side (the
   spurious lines from 20 to 0 per cent, the continuum under the trough
   from -44 to -3) and on the forest outside the regions; the cost is the
   metal lines inside the regions (0.78 to 0.62, the regions found 1000-1500
   km/s wider than the trough on each side: the extension of the edges to
   0.97), and the regions of Ly-a and NV on the Ly-a / NV emission, where
   the spline interpolates without data (+35 per cent, 13.5).
   Level 2 (tau_BAL under the narrow lines) gives the metals back; a
   narrower edge (0.95) is the cheap step.
5. *The lines at the cap* (`n_at_cap`) go to 0 where the DLAs are found:
   the cap of 19 is now a property of the free lines, as 4.5 wants; a line
   at the cap is a damped component missed.

*Proposed* (for Guido): `damped` on in the chain of 7e.5 at z_em <= 4 (or
on everywhere with the Ly-b region at z_em 4.5 left to the prior on the
shape); the BAL regions on, with the edges to 0.95, level 2 when the metals
in the regions are needed; the Lyman-limit systems with the Ly-b forest of
7e.7.

### 13.5 After the figures (17-18 December 2026)

The figures of the continuum before and after on each mock (a page for
Guido, not in the repository: the scripts in the scratchpad of the session;
`--dump` of `first_pass_step1.py` saves the arrays) showed two things the
medians hid:

- *The wing of a DLA over the Ly-b / OVI emission* (`r8900`,
  `crowded_r8900`, z_em 3.5: the emission at 462 nm, the wing at 1 per cent
  452-486 nm). Ly-b and OVI were not among the emission lines whose knots
  stay (`EMISSION_NM`, the list of the denser knots); one cubic piece over
  the wing missed the emission by +-15 per cent, the median +2.5 hiding it.
  Now `EMISSION_KEEP_NM` (`EMISSION_NM` and 102.57, 103.38 nm) keeps the
  knots within 3000 km/s of them inside a span or a region; the list of the
  denser knots is unchanged, the fallback too (Guido, 17 December 2026).
  The continuum of the wings goes to +0.6 (5.6) and -0.1 (7.8) per cent, the
  column of the DLA to 0.15 dex low (13.4 item 1).
  *One knot at the peak instead* (Guido, 18 December 2026): of the two
  lines, the knot nearest to each peak is the same pair at R 8900 (knots
  every 4000 km/s, the peaks 2400 km/s apart), so the results were the
  same; one knot at the peak of the blend (102.9 nm), the others in the
  wing dropped, takes the column back (-0.03 dex, 0.00 with the true
  component given), but the continuum of the wing to RMS 10.9 per cent
  (6.2 with two knots), +20 per cent on the red wing (one cubic piece over
  13000 km/s), and the lines of tau_0 1-3 off by more than 0.1 dex from 16
  to 30 per cent; on the mock `bal` it never enters (the OVI region does
  not hold the peak), and the numbers go back to those without the knots
  (the Ly-b region +19 per cent). The column is right by a compensation of
  two errors of the continuum: kept, the two knots (Guido, 22 December
  2026), the column of such a DLA a known limit (F208): inside a wing the
  emission and the wing are degenerate without a model of the shape of the
  emission (the refit with the low ions of 7e.5, or the prior on the shape
  of 4.3 item 3, as F207).
- *The BAL regions on an emission line*: the regions of Ly-a and NV of the
  mock `bal` fall on the Ly-a / NV emission (527-550 nm); masked, the
  spline interpolates over the peak without data: up to +35 per cent (the
  median on the true BAL pixels of the forest +34; up to +100 before the
  knots of the Ly-b / OVI emission were kept, which also took the Ly-b
  region outside the regions from +19 to -1.7 per cent). To be decided: the regions not masked on an
  emission line, or level 2 (the data kept).

### 13.6 The error of the continuum by scale and on the lines

The median and the 16-84 range say how wrong the continuum is, not on which
scale nor what it costs (Guido, 17 December 2026).
`benchmarks/continuum_errors.py` (from the arrays of `--dump` and the truth;
`benchmarks/results/continuum_errors.json`) splits delta = C / C_true - 1
on a set of pixels into its slow part (the running mean over 8000 km/s on
the set: level and tilt, which move the mean transmission of the forest)
and the rest (the scale of the knots, which moves the single lines), and
gives the error of the column of each true line, detected (3 sigma) and not
saturated (tau_0 < 3), that the continuum alone makes, by the apparent
optical depth: N' / N = 1 + int ln(1 + delta) dv / int tau dv over +-2
sqrt(b^2 + b_inst^2) (for a profile fit about 0.6 of this: a constant
offset under a Gaussian line). The wings of the true DLAs (RMS, slow, fast
in per cent; the median |dlog N| of the lines with tau_0 0.3-1 and 1-3,
and the share above 0.1 dex):

| mock | variant | RMS | slow | fast | tau_0 0.3-1 | tau_0 1-3 |
|---|---|---|---|---|---|---|
| dla | before | 13.0 | 8.6 | 6.7 | 0.041 (0.37) | 0.031 (0.35) |
| dla | found | 2.0 | 1.2 | 1.3 | 0.028 (0.01) | 0.009 (0.00) |
| r8900 | before | 11.4 | 9.2 | 4.6 | 0.083 (0.63) | 0.049 (0.41) |
| r8900 | found | 6.2 | 1.8 | 4.8 | 0.089 (0.48) | 0.034 (0.16) |
| crowded_r8900 | before | 12.1 | 10.0 | 4.6 | 0.101 (0.67) | 0.054 (0.41) |
| crowded_r8900 | found | 6.5 | 3.3 | 4.2 | 0.135 (0.72) | 0.053 (0.20) |
| base_z4.5 | true given | 12.3 | 9.3 | 7.7 | 0.215 (0.78) | 0.067 (0.28) |

Reading:
1. *The DLAs remove the slow error, not the fast one.* At R 8900 the slow
   part goes from 9-10 to 2-3 per cent, the part on the scale of the knots
   stays at 4-5: it is the error of the continuum of the forest at R 8900
   that 7e.2-bis and 7e.2-ter found (the shape from window to window), not
   of the DLA. At R 45000 both go to 1-2 per cent.
2. *The lines that the continuum decides are the weak ones.* For tau_0 <
   0.3 (a depth of a few per cent, detected at S/N 100) the median |dlog N|
   is 0.15-0.4 dex everywhere, before and after, even where the continuum
   is within 2 per cent: such a line needs the continuum to 1 per cent or
   better, which step 1 does not give. For tau_0 1-3 the DLA takes the share
   above 0.1 dex from 35-41 per cent to 0-20.
3. *The forest outside the DLAs* has an RMS of 5-10 per cent at both
   resolutions, with 0.1-0.2 dex on the lines of tau_0 0.3-1: the continuum
   of step 1 in the forest is the limit of the columns of the forest, and
   the error of the continuum should be part of their error (the pull of the
   continuum, with its covariance from the spline: a PR of its own,
   proposed).

## 14. The continuum after 7e.4: the plan (Guido, 22 December 2026)

*Where it stands* (sections 10-13): the slow error of the continuum (level
and tilt over 8000 km/s) is 2-3 per cent once the DLAs are found first;
the error on the scale of the knots in the forest stays 4-5 per cent at R
8900, and over the whole forest 5-10 per cent at both resolutions; the
largest errors, those a user sees, are on the emission lines: +15 per cent
on the Ly-b / OVI emission under the wing of a DLA (F208), up to +35 where
a BAL region covers the Ly-a / NV emission (13.5), the Ly-b region at
z_em 4.5 under a DLA (F207). A prior on the level (7e.2-bis) and a penalty
on the curvature (7e.2-ter) did not help: the spline does not know where
the emission is, and where it has no data it interpolates.

*Decided*:
1. No predictor of the continuum trained on a library (PCA, autoencoders,
   4.3 item 3): the training is not feasible at high resolution, the
   primary target of Astrocook.
2. *The continuum on a template* (PR 7e.4-bis): the flux divided by a
   quasar composite at z_em (`core/templates.py`, `qso_composite`, the
   file of V1), the spline fitted to the ratio: the fitter knows where the
   emission lines are, and the spline models only how this quasar differs
   from the composite. The composite (Guido, 22 December 2026;
   `docs/templates.md`): Stevans et al. 2014 below 1200 A and Harris et
   al. 2016 at 1130-2500 A, both corrected for the H I absorption, so the
   blue side is an unabsorbed continuum and the ratio has no mean forest
   to undo; Vanden Berk et al. 2001 at 2500-3900 A; Glikman et al. 2006
   above 3600 A. The emission lines of the mocks take their positions from
   Vanden Berk et al. 2001 (`QSO_EMISSION_LINES_FULL`) and are Gaussians,
   not the profiles of the composite: the measure on the mocks is of a
   template that does not match the true shape, not optimistic.
3. *The knots placed strategically*, not on a uniform grid: on the peak
   and the sides of each emission line of the template (where the ratio
   changes from object to object: the Baldwin effect, the blueshift of
   CIV), sparse where the ratio is smooth (the forest, the continuum
   between the lines).
   *Two variants* (22 December 2026): (a) the flux divided by the
   composite, the spline on the ratio with the knots of item 3; (b) the
   hybrid: the composite split into a smooth continuum and the profiles of
   its emission lines (the profiles of the composite, not Gaussians), each
   line with a free amplitude and velocity shift fitted on its visible
   part (the red wing of Ly-a, the CIV outside the forest), a spline with
   few knots for the rest. The reason for (b): the emission lines vary
   from quasar to quasar (the equivalent width by a factor 2, the Baldwin
   effect; the CIV shifted by 0-3000 km/s; z_em from a catalogue off by
   hundreds of km/s), and where the data are missing (under a BAL, the
   wing of a DLA) (a) imposes the amplitude and position of the
   composite, while (b) measures them on this quasar and extrapolates a
   peak of the right shape. About 12 parameters instead of dense knots;
   the shifts give z_em (7b.3). The knots of item 3 then model only what
   the profiles of the composite miss. Neither variant removes the error
   of the forest on the scale of the knots (4-5 per cent at R 8900, the
   degeneracy of the continuum with the free lines): there the remedies are
   the Lyman series in step 3 (item 6) and the declared uncertainty (item
   5).
4. *An oracle* in the same PR: the continuum fitted with the true lines
   given, the ceiling of any continuum fitted with the lines, against which
   the template is read.
5. *The uncertainty of the continuum* (PR 7e.4-ter, 7b.4): the covariance
   of the coefficients of the spline, as a band and in the errors of the
   columns; on the weak lines of the forest the continuum is the largest
   error (13.6 item 2) and today no error bar carries it.
6. *The continuum free in step 3* (5.6): the identifications, the Lyman
   series above all, constrain it.

*The measure on real continua*: the mocks have synthetic continua; the
twins and the development spectra (`astrocook-data`, aggregates only in
this repository) say how much the composite helps on a real quasar.

z_em: the template needs it; the mocks know it, a real spectrum has it from
its catalogue or from 7b.3 (which can use the same template).


## 15. The continuum on a template: two variants measured (PR 7e.4-bis, 22-23 December 2026)

Both variants of section 14 item 3 are options of the prototype
(`first_pass_arrays(template=TemplateOptions(...))`, code in
`fitting/continuum_template.py`), off by default. A third option,
`envelope`, was added on the way (15.3): without it neither variant works.
*Measured on the 16 mocks of the development set (15.2-15.6) and on the twins
of the 7 development spectra (15.7); the measure on the real spectra is still
running.*

In short: the divided spline (a) started on the envelope takes the error of
the forest from 7 to 3 per cent (the median of the mocks) and is the best of
the four in the forest; its price is more spurious weak lines on the red
side. The hybrid (b) is as good or better away from Ly-a, but misses the
blue wing of the Ly-a emission by up to 35 per cent. *On the twins, whose
continua are real, the order is reversed*: the plain spline is the best in
the forest. Neither is the best everywhere, and the BIC of the forest tells
which to take in 19 cases of 22: the choice goes to PR 7e.4-quater (15.8,
measured in section 16).

### 15.1 What is in it

- *(a) divide*: C = T S, T the composite at z_em, S a cubic B-spline with
  knots at 0, +-1500, +-3000 km/s from the peak of each emission line,
  every 2000 km/s on the red side and every 4000 in the forest and in the
  Ly-b region.
- *(b) hybrid*: C = T_c S + sum a_k P_k(v - s_k), T_c the composite with its
  main emission lines removed (a power law under each), P_k the profiles of
  OVI (with Ly-b), Ly-a, NV, SiIV, CIV, CIII] and MgII. The amplitude and the
  shift of each line are free, the shift linearised and the profile moved
  after each solution of the whole spectrum.
- Both are linear in the coefficients, so the windows, the polish and the
  refit of the DLAs use them as the plain spline.
- *Priors*, Gaussian and wide where there are data: the curvature of the
  ratio from knot to knot (0.1 of its level; 0.03 measured for the hybrid),
  the amplitude of a line (50 per cent), its shift (500 km/s; 1500 for SiIV
  and CIV). First values, not tuned.
- The composite below 1200 A is a step function in its file (bins of 3-5 A):
  interpolated smoothly here (F210).

The variants of `benchmarks/first_pass_step1.py`: `<variant>+divide`,
`<variant>+hybrid`, with `_c<curvature>` and `_e` (the envelope), and
`<variant>+env` (the plain spline with the envelope). Here `<variant>` is
always `fallback_strong` (the DLAs and the BALs found first, section 13).

### 15.2 The oracle

The continuum fitted with the true lines given
(`benchmarks/continuum_oracle.py`, `results/continuum_oracle.json`): what
the form of the continuum cannot do, without the degeneracy with the lines.
RMS in per cent, the median of the mocks that have the set (one mock for the
BAL):

| set | plain | divide | hybrid (c 0.03) |
|---|---|---|---|
| forest | 2.3 | 1.0 | 0.9 |
| Ly-b region | 1.1 | 0.6 | 0.4 |
| red side | 0.6 | 0.5 | 0.6 |
| wings of the DLAs | 7.7 | 8.4 | 4.2 |
| 3000 km/s around OVI | 1.6 | 0.6 | 0.4 |
| 3000 km/s around Ly-a | 4.8 | 1.6 | 3.6 |
| BAL, red side | 7.9 | 4.1 | 4.7 |
| BAL, on the Ly-a / NV emission | 16.5 | 42.9 | 16.9 |

The form of the plain spline allows 2.3 per cent in the forest and the fit
makes 7: most of the error of step 1 in the forest is the degeneracy with
the lines, not the knots.

### 15.3 The start of the forest, and the envelope (F209)

The first runs of both variants were worse than the plain spline in the
forest (15.4, the columns without envelope). The trace of the windows gave
the cause, which is there with the plain spline too: *the continuum from
which the forest starts is 50-75 per cent too low* in 13 of the 16 mocks
(all but `base_z2.5`, `emission`, `snr10`). The asymmetric clipping of the
start does not reach the continuum in a resolved, saturated forest, and the
polish after the red side, whose model has no forest line yet, pulls it down
again. The forest is then fitted from Ly-a blueward, each window against
the coefficients of its blue neighbours frozen too low: the free ones
overshoot, the lines absorb the excess, and the error passes to the next
window.

*The envelope* (`envelope=True`): in each 1500 km/s blueward of Ly-a the
0.95 quantile of the flux averaged on 50 km/s, as one point of 5 per cent,
in place of the pixels, in the start and in the polish until the windows of
the forest run; the points more than 10 per cent below the fit are left
out. First values, not tuned. The RMS of the starting continuum in the
forest, per cent:

| mock | plain | plain + env | divide + env | hybrid + env |
|---|---|---|---|---|
| r8900 | 53 | 23 | 12 | 11 |
| dla | 55 | 22 | 8 | 11 |
| bal | 49 | 66 | 42 | 7 |
| base_z4.5 | 76 | 86 | 20 | 19 |
| emission | 32 | 72 | 6 | 9 |
| base_z2.5 | 30 | 24 | 5 | 6 |

The plain spline does not profit much from the envelope: it does not know
where the emission is. The two options need each other.

### 15.4 The development set

`results/first_pass_step1_template.json` (the records without their
windows) and `results/continuum_errors_template.json`. The RMS of the
continuum in the forest, per cent (outside the DLAs and the BALs; "-": not
run):

| mock | plain | plain + env | divide | hybrid | divide + env | hybrid + env |
|---|---|---|---|---|---|---|
| base_z2.5 | 3.1 | 2.7 | - | - | 0.9 | 6.6 |
| emission | 5.4 | 4.5 | - | - | 1.1 | 9.0 |
| control | 5.7 | 7.2 | - | - | 1.9 | 10.4 |
| snr10 | 6.0 | 6.0 | - | - | 3.9 | 4.9 |
| crowded_r45000 | 6.8 | 7.2 | - | - | 1.7 | 12.0 |
| forest_metals | 6.9 | 7.1 | - | - | 2.8 | 12.9 |
| proximity | 2.6 | 5.1 | - | - | 1.6 | 16.2 |
| base_z3.5_snr100 | 4.6 | 7.2 | - | - | 2.4 | 14.5 |
| r8900 | 4.8 | 5.7 | 11.8 | 11.1 | 4.4 | 6.1 |
| crowded_r8900 | 6.7 | 5.8 | 7.1 | 8.8 | 3.8 | 5.8 |
| dla | 10.3 | 9.3 | 40.2 | 32.5 | 2.3 | 6.9 |
| bal | 6.9 | 2.4 | 54.2 | 38.0 | 2.7 | 1.4 |
| base_z4.5 | 50.1 | 12.8 | 83.2 | 34.7 | 6.0 | 5.9 |
| subdla_lls | 16.2 | 24.0 | - | - | 6.2 | 7.5 |
| telluric | 14.1 | 12.9 | - | - | 5.8 | 6.1 |
| telluric_column | 54.5 | 9.3 | - | - | 5.9 | 5.6 |

Over the 16 mocks (the RMS the median of the mocks, in brackets the worst;
the lines summed or the median):

| | plain | plain + env | divide + env | hybrid + env |
|---|---|---|---|---|
| forest, RMS % | 6.8 (54) | 7.2 (24) | 2.8 (6.2) | 6.8 (16) |
| forest, slow / fast part % | 4.4 / 4.5 | 4.7 / 4.8 | 1.7 / 1.7 | 5.0 / 4.6 |
| Ly-b region, RMS % | 3.0 (857) | 3.2 (226) | 2.9 (36) | 2.4 (12) |
| wings of the DLAs (7 mocks), RMS % | 17 (996) | 52 (460) | 9.8 (65) | 64 (98) |
| around OVI, RMS % | 4.7 (161) | 2.6 (61) | 1.6 (9.6) | 1.6 (7.6) |
| around Ly-a, RMS % | 6.9 (28) | 7.2 (32) | 3.2 (39) | 9.7 (30) |
| red side, RMS % | 0.7 (2.0) | 0.5 (1.9) | 0.7 (1.7) | 0.8 (1.7) |
| forest lines, tau_0 0.3-1: share off by > 0.1 dex | 0.47 | 0.44 | 0.26 | 0.41 |
| forest lines, tau_0 1-3: share off by > 0.1 dex | 0.11 | 0.10 | 0.04 | 0.09 |
| spurious lines in the forest | 488 | 314 | 282 | 326 |
| H I lines of log N > 13 found (median) | 0.86 | 0.86 | 0.86 | 0.86 |
| spurious lines, red side, without the 2 telluric mocks | 64 | 41 | 115 | 148 |
| metals found, red side (median) | 0.85 | 0.88 | 0.87 | 0.87 |
| log N of the DLAs and sub-DLAs, RMS dex | 0.092 | 0.091 | 0.083 | 0.099 |
| CPU, hours | 8.3 | 6.6 | 6.2 | 6.4 |

### 15.5 The cases of 7e.4

- *F207* (the Ly-b region under a DLA at z_em 4.5): the runaway to 10 times
  the true continuum is gone on `base_z4.5` (RMS in the Ly-b region 857 per
  cent plain, 17 with the envelope, 13 divide, 5 hybrid; in the wings 996,
  52, 10, 95). It is reduced, not solved: the wings of `subdla_lls` stay at
  65 (divide) and 87 per cent (hybrid), its Ly-b region at 36 and 6.
- *F208* (the column of the DLA of `r8900` and `crowded_r8900`): from -0.15
  to -0.05 dex, with the envelope alone too (-0.05, -0.04); the hybrid
  -0.03. The gain is in the start, not in the shape of the emission. The
  continuum of the wing is the same (5-8 per cent). On `base_z4.5` the
  error of log N of the DLA grows instead, from -0.05 to 0.12-0.16 dex in
  the variants with the envelope, the plain spline included.
- *The BAL on the Ly-a / NV emission* (`bal`): not solved. RMS 32 per cent
  plain, 90 with the envelope, 64 divide, 21 hybrid. The hybrid is the only
  one that improves, near its ceiling (17): the amplitude of a peak without
  data is a guess. On the red side the BAL regions go from 10 to 4-8.

### 15.6 Reading

1. *Neither option helps alone.* The envelope alone leaves the median of
   the forest where it was (7.2 per cent, against 6.8); it takes away the
   runaways, a third of the spurious lines of the forest and a fifth of the
   CPU time. The template alone is worse than the plain spline (5 mocks).
   Together, with (a), the forest goes to 2.8 per cent and both the slow and
   the fast part fall by more than half; it was the fast part that 7e.2-bis,
   7e.2-ter and 7e.4 could not move.
2. *The hybrid fails in one place.* Between 118 and 121.5 nm rest its
   continuum is 8-34 per cent too high (the median; RMS 21-38) on five mocks
   at R 45000 without a DLA; from 104 to 114.5 nm it is within 1-2 per
   cent, as (a). The cause is
   probably the profile: the Ly-a of the composite has broad wings, that of
   the mocks is a Gaussian, and the few knots of S cannot take the blue wing
   back, over a forest that lets the continuum go up. On a real quasar the
   wings of the composite may be right: *the mocks cannot judge this*.
   Knots on the blue wing of Ly-a in the hybrid are the obvious remedy, not
   tried.
3. *The price of the template on the red side*: 115 spurious lines (divide)
   and 148 (hybrid) against 64, most of them at the highest S/N
   (`base_z3.5_snr100`: 47 and 31, from 13). Probably the small structures
   of the composite (weak emission lines, noise) that the mocks do not have
   and the ratio must undo; on real quasars part of them is real. Not
   verified.
4. *The weak lines*: for tau_0 < 0.3 the continuum still moves 75 per cent
   of the columns by more than 0.1 dex (82 plain). 7e.4-ter stays needed.

*Caveats*: the emission lines of the mocks are Gaussians, their continuum
between them is smooth; the z_em given is off by a draw of sigma 500 km/s
(larger errors and the blueshifted CIV, for which the hybrid was designed,
are not measured); one mock has a BAL; the constants of the envelope and the priors are first
values; the two variants without the envelope were run on 5 mocks only.

### 15.7 The twins of the development spectra

`benchmarks/first_pass_real.py --kinds twin`: the pixels, the errors and the
continuum of each of the 7 development spectra, with the forest, the
Lyman-limit systems and the metals of the realistic mocks (98-161 nm rest).
The true continuum is that of SQUAD, a real shape. Only aggregates are given
here (the spectra are private). RMS in per cent, the median of the 7 (in
brackets the worst), outside the damped components; the lines summed:

| set (nm rest) | plain | plain + env | divide + env | hybrid + env |
|---|---|---|---|---|
| OVI (102-104.5) | 1.6 (5.6) | 1.7 (5.3) | 0.7 (2.0) | 1.2 (3.1) |
| forest (104.5-118) | 0.9 (2.8) | 1.1 (1.6) | 3.0 (4.7) | 3.5 (15.7) |
| blue wing of Ly-a (118-121) | 1.4 (5.0) | 1.2 (9.3) | 1.9 (3.3) | 10.2 (31.9) |
| peak of Ly-a (121-122.5) | 1.3 (17.7) | 0.7 (17.8) | 4.5 (16.6) | 2.9 (12.4) |
| red side (126-137) | 0.4 (3.0) | 0.4 (3.0) | 0.7 (2.0) | 0.8 (1.7) |
| spurious lines, forest | 473 | 332 | 519 | 574 |
| spurious lines, red side | 474 | 482 | 682 | 517 |

*The form alone*: each continuum fitted to that of SQUAD, without lines nor
noise (RMS in per cent, the median of the 7):

| set | plain | divide | hybrid |
|---|---|---|---|
| OVI | 1.1 | 0.9 | 0.4 |
| forest | 0.7 | 0.8 | 0.7 |
| blue wing of Ly-a | 0.5 | 0.9 | 0.4 |
| peak of Ly-a | 0.5 | 1.8 | 0.8 |

1. *The plain spline is near what its form allows*, and the envelope takes
   away a third of its spurious lines in the forest.
2. *The quasars are not the composite*: relative to the rest of the spectrum
   the peak of Ly-a goes from 0.5 to 1.1 times that of the composite (weaker
   in 6 of 7), the Ly-b region from 0.6 to 3.4 times (the spectra are not
   flux-calibrated). The mocks checked (5) stay within 0.7-1.2 and favour (a).
3. *The failure of (b) on the blue wing is there too*, so the Gaussian lines
   of the mocks (15.6, item 2) are not its only cause. The form could follow
   the wing: the error is in the fit, probably a high continuum paid by more
   lines while the red side alone sets the amplitude of Ly-a (not verified).

*Caveats*: the continuum of SQUAD is a smooth curve by construction, which
favours a spline; only one twin has a dense forest (z_em > 3).

### 15.8 Which continuum: a choice by the data

The plain spline and (a), both with the envelope, on the 23 cases with a
known continuum (16 mocks, 7 twins); the RMS over 104.5-120.5 nm rest, and
the rules that a run could apply without the truth:

| rule | RMS %, median | the better one taken |
|---|---|---|
| always plain + env | 5.5 | 5 of 23 |
| always divide + env | 3.0 | 18 of 23 |
| divide if less than 40 per cent of the pixels are above 0.95 | 2.5 | 21 of 23 |
| the lower BIC | 2.5 | 19 of 22 |
| the better one | 2.5 | 23 of 23 |

The BIC is that of the same pixels, residuals clipped at 6 sigma, 3 parameters
per line of the forest (not computed for `bal`, whose arrays have invalid
values there; the plain spline is taken in the median). The threshold on the
clear pixels was chosen on these cases, and the density of the forest is not
the cause alone: at z_em about 2.5 the mocks prefer (a), the twins mostly the
plain spline. The BIC sees both the density and the likeness to the
composite, and needs no threshold. Its three errors cost 0.6, 1.1 and 4.1
per cent of RMS.

### 15.9 Decisions and open points

1. *Decided (Guido, 23 December 2026)*: the choice by the BIC between the
   plain spline and (a), both with the envelope, in PR 7e.4-quater; (b) is
   not proposed. The uncertainty of the continuum after it (7e.4-ter): the
   covariance of the chosen one, and the difference between the two as the
   systematic part, scaled on the mocks and the twins. The BIC is not to be
   used as a weight: its differences are mostly of hundreds, the weights
   would be 0 and 1.
2. *Still to do*: the 7 real spectra (running; there the continuum of SQUAD
   is a reference, not the truth), reported in a PR of its own; a z_em off by
   more than 500 km/s; the red side at high S/N; the choice zone by zone.
3. The references of the composite (`docs/templates.md`) were completed and
   checked through web searches only: the sites of the articles are not
   reachable from the cloud session, so the statements on the samples and
   on the H I corrections are to be verified on the articles.

## 16. The choice of the continuum by the data (PR 7e.4-quater, 23-24 December 2026)

*Measured on the 16 mocks of the development set and on the twins of the 7
development spectra (only aggregates of the twins are given: the spectra are
private); the real spectra belong to the PR that follows 7e.4-bis.*

In short: the BIC of the forest takes the better of the two continua in 19
cases of 23 and brings the median RMS from 6.1 (always the plain spline) or
3.7 (always the composite) to 2.4 per cent, 1.7 being the best that a choice
can do. The red side fitted once with the plain spline removes the spurious
lines that the composite added there (40 against 115). It costs 1.9 times a
single fit: the red side is 7 per cent of the time, so that sharing it saves
little. Off by default.

### 16.1 What is in it

`first_pass(..., choice=ChoiceOptions())`, code in
`fitting/continuum_choice.py`; None (the default) changes nothing (six
variants of the first pass checked bit by bit against master). It sets
`envelope` itself, and is not combined with `template`, `forest_prior` and
`forest_stiffness`.

1. *The red side is fitted once*, with the plain spline: its lines, the scale
   of the errors, the damped components and the BAL regions are common.
2. *The forest is fitted twice* from there, with the plain spline and with
   the divided composite, each started again on the envelope (16.3).
3. *The BIC*: the pixels of the forest where every model is valid, residuals
   clipped at 6 sigma, 3 parameters per line. The masked BAL regions gave NaN
   in 15.8: they are now left out, and `bal` is computed too.
4. If the composite wins, the continuum and the lines of the red side stay
   those of the plain spline, joined over 2000 km/s redward of the Ly-a peak.

The result holds both candidates (`choice["candidates"]`), for the systematic
part of the band of 7e.4-ter. The first pass is now split into stages
(`prepare`, `red_side`, `forest_side`, `finish`) that can be saved between
one and the next: `benchmarks/continuum_choice.py` runs them, resumes a run
cut short, and compares the rules without fits (`--report`,
`results/continuum_choice.json`).

### 16.2 The false BAL regions

The search of 13.1 (a stiff continuum on the red side) finds one false region
in the 118 mocks without a trough and one in the 7 real development spectra
(none in the twins): the stiff continuum passes above an unabsorbed flux. A
false region removes good pixels from the fit and from the BIC.

`BALOptions(recheck=True)` (off by default, on in the measures of this
section) fits the composite with the regions masked, passes across them, and
measures the trough again: a region is kept if the widest stretch with a
smoothed flux below 0.9 is at least 1500 km/s. On the grid `realistic` (134
mocks) the 16 true troughs are all kept and the false one is dropped, with
the damped components unchanged (`results/strong_search.json`); the one of
the real spectrum is dropped too. The true troughs measure 2088 km/s or more,
the false ones 1118 and 0. *The threshold was set on these cases*: a real
trough narrower than 1500 km/s would be lost. Two other tests, on a stiff
template and on a plain interpolation, do not separate true from false.

### 16.3 A swing of the spline at the start of the forest (F212)

In the first version the plain forest went on from the red side and the
composite was refitted whole. In 2 of the first 7 cases (one per continuum)
the spline between the forest and the Ly-a emission swung to several times
the continuum, down to negative values: the smoothing of the refit is 100
times weaker than that of the start, and the points of the envelope there are
few. One composite ended with an RMS of 115 per cent. Now both start alike
and the coefficients of the forest are held at the start in the refit of the
red side: that case ends at 3.8 per cent, the other 8 forests refitted for
comparison move by 0.2 or less. All the numbers below are with this start.
*The option `envelope` alone still has the swing*: correcting it changes the
numbers of 7e.4-bis, and is left to Guido.

### 16.4 The rules compared

RMS over 104.5-120.5 nm rest, outside the damped components, as in 15.8;
"lost": the RMS lost against the better one when a rule errs.

| rule | median % (worst) | mocks: better one | twins: better one | largest losses, % |
|---|---|---|---|---|
| always plain | 6.1 (13.4) | 2 of 16 | 5 of 7 | 9.0, 6.3, 6.2 |
| always composite | 3.7 (7.1) | 14 of 16 | 2 of 7 | 3.2, 3.0, 1.9 |
| *BIC, forest* | 2.4 (7.1) | 14 of 16 | 5 of 7 | 3.8, 0.6, 0.4, 0.1 |
| BIC, forest and Ly-b | 2.4 (7.1) | 14 of 16 | 6 of 7 | 3.8, 0.6, 0.4 |
| BIC, Ly-b region alone | 4.1 (8.8) | 11 of 16 | 3 of 7 | 5.1, 4.8, 3.2 |
| BIC, forest, coefficients counted | 2.4 (8.8) | 13 of 16 | 5 of 7 | 4.8, 3.8, 0.6 |
| BIC, first 2 windows of the forest | 1.7 (7.1) | 15 of 16 | 6 of 7 | 0.6, 0.4 |
| BIC, first 4 windows | 2.4 (8.8) | 12 of 16 | 6 of 7 | 4.8, 3.8, 2.6 |
| BIC, first 6 windows | 2.4 (8.8) | 13 of 16 | 6 of 7 | 4.8, 3.8, 0.6 |
| the better one | 1.7 (6.6) | 16 of 16 | 7 of 7 | |

1. *The four errors of the BIC*: one is costly (`proximity`, 5.2 instead of
   1.4 per cent), the others cost 0.6 or less. They are not all near ties: the
   difference is +245 on `proximity` and -22000 on `base_z4.5`.
2. *The first two windows* do best, but four and six do worse: the order is
   not that of a rule that improves with the data, and 21 against 19 of 23 is
   not a significant difference. A clue, not a rule to adopt.
3. The BIC has to be read with care at z_em 4.5: differences of -9000 to
   -22000 come from the OVI and Ly-b edge of the forest (102-105 nm), where the
   plain spline fails, not from the set scored here.

### 16.5 Zone by zone

- *The red side*: 40 spurious lines (14 mocks, without the two with
  tellurics), against 41 of the plain spline and 115 of the composite in 15.4.
  The gain comes from fitting the red side once, before the join, whose width
  (0, 1000, 2000 or 4000 km/s) moves the medians around Ly-a by 0.2 per cent
  on the mocks and up to 0.6 on the twins, in opposite directions: 2000 is a
  convention.
- *Window by window in the forest* (the continuum of the lower BIC in each
  core, without a refit): median 3.7 per cent on the mocks and 1.4 on the
  twins, against 4.1 and 1.3 of the single choice. No clear gain, and the
  steps between the windows would have to be joined: not proposed.
- *Spurious lines of the forest*, with the choice: 292 on the mocks and 349
  on the twins (plain 289 and 330, composite 294 and 511).

### 16.6 The cost

| CPU hours | red side | forest, plain | forest, composite | all |
|---|---|---|---|---|
| 16 mocks | 0.5 | 4.3 | 4.2 | 9.0 |
| 7 twins | 0.6 | 2.2 | 2.7 | 5.5 |

1.9 times one fit with the plain spline. The red side is 7 per cent, so
fitting it once does not reduce the cost much. The two forests are
independent: on two processes the elapsed time is that of one fit (the
prototype runs them in sequence). An early choice, on the first windows, is
the only real saving; it needs more cases than these (16.4, item 2).

### 16.7 What it does not solve

*The region of Ly-b at z_em 4.5* (F207). On the 4 mocks at z_em 4.5 the
composite does worse here than in 15.4: 25-96 per cent there, against 13-36,
and in the wings of the DLAs 65-350 against 10-65. The start of that region is
the same with the coefficients held or not, so the hold is not the cause; the
runs differ only in small ways (the lines of the red side), to which the
runaway is sensitive. The forest is close to 15.4 in most mocks, but not in all
(composite, per cent: `base_z3.5_snr100` 4.3 from 2.4, `dla` 3.7 from 2.3,
`forest_metals` 1.6 from 2.8; the median 3.8 from 2.8, plain spline 7.4 from
7.2).

### 16.8 For Guido

1. The default of the prototype in the chain of 7e.5: the BIC of the forest
   is proposed, with the recheck of the BAL regions.
2. The swing with `envelope` alone (F212): to be corrected as here?
3. The early choice on the first windows: worth a measure on the grid
   `realistic`? It would take the cost from 1.9 to about 1.1-1.2 (estimated
   from the number of windows, 2 of 13, not measured).
4. F207 is now the largest error left, and no choice between the two
   continua removes it.
