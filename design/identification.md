# Identification as a comparison between hypotheses

Design document of phase 7, PR 7c.2 (`ROADMAP.md`, phase 7, block 7c).
Written on 18 November 2026 and read by Guido the same day: his
decisions, and the proposals added after his questions (accepted the
same day), are in the last section. No production code comes with this document: the experiment of
section 4 is `benchmarks/identification_hypotheses.py`.

The goal of the block (phase 7): *every absorbed region accounted for,
identified or explicitly unidentified, with alternatives and a
credibility, tellurics recognised*. The proposal, in one paragraph: the
absorbed regions are found by a detector of their own (not by the clipping
of the continuum), grouped by the transitions that can link them; for each
group a short list of alternative hypotheses (metal X at z, Ly-a, an
unidentified line, telluric, BAL or DLA from 7b), each a forward model of
all its lines convolved with the resolution, measured on the same pixels by
`evaluate_model` (PR 7a.5); a cheap evaluation for all (N and b from the
apparent optical depth), a short fit for the finalists; the credibility of
each the weight exp(-ΔIC/2) of an information criterion, BIC or the SpIC of
Webb et al. (2021) by the experiment of section 4; the alternatives kept
with their weights in the data structure of 7c.3.

The block closed on 30 November 2026 (PR 7c.Z): what the prototype
taught, and what moves to block 7e, are in the last section.

## 1. The current algorithm and its numbers

`identify_lines` (`astrocook/core/spectrum_lines.py`, recipe
`absorbers.identify_lines`, default multiplets `CIV,SiIV,MgII,Ly_ab`):

1. *Regions.* The absorbed pixels are the mask `abs_mask` of
   `find_absorbed` (`find_absorbed_regions`, `core/spectrum_operations.py`):
   the pixels below the running mean of the iterative clipping of the
   continuum by more than kappa = 2 sigma (window 5000 km/s in the forest,
   400 on the red side). Contiguous pixels (at least 3) are a region;
   regions closer than `merge_dv` = 10 km/s are merged.
2. *Kinematic candidates.* For each doublet of `STANDARD_MULTIPLETS` with
   exactly two lines (CIV, SiIV, MgII, ...; the longer multiplets are
   never searched, F93 item 2), two regions are a candidate when they
   overlap once one is shifted by the lag of the doublet; the metals on the
   red side of the Ly-a emission only (in the forest the threshold is
   1.1, impossible), the `Ly_ab` pairs in the forest only; no candidate
   beyond z_em by more than 3000 km/s (F55).
3. *Score.* `rate_doublet_candidate`: the R^2 of F_1 = F_2^gamma (gamma =
   f_1 lambda_1 / f_2 lambda_2) on the normalised flux in the overlap
   window (padded by 30 km/s), in the logarithmic frame of the lags since
   PR 7c.1; a candidate is accepted above 0.5. The relation holds for the
   optical depth before the convolution: after it, and for unresolved or
   saturated lines, it holds only approximately.
4. *Ly-a by default.* Every region of the forest without an accepted
   candidate is labelled Ly-a with score 0 (F51), whatever the multiplets
   asked; the dropped candidates are listed with their score in
   `details.dropped_candidates` (F119, PR 7-ter of 6-ter).
5. *De-blending.* Each identified region gives one candidate system per
   peak of 1 - F (prominence max(0.02, 3 sigma)), with N from the AOD around
   the peak and b from its width; `doublets_auto` and `components_auto`
   then fit them.

The pairs are not stored (each region keeps its [transition, score]
pairs, F93 item 1); there are no alternatives, no credibility, no
telluric hypothesis, and the "unidentified" label does not exist: a region
of the red side without a candidate is simply not identified.

**Its numbers** (PRs 7a.2 and 7c.1, reference
`benchmarks/results/validate_mocks_robustness_baseline.json`):

| | `full` | `robustness` |
|---|---|---|
| CIV purity / completeness | 0.993 / 0.870 | 0.859 / 0.809 |
| SiIV purity / completeness | 0.987 / 0.857 | 0.823 / 0.779 |
| MgII purity / completeness | 0.988 / 0.913 | 0.864 / 0.808 |
| CIV completeness by sigma of the weaker line, 3-5 / 5-10 / > 10 | 0.12 / 0.55 / 0.96 | |
| SiIV, same | 0.17 / 0.45 / 0.93 | |
| MgII, same | - / 0.29 / 0.96 | |
| False candidates on tellurics (all species) | | 172 (MgII 57 of its 64 false) |
| False candidates on associated absorbers | | 49 CIV, 39 SiIV (7a.2) |

The pixels (7a.2): of the detectable absorbed pixels, 73-88% carry only
the Ly-a by default, about 1% an identification that was tested, 10-22% are
in no region at all (78% of the BAL pixels, 96% of the telluric ones). The
Ly-a/Ly-b pairs (`validate_lyab_pairs.py`, 7c.1): purity 0.84, completeness
0.087 over the components with a detectable Ly-b (0.27 at z_em 2.5, 0.05 at
4.5): the dense forest is merged into long regions, and a pair is found per
pair of regions, not per component.

What the numbers say: the identification of the metals on the red side is
pure and, above 10 sigma, complete; it loses most systems between 3 and 10
sigma (F57), where the experiment of section 4 shows that the information
is there (a doublet at 3-5 sigma of its weaker line is told from noise in
every trial, with the true continuum); the forest is not identified but
assumed; nothing of the BALs and tellurics is recognised.

## 2. The literature, and what to reuse

References from memory are marked (*); their details are to be checked
before they enter the docs or the paper.

**Automatic Voigt fitters.**
- *AutoVP* (Davé, Hernquist, Weinberg & Katz 1997, ApJ 477, 21): the
  forest of simulations decomposed automatically, components added at the
  minima of the residuals until a chi2 criterion is met. All lines are
  Ly-a: no identification.
- *VPFIT* (Carswell & Webb 2014, ascl:1408.015) with *RDGEN*: the
  interactive standard; the identification is the user's, VPFIT adds and
  removes components by chi2 and the significance of each. The `fort.26`
  format is the import of 7a.3.
- *GVPFIT* (Bainbridge & Webb 2017, MNRAS 468, 1639)(*) and *AI-VPFIT*
  (Lee, Webb, Carswell & Milaković 2021, MNRAS 504, 1787)(*): a genetic
  algorithm, then a non-deterministic placement of components, with the
  number of components decided by an information criterion; Webb et al.
  (2021, MNRAS 501, 2268) introduce the SpIC for that decision and find
  AICc overfitting and BIC underfitting (section 5 of their paper). Their
  setting is one species set known in advance: they choose the components,
  not the identification. What to reuse: the SpIC (in `evaluate_model`
  since 7a.5) and the idea that a criterion, not a threshold on a score,
  decides.
- *VIPER* (Gaikwad et al. 2017, MNRAS)(*): automatic Voigt fitting of the
  forest with the number of components chosen by AICc. *BayesVP* (Liang &
  Kravtsov 2017, arXiv:1710.09852)(*): MCMC fits with the Bayesian
  evidence for the number of components (the "dynesty for important
  cases" of section 5 of the roadmap).

**Doublet searches in surveys.** The CIV and MgII catalogues of SDSS
(e.g. Nestor, Turnshek & Rao 2005, ApJ 628, 637, MgII; Cooksey et al.
2013, ApJ 763, 37, CIV; Seyffert et al. 2013, ApJ 779, 161, MgII; Zhu &
Ménard 2013, ApJ 770, 130, MgII)(*) search the doublets on the spectrum
normalised by a smooth continuum (a spline, or a PCA/NMF model of the
quasar), with a filter matched to the line profile (a Gaussian of the
instrumental width), and accept a pair on two thresholds (typically 4-5
sigma on the stronger line, 2.5-3 on the weaker), the doublet ratio
within its physical range (1 to 2 for thin to saturated) and the
separation within a tolerance; completeness and purity measured by
injecting simulated doublets into real spectra. What to reuse: the
detection on the normalised flux with a matched filter (section 5), the
two thresholds of a pair as a cheap pre-filter of the candidates, the
injection of doublets into real spectra as a measure (the twins of 7a.3
are the same idea).

*PILOT* (Pistis, Fumagalli, Fossati et al. 2026, A&A, arXiv:2612.11632,
read on 10 December 2026; code at github.com/Franstis/PILOT) is the
closest published method to step 2 of block 7e (`design/whole_model.md`,
5.5): the identification works on a list of lines rather than on pixels.
Its chain: an autoencoder continuum (Pistis et al. 2025, below), a U-Net
mask of the absorbed pixels (Mangola et al. 2026, A&A 715, A101: 90 per
cent complete at S/N_line 3.9), one line per masked region (its
1 - F weighted centroid and its EW), then a combinatorial match of the
lines of a multiplet within a fixed tolerance of 150 km/s (tuned on the
mocks by the balanced recall), with the EW ratio within 3 sigma of the
optically thin and thick limits of the curve of growth; a score
(1 - dz/z_tol) x (N_seen / N_expected); single lines at the z of the
systems found; four hand-written corrections (CIV and SiIV recall each
other; a "CIV" that is OI 1302 + SiII 1304 at the z of a CII or SiII
system; a "MgII" that is SII at the z of a FeII system); a last check of
the EW ratios. On WEAVE-like mocks (R 5000 and 20000, 15 ions) CIV,
MgII, FeII and SiIV are 80 per cent complete (90 above S/N_line 7) with
purity above 0.9, counted per line, the detection included; on DESI DR1
2 x 10^5 CIV in 1.3 x 10^5 spectra in about 5 h on one core, whose f(W),
corrected by injections into the real spectra, agrees with Cooksey et al.
2013 and Hasan et al. 2020. What it confirms: the limit is the
detection, not the classification (our F57). What it lacks for our
spectra, by its own discussion: velocity structure (one centroid per
region), a tolerance that scales with the resolution (it names the UVES
spectra of SQUAD as the open case), a credibility (the score is not
calibrated). What to reuse: the aliases between ions of the same
separation as a doublet (F193); the confusion matrix per transition as a
metric of the benchmark; the f(N) or f(W) corrected by injections as the
physical check of the reference paper; the limits of the curve of growth
as a cheap pre-filter where the fitted N and b are degenerate (R 8900).

**Classifiers.** DLAs: Gaussian processes on the forest (Garnett et al.
2017, MNRAS 472, 1850)(*), convolutional networks (Parks et al. 2018,
MNRAS 476, 1151)(*); MgII and CIV: networks trained on the SDSS catalogues.
They are trained on low-resolution survey spectra, and give a probability
without a model: what to reuse is the habit of reporting a probability,
not the classifiers (the DLAs belong to 7b, the metals of high-resolution
spectra have too few labelled examples).

**Tellurics.** Masks of the bands (the simplest; e.g. the masks of the
radial-velocity pipelines), templates scaled by airmass, and models fitted
on the spectrum: *Molecfit* (Smette et al. 2015, A&A 576, A77; Kausch et
al. 2015, A&A 576, A78), *TelFit* (Gullikson et al. 2014, AJ 148, 53)(*),
on the LBLRTM radiative transfer; SkyCalc (Noll et al. 2012, A&A 543,
A92; Jones et al. 2013, A&A 560, A91) for the model of 7a.1. The fit of the
telluric transmission is 7b.6; for the identification what matters is
that the telluric hypothesis is a model like the others (section 7).

**What no tool does** (as far as known): the identification of the
metals of a high-resolution spectrum as a comparison of forward models of
alternative identifications with a credibility. The closest are the
interactive habits of the observers (look for the other lines of a
candidate ion; prefer a doublet to two forest lines when the ratio is
right) and the automatic search of the SDSS catalogues, which the proposal
combines.

## 3. The hypotheses

### 3.1 Groups

The absorbed regions (section 5) are the nodes of a graph; two regions
are linked when a transition pair of the requested species can put them at
the same redshift (within the tolerance of the kinematic search, which
exists: `_find_kinematic_doublet_candidates`), the two lines of a doublet,
two lines of a longer multiplet (section 8), Ly-a and Ly-b (in the forest),
and the lines of different ions of one system at the same z (CIV and SiIV,
MgII and FeII; section 3.5). The connected components of the
graph are the *groups* (the "blocks" of section 5 of the roadmap): the
alternatives of a group do not change the evaluation of another, so the
groups are evaluated one by one, in parallel if needed. These groups are
not the groups of the fits (`SystemList.get_connected_group`, the
components whose profiles overlap): an identification group joins regions
that one hypothesis can explain together, also far apart in wavelength;
the components of the accepted hypotheses are then fitted in the groups of
the fits, as today (Guido, 18 November 2026).

In the dense forest the graph percolates: every region is linked to some
other by the Ly-a/Ly-b lag or by a metal lag. Two limits keep the groups
small: (a) the edges are kept only for candidates that pass a cheap
pre-filter, the R^2 score of today with a low threshold (decided: Guido,
18 November 2026; the threshold to measure in 7c.4), (b) a group
above a size (to agree, e.g. 6 regions) is split at its weakest edges,
those of the lowest pre-filter significance. The regions of the forest
that no edge reaches are groups of one region, with the hypotheses Ly-a
(when asked, section 6) and unidentified.

### 3.2 Alternatives

For each group a short list of hypotheses, each explaining *every* region
of the group (otherwise the chi2 punishes the one that leaves a region
unmodelled, not the one that is wrong):
- *metal X at z*: the components of the species (as many as the peaks of
  the de-blending), all the lines of X in the coverage (section 8);
- *Ly-a*: one component per peak, with its Ly-b where covered (the higher
  orders not in the model of the identification: section 12); in the forest only, or beyond it within the margin of F55;
- *unidentified*: one free line per peak, modelled as a Voigt profile of a
  placeholder transition (the Ly-a profile at its wavelength, k = 3), with
  no consequence elsewhere; on the red side it is the alternative of a
  metal; in the forest it has the model of Ly-a without its Ly-b;
- *telluric*: the telluric transmission alone (section 7);
- *BAL* or *DLA*: the region inside a trough or a damped profile of the
  emission model of 7b; these regions are taken out of the groups and
  labelled by 7b (the common decision on the vocabulary, last section).

A hypothesis mixes labels (in the alias scenario of section 4: a CIV at
z' and a Ly-a for the line it leaves). The enumeration per group is: each
accepted kinematic candidate of the group as the anchor of one hypothesis,
the other regions completed by the default label of their side (Ly-a in
the forest when asked, unidentified otherwise), plus the hypothesis "all
default". A group of n candidates gives n + 1 hypotheses, not 2^n; the
pairs of candidates that do not share a region can be combined in one
hypothesis (two metal systems in one group) when both win alone.

### 3.3 Evaluation and credibility

Each hypothesis is a system list (the components of the hypothesis plus
the fixed rest of the spectrum), measured by `evaluate_model` on the
pixels of the group: the union of the windows around every line of every
hypothesis of the group (the same pixels for all, as the comparison
requires). The model is convolved with the resolution, so the relation
F_1 = F_2^gamma is replaced by the forward model where it does not hold
(unresolved lines, saturation), and a multiplet of any length is a model
like a doublet. Every component of a hypothesis is counted
(`min_influence = 0`): a hypothesis pays for all its parameters.

Two stages:
1. *Without a fit*, for every hypothesis: N from the apparent optical depth
   (AOD) of the lines (the largest over the lines of a multiplet, which
   corrects the saturation of the stronger), b from the second moment of
   N(v) with the instrumental width subtracted, z from the candidate. A
   screen: the hypotheses far behind (ΔIC above a threshold, e.g. 20) are
   dropped.
2. *A short fit* (300 evaluations, the bounds of the pipelines) of the
   finalists from their AOD start, and the comparison on the fitted ones.
   The experiment (section 4) shows why the second stage is needed: the
   AOD start of a doublet is a poor model of saturated lines, and the
   comparison without a fit favours the hypothesis with more free lines
   (the doublet against two Ly-a: 76-94% right by AOD, 97-99% after the
   fit, SpIC_H); and that it is cheap (a few ms per fit of an isolated
   system, section 10).

The credibility of hypothesis i of a group is its weight
w_i = exp(-ΔIC_i / 2) / Σ_j exp(-ΔIC_j / 2), ΔIC_i = IC_i - min_j IC_j
(Akaike weights for AIC, the approximate posterior for BIC; for the SpIC
the same form, by analogy, as Webb et al. 2021 do not define weights). The
criterion: BIC or SpIC_H by the experiment (section 4); proposed SpIC_H as
the default, BIC reported next to it, and the choice measured again in
7c.4 on the full mocks (decided: SpIC_H, BIC reported; Guido, 18 November 2026).

The weights assume a chi2 that is calibrated: errors that are right and
independent pixels. The reductions are rebinned, so neighbouring pixels
are correlated, and the error spectrum can be off by some per cent; a
chi2 inflated by a factor s inflates every ΔIC by s, and the weights
become overconfident (a ΔIC of 10, w = 0.99, is 5 with s = 2, w = 0.92).
The mocks of the experiment of section 4 have independent pixels, so its
weights are the optimistic case. Proposed: the weights tempered by the
chi2 per degree of freedom of the accepted model on the pixels of the
group (ΔIC / max(1, chi2_nu)), or by an effective number of pixels from
the correlation of the noise when it is known; which one, measured by the
calibration of F164 (section 11) on the twins and the development
spectra, where the correlation is real (after the conversation of PR #798,
18 November 2026).

### 3.4 A prior on the incidence of the ions

The weights above assume equal prior odds of the hypotheses. In the
forest they are not equal: a line of logN 13 is far more likely a Ly-a
than a CIV. The prior odds of two hypotheses enter as
ΔIC → ΔIC - 2 ln(P_1 / P_2).

The right odds are not the ratio of the line densities dN/dz of the ions:
the Ly-a hypothesis of a doublet candidate needs *two* Ly-a lines at the
lag of the doublet, the second within the tolerance of the search. At
z = 3 the forest of the mocks has dN/dz = 1700 for 12 < logN < 17
(`astrocook/mocks/populations.py`, set to give the mean transmission of
Faucher-Giguère et al. 2008): about 0.023 lines per km/s, so a second line
within ±5 km/s by chance has a probability of about 0.2 (0.07 above logN
13); CIV systems above logN 12.5 have dN/dz of order 5-10 at z ~ 2-3
(D'Odorico et al. 2010; Cooksey et al. 2013 for the stronger ones)(*).
The odds of the Ly-a pair against the CIV are then of order 1700 × 0.2 / 10
≈ 30 for weak lines, of order 1-10 above logN 13: not negligible, and
dependent on z, logN and the tolerance. A proper prior would integrate
over the column densities (the evidence, not the maximum likelihood),
which the criteria do not.

The experiment gives the effect (section 4.3): with odds 10 for the Ly-a,
SpIC still keeps 82% of the true CIV doublets in the forest, with odds 100
only 16% (BIC 98% and 86%). Proposed:
- no prior in the prototype (odds 1), the option in the recipe with its
  sources (a table of dN/dz per ion and z range in the package, cited);
- the metals in the forest stay off by default (as today: a prior of
  zero), and open on request; where a metal of the forest has another
  ion of the same system on the red side (CIV in the forest with MgII
  outside; SiIV with CIV), the link of section 3.1 makes the group, and
  the other ion is the evidence the prior cannot give;
- the prior of the mocks must not come from the mocks: the forest of
  `lya_forest` has its own dN/dz (1700 (1 + z)^2.5 / 4^2.5), and a prior
  taken from it would measure the generator, not the method.

### 3.5 The sweep of the anchored systems: rarer and single lines

(Added after Guido's reading, 18 November 2026.) The anchors (doublets
and the pairs of section 8) find the systems; most other lines of a
system are too weak, too rare or single (CII 1334, SiIII 1206, OI 1302,
AlII 1670, the weaker FeII and SiII lines) to be found by a pair. They are
identified as consequences of the anchored systems, in a second pass:
- for each accepted system at z, and for each species of the table with
  lines in the coverage (all species, not only the requested anchors), a
  hypothesis "Y at z": components at the redshifts of the anchor's
  components (the kinematics of ions of different ionisation differ: z
  free within the width of the anchor's profile, b free), N from the AOD
  at the predicted positions;
- evaluated on the pixels of its predicted lines against the labels those
  pixels already have (unidentified, the assumed Ly-a, another
  hypothesis): accepted when it lowers the criterion of the groups
  involved, i.e. when it explains regions left unexplained at the cost of
  its parameters; the z of a known system is the prior that makes a single
  line credible, where alone it would be unidentified;
- where nothing is there, the same evaluation gives the upper limit of
  the column of Y (F156, 7d.7), from the same pixels;
- an accepted species becomes an edge of the graph: the regions it
  explains join the group of its system, so a later comparison sees them
  together (a "Ly-a" of the forest that is the SiII 1260 of a system of
  the red side).
Cost: some tens of systems by some tens of species with a line in the
coverage, each a cheap evaluation on a few windows: of the order of the
first pass. The same sweep, with Ly-a and Ly-b, tests the H I of a
metal system (its lines in the forest).

*As implemented in PR 7c.4d* (`astrocook/fitting/hypotheses_sweep.py`;
what changed from the text above, found on the mocks):
- the species: by default the H I alone (`sweep="HI"`, Guido, 24 November
  2026); with `sweep="all"` the common ones (`SWEEP_ALL`: H I, CIV, SiIV,
  MgII, NV, OVI, AlIII, CII, CIII, SiII, SiIII, OI, AlII, FeII, MgI). On
  the grid full, whose mocks have no other ion, "all" accepted 380 rarer
  species, all false, 314 of them with every line in the forest (a line of
  the forest fits as CII or SiIII as well as Ly-a: no prior, F174), and
  took the median time to identify from 4 s to 110 s. The ions of the
  damped systems (NI, SII, NiII, CrII, ZnII, MnII) are in the table, not in
  `SWEEP_ALL` (half the false species and half the time on the mocks with
  rich systems); CII and SiII as their ground-state
  lines (F173: custom series in PR 7c.4d, the standard multiplets since PR
  7c.4d-ter, which took the excited lines out of them); only the systems of the metal anchors, not those of the
  Ly-a/Ly-b pairs (the metals of the forest off by default, decision 2);
- the H I one component at the column-weighted redshift of the anchor,
  the metals one per component of the anchor; N from the AOD as the least
  over the lines (the AOD of a line blended with the forest is an upper
  limit);
- the labels compared: the default components on the core of a predicted
  component are replaced, the other default components of the regions
  within the profile (the neighbours) are free on both sides, the rest of
  the model fixed; the window without the pixels of the regions that the
  test does not touch (as the window of a group);
- the null hypothesis has as many free lines as the species puts on its
  pixels (the refinement of the labels with that many more components):
  the regions of the groups without pairs keep the components of the
  de-blending, often fewer than their lines, and with the refinement of
  both sides alone any species won by filling them (an H I where the
  mock has none, by 66 in the SpIC);
- accepted when its criterion is not above that of the labels by more
  than `SWEEP_TIE` (0.1): a single line replacing a single default line
  is the same model, and the tie goes to the known redshift; its weight
  then about 0.5 (F174: a prior of chance coincidence would decide it);
- the components that leave the profile of the anchor, then those without
  influence (below 1), dropped; a comparison of more than `SWEEP_MAX_K`
  (24) free parameters in the labels not made (the time: F167, F171);
- in the structure each test a group of its own, `anchored_on` the group
  of its system, one hypothesis with its weight against the labels; an
  accepted species an edge from the strong line of the anchor to the
  region of its strongest line.

### 3.6 The evidence in place of a criterion (PR 7c.4d-quater, an experiment)

(Guido, 26 November 2026.) The failures of the prototype share one form:
two hypotheses with the same chi2 (a line of the forest fitted as CII or
SiIII as well as Ly-a; two telluric lines at the lag of MgII, F172; a single
line at a known redshift against a free line, decided by `SWEEP_TIE`), where
AIC, BIC and SpIC count the parameters but not how plausible their values
are. The experiment: the Laplace approximation of the evidence, with priors
of population per species from the literature, measured against SpIC_H and
BIC where they fail. An option, no default changed:
`identify_hypotheses(evidence="record")` computes it next to the criteria
(`evidence` in the criteria of the structure, -2 ln Z), `"decide"` decides by
it (the criterion `"evidence"`, no tie in the sweep); the module
`astrocook/fitting/evidence.py`; not an option of the recipe.

*The evidence.* ln Z = -chi2/2 + ln pi(theta_0) + (1/2) g^T H^-1 g + (k/2)
ln 2 pi - (1/2) ln det H at the end of the short fit, H = J^T J (the
analytic Jacobian of PR 7c.4d-bis, on the pixels of the comparison) plus the
curvature of -ln pi (its concave part), g the gradient of ln pi (the step to
the maximum of the posterior; that of the likelihood left out: a fit
stopped before convergence gained the Gauss-Newton step, which overestimates,
2160 in ln Z in one trial). A weak Gaussian on every parameter (200 km/s in
z, 3 dex in log N, 50 km/s in b) keeps a parameter that the pixels do not
constrain finite: it is part of the prior (a cut-off of the power law of the
columns below detection). Exact for a linear Gaussian model (a test). The
cost: one Jacobian per evaluation, about three models.

*The priors.* Each component an absorber of a Poisson process, density
rho_s(z) phi_s(log N) g_s(b): the incidence per unit z above a column, a
power law of the columns, the distribution of b. From the literature, never
from the generator of the mocks (built from similar literature: so the mocks
are an optimistic test of these priors, and the twins and the development
spectra are the real one):

| species | incidence | columns | b |
|---|---|---|---|
| H I (assumed Ly-a, the Ly-a/Ly-b pairs) | 6.1 (1+z)^2.47 above log N 13.64 (Kim et al. 2002) | beta 1.5 (Kim et al. 2001; Hu et al. 1995) | Gaussian 28 +- 10 km/s (Hu et al. 1995), the cut-off at 20 km/s not applied |
| CIV | 10 per unit z above log N 12.5 (the systems of D'Odorico et al. 2010, about two components each) | beta 1.8 (Songaila 2001) | lognormal, median 10 km/s, 0.4 in ln b (Rauch et al. 1996: fewer than 8% below 6 km/s) |
| SiIV | a third of the CIV | as CIV | as CIV |
| MgII | 5 above log N 12 at z ~ 1 (Churchill et al. 1999; Nestor et al. 2005) | as CIV | as CIV |
| a species at a known system (the sweep) | 0.5 (a choice, not from the literature) uniform over the profile of the anchor; the H I of the system 1 | beta 1.8 above 12 (H I: the forest) | as CIV (H I: the forest) |
| unidentified | the regions per unit z of the spectrum in their zone (measured, F174 direction 2) | uniform over 11-15 | log-uniform 1-100 km/s |

arXiv was not reachable from the session: the values marked "to verify" in
the module are as quoted by later papers and reviews.

*Results* (the four measures of the plan):

1. *The controlled pairs* (section 4, `identification_hypotheses.py
   --evidence --trials 100`, 3000 trials; `evidence` with the priors,
   `ev_noinc` the same with every incidence equal: the columns and b
   alone), the fraction that picks the truth after the fit, by the
   significance of the weaker line (3-5, 5-10, >10 sigma):

   | scenario | SpIC_H | BIC | evidence | ev_noinc |
   |---|---|---|---|---|
   | `doublet_vs_lya` | 0.98 / 0.97 / 0.99 | 1.00 / 0.99 / 1.00 | 0.33 / 0.51 / 0.91 | 0.93 / 0.91 / 0.99 |
   | `doublet_vs_lyab` | 1.00 / 0.99 / 1.00 | 1.00 / 1.00 / 1.00 | 0.65 / 0.91 / 1.00 | 1.00 / 1.00 / 1.00 |
   | `coincidence` | 0.82 / 0.87 / 0.97 | 0.73 / 0.86 / 0.95 | 1.00 / 1.00 / 1.00 | 0.84 / 0.88 / 0.95 |
   | `alias` | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 1.00 | 0.68 / 0.99 / 1.00 | 0.92 / 1.00 / 1.00 |
   | `detection` | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 1.00 | 0.99 / 1.00 / 1.00 |

   The incidence decides: it adds 16.6 to -2 ln Z of the two Ly-a against
   the CIV (the H I of the forest at z 3.1 is 20 times as frequent as the
   CIV per unit z, and two of them are needed), the prior odds of section
   4.3 made from the literature, of the order of the odds 100 there. It
   fixes every coincidence and loses most of the true doublets of the
   forest below 10 sigma when the Ly-a alone is modelled. The experiment
   has the two truths in equal numbers, not the forest's proportions, so a
   fraction "right" here is not the measure of a prior: with the
   literature incidence the evidence says that a weak pair at the lag of
   CIV in the forest is more often two H I, which is the claim of section
   3.4, and only the calibration on spectra with the real proportions (the
   twins) can say whether it is right. The columns and b alone
   (`ev_noinc`) do no better than SpIC_H: in the mocks the b of the CIV
   (4-20 km/s) and of the H I (15-40) overlap, and a CIV fitted as two Ly-a
   keeps its narrow b, which the prior of the forest penalises, but not more
   than the 3 parameters the SpIC counts.
2. *The sweep* (`validate_sweep.py --sweep all --evidence record`, 36 mocks
   with rich systems; `validate_mocks.py --grid full --method hypotheses
   --sweep all --evidence record`, 135 mocks with no ion but CIV, SiIV, MgII
   and the H I). The decisions recounted from the differences recorded,
   first order (the run decided by SpIC_H, the later tests saw its
   decisions). Grid full, the rarer species accepted, all false: SpIC_H 369,
   BIC 329, evidence 366 (CII 77 / 73 / 52, OI 74 / 69 / 43, SiIII 82 / 74 /
   81, NV 64 / 57 / 77, SiII 37 / 26 / 52, FeII 11 / 9 / 21, SiIV 18 / 16 /
   30); the H I of the sweep 161 (155 right) / 159 / 197 (182 right). Of
   the 108 false species that tie in the SpIC (the same model) the evidence
   rejects 79; of the 261 that win in the SpIC by the chi2 it keeps 202; of
   the 739 the SpIC rejects it accepts 135. The rich mocks: the ions found
   SpIC_H / evidence AlII 45 / 49, CII 58 / 48, FeII 11 / 10, MgI 26 / 29,
   OI 23 / 18, SiII 23 / 25, SiIII 27 / 26 of 101 (37 for FeII and MgI);
   the rarer species accepted 282 / 276, purity 0.809 / 0.804 (BIC 272,
   0.827); the H I 46 / 55, purity 0.98 / 0.95. The evidence resolves the
   ties as intended, but the false species of the forest are mostly not
   ties: they win on the chi2, where the labels of the forest are
   under-modelled (a region of several lines with fewer components) and a
   species with lines on several regions fills them. No prior on the
   values of the parameters removes a better fit; the evidence moves the
   decisions at the margin, in both directions. A second run of the rich
   mocks deciding by the evidence (`--evidence decide`, the first pass
   and the sweep): the rarer species accepted 302, purity 0.785 (SpIC_H
   282, 0.809); the ions found AlII 54, CII 55, FeII 9, MgI 28, OI 20,
   SiII 25, SiIII 30 (213 -> 221 of 579); the metals of the first pass
   (completeness/purity) CIV 0.688/0.958 -> 0.736/0.977, SiIV 0.778/0.939
   -> 0.806/0.887, MgII 0.931/0.940 -> 0.931/0.972.
3. *The telluric doublets* (cases `telluric` and `combined` of the grid
   robustness, 72 mocks; `validate_mocks.py --grid robustness --cases
   telluric combined --method hypotheses`, the sweep of the H I, with
   `--evidence record`, whose decisions are those of SpIC_H, and with
   `--evidence decide`, a second run deciding by the evidence; SpIC_H /
   evidence): the false candidates on the tellurics CIV 88 / 90, MgII 60 /
   50, SiIV 19 / 22, Ly-a 67 / 68; purity CIV 0.553 / 0.569, SiIV 0.592 /
   0.618, MgII 0.527 / 0.638; completeness CIV 0.685 / 0.731, SiIV 0.662 /
   0.713, MgII 0.681 / 0.708; the fit 559 / 585 true components, 285 / 250
   spurious; the credibility ECE 0.243 / 0.246, Brier 0.269 / 0.250; the H I
   of the sweep 86 / 106 accepted (purity 0.94 / 0.93); the median time to
   identify 6.3 / 6.0 s (both runs with the evidence computed). Two telluric
   lines at the lag of a doublet are real absorption with a compatible
   ratio: the doublet explains them as well as two unidentified lines, and
   its incidence is not small against that of the unidentified lines on
   the red side, which the telluric bands themselves raise. The evidence
   takes off 10 of the 60 false MgII; the rest needs the hypothesis that
   knows the tellurics (7c.5, F172).
4. *The widths* (F174 direction 4; `validate_widths.py`, 27 mocks of the
   rich grid at z_em 3.5, R 8900, 45000, 140000; the default lines of the
   forest of an accepted hypothesis matched to the true line nearest to
   their Ly-a within the larger of half the FWHM and 10 km/s). Almost all
   of them keep the AOD parameters of a region that no pair links (fewer
   than 20% fitted), so their b is that of the AOD. The median b of the
   H I 16-35 km/s, of the true metal lines 8-13; the fraction below 12
   km/s: the metals 0.61-0.83 at R >= 45000 and 0.23-0.26 at R 8900, the
   H I 0.03-0.16 (0.36 at S/N 10, R 140000); the ratio of the priors of b
   (`B_METAL` against `B_FOREST`) calls metal 0.77-0.94 of the metals at R
   >= 45000 (0.63-0.76 at 8900) and 0.17-0.54 of the H I. The H I lines are
   6-13 times as many as the metal lines: at S/N 30, R 45000, b < 12 km/s
   marks 76 metals and 61 H I (purity 0.55), the ratio of the priors 97 and
   204 (0.32). The width is a filter of candidates at R >= 45000, not a
   decision, as F174 said; at R 8900 it does not separate. The mocks draw
   the b of the forest from a lognormal with a floor at 10 km/s and the
   metals from 4-15 km/s: real spectra separate less.

*What it says.* The evidence does not separate where the criteria fail.
It decides the true ties (the same model, a single line at a known
redshift against a free line) with a reason, where `SWEEP_TIE` gave them
to the known redshift (it rejects 79 of the 108 false ties of the grid
full), but the dominant failures are not ties: the false species of the
forest win on the chi2 of under-modelled regions, and the telluric
doublets are real absorption with the ratio of a doublet; no prior on the
values of the parameters removes a better fit. Its numbers move at the
margin, in both directions (the grid full 369 -> 366 false rarer species;
the tellurics MgII purity 0.53 -> 0.64, CIV and SiIV +0.02-0.03, the
completeness +0.03-0.05, ECE the same). What it does carry is the
incidence, the strongest lever of the controlled pairs: with the
literature values it fixes every chance coincidence of two Ly-a and loses
most of the weak doublets of the forest, the trade of section 4.3, now with
odds from the literature instead of chosen ones; whether that is right in
the forest is a question of calibration on spectra with the real
proportions (the twins, F164), not of the mocks. The width (direction 4)
is a filter of candidates at R >= 45000 (the metal lines of the forest
mostly below 12 km/s, the H I mostly above), not a decision.

*The two combined* (after the review, Guido, 30 November 2026): SpIC_H
decides, the evidence only where |Delta SpIC_H| <= T (in place of
`SWEEP_TIE`), recounted at first order from the same runs of the sweep
(grid full, false rarer species; the rich mocks, rarer species accepted /
right / purity; the H I right on both):

| rule | grid full: false rarer | H I right | rich: rarer accepted / right / purity | H I right |
|---|---|---|---|---|
| SpIC_H, `SWEEP_TIE` 0.1 | 369 | 155 | 282 / 228 / 0.809 | 45 |
| T = 0.1 | 290 | 155 | 252 / 210 / 0.833 | 45 |
| T = 1 | 281 | 159 | 253 / 212 / 0.838 | 45 |
| T = 2 | 285 | 163 | 256 / 217 / 0.848 | 46 |
| T = 4 | 281 | 171 | 260 / 222 / 0.854 | 48 |
| evidence alone | 366 | 182 | 276 / 222 / 0.804 | 52 |

Better than either alone: a quarter of the false rarer species gone (the
ties and the near-ties), the purity of the rich mocks 0.81 -> 0.85, a few
true ions lost (228 -> 222 at T = 4). The other 280 false species are the
clear wins of under-modelled regions: a rule of decision, not a cure; those
are for directions 1 and 4 of F174.

Proposed for 7e.1 and 7c.4g (to decide with Guido): the evidence not at the
centre of the comparison on this evidence, SpIC_H kept; the evidence an
option, the form in which the prior of the incidence (section 3.4, 7c.4g)
enters if it enters, with its calibration on the twins; the width as the
filter of the candidates of the sweep (direction 4), not as a prior of the
decision; the tellurics by their hypothesis (7c.5). Not measured: the
grid full decided by the evidence (the recount is first order; the rich
mocks were run deciding by it), the sensitivity to the values of the priors (the incidence of the H I, the
0.5 of a species at a system), the twins and the development spectra.

Decided by Guido on 30 November 2026 ("What the prototype taught",
"Decisions at the closing"): SpIC_H at the centre, the evidence on the
near-ties only (T provisionally 2); 7c.4g material of 7e.

## 4. The experiment: controlled pairs of alternatives

`benchmarks/identification_hypotheses.py`. Each trial is a mock (flat
continuum, the true continuum given, a window of a few nm, no forest) with
a known truth and two hypotheses, one true, measured by `evaluate_model`
on the same pixels (the union of ±200 km/s around every line of either),
without a fit (AOD) and after a short fit. The scenarios:

| scenario | truth | true hypothesis (k) | false hypothesis (k) |
|---|---|---|---|
| `doublet_vs_lya` | CIV doublet, logN 11.8-14.8, b 4-20 | CIV (3) | two Ly-a on its lines (6) |
| `doublet_vs_lyab` | the same | CIV (3) | two Ly-a with their Ly-b (6), the Ly-b pixels added |
| `coincidence` | two Ly-a at the CIV lag (±5 km/s), logN 12.3-14.5 and b 15-40 each, independent | two Ly-a (6) | CIV (3) |
| `alias` | CIV doublet | CIV (3) | CIV with its 1548 on the true 1550, and a Ly-a on the true 1548 (6) |
| `detection` | CIV doublet (the low columns below the detection limit) | CIV (3) | no absorber (0) |

The grid: S/N 10, 30, 100 by R 8900, 45000, 100 trials per scenario and
cell (3000 trials); the significance of each trial is that of its weaker
line (CIV 1550, or the weaker Ly-a of a coincidence), with the rule of
`validate_mocks.is_detectable`. A trial picks the truth when the criterion
of the false hypothesis is larger.

**Limits of the design.** The lines are isolated: no blends with the
forest, the true continuum (no continuum error), the Ly-b of the
`doublet_vs_lyab` falls on a clean continuum (in a spectrum, in the Ly-b
forest: this is its best case). The `coincidence` draws its two Ly-a
independently, so some pairs have the ratio of a doublet by chance (then
the data cannot tell, and a prior is the only help). The criteria are
measured on the maximum likelihood, not on the evidence.

### 4.1 Results

3000 trials in 4.5 minutes on 4 cores (`--trials 100`, the default 40).
Fraction of the trials that pick the truth, after the short fit, by the
significance of the weaker line:

| scenario | sigma | n | chi2 | aic | aicc | bic | spic | spic_a | spic_b |
|---|---|---|---|---|---|---|---|---|---|
| `doublet_vs_lya` | <3 | 152 | 0.16 | 0.88 | 0.91 | 0.99 | 0.97 | 0.98 | 0.83 |
| `doublet_vs_lya` | 3-5 | 43 | 0.23 | 0.91 | 0.91 | 1.00 | 0.98 | 1.00 | 0.93 |
| `doublet_vs_lya` | 5-10 | 87 | 0.08 | 0.94 | 0.95 | 0.99 | 0.97 | 0.98 | 0.98 |
| `doublet_vs_lya` | >10 | 318 | 0.04 | 0.92 | 0.93 | 1.00 | 0.99 | 0.92 | 1.00 |
| `doublet_vs_lyab` | <3 | 201 | 0.30 | 0.91 | 0.91 | 0.99 | 0.97 | 0.97 | 0.90 |
| `doublet_vs_lyab` | 3-5 | 46 | 0.46 | 0.89 | 0.91 | 1.00 | 1.00 | 1.00 | 1.00 |
| `doublet_vs_lyab` | 5-10 | 85 | 0.86 | 0.98 | 0.98 | 1.00 | 0.99 | 0.99 | 1.00 |
| `doublet_vs_lyab` | >10 | 268 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| `coincidence` | <3 | 80 | 0.95 | 0.82 | 0.82 | 0.78 | 0.80 | 0.74 | 0.84 |
| `coincidence` | 3-5 | 45 | 0.96 | 0.89 | 0.82 | 0.73 | 0.82 | 0.82 | 0.84 |
| `coincidence` | 5-10 | 101 | 0.99 | 0.91 | 0.89 | 0.86 | 0.87 | 0.88 | 0.87 |
| `coincidence` | >10 | 374 | 1.00 | 0.98 | 0.98 | 0.95 | 0.97 | 0.98 | 0.97 |
| `alias` | <3 | 175 | 0.30 | 0.92 | 0.92 | 0.99 | 0.97 | 0.99 | 0.89 |
| `alias` | 3-5 | 50 | 0.52 | 0.96 | 0.98 | 1.00 | 1.00 | 1.00 | 1.00 |
| `alias` | 5-10 | 68 | 0.93 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| `alias` | >10 | 307 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| `detection` | <3 | 146 | 0.92 | 0.60 | 0.60 | 0.36 | 0.52 | 0.47 | 0.60 |
| `detection` | 3-5 | 68 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| `detection` | 5-10 | 68 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| `detection` | >10 | 318 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |

The same without a fit (N and b from the AOD), four criteria:

| scenario | sigma | n | chi2 | aic | bic | spic |
|---|---|---|---|---|---|---|
| `doublet_vs_lya` | <3 | 152 | 0.37 | 0.76 | 0.91 | 0.94 |
| `doublet_vs_lya` | 3-5 | 43 | 0.60 | 0.86 | 0.93 | 0.86 |
| `doublet_vs_lya` | 5-10 | 87 | 0.61 | 0.74 | 0.84 | 0.76 |
| `doublet_vs_lya` | >10 | 318 | 0.72 | 0.76 | 0.79 | 0.76 |
| `doublet_vs_lyab` | <3 | 201 | 0.41 | 0.85 | 0.95 | 0.92 |
| `doublet_vs_lyab` | 3-5 | 46 | 0.72 | 0.91 | 1.00 | 0.96 |
| `doublet_vs_lyab` | 5-10 | 85 | 0.75 | 0.87 | 0.95 | 0.87 |
| `doublet_vs_lyab` | >10 | 268 | 0.95 | 0.96 | 0.97 | 0.96 |
| `coincidence` | <3 | 80 | 0.97 | 0.84 | 0.81 | 0.81 |
| `coincidence` | 3-5 | 45 | 0.93 | 0.84 | 0.78 | 0.82 |
| `coincidence` | 5-10 | 101 | 0.98 | 0.93 | 0.92 | 0.93 |
| `coincidence` | >10 | 374 | 0.97 | 0.95 | 0.94 | 0.95 |
| `alias` | <3 | 175 | 0.57 | 0.85 | 0.98 | 0.95 |
| `alias` | 3-5 | 50 | 0.82 | 0.96 | 1.00 | 0.96 |
| `alias` | 5-10 | 68 | 0.88 | 0.96 | 0.97 | 0.96 |
| `alias` | >10 | 307 | 0.99 | 0.99 | 0.99 | 0.99 |
| `detection` | <3 | 146 | 0.71 | 0.38 | 0.21 | 0.32 |
| `detection` | 3-5 | 68 | 1.00 | 1.00 | 0.96 | 0.99 |
| `detection` | 5-10 | 68 | 1.00 | 1.00 | 1.00 | 1.00 |
| `detection` | >10 | 318 | 1.00 | 1.00 | 1.00 | 1.00 |

After the fit, the trials above 3 sigma by cell:

| scenario | S/N | R | n | aic | bic | spic |
|---|---|---|---|---|---|---|
| `doublet_vs_lya` | 10 | 8900 | 47 | 0.96 | 1.00 | 0.98 |
| `doublet_vs_lya` | 10 | 45000 | 69 | 0.91 | 1.00 | 0.97 |
| `doublet_vs_lya` | 30 | 8900 | 70 | 0.97 | 1.00 | 1.00 |
| `doublet_vs_lya` | 30 | 45000 | 83 | 0.90 | 1.00 | 0.99 |
| `doublet_vs_lya` | 100 | 8900 | 83 | 0.93 | 0.99 | 0.99 |
| `doublet_vs_lya` | 100 | 45000 | 96 | 0.90 | 1.00 | 0.97 |
| `doublet_vs_lyab` | 10 | 8900 | 38 | 1.00 | 1.00 | 1.00 |
| `doublet_vs_lyab` | 10 | 45000 | 55 | 0.98 | 1.00 | 1.00 |
| `doublet_vs_lyab` | 30 | 8900 | 57 | 0.98 | 1.00 | 1.00 |
| `doublet_vs_lyab` | 30 | 45000 | 75 | 0.96 | 1.00 | 0.99 |
| `doublet_vs_lyab` | 100 | 8900 | 77 | 1.00 | 1.00 | 1.00 |
| `doublet_vs_lyab` | 100 | 45000 | 97 | 0.98 | 1.00 | 1.00 |
| `coincidence` | 10 | 8900 | 50 | 0.76 | 0.66 | 0.70 |
| `coincidence` | 10 | 45000 | 81 | 0.95 | 0.84 | 0.89 |
| `coincidence` | 30 | 8900 | 89 | 0.94 | 0.88 | 0.90 |
| `coincidence` | 30 | 45000 | 100 | 0.99 | 0.98 | 0.99 |
| `coincidence` | 100 | 8900 | 100 | 1.00 | 1.00 | 1.00 |
| `coincidence` | 100 | 45000 | 100 | 1.00 | 1.00 | 1.00 |
| `alias` | 10 | 8900 | 45 | 1.00 | 1.00 | 1.00 |
| `alias` | 10 | 45000 | 61 | 1.00 | 1.00 | 1.00 |
| `alias` | 30 | 8900 | 61 | 1.00 | 1.00 | 1.00 |
| `alias` | 30 | 45000 | 80 | 0.99 | 1.00 | 1.00 |
| `alias` | 100 | 8900 | 83 | 0.99 | 1.00 | 1.00 |
| `alias` | 100 | 45000 | 95 | 1.00 | 1.00 | 1.00 |
| `detection` | 10 | 8900 | 44 | 1.00 | 1.00 | 1.00 |
| `detection` | 10 | 45000 | 68 | 1.00 | 1.00 | 1.00 |
| `detection` | 30 | 8900 | 67 | 1.00 | 1.00 | 1.00 |
| `detection` | 30 | 45000 | 88 | 1.00 | 1.00 | 1.00 |
| `detection` | 100 | 8900 | 88 | 1.00 | 1.00 | 1.00 |
| `detection` | 100 | 45000 | 99 | 1.00 | 1.00 | 1.00 |

The median weight of the truth (fit, above 3 sigma) is 1.00 for every
criterion in every scenario except `doublet_vs_lya`: chi2 0.27, AIC 0.88,
AICc 0.91, BIC 1.00, SpIC_H 0.97, SpIC_A 0.91, SpIC_B 0.99.

### 4.2 What the results say

- *chi2 alone cannot identify.* Two Ly-a lines with free N and b contain
  the doublet as a special case, so their chi2 is lower in 96% of the
  trials above 10 sigma (`doublet_vs_lya`): any choice by the fit alone
  prefers the hypothesis with more lines. The penalty decides.
- *The nested case follows the theory.* For `doublet_vs_lya` the chi2
  gained by the 3 extra parameters is distributed about as chi2 with 3
  degrees of freedom: AIC (penalty 6) keeps the doublet in 1 - P(chi2_3 >
  6) ≈ 0.89 of the trials (measured 0.88-0.94), BIC (3 ln n ≈ 16 for 200
  pixels) in nearly all (0.99-1.00). SpIC_H is between them (0.97-0.99):
  its R_a is smaller than n for weak lines, so its penalty is too.
- *The coincidences are the hard case, and BIC is weakest there.* Two
  unrelated Ly-a lines at the lag of the doublet are taken for a CIV in
  9-27% of the trials between 3 and 10 sigma (BIC 0.73-0.86, SpIC_H
  0.82-0.87, AIC 0.89-0.91), at S/N 10 and R 8900 in 24-34%. The misses are
  the pairs whose columns happen to differ by about the doublet ratio:
  for SpIC_H the median |ΔlogN - log 2| of the misses is 0.22 dex, of the
  hits 0.89; the data cannot tell those apart, and only a prior (or the
  Ly-b, or another ion) can. The penalty that protects the doublet in
  `doublet_vs_lya` is what favours it here: the choice of the criterion
  is a trade between the two, and SpIC_H is the balanced one (as Webb et
  al. 2021 find for the number of components).
- *The forward model of the whole series is the strongest evidence.* With
  the Ly-b of the interlopers in the model (`doublet_vs_lyab`, its best
  case: a clean Ly-b), BIC and SpIC keep the doublet in 99-100% of the trials
  above 3 sigma (AIC 89-100%), even chi2 above 10 sigma; the Ly-b of the Ly-a
  hypothesis predicts an absorption that is not there.
- *The alias* (the wrong pairing of a kinematic search) is rejected in
  89-99% of the trials below 3 sigma by the penalised criteria, and in
  all above 5 sigma.
- *Detection is not limited by the comparison.* Between 3 and 5 sigma of
  its weaker line the doublet beats "no absorber" in every trial by every
  criterion, with the true continuum; below 3 sigma the penalised criteria
  say "no absorber" in 40-64% of the trials, as they should. The 0.12-0.17
  completeness of the benchmark at 3-5 sigma (F57) is lost in the
  detection of the regions, before any comparison (section 5).
- *The evaluation without a fit is a screen, not a judge.* The AOD
  parameters of a doublet (N the largest of its lines, one b) are a poor
  model of saturated lines: in `doublet_vs_lya` above 10 sigma SpIC_H
  picks the doublet in 76% of the trials by AOD and 99% after the fit; in
  `alias` and `detection` the AOD is nearly as good as the fit. The AOD
  can drop the alternatives far behind, the finalists need the fit.
- *Resolution and S/N.* Above 3 sigma the cells differ little, except the
  coincidences, which become harder at low S/N and low R (fewer pixels
  across a line, less shape to tell two lines from a doublet).

Proposed from these numbers: SpIC_H as the criterion, BIC reported next to
it; the Ly-b modelled with the Ly-a wherever it is covered; the short fit
of the finalists. To be measured again in 7c.4 on the full mocks, with the
forest, blends and the estimated continuum, which this experiment leaves
out.

### 4.3 The prior

Fraction of the trials (fit, above 3 sigma) that pick the truth when the
prior odds of the Ly-a hypothesis against the CIV one are added as
2 ln(odds) to its criterion:

| scenario | odds Ly-a : CIV | AIC | BIC | SpIC_H |
|---|---|---|---|---|
| `doublet_vs_lya` | 1 | 0.92 | 1.00 | 0.98 |
| `doublet_vs_lya` | 10 | 0.36 | 0.98 | 0.82 |
| `doublet_vs_lya` | 100 | 0.01 | 0.86 | 0.16 |
| `doublet_vs_lyab` | 1 | 0.98 | 1.00 | 1.00 |
| `doublet_vs_lyab` | 10 | 0.93 | 1.00 | 0.97 |
| `doublet_vs_lyab` | 100 | 0.83 | 0.99 | 0.88 |
| `coincidence` | 1 | 0.96 | 0.92 | 0.93 |
| `coincidence` | 10 | 0.99 | 0.93 | 0.97 |
| `coincidence` | 100 | 0.99 | 0.97 | 0.99 |
| `alias` | 1 | 1.00 | 1.00 | 1.00 |
| `alias` | 10 | 0.96 | 1.00 | 0.98 |
| `alias` | 100 | 0.92 | 1.00 | 0.92 |

The prior moves the trade of section 4.2: odds of 10 recover most of the
coincidences (SpIC_H 0.93 → 0.97) at the cost of 16% of the true doublets
when only the Ly-a is modelled, 3% when its Ly-b is; odds of 100 lose most
of the doublets of the forest under SpIC_H unless the Ly-b is modelled.
With the odds of section 3.4 (order 1-30, by z and logN) the prior matters
in the forest, and the Ly-b, or another ion of the system, matters more.

## 5. Detection decoupled from the continuum, and the scoring

**Detection** (F57). Today the regions are the pixels that the clipping
of the continuum rejects: a weak line pulls the running mean down by a
fraction of its depth, and its pixels do not reach 2 sigma; the
completeness at 3-5 sigma is 0.12-0.17. The experiment shows that the
comparison itself is not the limit: a CIV doublet whose weaker line is at
3-5 sigma is preferred to "no absorber" in every trial by every criterion
(section 4.1, `detection`). Proposed:
- the detection on the flux normalised by the final continuum (of 7b, or
  the current one: last section), with a bank of matched filters: for
  each pixel the significance of a Gaussian absorption of FWHM the
  instrumental one combined with b = 5, 15, 40 km/s (three widths), S =
  Σ w_i (1 - F_i) / σ_i^2 / sqrt(Σ w_i^2 / σ_i^2), w the filter; a line
  where S > 3 for any width, its extent where S > 1 (the region);
- the doublets (and multiplets) searched also on the joint significance
  of their lines at the lag, the filter of the weaker scaled by the ratio
  of f lambda: a doublet whose lines are at 3 and 1.5 sigma has a joint
  significance of about 3.4, and is tested; the look-elsewhere effect (the
  number of independent positions and lags) is what the threshold of 3
  must face, and the purity of the benchmark measures it; as built in
  PR 7c.4b (`core/line_detection.py`), a joint seed also needs every line
  above 1 sigma, the lines consistent with their ratio (chi2 = Σ S_k^2 -
  J^2 <= 9) and J at its peak, or a strong line makes a "doublet" with the
  noise at every lag (and the wings of a strong line one at its side);
  the threshold of J is 4, not 3 (decided: Guido, 19 November 2026): at
  3 the doublets add about 3 times the false regions of the lines alone,
  at 4 about 1.2 times, with almost the same completeness (PR 7c.4b); at
  4 a thin doublet needs its stronger line above about 3.6 sigma, so the
  joint search gives its region to the weaker line instead of finding
  doublets whose lines are both below 3 sigma;
- the regions of the detection replace `abs_mask` in the identification
  (`abs_mask` stays the continuum's mask for the continuum).

**Scoring** (F119). The R^2 of F_1 = F_2^gamma is replaced by the
comparison of the forward models: it fails after the convolution and at
low S/N (F119: 0.48 for a SiIV at S/N 50, before the fix of the frame of
7c.1), and it gives no credibility. It survives as the pre-filter of
section 3.1, with a low threshold (decided: Guido, 18 November 2026).

## 6. Ly-a only when asked; the assumed Ly-a and the interlopers

F51 and F93 item 3: today every region of the forest without a doublet is
labelled Ly-a with score 0, even when Ly-a is not asked. Proposed:
- the Ly-a is a hypothesis like the others, present only when asked
  (`Ly_a` or `Ly_ab` among the species); otherwise the region is
  *unidentified*;
- a region labelled Ly-a by default (no Ly-b covered, no alternative
  tested) is marked *assumed*, one with its Ly-b tested *identified*; the
  output, the window of the identifications and the log say which
  (F93: "the assumed Ly_a as such");
- the interlopers: in the forest, a metal candidate is compared with the
  Ly-a lines that would explain the same regions (section 3.2), with the
  Ly-b of the Ly-a hypothesis where covered (`doublet_vs_lyab` of the
  experiment); on the red side the alternative of a metal is the
  unidentified line;
- the forest treated statistically (the first point of the conversation
  of PR #798): if 7b adopts the mean transmission expected at each
  redshift as the backbone of the continuum, the Ly-a hypothesis of a
  group of the forest can become a statistical one, the likelihood of
  the flux under the distribution of the forest at that z, instead of a
  list of Voigt lines, with no free parameters per line. The metals, the
  strong H I and the DLAs stay explicit models. It removes the penalty of
  the free lines of the interlopers (section 4) and gives the prior of
  section 3.4 a basis in the data; an option to evaluate after 7b.1, not
  in the prototype. Likewise a learned proposer of hypotheses (the second
  point of #798, after phase 7) would only add hypotheses to a group,
  judged by the same likelihood and logged as the others.

## 7. Tellurics as a hypothesis

The identification reads the column `telluric` (the transmission, 1 where
there is none), whoever wrote it: 7b.6, or a model made outside Astrocook
(Molecfit, TelFit, the pipeline) imported as a column (after Guido's
reading, 18 November 2026). Three cases:
- *a model in the column, the flux not corrected*: as below, every
  hypothesis sees cont × telluric × absorption;
- *the flux already corrected* (the tellurics divided out, outside or by
  a recipe): the spectrum says so (a flag of its metadata, e.g.
  `TELLURIC_CORRECTED`, set by the recipe or the user), and the
  identification adds no telluric hypothesis; where the model is deep
  (transmission below about 0.5, when the column is there) the correction
  leaves residuals and inflated errors, and those regions are labelled
  *telluric residual*, kept out of the anchors (a doublet on a residual of
  the A band is the F54 case again);
- *nothing known*: the mask of the bands from the template of 7a.1, below.

F54 and F155: the O2 A band gives doublets with good scores (CIV at
z = 3.927 on J0103-1305), and the robustness grid has 172 false candidates
on tellurics (MgII 57 of its 64 false ones). Proposed:
- with the telluric model of 7b.6, the spectrum seen by every hypothesis
  is cont × telluric × absorption: all hypotheses include the telluric
  transmission (a column of the spectrum, last section), and the
  *telluric* hypothesis is the one with no absorber in the region, k = 0
  locally (the parameters of the telluric fit are global, a few for the
  whole spectrum); a doublet on a telluric line then has to beat the
  telluric alone with its 3 extra parameters;
- before 7b.6, or without the model: a mask of the bands from the template
  of 7a.1 (transmission below 0.9 at airmass 1.5), whose regions are
  labelled *telluric (masked)* and given no metal candidate; a weaker
  rule, measured against the model on the `telluric` case of the
  robustness grid;
- the application is 7c.5 (after 7b.6).

## 8. The standard multiplets (#455)

Today `STANDARD_MULTIPLETS` is the list of the lines both searched and
fitted, and only the doublets are searched. Proposed: two roles apart.
- *Search*: the anchor pairs, the two lines of a species most likely to be
  detected together (the strongest, or the doublet), as today for CIV,
  SiIV, MgII, plus pairs for FeII (2382/2600, 2344/2586) and SiII
  (1260/1526, 1304/1526) when they are asked; an anchor gives a kinematic
  candidate.
- *Model*: the hypothesis of the species at z has all its lines in the
  coverage of the spectrum, from the table of transitions, those weaker
  than a threshold at the column of the candidate dropped (their
  absorption below, say, 0.1 sigma); so the other lines are evidence
  (or counter-evidence: a FeII 2382 without its 2600 is not FeII).
- The 10 species of #455 with 3 or more transitions and no entry (in
  the table: CI, CoII, FeI, MgI, OI, PII, SIII, TiII, and NII, OII, OIII
  with their emission lines) get their entry of the model role
  automatically from the table; no new anchors for them until an
  analysis needs them.
- The fit of a subset of the lines of a multiplet (the request of #455)
  is the fit side, not the identification: the model role gives the
  lines, the fit window the subset (7d.3, F148).

## 9. Pairs and alternatives kept: requirements of 7c.3

The data structure of 7c.3 must hold, per group:
- the regions (x ranges, the detection significance) and the edges that
  made the group (the transition pair, the lag, the pre-filter value):
  the pairs of F93 item 1, stored, not found again by the window;
- per hypothesis: the components (series, z, logN, b, their errors, the
  uuids of the system list when it is the accepted one), the stage (AOD
  or fit), chi2, k, n, every criterion (AIC, AICc, BIC, SpIC H/a/b), the
  weight, the status (accepted, alternative, dropped by the screen), the
  reason in words for the log;
- the dropped candidates with their score and threshold (F119, today in
  `details.dropped_candidates`);
- the parameters of the run (criterion, prior, thresholds) to replay it.
It must live in the archive next to the system list (FITS cannot hold it
in a header: the mechanism shared with the Bayesian samples, F28), and be
read by the GUI (7c.7) and the MCP outputs (7c.6). Size: a few hundred
groups of a few hypotheses each, kB to a few hundred kB per spectrum.

Implemented in PR 7c.3: `astrocook/core/identification.py` (the structure,
in the metadata of the spectrum) and `astrocook/io/archive_data.py` (its
file in the archive, with the Bayesian samples).

## 10. The cost

**Measured.** `evaluate_model` (PR 7a.5): 0.7 s on a whole mock of 58
thousand pixels and 140 components (the model 0.05 s, the rest the
profiles one by one), 0.07 s on a 5 nm window. In the experiment (windows
of a few hundred pixels, one to two components per hypothesis): a median of 12-40 ms per trial for two hypotheses, each evaluated by AOD,
fitted and evaluated again, on mocks of a few thousand pixels; on the mocks
of `doublet_vs_lyab`, which span 420-505 nm (some 30 thousand pixels at R
45000) for 360 pixels evaluated, 1.05 s (p95 4 s): `evaluate_model` and the
fit compute the model and the profiles on the whole spectrum, so the cost
follows the length of the spectrum, not the pixels of the comparison.

**Estimated per spectrum.** A mock of the `full` grid at z_em 3.5 has
about 1600 forest lines (12 < logN < 17) in its forest, a few hundred
regions after the merging, and some tens on the red side. With n + 1
hypotheses per group, about 1000-2000 hypotheses per spectrum; at 10-50 ms
each (AOD screen and the fit of the finalists of groups of a few
components) that is 0.5-2 minutes, against the hour of section 5. Two
conditions for it:
- the evaluation in a window around the lines of the group, not on the
  whole spectrum: the window of the pixels of the group (±200 km/s around
  each line in the experiment; the union of ±(3 FWHM + 5 b)
  around each line, decided), and the profiles of
  `evaluate_model` computed on that slice;
- the components outside the group fixed: their transmission computed
  once per group and multiplied (a cache, not a recomputation per
  hypothesis); the system list of the rest does not change between the
  alternatives of a group.
The groups are independent, so the evaluation can be parallel; the budget
is a time per spectrum logged next to the result.

**Done in PR 7c.4a** (18 November 2026): `EvaluationWindow`
(`astrocook/fitting/evaluation_window.py`) cuts the pixels of a group out of
the spectrum and keeps the fixed components that reach them, once per group;
the fixed components are frozen in the model of the window rather than
multiplied as a transmission (the product of the convolved fluxes moved the
ΔIC of blended hypotheses by up to 1.3 at R 8900); the short fit takes its
pixels from the data as on the whole spectrum, not from the window of the
start (limited to it, a broad saturated line started narrow was fitted on
its core); the pixels of the comparison are the union of the windows and
of the pixels each hypothesis takes from the data (Guido, 18 November 2026).
The statistics equal those on the whole spectrum within 1e-5; a hypothesis takes 17-22 ms in a
forest of 32 thousand pixels, the trials of `doublet_vs_lyab` 1.34 s → 0.068 s
(the row of 7c.4a in `ROADMAP.md`).

## 11. The criterion of "better" for 7c.8

Measured with `validate_mocks.py --compare` on both grids, the pairs with
`validate_lyab_pairs.py`, and the development spectra (7a.4).

Must improve:
- the completeness of the metals between 3 and 10 sigma (F57: CIV 0.12 and
  0.55, SiIV 0.17 and 0.45, MgII 0.29 at 5-10), in both grids;
- the pixel outcomes of 7a.2: the detectable absorbed pixels with a tested
  identification (about 1% today) or an explicit unidentified label; the
  pixels in no region (10-22%);
- the false candidates on tellurics (172 in `robustness`) and on the
  associated absorbers (49 CIV, 39 SiIV);
- the completeness of the Ly-a/Ly-b pairs (0.087), at a purity of at
  least 0.84.

Must not worsen (beyond the noise of the seeds):
- the purity of CIV, SiIV, MgII (`full` 0.987-0.993, `robustness`
  0.82-0.86);
- the fit after the identification: matched, spurious, the pull widths
  and the system column of `doublets_auto`;
- the time: within the budget of section 10, and stated.

New, measured by 7c.4 (F164, proposed in PR #798): the calibration of
the credibility. Of the hypotheses given weight 0.8, about 80% should be
right: a reliability diagram (bins of weight against the fraction of
hypotheses that are true on the mocks), its expected calibration error
and the Brier score, in `validate_mocks.py`, over all the hypotheses of
the groups (the alternatives too, not only the accepted ones), per
category (metal against interloper, coincidence, telluric) and by S/N
and R; the same metric then for the flags of the components (7d). A
criterion of "better" in its own right: a prototype more complete but
overconfident is not better. On the mocks the noise is independent; on
the twins and the development spectra the calibration measures also the
tempering of section 3.3.

## 12. The interface of the prototype

- `absorbers.identify_lines` gets `method`, `"doublets"` (the current
  algorithm, the default) or `"hypotheses"` (the prototype), as the
  `method` of the continuum of 7b.2; the parameters of the prototype:
  `species` (the anchors searched; default all the species with an anchor,
  below), `criterion` (`"spic"`, `"bic"`,
  `"aic"`), `prior` (`"none"`, `"incidence"`), `assume_lya` (the Ly-a by
  default of the forest, off unless asked, F51), `max_group` and the screen
  threshold; the rest of the chain (`doublets_auto`, `components_auto`)
  reads the same `abs_ids` and system list, so it works unchanged with
  either method.
- *The species by default* (after Guido's question, 18 November 2026: why
  ask the user at all?). Proposed: all, in the sense of section 8 and 3.5:
  every species with an anchor is searched (CIV, SiIV, MgII, NV, OVI,
  AlIII, CII, FeII, SiII, ... and `Ly_ab` in the forest), every
  species of the table is swept at the z of the anchored systems; the
  parameter restricts the anchors, it does not need to be set. The cost of
  "all" is not the time but the purity: each anchor searched adds chances
  of a coincidence (the hard case of section 4), the look-elsewhere effect
  of section 5 grows with the number of species; the prior of the
  incidence (section 3.4, an option) is the natural guard for the rare
  species. 7c.4 measures the purity with all the anchors against CIV,
  SiIV, MgII alone; if it drops, the default is the common anchors, the
  rest swept.
- *The fit of the identification* (after Guido's question). The short fit
  of the finalists consolidates the comparison; it is not the model. The
  accepted hypothesis is the output system list, with the parameters of
  its short fit as the starting values (better than the AOD guesses of
  today) and marked as such; the alternatives keep theirs in the
  structure of 7c.3, so that the GUI can show them and the user swap one
  in. The model is made by the fits that follow (`doublets_auto`,
  `components_auto`: the components added from the residuals, the full
  number of iterations, the flags of 7d).
- *Showing the graph* (after Guido's question; the GUI is 7c.7). The
  graph as such (nodes and edges) says little; on the spectrum it does:
  the regions coloured by their accepted label, their transparency by its
  weight, and the edges of the selected region drawn as arcs to the
  regions its hypotheses link (one colour per species), so that a click on
  a line shows which lines its identification rests on. For a group, its
  hypotheses side by side as velocity stacks of their lines (the panel of
  the System Inspector and of `spectrum_plot_velocity`), with their
  weights. Those panels should come from one piece of code: F163 (the
  Inspector draws its panel apart from `plotting.py`) is best closed
  before or with 7c.7, so that the GUI and the MCP tools show the
  alternatives in the same way.
- *Replacing the old method* (after Guido's question). The prototype
  becomes the default only in 7c.8, if the benchmark shows it better, and
  the old method stays selectable (`method="doublets"`) at least for a
  release; whether to remove it then is Guido's decision. One care for
  7c.8: the logs record the parameters used, and a log written before the
  change has no `method`; it must replay with `"doublets"`, not with the
  new default (a default by version of the log, or `method` added on
  load). the system list of the accepted hypotheses as today, the
  groups with their alternatives in the structure of 7c.3, a summary in
  `RecipeResult.extra` (7c.6), and one line of the log per group decided
  ("CIV at z = 2.2295 (w = 0.97) against two Ly-a (0.03), SpIC").
- The system of an accepted Ly-a/Ly-b pair (from 7c.1): an H I system
  with its Ly-b, one component fitted on both lines, and the Ly-b region
  labelled as such (decided `Ly_ab`: Guido, 18 November 2026); a `Ly_a`
  system where the Ly-b is not covered. The higher orders of the series
  (Ly-g and beyond) are not used by the identification, neither as
  anchors nor in the model (Guido, 18 November 2026, after a first
  proposal of the whole `Lyman` series):
  - they fall in ever denser absorption (the Ly-b, Ly-g, ... forests
    overlap) and converge, so in the identification they would mostly
    find absorption to explain whatever the hypothesis: the pixels of the
    comparison hold unmodelled blends, and a hypothesis that predicts a
    line there is rewarded for a blend it did not cause. A line predicted
    on a clean continuum can falsify an H I hypothesis, but a line found
    in a blend supports nothing; the Ly-b already has this bias in the
    Ly-b forest (the `doublet_vs_lyab` of section 4 is its best case);
  - they are not always accessible: out of the spectrum, or below the
    Lyman limit of a stronger system at higher z, where the flux is zero;
  - they are hard to fit even when identified, and that belongs to the
    fit: the column of a saturated H I (logN above about 15, where Ly-a
    and Ly-b are flat-bottomed) needs them, as a choice of the lines to
    fit (#455, 7d), not of the identification.
  The software can carry the whole series (checked: a `Lyman` and a
  `Ly_ab` system on a mock that covers Ly-a and Ly-b only give the same
  logN, b and chi2, the lines out of the spectrum add nothing), so the
  choice can be reopened for the fit of the strong systems. The
  Lyman-limit continuum belongs to the DLAs and LLSs of 7b.

**Done in PR 7c.4c** (19-20 November 2026): the prototype,
`identify_lines(method="hypotheses")` (`astrocook/fitting/hypotheses.py`),
also in `components_auto` and `doublets_auto` (`method`). What differs from
the sections above, learned on the mocks:
- *The pre-filter*: R^2 ≥ 0.3 on the regions of the matched filters (0.2
  and 0.3 alike; 0 doubles the time and halves the purity, F169).
- *No screen by the AOD*: the AOD parameters of a metal hypothesis are
  poor (a MgII fit from them started at chi2 7645, from the fit 88), and
  every threshold measured (ΔIC 10, 20, 40) dropped half of the true CIV
  and SiIV systems (completeness 0.44 against 0.77, ECE 0.31 against
  0.03) to save 2.5 s per spectrum; the option stays, off.
- *The "no line" hypothesis*, besides the n + 1: a group of noise is
  explained by nothing; and a candidate whose lines have no peak of the
  de-blending at its lag is dropped before the comparison.
- *The refinement by the residuals* (up to 3 components added to each
  finalist, kept when the criterion falls): without it a metal hypothesis
  built on the peaks has fewer components than the system and loses against
  the free lines of the default labels; with it the comparison is fair, but
  it is modeling inside the identification (F170, to decide).
- *The combination* of the anchored finalists that explain different
  peaks, greedy from the best, kept when the criterion falls (section 3.2).
- *A cap of the short fit*, 60 free parameters (F171): a group with a
  larger hypothesis keeps its default labels. 120 since the analytic
  Jacobian of PR 7c.4d-bis (Guido, 25 November 2026).
- *The species*: the anchors are the doublets of the standard multiplets
  and the pairs of FeII and SiII; `Ly_ab` in the forest; "all" the metals.
  The default is the common one of the recipe (CIV, SiIV, MgII, `Ly_ab`),
  not "all": on 18 mocks "all" leaves the purity of the three unchanged,
  takes 0.01-0.03 of their completeness and doubles the time (7.6 s
  median against 4.2), and the mocks hold no other species to gain.
- *The Ly-a/Ly-b pairs* are not found yet (`validate_lyab_pairs.py`, 54
  mocks): 117 pairs against 674 of `doublets`, the same purity (0.85),
  completeness of the detectable Ly-b 0.012 against 0.087, none at z_em
  4.5; the wide regions of the forest (F169) and the groups above the cap
  (F171) the likely causes, not yet diagnosed.

The numbers (grid full, 135 mocks; against `doublets`): completeness /
purity CIV 0.804 / 0.975 (0.870 / 0.993), SiIV 0.795 / 0.949 (0.857 /
0.987), MgII 0.845 / 0.961 (0.913 / 0.988); the fit after it 1494 true
components (1242), pull widths 1.6-2.1 (3.9-5.2), detectable pixels outside
every region 0.009 (0.100); the credibility ECE 0.022, Brier 0.038; 15 s per
spectrum to identify (0.17 s). The row of 7c.4c in `ROADMAP.md` has the
grid robustness and the runs without the refinement.

**Done in PR 7c.4c-bis** (20-21 November 2026): the base of the
prototype, before 7c.4d.
- *The score of a pair on its peaks* (F169): the R^2 of the two lines on
  the pixels of the peaks of the de-blending matched at the lag (each peak
  with its share of its region), not on the whole regions of the matched
  filters; the pre-filter measured again on 18 mocks at 0, 0.2 and 0.3, and
  kept at 0.3 (Guido, 20 November 2026: 0.2 and 0.3 alike; 0 halves the
  purity of CIV and MgII and multiplies the time by 30).
- *The regions split at their gaps* (`SPLIT_GAPS`, `GAP_SIGMA` = 2, Guido,
  21 November 2026): two adjacent peaks of a region of the filters are in
  two regions when the smoothed flux between them comes back to within 2
  sigma of the continuum. In the forest a region of the filters held tens
  of lines (8500 km/s and 49 peaks at z_em 3.5, R 45000, S/N 30), so one
  candidate stood for many systems and its group was above the cap of F171.
  The cost: the tellurics, split into single lines, become CIV and MgII
  pairs (F172).
- *The window of a group without the other groups*: the pixels of the
  regions of the other groups are left out of its evaluation window. With
  the split, the window of a group held unmodelled neighbours, chi2 of
  hundreds per pixel, and every hypothesis lost to the default labels
  (12 of 17 groups with a Ly-a/Ly-b candidate on one mock).
- *The refinement an option* (`refine`, on by default; F170): at most 3
  components added (`MAX_ADDED`, Guido, 21 November 2026), and fewer when
  the next one does not lower the criterion. With no fixed number, the
  same completeness, a lower purity on the grid robustness (SiIV 0.71
  against 0.75, MgII 0.70 against 0.76) and 2.6 times the time.
- *The Ly-a/Ly-b pairs* (`validate_lyab_pairs.py`, 54 mocks): the two causes
  of 7c.4c were the score on the wide regions of the forest and the windows
  full of neighbours; with the changes above 534 pairs (117; `doublets`
  674), purity 0.88, completeness of the detectable Ly-b 0.059 (0.012;
  0.087), still weak at z_em 4.5 (0.010).

The numbers (grid full, 135 mocks; in parentheses 7c.4c, then `doublets`):
completeness / purity CIV 0.868 / 0.972 (0.804 / 0.975; 0.870 / 0.993),
SiIV 0.864 / 0.957 (0.795 / 0.949; 0.857 / 0.987), MgII 0.917 / 0.942
(0.845 / 0.961; 0.913 / 0.988); the fit after it 1557 true components, 55
spurious (1494, 47; 1242, 12); the credibility ECE 0.038, Brier 0.060
(0.022, 0.038); 4.1 s per spectrum to identify (median; 15 s). The row of
7c.4c-bis in `ROADMAP.md` has the grid robustness, the Ly-a/Ly-b pairs and
the runs with no fixed number of added components.

## Common decisions with 7b

Taken to the conversation "7 · plan of the phase" (Guido, 16 November
2026); the three proposals below accepted by Guido on 18 November 2026:
1. *One vocabulary of the regions*: BAL, DLA, telluric, forest (Ly-a,
   assumed or identified), metal, unidentified, as the categories of the
   truth map of 7a.1 (forest, metal, strong_hi, bal, telluric). 7b writes
   the regions it owns (the masks of the BAL troughs and of the DLA cores
   and wings, the `telluric` column), the identification reads them, takes
   them out of its groups, and writes the final label of every region in
   its structure (7c.3) and in `abs_ids`.
2. *The continuum of 7c.4*: the current one (`estimate_auto`), so that the
   two prototypes are measured apart; 7c.4 measured again on the
   continuum of 7b.2 when it exists.
3. *The telluric model as a column*: `telluric`, the model transmission
   (1 where there is none), written by 7b.6 or imported (section 7), read
   by the identification and the fit.

## Decisions (Guido, 18 November 2026)

On the questions of the first version of this document:
1. The criterion: SpIC_H by default, BIC reported next to it.
2. The prior: none in the prototype (an option of the recipe, with its
   sources), the metals of the forest off by default and opened by a link
   to another ion.
3. The detection by matched filters, threshold 3 sigma per line and on
   the joint significance of a doublet, as the direction of 7c.4.
4. The R^2 score kept as the pre-filter of the candidates.
5. The groups of the identification, distinct from those of the fits
   (section 3.1): at most 6 regions, n + 1 hypotheses.
6. The window of the pixels of a group: ±(3 FWHM + 5 b) around each line.
7. An accepted Ly-a/Ly-b pair gives an H I system with its Ly-b (`Ly_ab`;
   `Ly_a` where the Ly-b is not covered); the higher orders not used by
   the identification (section 12).
8. The two roles of the multiplets (search anchors and model lines), with
   the anchors of FeII and SiII.
9. The three common decisions with 7b, above.

Added after the reading, and accepted by Guido the same day: the sweep of the anchored
systems for the rarer and single lines (section 3.5); the species "all"
by default (section 12); the short fit as starting values, not the model
(section 12); the display of the graph and F163 (section 12); the
telluric model made outside Astrocook, and the flux already corrected
(section 7); the replay of the old logs after 7c.8 (section 12); the
calibration of the credibility, F164, as a criterion of "better"
(section 11), with the weights tempered for a chi2 that is not calibrated
(section 3.3); the forest as a statistical hypothesis, an option after
7b.1 (section 6).

## What the prototype taught (closing of block 7c, 30 November 2026)

(PR 7c.Z, no code.) Block 7c was closed by Guido on 26 November 2026: the
development had branched into many ways (the pairs of the forest, the
sweep, the tellurics, the caps, the priors), each with a small
incremental gain; better to stop and face the problem as a whole, keeping
what is good. The problem as a whole is block 7e (`ROADMAP.md`, phase 7,
"7e – The whole model"): one model of the emission and the absorption
together, the procedure of an expert as its backbone. This section is
where its design document (7e.1) starts: what is kept, the numbers of the
prototype against `doublets`, where its criteria fail and why, what a
local comparison by groups cannot do, the cost of the forest, the result
of the experiment on the evidence, and the decisions taken at the closing.

### What is kept

- *The fix of F68* (PR 7c.1, #793): the score of a pair
  (`rate_doublet_candidate`) in the logarithmic frame, as the lags; in the
  default method. The Ly-a/Ly-b pairs went from a score of 0 to 0.99, and
  the misalignment of 6 km/s was most of the lower completeness of SiIV
  (by the significance of the weaker line, 5-10 sigma 0.27 -> 0.45, above
  10 sigma 0.76 -> 0.93).
- *The structure of the candidates and the structured data of the archive*
  (PR 7c.3, #801): `core/identification.py` (regions, groups, edges,
  hypotheses with weights and criteria, the dropped candidates) in the
  metadata of the spectrum, and `io/archive_data.py`, the table of the
  files of the `.acs2` that a FITS header cannot hold (also the Bayesian
  samples, F28). The state between the atomic steps of the chain of 7e
  (decision (a) of 7c.4e).
- *The evaluation in a window* (PR 7c.4a, #804):
  `fitting/evaluation_window.py`, the pixels of a group cut out as a
  spectrum of their own, the components outside it carried as frozen
  components of the model (not as a transmission multiplied apart: that
  moved a ΔSpIC_H by 0.2-1.3). The unit of the local fits of 7e (the
  windows with overlap of the whole spectrum).
- *The analytic Jacobian* (PR 7c.4d-bis, #825, F167, F171): the Jacobian
  of the convolved Voigt model costs about three models whatever the
  number of free parameters (a short fit of k = 120 in a DLA trough 107 ->
  6 s); `fit(model=False)` and `model='fit_pixels'`;
  `evaluate_uncertainties` with the same Jacobian (the errors of the
  pipelines exact). It serves every pipeline (`metals_auto` 1143 -> 543 s
  on a forest of 400 lines) and is what makes a fit of the whole spectrum
  thinkable.
- *The detection by matched filters* (PR 7c.4b, #805, F57):
  `core/line_detection.py`, three widths and the joint significance of a
  doublet. The metal systems with the weaker line at 2-3 sigma in a
  region 0.08 (`abs_mask`) -> 1.00; its price, the false regions of the
  red side, is mostly the bias of the continuum (F168), which 7b removes.
- *The calibration of F164* (PR 7c.4c, #807): in `validate_mocks.py`
  (`phase7["calibration"]`), the reliability diagram, ECE and Brier by
  kind, S/N and R. The yardstick of every credibility of 7e.
- *The prototype* `identify_lines(method="hypotheses")` (PRs 7c.4c,
  7c.4c-bis, 7c.4d; `fitting/hypotheses.py`, `fitting/hypotheses_sweep.py`):
  selectable, not the default (`"doublets"`), with its options (`refine`,
  on; `sweep`, `"HI"`; the evidence as an option of
  `identify_hypotheses`, not of the recipe). It stays as a reference for
  7e and as a way for the agents, not as the base to grow.
- *The sweep of the H I* (`sweep="HI"`, PR 7c.4d, #820): the H I of the
  metal systems at their known redshift, purity 0.96, a quarter of them
  found (133 of 499 on the grid full), 131 assumed Ly-a passed to the H I
  of their system with 2 wrong. The first piece of step (5) of the
  procedure of the expert.
- Along the way: the standard multiplets `CII` and `SiII` with their
  ground-state lines (F173, #838); the reproducibility of the groups of
  `metals_auto` (F175, #841); the module of the evidence
  (`fitting/evidence.py`, #844) with its priors of population from the
  literature (F182); the scripts of the measures in `benchmarks/`
  (`identification_hypotheses.py`, `validate_detection.py`,
  `identification_thresholds.py`, `validate_lyab_pairs.py`,
  `validate_sweep.py`, `validate_widths.py`).

### The numbers against `doublets`

The prototype with its defaults as merged (7c.4c-bis and 7c.4d, the times
after 7c.4d-bis; completeness / purity; in parentheses `doublets`):

| | grid `full` (135 mocks) | grid `robustness` |
|---|---|---|
| CIV | 0.868 / 0.972 (0.870 / 0.993) | 0.771 / 0.789 (0.809 / 0.859) |
| SiIV | 0.864 / 0.957 (0.857 / 0.987) | 0.786 / 0.747 (0.779 / 0.823) |
| MgII | 0.917 / 0.942 (0.913 / 0.988) | 0.798 / 0.756 (0.808 / 0.864) |
| the fit after it: true / spurious components | 1558 / 55 (1242 / 12) | 2254 / 443 (1831 / 252) |
| pull widths z, log N, b | 1.6, 2.2, 1.7 (3.9, 5.2, 4.1) | 1.7, 1.9, 1.7 at 7c.4c (4.5, 4.1, 3.4) |
| false candidates on the tellurics | — | 234 (172) |
| credibility ECE | 0.038 | 0.113 |
| time to identify, median | 5.7 s (0.17 s) | 2.4 s |

The Ly-a/Ly-b pairs (`validate_lyab_pairs.py`, 54 mocks from 97.5 nm):
594 pairs, purity 0.80 (674, 0.84); the completeness of the detectable
Ly-b 0.059 at 7c.4c-bis (0.087), at z_em 4.5 0.010.

Read together: on the identification of the metals the prototype is not
better than `doublets` (the same completeness, the purity lower by
0.02-0.05 on `full` and 0.07-0.11 on `robustness`); on the fit after it,
much better (a quarter more true components, the widths of the pulls
halved: the refinement by the residuals and the short fits give starting
values that the pipeline of `doublets` does not), with more spurious
components; the H I of the metal systems is a new capability; the
Ly-a/Ly-b pairs of the forest do not yet work. The gain is in the model,
not in the labels: the argument for joining the identification and the
fit (F170), which 7e takes to the whole spectrum.

### Where the criteria fail, and why: the same chi2

Every failure that the block could not fix has one form: two hypotheses
that give the same model, or the same chi2, so that AIC, BIC and SpIC,
which count the parameters, decide by a margin that does not exist.
- *The rarer species of the sweep* (F174): with `sweep="all"` the grid
  `full` had 380 rarer species accepted, all false (369 in the recount of
  7c.4d-quater), 314 with every line in the forest. 132 were ties (a
  single line at the known redshift against a free line, the same model,
  decided by `SWEEP_TIE`); 248 were clear wins of the chi2, where the
  labels of the forest are under-modelled (a region of several lines
  with fewer components) and a species with lines on several regions
  fills them.
- *The telluric doublets* (F172): two telluric lines at the lag of CIV or
  MgII with a compatible ratio are real absorption with the ratio of a
  doublet; the doublet explains them as well as two unidentified lines.
  On the cases `telluric` and `combined` of `robustness` the purity of
  MgII 0.53, CIV 0.55.
- *The metals of the forest against two Ly-a* (section 4): the same
  pixels fitted either way; decided by the prior odds (section 4.3), which
  the prototype does not have (decision 2).
- *The refinement* (F170): without it a metal hypothesis whose components
  are fewer than the true ones loses against the free lines of the
  default labels, which fit any profile (the completeness 0.62 against
  0.80); with it, part of the false SiIV of `robustness`. A hypothesis is
  only as good as its model, and the null hypothesis (free lines from the
  peaks of the de-blending) is not the true model either.

What separates these hypotheses is not in the pixels of the group: it is
in the other lines of the system (the coherence of one kinematics across
the ions, F174 direction 1), in the shape of each line (the width,
direction 4), in the frequency of each kind of absorber (the incidence,
direction 2, section 3.4), in where the tellurics are (the template,
7c.5). The criteria do not see any of them.

### What the local comparison by groups cannot do

The prototype decides one group at a time, on a window, with the rest of
the spectrum frozen at the values it had. This is what made it fast
enough and measurable, and also what it cannot overcome:
- *The background is wrong.* The components outside the group are the
  default labels with their AOD parameters (fewer than 20% of the default
  lines of the forest are fitted, `validate_widths.py`): a hypothesis is
  compared against an under-modelled neighbourhood, and the clear wins of
  the sweep are the under-modelling, not the species.
- *The coherence is across groups.* The ions of one system, the Lyman
  series of one H I, the doublets of one velocity structure fall in many
  groups; decided one at a time the decisions are greedy and depend on the
  order and on where each short fit stops (7c.4d-bis: a few decisions at
  the margin flip when the fits end at slightly different points).
- *The continuum is fixed* (`estimate_auto`, the common decision with 7b):
  its one-sided bias makes false regions (F168), and the continuum and the
  lines of the forest are not separable in a window of a group.
- *The incidence is global.* The odds of a chance coincidence need the
  density of the lines over the spectrum, which a group can only borrow as
  a rate measured outside the comparison (`region_rates` of
  `evidence.py`).
- *The caps decide for the large groups.* `MAX_FIT_K` (120) and
  `SWEEP_MAX_K` (24) leave the largest hypotheses uncompared: in the
  damped troughs and the rich systems the cap, not the criterion, gives
  the answer.

Hence the holistic flow of 7e (`ROADMAP.md`, "The holistic flow"): first
a model of the whole spectrum (the continuum and free lines) until it
explains the data, then the identification on the fitted lines, then the
fit again with the identifications, where a constrained system has fewer
parameters than its free lines with the same chi2 and wins for that
reason.

### The cost of the forest

The time of the prototype is the forest: the groups of the forest are
many and each is refined. On the Ly-a/Ly-b pairs (54 mocks) 7c.4c-bis took
44 s median to identify, p95 418 s, the largest 3991 s; with the analytic
Jacobian 21, 301, 973 s (12296 -> 4185 s in all). The sweep `"all"`: 48 ->
14 s median; `SWEEP_MAX_K` 24, 36, 48 take 793, 3035, 7754 s for a few more
ions found (FeII 11, 15, 16 of 37). `doublets` takes 0.17 s. A model of
the whole spectrum at high z (7e.0) must be cheaper per line than a group
of the prototype: windows with overlap, a local spline, the analytic
Jacobian, and the forest fitted once rather than once per hypothesis.

### The experiment on the evidence

(Section 3.6, PR 7c.4d-quater, #844.) The Laplace evidence with priors of
population from the literature does not separate where the criteria
fail: it decides the true ties with a reason (it rejects 79 of the 108
false ties of the sweep on `full`), but the dominant failures are not ties
(the clear wins of the under-modelled forest, the telluric doublets, which
are real absorption), and no prior on the values of the parameters removes
a better fit. Its lever is the incidence: with the literature values it
fixes every chance coincidence of two Ly-a and loses most of the weak
doublets of the forest, the trade of section 4.3; whether that is right
needs spectra with the real proportions (the twins, F164). The width
(F174 direction 4) is a filter of candidates at R >= 45000 (the metal lines
of the forest 0.61-0.83 below 12 km/s, the H I 0.03-0.16, but 6-13 times
as many), not a decision; at R 8900 it does not separate. Combined with
SpIC_H on the near-ties only, a quarter of the false rarer species go
(369 -> 285 at T = 2) and the purity of the rich mocks rises 0.81 -> 0.85:
a rule for the ties, not a cure.

### Decisions at the closing (Guido, 30 November 2026)

After 7c.4d-quater:
1. *The criterion of 7e.1*: SpIC_H stays at the centre of the comparison
   (decision 1 confirmed); the evidence decides only the near-ties,
   |ΔSpIC_H| <= T, in place of `SWEEP_TIE`; T provisionally 2, to be
   measured again in 7e on the twins with the calibration of F164.
2. *7c.4g* (F174 direction 2) is no longer a PR but material of 7e: the
   prior of a chance coincidence is already in `fitting/evidence.py` (the
   incidence per species, `at_system`, the unidentified lines at the rate
   of the regions of the spectrum); the width is a filter of the
   candidates (step 3 of the procedure of the expert, row 7c.4e: the lines
   too narrow for an H I), not a prior of the decision; the incidence
   waits for its calibration on the twins.
3. *F182*: the values of the priors marked "to verify" in `evidence.py`
   (quoted from later papers and reviews: arXiv was not reachable from the
   session of 7c.4d-quater) to be verified on the articles, and the
   incidence to be calibrated on the twins (F164); open until 7e and 7a.3.

### What moves to 7e

Rows 7c.4e (the chain of atomic recipes, F170, and the eight steps of the
expert), 7c.4f (F174 direction 1), 7c.4g (as material, above), 7c.5 (the
tellurics, F54, F155, F172), 7c.6 and 7c.7 (the outputs and the GUI of the
structure of 7c.3), 7c.8 (the default), all taken up by the design
document of 7e.1. The decision of section 12 "the short fit as starting
values, not the model" is revised by decision (b) of 7c.4e (the model is
that of the joint recipe). Open findings carried: F164 (calibration),
F168 (the bias of the continuum, 7b), F172 (the tellurics), F174
(directions 1, 2 and 4), F182 (the priors); F170 is decided, its form the
chain of 7e.
