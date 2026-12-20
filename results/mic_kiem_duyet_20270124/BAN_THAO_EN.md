# How much of an essential agreement number is the reporting convention?

Draft, 14 December 2026. Every number traces to a console or results file in
`results/mic_kiem_duyet_20270124/`; the independent recomputation route is `code/gr1_catalog/verify.py`.

## Abstract

Machine-learning models that predict minimum inhibitory concentrations (MICs) from bacterial genomes are
commonly reported with essential agreement (EA), the share of predictions within one two-fold
dilution of the laboratory MIC. We show that on public antimicrobial susceptibility data the size of this number can be set as much by
the convention used for censored readings as by the model. It does not usually change which model wins:
the convention preserved the ordering of the two fitted arms on 13 of 14 drugs. Across 14 antimicrobials and
about 1,700 *Salmonella enterica* genomes with laboratory MICs, 0.3% to 95.8% of readings carry a
censoring sign, and each drug has only five to nine distinct values. Fitting the same features with an
interval-censored likelihood rather than with squared error on the substituted bound improved held-out
censored log-likelihood on 14 of 14 drugs (a confirmation of prior work, not a new result here) while *reducing* EA by 0.277 on average and by up to 0.94. On
simulated data with a known latent MIC, strict EA ranked the model fitted to the reported value above the
model fitted to the latent value in four of four censoring regimes, and the gap grew with the censoring rate (r = 0.99), while the correct
model was genuinely closer to the latent truth in all four. With a single free parameter, choosing the
constant by maximum likelihood rather than by the reported mode moved EA for ceftriaxone from 0.905 to
0.000. In an independent replication over 89 species-drug pairs in *Klebsiella pneumoniae*, *Escherichia
coli* and *Pseudomonas aeruginosa*, the same one-parameter contrast moved EA by a median of 0.555 where
censoring exceeded 0.8 and by a median of 0.000 where it fell below 0.3, although 10 of those 15 pairs
were non-zero and two pairs with no censoring at all still moved by 0.098 and 0.004. We also show that the censored
*Gaussian* loses identifiability when as little as 2% of the latent mass sits in a second mode, which is
the normal situation for MIC data, and that an interval-coverage metric is satisfied by an absurd
constant under one-sided censoring. An ordinal cumulative-logit model on the dilution grid, with the
censoring folded into the likelihood and read out at the modal level, avoided both failure modes and was the only
out-of-sample arm to reach high strict EA and high interval coverage together; we did not compute very
major errors for it, so no claim is made about its clinical error rate.

## 1. Introduction

Genome-based MIC prediction is usually evaluated with essential agreement: a prediction counts as correct
if it lies within one doubling dilution of the laboratory value. The reference study for non-typhoidal
*Salmonella* reports overall accuracy of 95% to 96% within one two-fold dilution and does not state how
censored readings were handled.

That omission matters because a laboratory MIC is not a number. A dilution series reports the lowest
tested concentration that inhibits growth, so an exact reading `v` means the true MIC lies in `(v/2, v]`;
a reading of `<= v` means only that it lies at or below the lowest tested concentration, and `> v` that
it lies above the highest. Censored readings are common, and rules for them exist: a CLSI verification workbook
specifies how off-scale results are carried, and the R package `MIC`, which states that it follows
ISO 20776-2, implements explicit tolerance options. We read the workbook and the package documentation,
not the ISO text itself. Machine-learning papers generally report a single EA number without naming the convention used.

A separate line of work has established that MIC models should be fitted with a censored likelihood
rather than by substituting the reported bound; a recent deposit compares four treatments over 77,382
readings for 41 antimicrobials in 5,584 *Klebsiella pneumoniae* genomes, of which 76.6% are censored.
**We do not claim the censored likelihood as a contribution.** We ask the next question: what happens to
the metric the field reports when a model is fitted correctly, and what should be reported instead.

## 2. Methods

**Data.** Laboratory susceptibility results for the external *Salmonella* record set (2,675 records, of which
1,718 carry at least one laboratory MIC) were taken from BV-BRC, restricted to rows with `evidence = Laboratory Method` and a measurement in mg/L; this gave
22,746 genome-drug readings. Fourteen drugs met a pre-registered emptiness rule of at least 300 genomes
and at least four distinct values. Readings were snapped to the canonical two-fold grid, because the
archive writes the same concentration two ways (`0.015` and `0.015625`).

Rows with `evidence = Computational Method` are predictions from BV-BRC's own XGBoost MIC model and were
excluded from the target; they were retained as a separate comparator arm.

**Intervals.** On the log2 grid, with `t` the log2 of the reported value, an exact reading gives
`(t-1, t]`, a `<= v` reading `(-inf, t]`, and a `> v` reading `(t, inf)`.

**Arms.** B0, a constant fitted by censored maximum likelihood; B0m, a constant set to the reported mode
(added post hoc, see Results); B1, a lookup returning the median MIC of training genomes with the same
30-family AMRFinderPlus profile; B2, ridge regression on the substituted point value, the current
practice; B3, BV-BRC's deployed XGBoost predictions; M1, linear regression fitted by interval-censored
Gaussian likelihood on the same features as B2; M2, an ordinal cumulative-logit model on the dilution
grid with censoring folded into the likelihood. Hyperparameters were chosen inside each training fold.
Evaluation used leave-one-serovar-out, so no genome was scored by a model that had seen its serovar.

**Metrics.** Strict EA, computed against the reported value as ML papers do; tolerant EA, where a
prediction agrees if it lies within one dilution of some value the reading permits; interval coverage;
held-out censored log-likelihood; and VME and ME against CLSI breakpoints.

**B3 is an in-sample upper bound.** These NARMS genomes are public and were almost certainly in the
training set of the deployed model. Its numbers are not comparable with the out-of-sample arms and are
reported only to show what a well-trained model can reach.

**Simulation.** Latent MICs were drawn from a known linear model, then "measured" through a panel with a
floor and a ceiling, rounding up to the next grid step as a dilution series does. Because the latent
value is known, the two criteria (agreement with the reported value, closeness to the truth) can be
scored separately.

## 3. Results

### 3.1 Censoring is the normal case

Across the 14 drugs the censored share runs from 0.3% (azithromycin) to 95.8%
(trimethoprim-sulfamethoxazole); tetracycline is 94.6% (53.5% left and 41.1% right), ceftriaxone 90.2%,
ampicillin 87.3%. Each drug carries only five to nine distinct values.

Two denominators appear below and are named where they differ. The census above is over all
laboratory rows; the modelling tables are over the subset of genomes that also have gene calls and a
recorded serovar. The censored shares differ between the two by at most 0.004 for every drug.

### 3.2 Correct fitting improves the likelihood and damages the reported metric

The censored fit M1 beat the point fit B2 on held-out censored log-likelihood on **14 of 14** drugs. On
strict EA it was worse by 0.277 on average, and by far more where censoring was heavy: ceftriaxone 0.056
against 0.978, trimethoprim-sulfamethoxazole 0.038 against 0.981, tetracycline 0.383 against 0.984. On
interval coverage the ordering reversed (0.930 against 0.491, 0.943 against 0.567, 0.927 against 0.4955).

This difference must be read against the spread across the eight serovar hold-outs, which we report
here for the first time: the mean range across folds is 0.156 for the point fit and 0.323 for the censored
fit, and reaches 0.955 for a one-parameter constant on tetracycline. Measured fold by fold, the sign of the
difference is consistent across all eight folds on only **5 of 14** drugs: ceftriaxone, ciprofloxacin,
streptomycin, tetracycline and trimethoprim-sulfamethoxazole. Four of those five are the most heavily
censored drugs in the panel. On the other eight drugs the difference changes sign between folds and we do
not claim it per drug. The effect is therefore robust exactly where censoring is heavy, which is what the
proposed mechanism predicts, and inside the split band elsewhere.

### 3.3 The convention alone moves EA by up to 0.91

For the same M1 predictions, strict and tolerant EA differ by 0.910 for trimethoprim-sulfamethoxazole and
0.899 for ceftriaxone. The difference tracks the censored share (r = 0.827) and is **exactly zero** for
all seven drugs with censoring at or below 37.4%.

It changes the size of the number, not usually the comparison: under both conventions B2 still scores
above M1 on 13 of the 14 drugs, and only streptomycin reverses. A pre-registered prediction that the two
conventions would reverse this ordering on at least six drugs failed at one.

The same thing happens with one free parameter. For ceftriaxone, a constant chosen by censored maximum
likelihood gives EA 0.000; a constant set to the reported mode gives 0.905.

### 3.4 On known ground truth, strict EA inverts the ranking

| censoring | strict EA, correct model | strict EA, naive model | RMSE to truth, correct | naive |
|---:|---:|---:|---:|---:|
| 0.121 | 0.758 | 0.814 | 1.170 | 1.293 |
| 0.269 | 0.786 | 0.864 | 1.177 | 1.358 |
| 0.377 | 0.816 | 0.908 | 1.197 | 1.442 |
| 0.505 | 0.830 | 0.952 | 1.230 | 1.564 |

In four of four regimes strict EA preferred the model that was further from the truth, and the gap grew
with censoring (r = 0.991).

### 3.5 The clinical consequence runs the other way

Very major errors (resistant called susceptible) were computed for the nine drugs with CLSI breakpoints
in the project's table and are reported for the seven with at least 50 resistant genomes. For ampicillin, on 463 resistant genomes, strict EA ranks B2 (0.933) far above M1
(0.460) while VME ranks them the opposite way: B2 misses 82.1% of resistant genomes and M1 misses 4.3%.
Ciprofloxacin (2 resistant genomes), sulfisoxazole (0) and nalidixic acid (23) are excluded as too thin;
the table does carry VME values for ciprofloxacin and nalidixic acid, and they should not be quoted.

### 3.6 But the censored Gaussian is the wrong family, and we can say why

Against ourselves. The most extreme collapse is in the **one-parameter constant**, not in the
regression: for ceftriaxone the censored-likelihood constant sits at -15.41 on the log2 scale, 13.4
doublings below the panel floor, with sigma 10.56, and its log-likelihood changes by only 0.024 when the
mean is moved four doublings down. The regression M1 is pulled the same way but far less: its ceftriaxone
predictions average -5.14, 3.1 doublings below the floor, and **91.2% of them fall below the panel
floor**, which is the direct reason its strict EA is 0.056. An earlier version of this manuscript
attributed the -15.4 figure to M1; it belongs to the constant, and the correction weakens the claim. Two simulations separate the cause, and neither is clean. Censoring alone leaves the mean recoverable: a
purely unimodal latent distribution censored at 95.4% still gave 1.15 against a true 1.00. But it already
flattens the likelihood badly, from a curvature of 5.28 with no censoring to 0.60 at 95.4%. Adding 2% of
mass in a second high mode, on top of about 90% censoring, moved the fitted mean from -0.92 to -3.23,
raised sigma from 0.72 to 2.81 and took the curvature from 2.28 to 0.31. The two runs start from
different baselines, so the honest statement is that censoring flattens the likelihood and bimodality
then moves the estimate, rather than that censoring alone is harmless. MIC distributions are bimodal by
construction, so this is the normal case.

Interval coverage is also unsafe on its own: a constant prediction of -30 on the log2 scale, a MIC near
one billionth of a mg/L, achieves coverage 0.903 for ceftriaxone and 0.941 for
trimethoprim-sulfamethoxazole on the modelling cohort, against the fitted model's 0.930 and 0.943 on the
same cohort. It discriminates only where
censoring is two-sided.

### 3.7 Changing the distribution family, not the principle, resolves the conflict

The ordinal model M2 cannot place mass below the lowest grid level, so it stays identified. Read out at the expectation it beat M1 on strict EA on 13 of 14 drugs; read out at the modal level, which
is what we recommend below, on 12 of 14. Its own log-likelihood beat M1's on 9 of 14 even though M1's
variance was fitted on the held-out fold.

The point summary matters, and in different directions for different metrics. For interval coverage the
modal readout is better on 13 of 14 drugs and the difference is large (ceftriaxone 0.024 at the
expectation against 0.944 at the mode); for strict EA the modal readout is better on only 3 drugs and
worse on 8. For ceftriaxone M2 at the modal level reaches strict EA 0.977 and interval coverage 0.944
together, with an own-model log-likelihood of -0.235.

**We must report a failure here.** A pre-registered prediction that M2 would beat M1 on the *common*
scorer (a point prediction plus a variance fitted after the fact) on at least 10 of 14 drugs failed at
one. That scorer discards M2's discrete distribution and rewards a large variance, which is what M1 has;
the -0.235 above is M2's own scorer and the two are not interchangeable. The registered response to this
failure was to suspect our implementation first, and a control fitting the ordinal model to data
generated from it recovers the true coefficients (correlation above 0.99) and beats an intercept-only
null, so the implementation is not the explanation.

### 3.8 Replication in three other species

This section was **not pre-registered**; the direction was already known from the *Salmonella* result, so
it is a replication of a fixed measurement rather than a new test. Laboratory MICs were taken from BV-BRC
for *K. pneumoniae*, *E. coli* and *P. aeruginosa*, giving 89 species-drug pairs after the same emptiness
rule. The censored share has median 0.569 and reaches 0.967.
The one-parameter contrast (constant by likelihood against constant by mode) moved EA by up to 0.916,
with median 0.555 among the 21 pairs censored at 0.8 or above and a median of 0.000 among the 15 pairs
censored below 0.3 (r = 0.560 overall). The low-censoring group is not uniformly zero: 10 of its 15 pairs
move, up to 0.252, and two pairs with no censoring at all move by 0.098 and 0.004, so the replication
shows a trend rather than the clean floor the *Salmonella* data showed.

### 3.9 The model cannot tell you when to distrust it

An ordinal model returns a distribution, so it can in principle say when it is unsure. We tested that
directly on the nine drugs with at least 30 errors, pre-registering the comparison. Ranking genomes by
the model's own maximum class probability and withholding the least confident 20% **beat random
withholding on only 4 of 9 drugs**, against a pre-registered bar of 7, and that count was identical at
every coverage level from 90% down to 50%. On the other five drugs the model's confidence was *worse*
than random.

The failure has a shape. We predicted the benefit would grow with a drug's error rate; the correlation
was **-0.530**, the opposite sign. Confidence paid off on ceftriaxone (error 0.045, a 0.867 relative
reduction) and amoxicillin-clavulanate (0.047, 0.737), and failed on streptomycin (0.182, -0.099) and
ciprofloxacin (0.160, -0.179). The posterior locates errors only where errors are already a handful of
identifiable outliers, and is uninformative where they are common, which is where it would be needed.

Part of this was our own design error, which we report: the confidence is the probability of the *modal*
level while the pre-registered error was scored on the *expectation*. Rescoring on the modal readout
(post hoc) raises the count to 6 of 9, still short of the bar.

Two model-free rules did better. Withholding genomes whose 30-family profile was never seen in training
beat random on **7 of 9** drugs, and the withheld cells were enriched 2.46-fold for such profiles. This
reproduces, on a different task and by a different route, a finding from the same project's record-error
work: errors concentrate on genotypes the archive has not seen before. The practical implication is that
an abstention rule for MIC prediction should be built from training-set coverage, not from the model's
posterior.

## 4. Discussion

Essential agreement was designed to compare one susceptibility testing device against a reference method,
where both sides report on the same censored panel. A model that estimates the latent MIC is not
reporting on that panel, and scoring it against the reported value rewards reproducing the reporting
convention. Where censoring is light the distinction is invisible; where it is heavy it dominates.

The practical recommendations are narrow and testable. Report the EA convention used, and report EA
beside a likelihood or coverage measure. Do not select among MIC models on strict EA alone when a
material share of readings is censored; we saw the strict-versus-tolerant gap open above a censored share
of about 0.37 in *Salmonella*, but the replication moved EA even at a censored share of zero, so we do not
propose a threshold. Fit on the dilution grid with an ordinal censored likelihood rather
than a censored Gaussian, check identifiability by printing the fitted parameters against the observed
range, and read out the modal level.

**Limitations.** The feature set is 30 acquired resistance gene families, so absolute performance is not
state of the art; the comparisons are within-feature-set. The replication covers the one-parameter
contrast only, because gene calls for the other species were not assembled. B3 is in-sample. The
simulation assumes a dilution series that rounds up and a correctly specified latent model; it is a
demonstration that the inversion can occur, not an estimate of how often it does. Fourteen predictions were
registered before the analyses; eight held, six failed, and one (whether every feature-using arm loses
more accuracy than the constant when a serovar is held out) could not be scored from the files first
deposited. We have since rerun those arms under a matched random split and scored it: it **fails**, holding
on 8 of 14 drugs rather than all 14, because the censored regression sometimes does better under the
serovar split than under a random one. The spread across the eight serovar hold-outs, which both
pre-registrations require, is now reported in section 3.2. One registered prediction passes
only against a constant arm that was added post hoc, and we score it as failed. An independent audit of
this draft against the source files returned seventeen problems, of which the most serious is corrected in
section 3.6; that audit is deposited with the results.
