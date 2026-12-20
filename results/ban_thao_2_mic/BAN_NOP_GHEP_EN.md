# Calibration redistributes caution but does not create discrimination: distribution-free uncertainty
for genome-based MIC prediction in *Salmonella*


<!-- Ban ghep tu dong tu cac tep roi trong results/ban_thao_2_mic/. KHONG sua truc tiep o day; sua o tep goc roi chay lai code/gr1_mic/ghep_ban_nop.py. Xoa dong nay truoc khi nop. -->


## Abstract

Genome-based minimum inhibitory concentration (MIC) predictions increasingly carry uncertainty
estimates, usually validated by random splitting, while deployment presents new lineages. Using 1,677 *Salmonella* genomes, eight serovars and ten antimicrobials, we show that a
conformal layer on a censored ordinal model reaches nominal 90 percent coverage on all ten drugs
under random splits and loses it on nine of ten under leave-one-serovar-out splits.

Two failures need different repairs. Lineage shift is a calibration problem: pooling
nonconformity scores across training lineages and reweighting them by density ratio reaches 0.922
coverage, nine of ten at nominal, beating either, because pooling offsets the collapse in
effective calibration size that reweighting causes. On ten unseen serovars it holds 0.926.

Class imbalance is different. The fraction of resistant genomes called confidently susceptible runs
from 1.4 to 100 percent, tracking prevalence. An asymmetric loss and label-conditional
Mondrian calibration leave it unchanged: missed isolates are ones the model is confidently wrong
about. Inverse class frequency weighting of the censored likelihood cuts it from
0.323 to 0.039 and leaves coverage untouched; calibration lowers it only by widening, at 8.7 times
the cost. Across four repairs, how much each widens the sets predicts cost, r 0.993, whichever layer it
changes. Requiring agreement with a gene-catalogue rule
cuts missed resistance from 2.2 to 1.5 percent for 17 confident calls in 11,563.

Failure cannot be anticipated without labels: across 258 fresh folds five unlabelled diagnostics
stay below 0.30, the standard covariate-shift test weakest, while a labelled measure reaches 0.336.

## Importance

Surveillance programmes increasingly sequence rather than culture, and genome-based susceptibility
predictions are moving towards clinical use. A prediction that comes with a guaranteed error rate is
far more usable than a point estimate, which is why distribution-free methods appeal.
This study shows that such guarantees, validated the usual way, break where it matters: on a
lineage the model has not seen. It separates two failures that are routinely conflated, shows which
recalibration can repair and which it cannot, and restores the guarantee on nine of ten drugs. It shows
that pooling very major error rates across drugs hides complete failure where resistance is rare. And
it shows that the method and the gene rule genotype-based reporting already uses fail on different
isolates: requiring both to agree misses a third fewer resistant isolates than the method alone,
for 17 actionable answers in 11,563. No unlabelled diagnostic warns of failure in advance.

## Introduction

Genome-based prediction of minimum inhibitory concentrations is now routine in surveillance. Models
built on resistance gene catalogues, k-mers, or learned representations reach high agreement with
broth microdilution, and a growing number report their predictions with an interval rather than a
point. The question this paper asks is what those intervals are worth.

Distribution-free conformal prediction is the natural tool: it converts any predictor into one that
outputs a set with a guaranteed coverage probability, assuming only that calibration and test data
are exchangeable. It has been applied to antimicrobial resistance from MALDI-TOF mass spectra, where
the authors are explicit that their guarantee is marginal, holding on average rather than for any
single isolate. We are not aware of a published application to genome-based MIC on the dilution grid,
where the outcome is ordinal, interval-censored, and read against clinical breakpoints.

Exchangeability is exactly what bacterial populations violate. Isolates arrive in lineages; a
laboratory that has sequenced Typhimurium and Enteritidis will one day be handed a Kentucky. Our
first question is therefore whether a conformal guarantee validated by random splitting survives the
split that deployment actually imposes. It does not, and most of this paper is about what to do next.

The errors that matter here are not symmetric. Calling a resistant isolate susceptible, the very
major error, can send a patient to a drug that will not work; the reverse wastes a drug. Reported very
major error rates for genome-based *Salmonella* MIC prediction are a few percent. We show that this
figure, pooled across drugs as it conventionally is, conceals complete failure on the drugs where
resistance is rare, and that an interval-valued prediction makes the concealment visible in a way a
point prediction does not.

Five contributions follow. We characterise the lineage failure and place three repairs on a
coverage-width frontier, finding that the best is a combination of pooling nonconformity scores across
lineages with likelihood-ratio reweighting, and we show that its coverage holds on ten serovars the
cohort has never seen. We show that the conventional scoring rule deletes
four fifths of the resistant genomes, because resistant isolates are precisely the ones
censored above, and that the obvious remedy is almost vacuous. We separate, by a factorial design, what a calibration
layer can and cannot repair, and quantify the difference as a cost per unit of improvement. And we
show that none of this can be anticipated from unlabelled genomes, against a measured reliability
ceiling that rules out a sample-size explanation, while a measure that uses labels does clear the same
threshold on the same cells, which locates the obstacle precisely. Finally, we compare the method with
the gene-catalogue rule genotype-based reporting already uses: alone it does not pay its way against
that rule, and requiring the two to agree misses a third fewer resistant isolates than the method
alone at almost no cost in actionable answers.

## Results

### 1. The ten drugs are not one population, and the base model is an ordinary one

Table 1 gives the per-drug picture the rest of this section depends on. Censoring runs from 0.3
percent of readings for azithromycin to 80.1 percent for ciprofloxacin; resistance prevalence from
0.1 to 15.3 percent; grids hold six to eight dilution levels. Nothing licenses a single pooled figure.

Before asking what a calibration layer is worth we check the predictor it wraps. Under
leave-one-serovar-out splits, essential agreement, the fraction of genomes whose modal predicted level
falls within one doubling dilution of the measured value, is **0.9428** pooled over isolates, inside
the range published for *Salmonella* MIC models; exact agreement is 0.604. Nine of ten drugs lie
between 0.907 and 0.998.

Ciprofloxacin reads **0.003**, and the reason is not that the model collapses but that it is offset by
exactly one dilution too many. Of its 1,677 observations, 1,344 are left-censored, so the predictive
mass sits at the bottom of the panel: the modal prediction is 0.0078 mg/L for 308 of the 317 scored
genomes. The exact readings sit two doubling dilutions above, at 0.0312 mg/L for 283 of those 317.
Essential agreement allows one dilution, so almost every record fails by one step. **Allowing two
dilutions instead of one raises ciprofloxacin from 0.003 to 0.899**, and three raises it to 0.937; the
mean absolute error is 2.22 dilutions with a median of exactly 2. Removing the drug raises the per-drug
mean to 0.9615.

Nalidixic acid is the control, and it is the cleanest one available: the same drug class, the same
resistance mechanism, and none of its records left-censored. Its essential agreement is 0.988, its
median absolute error is zero, and its modal prediction is the modal observation. The difference
between the two quinolones is not the biology and not the model; it is whether the panel's lowest
tested concentration sits above or below where the isolates actually are.

This is the paper's two-populations problem appearing in a conventional accuracy measure. The model is
fitted on a cohort that is 80.1 percent left-censored and scored on the fifth that is not, and those two
populations differ by a systematic offset rather than by noise. The same censoring that will be shown
to hide resistant isolates from a scoring rule also hides a whole drug from essential agreement.

### 2. The guarantee holds under random splits and breaks across lineages

A conformal layer built on the censored ordinal model reaches nominal coverage on all ten drugs under
random splits, every drug within 0.03 of 0.90. Under leave-one-serovar-out splits coverage falls on
nine of ten, by 0.033 on average, nalidixic acid falling 0.139. The conformal sets are *narrower* than
the model's own nominal sets on eight of ten drugs, so this is not a width artefact.

The mechanism we first proposed, that held-out lineages carry gene profiles the model has not seen, is
refuted: the correlation between a lineage's novel-profile fraction and its coverage drop is +0.019
across drugs. Two further readings tried post hoc also failed across drugs; we report the exercise as
a cautionary case of selecting on ten points.

Calibrating on a single held-out lineage, the obvious repair, is worse than a size-matched mixed
control: nominal coverage on four of ten drugs against eight of ten. The cause is measurable on all
ten: the calibration threshold is **1.73 times** more variable across repetitions, 5.39 times for
ciprofloxacin. A single lineage does not estimate between-lineage variation; it estimates that
lineage's idiosyncrasy.

### 3. Repairing the lineage failure: three options on a frontier, and the best is a combination

Pooling nonconformity scores across all seven remaining serovars, each scored by a model excluding
both the held-out serovar and itself, beats standard split conformal on eight of ten drugs. Weighted
conformal, reweighting calibration scores by an out-of-fold density ratio, beats it further. Applying
both is best:

| method | coverage | mean levels | width cost | drugs at nominal |
|---|---|---|---|---|
| split conformal | 0.8644 | 2.2835 | baseline | 0 of 10 |
| pooled cross-lineage | 0.9014 | 2.6544 | +0.371 | 5 of 10 |
| weighted conformal | 0.9158 | 3.1706 | +0.887 | 8 of 10 |
| **pooled + weighted** | **0.9220** | 2.6832 | **+0.400** | **9 of 10** |

Reweighting is expensive for a measurable reason: the Kish effective sample size of the weight vector
is below half the calibration set on all ten drugs, median 0.21, so a 240-point calibration set
behaves like about 51 points. Pooling enlarges the score set and offsets exactly that loss, which is
why the combination is cheap. Effective sample size explains the average cost but does not rank cells:
its correlation with the per-cell gain is -0.198, the wrong sign.

Adaptive conformal does not help. Grouping scores by predicted modal level narrows the spread of
coverage on two of nine drugs and widens it on average, because the groups are degenerate:
chloramphenicol splits 1 / 1366 / 1. Normalising by a difficulty estimate tracks difficulty as
designed, 0.425 to 0.759, but widens sets 1.8-fold and improves coverage on none of ten.

**How many lineages are needed is the wrong question.** Varying the number of training serovars from
two to seven leaves coverage close to flat, 0.958 at two and 0.936 at seven, because the guarantee
holds by construction at any calibration size. What falls monotonically across all five sizes is the
share of sets covering the whole grid and therefore saying nothing: **0.375, 0.303, 0.145, 0.129,
0.073**, with mean width falling 4.13 to 2.68 levels (Figure 3). Streptomycin is the clearest case: at
two lineages it reaches 0.992 coverage while 88.7 percent of its sets are vacuous. Five of that
round's six predictions failed because they were written as though coverage were the quantity that
improves.

One implementation detail is worth reporting because it is easy to inherit. Routing the conformal
quantile through `numpy.quantile` returns the order statistic above the textbook one. Run on the same
arm, the two rules give coverage 0.8579 against 0.8511 and differ on 13 of 74 cells: **0.68
percentage points**, conservative. It changes no conclusion and favours the arms that lose, but it
doubles the smallest group size at which group-conditional calibration is usable, from nine to
nineteen.

### 4. The conventional scoring rule deletes most of the resistant genomes

A preregistered round intended to read conformal sets into susceptible-or-resistant calls returned
*not a test* on all six of its predictions, because only three of a required four drugs qualified. The
reason the rule fired is the finding. Across the seven study drugs carrying a CLSI resistant
breakpoint, restricting any measure to exact MIC readings removes **80.1 percent** of resistant
genomes: of 868 resistant genomes, 173 have an exact reading. Chloramphenicol keeps 2 of 66,
nalidixic acid 4 of 23, and sulfisoxazole none of its 227. Resistant isolates are the ones whose MICs
run past the top tested concentration, so they are precisely the ones censored. Sulfisoxazole makes the
point most sharply: every one of its resistant isolates is recorded as greater than 256 mg/L against a
resistant breakpoint of 512, so a label that reads the recorded number rather than the interval it
implies counts none of them as resistant at all; the Methods give the label we use.

Counting a right-censored observation as covered when the set intersects its interval makes coverage
almost automatic: the set contains the top level, so the criterion is satisfied trivially for **96.8
percent** of right-censored observations, on seven of seven drugs. The one drug where it does not,
nalidixic acid at 0.278, is also where coverage restricted to resistant genomes collapses to 0.278.

### 5. A one-sided bound makes the real failure visible, and aggregation hides it again

Replacing the two-sided region with a one-sided upper bound removes the trivial-satisfaction route,
because a bound equal to the top level is useless and uselessness is countable. Coverage is 0.9029,
the bound is non-vacuous on nine of ten drugs, and 84.9 percent of genomes receive a confident
susceptible call with an error between 0.4 and 3.5 percent.

The headline appears only here. The fraction of genuinely resistant genomes receiving a confident
susceptible call forms a staircase in prevalence (Figure 1): nalidixic acid, 1.4 percent resistant,
misses 100 percent; chloramphenicol, 3.9 percent, 56.25 percent; cefoxitin, 7.9 percent, 2.3 percent;
amoxicillin-clavulanic acid, 9.4 percent, 1.4 percent; gentamicin, 15.3 percent, 1.6 percent.

**How this is aggregated decides whether the failure is visible at all.** Averaging over drugs, one
vote each, gives 32.3 percent. Pooling all resistant genomes gives 10.3 percent, a threefold
difference, because gentamicin contributes 255 resistant genomes and nalidixic acid 18. The pooled
figure is the one conventionally reported, and it hides a drug that fails completely. Report per drug,
alongside prevalence for that drug.

### 6. Repairing the class failure: four interventions, one of which discriminates

The signal is present and the pipeline discards it. A plain class-balanced logistic regression on the
*same* 30-gene matrix reaches an area under the curve of 1.000 and recovers 100 percent of resistant
genomes for chloramphenicol, driven by `floR` at correlation 0.968, where the ordinal pipeline misses
56.25 percent. The feature we had assumed missing for nalidixic acid, `gyrA`, is present and is that
drug's strongest correlate at 0.858. The plain classifier is not uniformly better: where resistance is
common it is worse, 0.750 for gentamicin against the pipeline's 0.984.

Supplying that classifier's score to the ordinal model as a feature improves resistant coverage on two
of five drugs and degrades overall coverage on two of five. The same score as a decision-layer guard
cuts the missed-resistant rate from 0.323 to 0.085 for 2.9 percentage points of confident calls. A
signal usable as a decision rule but not as a feature points at the objective.

**Changing the objective works, and works better than the decision rule.** Weighting the censored
likelihood by inverse class frequency inside each fold cuts the rate to **0.039** and costs *fewer*
confident calls than the guard, 0.878 against 0.858 (Figure 2); both together reach 0.0297. The
mechanism explains why the conformal layer cannot absorb it: for chloramphenicol with Kentucky held
out the fitted thresholds move by **+0.0016** while the coefficient on `floR` rises from 4.897 to
**6.206**. Class weighting does not shift the intercept, the classical concern with weighted maximum
likelihood; it widens the discriminative slopes, and conformal prediction is invariant to monotone
recalibration but not to a change in ranking.

Three other interventions fail in the same instructive way, and two of them were attempts at a
stronger base model that produced a weaker one. An asymmetric penalty on the mass below the
observation leaves the missed-resistant rate **identical on all 25 cells** where it is defined, while
changing coverage on 13 of the round's 80 cells and the confident-call rate on 9. Label-conditional
Mondrian calibration, the repair reported for minority-class under-coverage in molecular
classification, leaves it **identical on all five drugs to the last digit**, while lowering the
confident-call rate for amoxicillin-clavulanic acid from 0.729 to 0.437. Enriching the feature map
with pairwise interactions raises coverage on seven of ten, but by widening, and lowers pooled
essential agreement from 0.9428 to 0.9261. Relaxing proportional odds, with K minus one independent
classifiers per cumulative threshold, *does* lower the missed rate from 0.108 to 0.033, but by nearly
doubling set width, 2.11 to 4.05 levels, leaving 19 of 74 cells vacuous for most genomes, and it
lowers essential agreement further, to **0.7935**. By a preregistered reading rule committed to in
advance of each, we therefore report as a limitation, rather than as a closed question, whether some
stronger censored model would remove the need for any of this.

**Cost per unit of missed-resistant reduction**, measured in confident calls given up, separates them:

| repair | located in | cost per unit |
|---|---|---|
| class-weighted likelihood | the objective | **0.027** |
| pooled cross-lineage plus weights | the calibration layer | 0.237 |
| relaxed proportional odds | the model | **0.677** |

These come from three cell sets, so the ranking is indicative, but the spread is too wide to be
accidental. A calibration layer, an over-parameterised feature map and a model with a constraint
removed all buy fewer misses by flattening the predictive distribution. Exactly one intervention here
buys them by discriminating better.

The fourth attempt, gradient boosting directly on the censored likelihood with an analytic gradient
checked against numerical differentiation, is the exception that sharpens the rule. It is not
uniformly stronger either: held-out log-likelihood improves on four of ten drugs, so by the same
preregistered rule the limitation stands after three independent attempts. But it **does not widen the
sets**, width ratio 1.011, and its cost per unit is **0.053**, second only to class weighting. It
halves the missed-resistant rate, 0.108 to 0.054, for three tenths of a percentage point of confident
calls.

Its gain is concentrated on the drug where an earlier section showed signal being discarded. For
chloramphenicol, held-out log-likelihood rises from -0.894 to -0.816, coverage from 0.826 to 0.912,
and the missed rate falls from 0.5625 to **0.0469** — the same value class weighting reaches, by a
completely different route. Where there is no structure to find it hurts: gentamicin's log-likelihood
falls and its missed rate rises from 0.0157 to 0.0235.

**It cannot be switched on selectively.** Held-out gain is uncorrelated with training-set gain
(-0.083, p 0.48) and with the number of rounds retained (-0.125, p 0.29); tightening a threshold on
training gain lowers the average held-out gain rather than raising it, from 0.0067 to 0.0020. A
leave-one-cell-out simulation of per-drug selection is right on 41 of 74 cells, 55.4 percent, below
the 56.8 percent achieved by never boosting at all. The gain lives in individual cells, not in drugs:
chloramphenicol has the largest mean gain, 0.115, with a standard deviation of 0.251 and half its
cells negative. This parallels the final section: there, coverage failure cannot be anticipated from
unlabelled genomes; here, a model improvement cannot be anticipated from labelled ones.

**This revises the criterion.** How much a repair widens the sets predicts what it costs (Figure 5):

| repair | width ratio | cost per unit |
|---|---|---|
| gradient boosting | 1.011 | 0.053 |
| class-weighted likelihood | 1.067 | 0.027 |
| pooled cross-lineage plus weights | 1.247 | 0.237 |
| relaxed proportional odds | 1.922 | 0.677 |

The two are related in magnitude rather than in rank, and the distinction matters. As a *ranking*, width
ratio gets one adjacent pair the wrong way round, Spearman rho 0.800, p 0.200; the inverted pair are
the two repairs whose width ratios differ by 5.5 percent, which is to say they are tied on the
predictor while their costs differ two-fold. As a *magnitude*, the relationship is close to linear,
Pearson r 0.993, p 0.007, and it survives dropping any one of the four points, r between 0.942 and
0.999. The fitted line is cost equal to 0.712 times the width ratio minus 0.686, so each additional ten
percent of width costs a further 0.071 per unit of missed-resistant reduction, and a repair that does
not widen the sets at all is predicted to cost 0.027, the cheapest of the four. That intercept does not
transfer to other cell sets: the sweep described below observes 0.128 at a width ratio of 0.999 on a
different 107 cells.

Four points are four measurements, not an estimated law, and the leave-one-out prediction errors, 0.032
to 0.140, are of the same size as the values being predicted at the cheap end. What the four points
support is the qualitative claim and a rough slope, not a calibrated rule.

**The same relationship holds inside a single repair, and holds more cleanly there.** Sweeping the
strength of one repair, the class weight, as balanced weights raised to a power between zero and two,
gives four more points (Figure 5B). On a preregistered run over 107 cells their rank order is perfect,
Spearman rho 1.000, against 0.800 across the four repairs, and cost rises monotonically through 0.128,
0.159, 0.780 and 2.067, a factor of 16.1 from the gentlest setting to the strongest. The slope is not
transferable, 4.103 within against 0.712 across, because the within-repair curve climbs a saturating
benefit from one baseline while the across-repair comparison spans four. What transfers is the shape and
the direction: a repair pushed harder widens the sets and costs more per unit, in that order, every
time. The relationship is therefore a property of the trade-off rather than a coincidence of four
heterogeneous repairs.

**The sweep also locates our own configuration on that curve, and it is not the cheapest point.** Half
the balanced weight costs 0.128 per unit of missed resistance avoided against 0.159 for the full
balanced weight, and it does not widen the sets at all, width ratio 0.999 against 1.066. But it stops at
a missed-resistant rate of 0.0401 where the full weight reaches 0.0285. It is a different point on the
trade-off, cheaper and less cautious, not a better version of the same thing. Past the balanced weight
the cost rises steeply, to 0.780 at one and a half times and 2.067 at twice, buying a further 0.007 of
missed resistance. The balanced weight is therefore not a knob that rewards turning up.

A descriptive sweep on 22 cells had suggested that half the weight reaches the *same* missed rate as
the full weight, which would have made it a free improvement. The preregistered run on 107 cells shows
it does not, by 0.0116, and we registered that comparison and its threshold before running precisely
because the first result was a minimum located after seeing the data. We report the full balanced weight
throughout, because that is what was preregistered and scored everywhere else in this paper.

The distinction is therefore not between the model and the calibration layer: two of these change the
model, and one of those buys caution while the other buys discrimination. **The distinction is how much
the repair widens the sets, and that is answerable by printing one more column.**

**Width is driven by how spread out the MICs are, and we could not show it matters whether that spread
is within or between lineages.** Post hoc on ten drugs, width tracked the within-lineage spread of
MICs, rho 0.770, rather than the between-lineage spread, 0.491. A preregistered round then tested both
on fresh folds, holding out every pair of serovars in turn, 258 cells after a degeneracy guard. Width
still tracks MIC spread, rho 0.588, above the 0.40 threshold set in advance. But the contrast collapsed:
within-lineage 0.588 against between-lineage 0.577, a gap of 0.011, with a bootstrap interval of minus
0.079 to 0.104 that straddles zero and a direction that holds in only 57 percent of resamples. The two
measures themselves correlate at 0.66. What survives is that **a wide set reflects MIC spread the gene
matrix cannot resolve, so it is correct rather than broken**; what does not survive is the claim that
the spread is specifically within-lineage. The post hoc 0.770 regressing to 0.588 is the ordinary price
of a maximum chosen after the fact, and is why the round was run.

### 7. The two failures are separable, but only in one direction

Crossing the two repairs in a two-by-two design on the drugs carrying a resistant breakpoint, with
both outcomes measured on the same folds (Figure 4):

| | baseline objective | class-weighted objective |
|---|---|---|
| **split conformal** | coverage 0.843, missed 0.331 | coverage 0.842, missed 0.038 |
| **pooled plus weighted** | coverage 0.917, missed 0.147 | coverage **0.919**, missed **0.028** |

The objective change leaves coverage alone: cross-effect **+0.0005** against a main effect of +0.0754,
seven tenths of one percent. The calibration change does *not* leave the missed rate alone, cutting it
from 0.331 to 0.147, which contradicts the simplest reading of the sections above. The resolution is
in how: calibration widens sets from 2.15 to 2.68 levels and gives up 0.0437 of confident calls, where
the objective repair gives up 0.0080, so per unit it is **8.7 times** more expensive. The repairs that
left the rate untouched entirely are exactly the calibration changes that do not widen. The two are
sub-additive, interaction +0.1746.

**This cell is the clearest single statement of what the pipeline is worth**, because both corners are
measured on one run over one set of folds. Against an unrepaired baseline, applying both moves
coverage from 0.843 to 0.919, drugs at nominal from one of seven to six of seven, and the
missed-resistant rate from 0.331 to 0.028, a twelvefold reduction, for 5.3 percentage points of
confident calls and 0.78 of a dilution level.

### 8. What a laboratory actually sees, on one drug that works and one that fails

Table 2 runs the recommended pipeline on two held-out lineages and lists what would be reported for
individual isolates, so that the quantities above can be read as outputs rather than as rates.

**Chloramphenicol with Newport held out, 80 isolates, is the case that works.** Forty-five isolates
receive a confident susceptible call and all forty-five are susceptible; thirty-five receive no
confident call and all thirty-five are resistant. There are no errors of either kind. The reason is
visible in the gene column: every flagged isolate carries `floR` alongside `aph`, `blaCMY`, `sul` and
`tet`, and receives a set spanning the whole grid, 2 to 64 mg/L, with an upper bound at the top level.
Every confident isolate carries no resistance determinant at all and receives a set of two levels, 4
to 8 mg/L, with a bound at the susceptible breakpoint. Fifty-six percent of isolates get an actionable
answer and the rest are correctly referred for testing.

**Nalidixic acid with Infantis held out, 128 isolates, is the case that fails, and it fails once.**
A hundred and eighteen confident susceptible calls are correct, nine isolates are correctly flagged,
and **one** is called confidently susceptible with an upper bound of 4 mg/L while its measured MIC is
above 64. That single isolate is the whole paper's failure mode in one row, and it is legible: the
nine correctly flagged isolates all carry `gyrA`, and the missed one does not. It carries `aph`,
`blaCTX-M`, `blaTEM`, `sul` and `tet`, none of which acts on quinolones.

We checked whether the mechanism was simply outside the gene matrix but inside the canonical target.
It is not: the missed isolate is wild type at all four quinolone resistance determining positions,
gyrA 83 and 87 and parC 80 and 84. Its resistance is therefore explained by neither the thirty gene
families nor the canonical point mutations. Earlier work on this cohort reached the same conclusion
from the other direction, attributing QRDR-independent nalidixic resistance in Infantis to `gyrB` or
efflux.

**That isolate is not an isolated case, and the pattern is at the level of isolates rather than
drugs (Figure 6).** On the seven drugs with a CLSI resistant breakpoint there are 868 resistant
genomes. Classifying them by whether they carry any allele that the project's allele-level catalogue
assigns to their drug, on NCBI's `Subclass` field, 838 do and 30 do not. Under the recommended pipeline
the missed-resistant rate is **0.0072** among those carrying a determinant and **0.433** among those
not, a 60-fold difference, so thirteen of the nineteen residual misses are isolates whose mechanism the
feature space cannot represent. The repair creates most of that asymmetry: without class weighting the
two rates are 0.025 and 0.467, and weighting the likelihood cuts the first by 71 percent while leaving
the second almost untouched. **The objective repair fixes almost every isolate whose mechanism is
visible and almost none whose mechanism is not.** No drug is predominantly resistant by an invisible
route; the invisible group is 30 genomes of 868, spread across five drugs, and it is small.

These figures were first computed with a coarser drug-to-family map that groups genes by a
three-letter prefix. That map assigns `aph` genes, strA and strB of streptomycin resistance, to
gentamicin and omits `ant(2'')-Ia`, which is a gentamicin mechanism; an internal note had already
flagged it. Under it the mechanism-absent group held 22 gentamicin-resistant isolates that do carry a
gentamicin allele, 21 of them `ant(2'')-Ia` and 17 of them Saintpaul. We report the allele-level
figures throughout and mention the coarse map only because it changed one conclusion below.

**Stratifying by lineage, in a preregistered round on held-out pairs of serovars**, each resistant
genome is scored in six or seven folds and contributes one value, the fraction of folds in which it is
missed. On the six drugs and the label definition that round used, the direction holds within the seven
lineages other than Saintpaul, 0.571 against 0.019 under the allele-level catalogue, and within
Saintpaul, 0.187 against 0.002, though Saintpaul then holds only 13 mechanism-absent genomes, below the
fifteen we had required for a stratum, so it is not a test. The preregistered round itself had used the
coarse map and concluded that Saintpaul was the weakest stratum; that conclusion was an artefact of the
17 misfiled Saintpaul genomes, which the pipeline flags correctly and which therefore diluted the
mechanism-absent group. Formal heterogeneity could not be tested, because only two lineages hold three
or more genomes in both groups. We report the direction and not a size.

### Against the rule a laboratory would actually use

Everything above compares calibration schemes with each other. The comparison that decides whether any
of this is worth doing is against the rule that genotype-based susceptibility reporting already uses:
**call an isolate susceptible when it carries no determinant for that drug.** We ran that rule with the
project's allele-level catalogue on the seven breakpoint drugs, 11,563 genome-drug observations of
which 868 are resistant.

| | confident susceptible calls | missed resistant |
|---|---|---|
| allele-catalogue rule | **0.9183** | 0.0346 |
| conformal pipeline, baseline objective | 0.7620 | 0.0403 |
| conformal pipeline, class-weighted objective | 0.7593 | 0.0219 |
| rule and pipeline, baseline objective | 0.7591 | 0.0161 |
| **rule and pipeline, class-weighted objective** | 0.7578 | **0.0150** |

**The rule is strong, and alone the pipeline does not justify its price against it.** The rule returns
an actionable answer on 91.8 percent of observations against the pipeline's 75.9, and misses 3.5
percent of resistant isolates against 2.2. The pipeline gives up 1,838 actionable answers to catch 11
more resistant isolates, **167 additional susceptibility tests for each resistant isolate not missed.**
That agrees with this project's earlier finding that a correct catalogue beats every learned model at
the level of binary calls.

**The two fail on different isolates, so they combine (Figure 7).** The rule misses exactly the 30
resistant isolates with no catalogued determinant. The pipeline misses 19: thirteen of those 30, and
six isolates that *carry* a determinant and still receive a confident call. Calling an isolate
susceptible only when **both** say so misses the intersection alone, **13 of 868 resistant isolates,
0.0150**, and costs 17 actionable answers out of 11,563 relative to the pipeline alone, **about 3
additional tests per resistant isolate caught.** It is at least as good as the pipeline alone on every
one of the seven drugs, it has no parameter to tune and learns nothing, and because the pipeline's calls
are out of fold and the catalogue is fixed, its performance here is an honest out-of-sample estimate.
On sulfisoxazole the two miss the same five isolates, none of which carries a `sul` allele, which is
the limit of what a catalogue can add. The combination was preregistered against these outcomes before
they were computed, and we recommend it. Once the rule is in the loop the class-weighted objective adds
little, 0.0161 to 0.0150, because both correct the same kind of miss. It also holds lineage by lineage:
on each of the eight held-out serovars it misses no more resistant isolates than the pipeline alone and
gives up at most 1.1 percentage points of confident calls, removing every miss in Anatum and Montevideo
and two of three in Newport. On the second fold structure, holding out pairs of serovars on the six
drugs of the original label, it halves the fraction of folds in which a resistant genome is missed,
0.029 to 0.014.

**The combination also changes which operating point is worth choosing (Figure 8).** Nothing in the
pipeline's fit depends on alpha, only its threshold does, so we reran the comparison at five
preregistered levels with one fit per held-out serovar; at 0.10 the calls reproduce those above exactly.
Alone, the pipeline breaks between 0.20 and 0.30: loosening the threshold lets it call susceptible
isolates that carry a resistance allele, and its misses rise from 22 to 52 of 868. The rule removes
exactly those calls. At **alpha 0.20 the combination makes confident calls on 0.860 of observations and
misses 16 resistant isolates, more calls and fewer misses than the pipeline at its recommended 0.10**,
on six of the seven drugs. At 0.40 it keeps **97 percent of the rule's confident calls, 0.895 against
0.918, while missing 17 resistant isolates against the rule's 30**; the pipeline alone at that level
misses 62. The two protect each other in opposite directions, and the advantage is not uniform across
lineages, holding in five of the eight. The price of a looser alpha is in the guarantee: at 0.40 the
one-sided bound promises only 60 percent coverage, so what keeps misses low there is the catalogue, an
empirical property of these data, not the conformal layer. We keep 0.10 as the recommended level and
report the curve so that a laboratory can choose its own point.

What the conformal layer still adds beyond any rule is the one thing a rule cannot provide: a stated
error rate, and a mechanism for holding it when the lineage changes.

### 9. The failure cannot be anticipated from unlabelled genomes

Five quantities computable from the held-out genomes alone were tested against the realised coverage
gap across 74 lineage-by-drug cells. None reaches the preregistered threshold of 0.30: the standard
covariate-shift test, a domain classifier's out-of-fold area under the curve, is the weakest at 0.099;
the model's own uncertainty the strongest at 0.272; nearest-neighbour gene distance 0.258; novel gene
family fraction 0.205; predicted-mean displacement 0.231.

Two controls matter. The domain classifier is correctly implemented: splitting the training set at
random returns 0.4975. And lineages are strongly separable even on 30 resistance gene families alone,
median area under the curve above 0.80 on all ten drugs, ranging to 0.996. Separability and coverage
failure are different quantities. The strongest raw predictor is strong mechanically: model
uncertainty correlates 0.594 with set width, so a more uncertain model produces wider sets and
therefore higher coverage, the opposite sign to the proposed mechanism.

**This is not a power problem.** Treating genomes within a cell as independent gives a reliability of
0.947 and a ceiling of 0.973 on any correlation; treating the number of distinct gene profiles per
cell as the effective sample size, a deliberately harsh bound given a median of 12 distinct profiles
per 120 genomes, gives 0.647 and a ceiling of 0.804. The strongest predictor reaches 0.272, far below
either. Cells are not independent, coming from eight lineages and ten drugs, so reported p-values are
optimistic; that strengthens a null and means the two nominally significant correlations should not be
read as significant.

The two worst cells are label-distribution shifts invisible in the covariates. Enteritidis on
streptomycin, at 0.037 coverage, has 26 of 27 genomes at a level the training serovars almost never
occupy; Kentucky on chloramphenicol, at 0.472, sits one dilution below the training mode with 196 of
231 genomes there, while that level is common enough in training, 21 percent, that a rarity measure
sees nothing. Five labelled measures were tried post hoc here and the best reached 0.299.

**A preregistered round on fresh folds then showed that the labelled measure clears the threshold the
unlabelled ones fail.** Holding out every pair of serovars in turn, 258 cells, the fraction of test
observations falling on dilutions that are rare in training correlates with the coverage shortfall at
rho 0.336, above the 0.30 threshold, while all five unlabelled diagnostics remain below it: model
uncertainty at minus 0.282, gene distance 0.239, centroid shift minus 0.143, novel genes 0.069, and the
domain classifier weakest at minus 0.024. The reliability ceiling on these folds is 0.969, far above
anything measured, so the gap is not a shortage of data. We predicted in advance that the labelled
measure would also fall short, and it did not.

**The sharpened claim is therefore about labels, not about predictability.** Coverage failure can be
anticipated from labelled data and cannot be anticipated from unlabelled data, on the same cells,
against the same outcome, at the same threshold. The only difference between the two sets of
diagnostics is whether phenotypes for the new lineage are in hand, and in deployment they are not.
That is a sharper statement than a flat negative, and it points monitoring at the one thing that
works: obtaining a small number of labels from the new lineage.


### 10. On ten serovars the cohort has never seen, coverage transfers and missed resistance does not

A preregistered round applied the recommended pipeline, fitted once on all eight cohort serovars and
not modified afterwards, to the ten *Salmonella* serovars in BV-BRC that hold enough laboratory MICs and
are absent from the cohort: Typhimurium, Hadar, Reading, Schwarzengrund, Derby, the monophasic variant
I 4,[5],12:i:-, Agona, Senftenberg, Muenchen, and IIIa 18:z4,z23:- of subspecies *arizonae*. They
contribute 2,120 genomes, and 82 serovar-by-drug cells with at least twenty exact readings, 11,764
readings in all. AMRFinderPlus could not be rerun on them, so the thirty family features were rebuilt
from BV-BRC's own resistance-gene annotation for the training and the test genomes alike. On the cohort
the rebuilt features agree with the original matrix at kappa 0.80 or above on nine drugs, and switching
annotation source moves leave-one-serovar-out coverage by 0.002. Streptomycin was excluded before any
model was run, because BV-BRC annotates a chromosomal aadA-family copy in almost every genome.

**Coverage transfers.** Averaged over cells, two-sided coverage on the new serovars is **0.926**,
against 0.930 when the same code holds out a cohort serovar, while standard split conformal falls to
**0.876**. The pipeline is ahead of split conformal in every one of the ten serovars, by the most in
Typhimurium, 0.934 against 0.795. Three of the 82 cells fall below the lowest coverage the same drug
reached when a cohort serovar was held out, two of them in subspecies *arizonae*, the most distant
lineage in the set. Unseen genomes of three cohort serovars, a control for a change of dataset rather
than of lineage, reach 0.945.

**Missed resistance does not transfer intact.** Pooled over 1,065 resistant observations on the
breakpoint drugs, the pipeline misses 49, **0.046**, against 60 for split conformal. Typhimurium holds
763 of those observations, most of them blaCMY-mediated resistance to amoxicillin-clavulanic acid and
cefoxitin, which the model catches easily. Without Typhimurium the pipeline misses 34 of 302,
**0.113**, nearly five times its rate when a cohort serovar is held out. The misses have the shape of
Figure 6: every one of the 23 missed gentamicin-resistant genomes lacks an aac and an ant gene, and
none of the 175 gentamicin-resistant genomes that carry one is missed. Senftenberg alone contributes 15
of the 23.

**The price of safety is higher on new lineages.** The pipeline gives a confident susceptible call on
0.683 of observations against 0.831 for split conformal, below the 0.70 we had predicted, and on
Typhimurium on 0.508. A post hoc ablation locates the cost in the density-ratio weights. Switching them
off alone raises confident calls to 0.792 at the price of one more missed isolate and 0.019 of
coverage, and in Typhimurium coverage falls from 0.934 to 0.853. The weights respond to a batch as a
whole, and Typhimurium, with blaCMY in 43 percent of its genomes, sul in 85 and tet in 84, is unlike
any cohort serovar; they widen sets exactly where the new lineage differs most, which protects coverage
and costs calls.

The round is external in lineage and not in source. The genomes come from the same database, largely
from the same surveillance programme and the same broth-microdilution panel, so it tests transfer
across serovars rather than across laboratories. Its missed-resistance counts use the earlier
resistance label, under which sulfisoxazole has no resistant isolate (Methods).

### 11. A direct guarantee on missed resistance does not survive a change of lineage

The obvious alternative to repairing coverage is to guarantee the quantity a laboratory cares about.
Conformal risk control does that: it chooses the call threshold so that the expected fraction of
resistant calibration isolates called susceptible stays below a chosen level. We ran it, preregistered,
in four arms, class-conditional with pooled cross-lineage or split calibration at levels 0.10 and 0.05,
under leave-one-serovar-out, on the cells where at least 9 resistant calibration isolates, or 19 at the
stricter level, make the level attainable. **None holds its level on held-out lineages.** Pooled
calibration at 0.10 misses 0.156 of resistant isolates and at 0.05 misses 0.118; split calibration
misses 0.134 and 0.081. The recommended pipeline, which promises nothing about missed resistance,
misses **0.022** on the same genomes.

The failure is concentrated, and its mechanism is visible. With Heidelberg held out on cefoxitin, the
pooled arm at 0.05 misses 30 of 33 resistant isolates. Its threshold is 0.040, so it calls an isolate
susceptible whenever the model puts more than 4 percent of its probability on the susceptible levels,
and it calls 338 of 342 Heidelberg genomes susceptible; the coverage threshold on the same model and
calibration pool is 0.644, and it misses none. On the calibration pool the risk-controlled threshold
misses 2.7 percent of cefoxitin-resistant isolates, on the held-out lineage 24.2. The loss charges
nothing for calling a susceptible isolate susceptible, so the threshold falls to the lowest value the
calibration isolates allow, and those isolates, drawn from other lineages, are the easy ones. **The
coverage threshold sits in the middle of the distribution, because every genome chooses it and most
genomes are susceptible, and the distance from there to where resistant isolates sit is a margin the
coverage guarantee never promised but that absorbs the change of lineage.** Risk control spends that
margin. The pattern survives the interval label: on sulfisoxazole the pooled arm at 0.05 misses 35 of
227 resistant isolates where the pipeline misses 5, and on cefoxitin 34 of 142 where the pipeline
misses 2.

### 12. A graph over gene families makes the model worse

Every model above is linear in the thirty family indicators. A preregistered round replaced that linear
predictor, inside the same censored cumulative-logit likelihood, with a graph convolutional network
whose nodes are the families and whose edges are co-occurrence recomputed inside each training fold,
with three comparison arms: a one-hidden-layer network on the same indicators, the graph network on a
degree-preserving shuffle of its graph, and the graph network with no edges. Penalties were chosen on
four drugs outside the study set before the study drugs were touched, and the folds were those of the
boosting round.

**The graph network is not better than the linear model, and the graph is what hurts.** It improved
held-out log-likelihood on four of ten drugs, lowered pooled essential agreement from 0.943 to 0.936,
and raised missed resistance under the recommended calibration from 0.035 to 0.054. The real graph was
no better than its shuffle, on five of ten drugs, and worse than no graph at all, on seven. What the
model learns shows why. Propagation over co-occurrence spreads the effect of the most connected
mechanism families onto the families that travel with them, so the single-family effect of floR on
chloramphenicol falls from 5.70 without the graph to 0.24 with it, and that of sul on sulfisoxazole from
6.51 to 1.28. Co-occurrence is not shared function. The recommended calibration was unaffected by the
change of model: its pooled coverage was 0.938 under the graph network against 0.942 under the linear
one, within 0.03 on eight of ten drugs.

**Two graph-free learned arms are leads, not results.** The network with no edges met our
preregistered rule for a stronger model, on seven of ten drugs, but it was one of four learned arms, its
margin is small, and its lower missed resistance reverses under the interval label, once sulfisoxazole
has resistant isolates. The one-hidden-layer network did not meet the rule, but it missed fewer
resistant isolates than the linear model under both labels and both calibrations, 0.022 against 0.027
under the recommended calibration and the interval label, while making slightly more confident calls.

**A confirmatory round on the ten new serovars did not confirm the hidden-layer network as safer.** We
placed it inside the recommended pipeline with nothing else changed, the same class weights, pooled
scores and density-ratio weights, and preregistered its comparison with the linear pipeline on the
serovars of Section 10 under the interval label, where the breakpoint drugs carry 2,172 resistant
observations. It missed 69 of them against 70, and the direction reverses when sulfisoxazole, half of
the resistant observations, is set aside; our reading rule required a relative reduction of a fifth
before the word better could be used, and the observed reduction is 1.4 percent. What it did do, here
and on the cohort, was make sharper sets without missing more: confident calls rose from 0.683 to 0.712
on the new serovars, in seven of the ten, and from 0.759 to 0.768 on the cohort, while mean set width
fell and coverage moved by less than 0.01 either way. We did not predict that gain as a superiority, and
a sign test over serovars does not separate it from chance, p 0.18. The recommended configuration stays
linear; the network is an option for a laboratory that values more decisive calls, not a gain in safety.

## Discussion

Measured on one run over one set of folds, applying both repairs moves coverage from 0.843 to 0.919,
taking drugs at nominal from one of seven to six of seven, and cuts the fraction of resistant isolates
called confidently susceptible from 0.331 to 0.028. It costs 5.3 percentage points of confident calls
and 0.78 of a dilution level. That is what the pipeline is worth; the rest of this section is about
which part of it does what, and why that matters more than the headline.

Two things fail, and they are not the same thing.

**Lineage shift is a calibration problem, and calibration solves it.** Marginal coverage holds under
random splits and breaks under lineage splits. Three repairs sit on a coverage-width frontier, and
the best is a combination: pooling nonconformity scores across training lineages, then reweighting
them by an estimated density ratio. Each alone is worse than both together, and the reason is
legible. Reweighting collapses the effective calibration sample to about a fifth of its nominal size,
which is what makes it expensive; pooling across lineages enlarges the score set and pays that cost
back. A practitioner holding seven lineages should do both.

**The repair travels, and its price rises on the way.** Applied without change to ten serovars the
cohort does not contain, the pipeline kept two-sided coverage at 0.926 while split conformal fell to
0.876, and it led in every one of the ten. What did not travel was the rest. Outside Typhimurium it
missed 11 percent of resistant observations, mostly isolates that carry no determinant the features
can see, and it made confident calls on 68 percent of observations rather than the three quarters it
makes on held-out cohort serovars, because the density-ratio weights widen sets in proportion to how
different the new batch is. Coverage is the property the method guarantees and it is the one that held;
a laboratory adopting the pipeline for a lineage it has not seen should expect to pay more for it.

**Class imbalance is a calibration problem only in the weak sense that caution helps.** A two-by-two
factorial separates the two repairs cleanly in one direction and not the other. The objective change
does not touch coverage: its cross-effect is seven tenths of one percent of the calibration factor's
main effect. The calibration change does touch the missed-resistant rate, halving it, but it pays for
that with width and with confident calls, and per unit of improvement it is nearly nine times more
expensive than changing the objective. The repairs that leave the rate untouched entirely are
precisely the calibration changes that do not widen. The honest summary is therefore not that
calibration cannot help, but that it can only help by being more cautious, while the objective helps
by discriminating better.

**Class imbalance is not a calibration problem in the strong sense.** Overall coverage
can sit at its nominal level while the fraction of genuinely resistant isolates called confidently
susceptible runs from 1.4 percent to 100 percent, tracking how rare resistance is for that drug. Two
different calibration repairs, an asymmetric loss and label-conditional Mondrian calibration, leave
that fraction identical to the baseline to the last digit, while visibly moving the decision boundary
for other genomes. The reason is simple once stated: a missed resistant isolate is one the model is
confidently wrong about, with almost all predicted mass below its true level, and no quantile can
raise a bound past that.

What does work is changing the model or importing an outside signal. Weighting the censored
likelihood by inverse class frequency cuts the missed-resistant rate eightfold and costs *fewer*
confident calls than a decision-layer guard built on a separate classifier. The mechanism is
measurable: weighting leaves the fitted thresholds where they were and widens the discriminative
coefficients. Conformal prediction is invariant to monotone recalibration, so an intercept shift
would have been absorbed; a slope change is not.

**How many lineages a laboratory needs is the wrong question, and asking it correctly changes the
advice.** We expected coverage to climb with the number of training lineages and to find a threshold
below which the method was not worth using. There is no such threshold, because there is no curve:
the guarantee holds by construction at every calibration size, which is the point of a
distribution-free method and which we failed to anticipate in five of six preregistered predictions.
What improves with more lineages is efficiency. At two lineages more than a third of the sets cover
the whole dilution grid and tell the laboratory nothing; at seven, 7 percent do. The advice to give a
laboratory is therefore not a minimum lineage count for safety, but an expectation about how often it
will receive an actionable answer.

**Width and coverage are separate quantities, and width is about the drug rather than the method.** Set
width tracks how spread out the MICs are, rho 0.588 on 258 cells in a preregistered round. We had
expected the relevant spread to be the within-lineage one specifically, from a post hoc contrast of
0.770 against 0.491 on ten drugs; on fresh folds that contrast collapses to 0.588 against 0.577, a gap
whose bootstrap interval straddles zero, so we withdraw it. What survives is enough for the practical
point: the spread is irreducible given a 30-family gene matrix, so a wide set is the honest answer
rather than a failure to repair, and a reader comparing methods on width alone will mistake an
unavoidable property of the drug for a defect of the calibration scheme.

**The same reversal appears in an independent comparison we did not design for it.** Earlier work on
this cohort compared reference-free FracMinHash 21-mer sketches against the 30-family matrix. Under
random cross-validation the k-mer representation is the better one, area under the curve 0.968 against
0.948. Under leave-one-serovar-out it is the worse one, 0.900 against 0.926, with balanced accuracy
0.793 against 0.837. The cross-serovar difference is not significant on its own, and we do not claim
the gene matrix is the stronger representation. The point is the sign change: the representation that
looks better under the easy split looks worse under the one deployment imposes. Whatever is being
chosen on a random split — a model, a representation, or a calibration scheme — is being chosen on the
wrong question.

**The guarantee cannot be certified in advance without labels.** On a new lineage there are no MICs,
so coverage cannot be measured. Five quantities computable from the unlabelled genomes, including the
standard covariate-shift test, all fall short of a modest threshold, and the standard test is the
weakest of the five even though lineages are strongly separable on resistance genes alone.
Separability and coverage failure are different quantities. This is not a power problem: the coverage
gap is a reliable measurement, with a ceiling on any correlation between 0.80 and 0.97 depending on
how conservatively one counts the effective sample size, and on the fresh folds described next that
ceiling rises to 0.969.

A preregistered round on a different fold structure, holding out every pair of serovars in turn and
yielding 258 cells, both replicated that null and sharpened it. The five unlabelled diagnostics again
stay below the threshold, the strongest at 0.282 and with its sign reversed from the first round, and
the covariate-shift test is again weakest. But a diagnostic that uses labels, the fraction of test
observations landing on dilutions that are rare in training, reaches 0.336 and clears the same
threshold on the same cells against the same outcome. We had predicted it would also fall short, and
recorded that prediction before running.

**So the result is about labels rather than about predictability.** What cannot be seen in advance is
not the coverage failure as such; it is the coverage failure *from covariates alone*. The failure is
a property of where the new lineage's phenotypes sit on the dilution ladder, and nothing in the gene
content we have is a usable proxy for that. This points monitoring somewhere concrete: rather than
watching covariate-shift statistics, which here carry almost no signal, obtain phenotypes for a small
number of isolates from the new lineage and measure where they land.

**The failure mode is legible one isolate at a time, which matters for how it should be fixed.**
Running the recommended pipeline on two held-out lineages and reading individual outputs, the case
that works and the case that fails look quite different. On chloramphenicol with Newport held out
there are no errors in 80 isolates: every flagged isolate carries `floR` and receives a set spanning
the whole grid, every confident isolate carries nothing and receives a two-level set. On nalidixic
acid with Infantis held out, one isolate in 128 is called confidently susceptible with a bound of 4
mg/L while its measured MIC exceeds 64. All nine correctly flagged isolates carry `gyrA`; the missed
one does not, and it is wild type at all four quinolone resistance determining positions. Its
mechanism is representable neither by the gene matrix nor by the canonical point mutations, which
matches an earlier finding on this cohort attributing QRDR-independent nalidixic resistance in
Infantis to `gyrB` or efflux.

Classifying all 868 resistant genomes on the seven breakpoint drugs with the project's allele-level
catalogue puts that isolate in a group of 30, against 838 carrying an allele the catalogue assigns to
their drug. The repaired pipeline misses 0.7 percent of the second group and 43 percent of the first.
The repair creates most of that gap: before class weighting the rates are 2.5 and 47 percent, so
weighting the likelihood removes seven tenths of the misses among isolates whose mechanism is visible
and very few among isolates whose mechanism is not. **A statistical repair can only reach the isolates whose mechanism the
features carry.** What remains is not miscalibration but an incomplete feature space, and the two have
different remedies, only one of them statistical. The direction holds within the seven lineages other
than Saintpaul and, below our preregistered floor for a stratum, within Saintpaul too; we report the
direction and not a size. A coarser, prefix-based drug map that an internal note had already flagged
first put Saintpaul's gentamicin isolates carrying `ant(2'')-Ia` in the mechanism-absent group and made
Saintpaul look like the weakest stratum; that was an artefact of the map.

**Against the rule that genotype-based reporting already uses, the pipeline alone does not pay its way,
and the two together do.** Calling an isolate susceptible whenever it carries no catalogued determinant
returns an actionable answer on 91.8 percent of observations and misses 3.5 percent of resistant ones;
the pipeline returns one on 75.9 percent and misses 2.2 percent, which is 167 extra susceptibility tests
per resistant isolate it catches that the rule does not. That is a poor exchange, and it agrees with this
project's earlier finding that a correct catalogue beats learned models on binary calls. But the two
miss different isolates: the rule misses those with no catalogued determinant, the pipeline misses some
of those and also six isolates that carry a determinant yet receive a confident call. Requiring both to
agree misses 13 of 868 resistant isolates, 1.5 percent, at a cost of 17 actionable answers out of
11,563 against the pipeline alone, about 3 tests per extra isolate caught, and it is at least as good as
the pipeline alone on every drug. It learns nothing and has nothing to tune. It also frees the threshold:
because the rule blocks the calls that a loose pipeline gets wrong, the combination at alpha 0.20 makes
more confident calls than the pipeline at 0.10 and misses fewer, and at 0.40 it keeps 97 percent of the
rule's confident calls while missing 17 resistant isolates against the rule's 30 (Figure 8).
**We recommend the combination**, and we note
that its value comes from the catalogue as much as from the conformal layer; what the conformal layer
contributes that no rule can is a stated error rate and a mechanism for holding it across lineages.

**Guaranteeing missed resistance directly is worse, not better.** A reader will ask why we repair
coverage at all when conformal risk control can bound the very major error rate itself. We ran it, and
on held-out lineages it missed 12 to 16 percent of resistant isolates at nominal levels of 5 and 10
percent, against 2.2 percent for the pipeline that promises nothing about them (Section 11). The reason
generalises beyond this dataset. A loss that charges only for missed resistance lets the threshold
fall to the lowest value the calibration isolates allow, and under lineage shift the calibration
isolates are the easy ones. The coverage criterion is chosen by every genome, most of them susceptible,
so it places the threshold mid-distribution and leaves a margin it never promised; that margin is what
absorbs a change of lineage. Any method that tunes a threshold to a resistance-only loss on
exchangeable calibration data inherits the same weakness, and a laboratory should not read its
nominal level as protection on a lineage it has not calibrated on.

**A reporting recommendation follows directly.** Aggregated very major error rates hide the failure
they are meant to expose. On our own data the same measure reads 32.3 percent averaged over drugs and
10.3 percent pooled over isolates, because the drugs with abundant resistance dominate the pool. The
pooled figure is the one conventionally reported, and it conceals a drug that fails completely.
Report per drug, alongside the prevalence of resistance for that drug.

**The predictor being calibrated is an ordinary one, and that matters for reading everything above.**
Its essential agreement under lineage splits is 0.9428 pooled, within the range reported for
*Salmonella* MIC models, so this is not a study of how to rescue a bad model. One drug is an exception
that proves the paper's own point: ciprofloxacin reads 0.003, not because the model fails but because
it is offset by exactly one dilution too many. Four fifths of its observations are left-censored, so
the predictive mode sits at the bottom of the panel while the exact readings sit two doubling dilutions
above it, and the measure allows one. Widening the tolerance to two dilutions raises the drug from
0.003 to 0.899. The same censoring that hides resistant isolates from a scoring rule also hides a whole
drug from a conventional accuracy measure, and in both places the mechanism is that the population the
model is fitted on and the population it is scored on differ systematically.

**We could not build a uniformly stronger base model, and we tried four times.** Enriching the
feature map lowered pooled essential agreement from 0.9428 to 0.9261; removing the proportional-odds
constraint lowered it to 0.7935; boosting directly on the censored likelihood improved held-out
log-likelihood on only four of ten drugs; and a graph network over gene-family co-occurrence lowered
essential agreement to 0.9359 and raised missed resistance, because propagation along co-occurrence
dilutes the effect of the families that actually confer resistance onto the ones that travel with them.
A hidden-layer network without the graph, tested in a confirmatory round on ten unseen serovars, missed
as many resistant isolates as the linear model and made somewhat more confident calls.
Whether some stronger censored model would remove the need for any of this therefore belongs in the
limitations, as the result of four attempts rather than as an open thread.

**Those attempts also corrected our own account of what separates a good repair from a merely
cautious one.** We had attributed the difference to where a repair sits, inside the model or in the
calibration layer. Boosting refutes that: it changes the model, as relaxing proportional odds does,
yet the two sit at opposite ends of the cost scale. What does separate them is how much they widen the
sets: width ratios 1.011, 1.067, 1.247 and 1.922 against costs 0.053, 0.027, 0.237 and 0.677, a close
to linear relationship, Pearson r 0.993, that survives dropping any one of the four points. It is not a
reliable *ranking* — the two cheapest repairs are tied on width to within 5.5 percent and come out in
the wrong order, Spearman rho 0.800 — and four points are four measurements rather than an estimated
law. But the fitted slope says something usable: every further ten percent of width costs about 0.071
per unit of missed resistance, and the line's value where a repair does not widen at all, 0.027, is the
cheapest cost we measured. **The criterion is how much a repair widens the sets, and it is answerable by
printing one more column.** A calibration layer always lands on the cautious side because widening is
the only move available to it.

Boosting's gain is real but not deployable, and we checked rather than assumed. On the drug where an
earlier section showed signal being discarded it reaches the same missed-resistant rate as class
weighting, 0.0469, by an entirely different route and without widening. The obvious next move is to
switch it on per drug. It does not work: held-out gain is uncorrelated with training-set gain (-0.083)
and with the number of boosting rounds retained (-0.125), tightening a threshold on training gain only
makes the average worse, and a leave-one-cell-out simulation of per-drug selection is right 55.4
percent of the time, below the 56.8 percent of simply never boosting. The gain concentrates in
individual cells rather than in drugs: chloramphenicol has the largest mean gain and a standard
deviation twice as large, with half its cells negative. **Boosting improves some cells and nothing
tells you which, not even the labelled training data.** It is an observation, not a recommendation.

The practical corollary stands and is sharper for it: a flatter model posts better coverage and worse
point accuracy at the same time, so a coverage figure reported without width and without point
accuracy cannot be interpreted.

## Limitations

**Eight lineages for fitting, ten more for testing, and one database for both.** The cohort holds
exactly eight serovars because it was assembled for an earlier cross-serovar validation study, whose
fetch script names those eight non-Typhimurium serovars and caps each at 350 genomes; Saintpaul stands
at exactly 350 genomes with a laboratory MIC and Heidelberg at 349, so the cohort is truncated within
its serovars as well as restricted across them. We tested transfer beyond it on the ten further
serovars in BV-BRC with enough laboratory MICs (Section 10): coverage held, at 0.926 against 0.876 for
split conformal, missed resistance outside Typhimurium did not, and confident calls fell. That test is
external in lineage only. It uses the same database, largely the same surveillance programme and the
same broth-microdilution panel, and features rebuilt from BV-BRC's annotation rather than a rerun of
AMRFinderPlus, so it says nothing about other laboratories, other panels or other species. The 74
lineage-by-drug cells of the cohort are not independent, and reported p-values are optimistic; this
strengthens the negative results and should temper the positive correlations.

**The internal cohort cannot substitute, for a measured reason.** It has adequate lineage structure,
six clusters of at least twenty genomes, but its MIC ladder is sparse and non-contiguous. Tetracycline
is reported at three concentrations only and ampicillin jumps from 4 to 32 mg/L. An ordinal model on a
doubling grid cannot be fitted to a panel like that, and the stored labels are binary. Surveillance
panels that report few concentrations are a real constraint on this family of methods.

**Censoring removes most resistant genomes from any exact-reading measure.** Restricting to exact
readings deletes 80.1 percent of resistant genomes across the seven drugs with a resistant breakpoint,
173 exact readings among 868, because resistant isolates are the ones whose MICs run past the top
tested concentration. Every measure in this paper that could be computed on
censored readings was; those that could not are reported as not applicable rather than computed on
the surviving fifth.

**No uniformly stronger base model was found, after three attempts.** Enriching the feature map,
removing the proportional-odds constraint, and boosting directly on the censored likelihood each
failed to improve the model across drugs: pooled essential agreement fell to 0.9261 and then to
0.7935, and held-out log-likelihood improved on four of ten drugs. Each round's reading rule committed
us in advance to recording this rather than reinterpreting it. Whether a stronger censored model
exists is therefore open, and the two failure signatures reported here survive all three attempts only
as weak evidence, since none of the comparison arms was stronger than the baseline. The one partial
success, boosting on chloramphenicol, is reported as an observation and not as a deployment option,
because we could find no signal that identifies in advance where boosting will help: held-out gain is
uncorrelated with training gain and with the number of rounds the inner validation retained, and a
leave-one-cell-out simulation of per-drug selection is right 55.4 percent of the time against 56.8 for
never boosting at all.

**One learned representation was tried for the ordinal problem itself, and it made the model
worse.** A graph network over co-occurrence of the thirty families, trained on the same censored
likelihood, was no better than the linear model and worse than the same network without its graph
(Section 12); earlier work on this cohort had found the same at the level of binary calls, where a
bipartite graph network reached F1 0.519 against 0.724 for the family matrix. A graph-free hidden-layer
network, confirmed on unseen serovars, was no safer and somewhat more decisive. Representations that do
not start from the thirty families, at the level of alleles, k-mers or sequence, remain untested for
the ordinal problem.

**Hyperparameters were fixed, not tuned, with one exception that we did sweep.** The penalty was held
at one throughout and the asymmetric penalty at a single value, so that comparisons between calibration
schemes were not confounded by tuning. The most consequential hyperparameter, the strength of the class
weight, was swept afterwards in a preregistered run across 107 cells. Cost per unit rises monotonically
with the weight, 0.128, 0.159, 0.780 and 2.067, so strengths above balanced are poor value. Half the
balanced weight is the cheapest setting and barely widens the sets at all, but it reaches a
missed-resistant rate of 0.0401 against 0.0285 for the full weight, so it is a different point on the
trade-off rather than a free improvement; which of the two a laboratory should use depends on what it
is willing to pay. The rest of the hyperparameters remain untuned, and a tuned version of any arm might
do better. The boosting learning rate, depth and patience were fixed on simulated data before any fit to
the cohort, where the chosen setting slightly *worsened* held-out likelihood when no nonlinearity was
present, confirming it does not manufacture signal. A tuned version of any arm might do better.

**The central criterion was assembled from four rounds, not preregistered as a comparison.** Each of
the four repairs was preregistered and scored on its own, but the comparison that orders them by width
ratio was constructed afterwards, from four cell sets that are not identical, and the four points are
four measurements rather than an estimated relationship. We did two things about this. We tested the
same relationship *within* a single repair, sweeping its strength, in a round preregistered before the
sweep was run, and it holds there with a perfect rank order on 107 cells. And we report the across-repair
figures with their leave-one-out prediction errors, which are of the same size as the values being
predicted at the cheap end. A reader should take the ordering and the direction as supported and the
slope as indicative.

More generally, the results in this paper divide into those carrying a preregistered test and those
that do not, and we mark the difference in the text rather than leaving it to be inferred. The lineage
failure, the three calibration repairs, the factorial separation, the unlabelled-diagnostic null and its
replication, the within-repair criterion, and the direction of the mechanism effect all rest on
registered predictions scored without revision. The four-repair ordering, the ciprofloxacin offset, the
k-mer comparison and the worked example are descriptive.

**The threshold is one order statistic conservative.** Routing the conformal quantile through
`numpy.quantile` returns the order statistic above the textbook one, worth 0.68 percentage points of
coverage measured directly on one arm. It does not change any conclusion, and it favours the arms
that lose, but it doubles the smallest group size at which group-conditional calibration is usable,
from nine to nineteen.

## Materials and Methods

### Cohort

We use the external BV-BRC *Salmonella* cohort assembled for an earlier study: 2,518 genomes with a
30-family acquired resistance gene matrix, of which 1,677 carry at least one laboratory-measured MIC
and a serovar assignment. The cohort spans exactly eight serovars, which the earlier study's
fetch script names explicitly and caps at 350 genomes each; before our own filters Saintpaul sits
exactly at that cap, at 350 genomes with a laboratory MIC, and Heidelberg one below it at 349.
Further *Salmonella* serovars with laboratory MICs exist in BV-BRC and were not fetched. The eight are: Heidelberg (342), Saintpaul (338), Enteritidis (245), Kentucky (245), Anatum (178), Infantis
(128), Montevideo (121) and Newport (80). Ten antimicrobials are analysed: nalidixic acid,
azithromycin, streptomycin, amoxicillin-clavulanic acid, chloramphenicol, ciprofloxacin, gentamicin,
ceftiofur, cefoxitin and sulfisoxazole.

The cohort reports 25 antimicrobials, and the ten are selected by two filters fixed before any
analysis, both required by the leave-one-serovar-out design rather than by any result. A drug must
carry at least 300 genomes and at least four distinct reported concentrations, which admits fourteen;
and it must carry at least 100 exact readings, at least three distinct exact levels, and at least five
serovars holding twenty or more exact readings, which admits ten. The second filter is the binding one
and it excludes four otherwise large drugs: ampicillin and ceftriaxone have exact readings on only
three and four serovars, while tetracycline and trimethoprim-sulfamethoxazole have 93 and 68 exact
readings concentrated on a single serovar. A drug whose exact readings sit in one or two lineages
cannot be held out by lineage, so it cannot answer this paper's question. Eleven further drugs fail
the first filter, most of them with fewer than 300 genomes tested.

Only records whose BV-BRC `evidence` field reads `Laboratory Method` are used, with
`measurement_unit` equal to mg/L. That second condition also settles the testing method without a
further filter: of the 29,123 laboratory records in mg/L, 29,109 are recorded as broth dilution and the
remaining 14 as MIC, and none as disk diffusion or agar dilution, because those methods report zone
diameters in millimetres or are not reported in mg/L at all. An earlier audit of this cohort found that
several apparently anomalous resistant calls were artefacts of disk testing, and recommended restricting
to broth MIC; the unit condition enforces that restriction as a side effect.

The same database also returns the authors' own XGBoost predictions
under a different evidence value; a cached export that drops the `evidence` column silently mixes the
two, so the filter is applied before any other step.

We considered the internal NARMS *Salmonella* Typhimurium cohort (1,167 genomes) as a second cohort
and rejected it for a measurable reason. Lineage structure is adequate: precomputed clusters give six
groups holding at least twenty genomes at both K = 150 and K = 200. The MIC ladder is not. The NARMS
panel reports only a few concentrations per drug and they are not a contiguous doubling series:
tetracycline is reported at 4, 16 and 32 mg/L only, ampicillin at 1, 2, 4 and 32. An ordinal model on
a doubling grid cannot be fitted to that, and the stored internal labels are binary rather than MIC
values. This is stated as a limitation, not left as future work.

### Censoring

MICs are recorded on a doubling grid. Writing `t` for log2 of the reported concentration, an exact
reading `v` means the true MIC lies in `(t-1, t]`; a reading `<= v` means `(-inf, t]`; a reading
`> v` means `(t, inf)`. Every likelihood and every nonconformity score below respects these
intervals; no step substitutes a point value for a censored reading.

### Resistance labels

A genome is resistant to a drug when its MIC interval lies entirely at or above the CLSI resistant
breakpoint R. For an exact reading that is the familiar `t >= log2(R)`. For a right-censored reading `> v`
the true MIC is at least the next doubling dilution, 2v, so the genome is resistant when 2v reaches R,
that is when `t + 1 >= log2(R)`. A left-censored reading is never labelled resistant. Reading the
recorded number instead of the interval, as an earlier stage of this work did, misses every isolate
recorded one dilution below R as a right-censored reading: 227 sulfisoxazole isolates recorded as
greater than 256 mg/L against R = 512, and 10 cefoxitin isolates recorded as greater than 16 mg/L
against R = 32. With the interval label the seven breakpoint drugs hold 868 resistant genomes rather
than 631, and sulfisoxazole holds 227 rather than none. Some analyses reported below were completed
before this was found and use the earlier label; each says so where it is reported, and the
recommended pipeline, the gene-rule comparison and the combination are reported with the interval
label.

### Base model

The base predictor is a cumulative-logit ordinal model over the observed dilution levels, with
thresholds parameterised by positive increments and an L2 penalty on the coefficients but not on the
intercepts. Its log-likelihood sums the probability mass over each observation's censored interval.
Features are the 30 binary gene-family indicators. The penalty is fixed at lambda = 1 throughout, so
that comparisons between calibration schemes are not confounded by tuning.

### Model variants tried

Three variants were fitted to test whether the failures reported here are a property of the base
model's rigidity.

**Class-weighted likelihood.** Each observation's log-likelihood term is multiplied by an inverse
class-frequency weight computed *inside* the fold being fitted. Computing it once on the whole label
array and slicing is wrong twice over: the weight ratio then borrows the held-out set's class balance,
and the balanced formula only guarantees the weights sum to the size of the array it was computed on,
so after slicing the likelihood carries less mass against an unscaled penalty.

**Richer feature map.** The 30 gene families plus the 28 pairwise interactions among the eight
families most correlated with the outcome, selected inside each training fold, under a penalty of 4
rather than 1, chosen in advance and not tuned.

**Relaxed proportional odds.** K minus one independent class-balanced logistic regressions, one per
cumulative threshold, each trained only on observations for which the indicator "level at or below j"
is determined: all observations for an exact reading, thresholds at or above the value for a
left-censored one, thresholds at or below it for a right-censored one. Fitted cumulative probabilities
are made monotone by a running maximum. Thresholds whose determined sample holds fewer than five
observations in either class fall back to the pooled rate, and the number of such fallbacks is
reported.

**Gradient boosting on the censored likelihood.** The linear predictor is replaced by the fitted
linear predictor plus a sum of shallow regression trees, each fitted to the analytic gradient of the
censored log-likelihood with respect to the linear predictor. Writing sigma_k for the cumulative logit
at threshold k, that gradient is minus [s_j(1-s_j) - s_{j-1}(1-s_{j-1})] over the interval probability
for an exact reading, minus s_j(1-s_j) over it for a left-censored one, and plus the same for a
right-censored one, with the conventions sigma at minus one equal to zero and sigma at K minus one
equal to one. The expression was checked against numerical differentiation, agreeing to seven decimal
places on all three observation types. Learning rate, depth and patience were fixed on simulated data
before any fit to the study cohort; the number of rounds is chosen on a validation split held out
inside the training data.

**Learned representations.** Four arms replace the linear predictor inside the same censored
cumulative-logit likelihood, leaving the thresholds as they are. The hidden-layer arm uses
eta = w2 . tanh(W1'x + b1) with sixteen units. The graph arm replaces the free first-layer matrix by
A tanh(A E W_a + b_a) W_b, where E is a learned sixteen-dimensional embedding of each family and A is the
normalised adjacency, with self-loops, of a co-occurrence graph built only from the genomes of the fit
in question: an edge joins two families whose normalised pointwise mutual information exceeds 0.30 and
which co-occur in at least five training genomes. Two controls use the same architecture on a
degree-preserving shuffle of that graph and on a graph with no edges. All arms are fitted by full-batch
L-BFGS with strong Wolfe line search in double precision, for at most 1,500 iterations, with a squared
penalty on the weights and none on the thresholds; the penalty, from a grid of 0.01 to 10, was chosen per arm on
four drugs outside the study set by leave-one-serovar-out log-likelihood before the study drugs were
fitted. The likelihood was ported to the deep-learning library and checked against the reference
implementation to within 1e-15. For the confirmatory round, the hidden-layer arm was placed inside the
recommended pipeline unchanged except for its predictor, with the same inverse class-frequency weights
multiplied into each observation's log-likelihood, and checked to reproduce the reference fit exactly
when all weights are one.

### Splits

Evaluation is leave-one-serovar-out except where stated. A serovar is held out when it contributes at
least twenty exact test readings and the remaining data holds at least 120 observations at two or more
distinct levels. This yields 74 usable serovar-by-drug cells out of a possible 80.

**Three rounds use a second fold structure, leave-two-serovars-out**, holding out every pair of
serovars in turn so that each model sees six lineages rather than seven and every test set is a
combination the first design never produced. The same admissibility conditions apply. This yields 278
cells across ten drugs and 28 pairs for the replication of the diagnostic null, 115 for the sweep of
class-weight strength on the drugs carrying a resistant breakpoint, and six or seven held-out folds per
genome for the stratified analysis of missed isolates. Training sets under the two designs overlap, so
the second is a semi-independent replication rather than an independent one; we say so wherever its
results appear.

Two calibration schemes are used. **Standard split conformal** draws a calibration set of max(40, 25
percent) of the exact-reading training observations at random, with a seed derived from an MD5 digest
of the drug and the held-out lineage or lineage pair, so the split is reproducible across processes
(Python's built-in `hash` on strings is salted per process and is not). **Pooled cross-lineage
calibration** instead fits, for each remaining serovar `t`, a model on the training data excluding both
the held-out lineage or pair and `t`, scores `t`, and pools the resulting score sets, seven of them
under leave-one-serovar-out and six under leave-two; the deployed model is fitted on all training
serovars. Both schemes are compared in the rounds that ask which calibration is better; the rounds that
ask about the objective or about which isolates are missed fix the calibration and vary only the thing
under test, and say which they fix.

### Conformal layers

Two-sided sets use the nonconformity score `1 - P(observed interval)` and include every level whose
predicted probability is at least `1 - q`. One-sided upper bounds use the score `F(j-1)`, the mass
strictly below the observation, and return `U = max{L : F(L-1) <= q}`; the mass *above* the
observation gives a reversed guarantee and was used by mistake in an early run, producing coverage of
0.610 against a nominal 0.90, which is a contradiction rather than a tuning problem.

The threshold is the order statistic `ceil((n+1)(1-alpha))` of the calibration scores, counted from
one, with alpha = 0.10. **We report the exact order statistic because it matters.** Routing this
through `numpy.quantile` with `method="higher"` and a quantile of `ceil((n+1)(1-alpha))/n` returns
the next order statistic up, because numpy interpolates at `(n-1)q`. That is conservative, by 0.3
percentage points of effective nominal level at a calibration set of 240 and 3.6 points at 46, and it
raises the smallest group that can yield a non-vacuous threshold from nine to nineteen. The rounds
reported here use the numpy form throughout so that arms are compared on equal terms; one round runs
both forms on the same arm and reports the difference directly.

**Conformal risk control.** The pipeline calls an isolate susceptible when its one-sided upper bound
lies at or below the susceptible level s, which happens exactly when m = F(s), the predicted mass at or
below s, exceeds the coverage threshold. Risk control keeps that decision family and changes only how
the threshold lambda is chosen: with loss L_i(lambda) equal to one when calibration isolate i is
resistant and m_i > lambda, lambda_hat is the smallest value for which (n/(n+1)) R_n(lambda) + 1/(n+1)
is at most alpha. In the class-conditional form n counts only resistant calibration isolates, so the
controlled quantity is the probability that a resistant isolate is called susceptible; the level is
attainable only when n reaches 9 at alpha 0.10 and 19 at alpha 0.05, and an unattainable cell makes no
susceptible call. Calibration sets were built either by a random split of all training genomes or by
pooling cross-lineage scores as for coverage, on the same class-weighted model, so that the risk and
coverage arms differ only in their threshold.

### Decision layer

Clinical calls use CLSI breakpoints, available for seven of the ten drugs. A genome is called
confidently susceptible when the upper bound's level lies at or below the susceptible breakpoint. The
missed-resistant rate is the fraction of genomes whose measured MIC is at or above the resistant
breakpoint that nonetheless receive a confident susceptible call. This measure is computable on
censored readings, which matters: restricting any measure to exact readings removes 80.1 percent of
resistant genomes from the cohort, and for two drugs leaves fewer than five.

### Comparator from current practice, and the combination

The pipeline is compared against the rule genotype-based susceptibility reporting already uses: an
isolate is reported susceptible when it carries no acquired determinant assigned to that drug. The
assignment is made at the level of alleles, by the project's existing machine-read catalogue, which
places each AMRFinderPlus allele in a drug from NCBI's `Class` and `Subclass` fields: for instance
`ant(2'')-Ia` and the `aac(3)` alleles to gentamicin and the class C beta-lactamases to
amoxicillin-clavulanic acid and cefoxitin, while `aph(3'')-Ib` and `aph(6)-Id`, which are
streptomycin genes, are not assigned to gentamicin. Allele sets per genome are the NCBI Pathogen
Detection calls for the cohort. A coarser map that assigns whole gene families by a three-letter prefix
was used in a first pass and is described in the Results only to explain one conclusion it changed.

The comparison runs on the seven drugs that carry a CLSI resistant breakpoint, over 11,563
genome-drug observations of which 868 are resistant under the interval label, and scores the rule on the
same two quantities as the pipeline: the fraction of observations receiving a confident susceptible
call, and the fraction of resistant isolates among them. For sulfisoxazole and cefoxitin, whose labels
change under the interval definition, the class-weighted pipeline was refitted with the corrected
labels, since its weights depend on them.

**The combination** calls an isolate confidently susceptible only when the rule and the pipeline both
do: the isolate carries no catalogued allele for the drug, and the pipeline's one-sided conformal upper
bound lies at or below the CLSI susceptible breakpoint. It has no parameter. The pipeline's calls are
taken from leave-one-serovar-out folds and the catalogue is fixed in advance, so the combination's
performance on this cohort is an out-of-sample estimate.

The combination keeps the conformal guarantee, because it only ever withholds a confident call the
pipeline would have made. If a resistant isolate is called susceptible by the combination, it was
called susceptible by the pipeline, so its upper bound lies at or below the susceptible breakpoint and
therefore below its true MIC; the event is contained in the event that the one-sided bound fails, whose
probability the conformal layer holds at alpha under exchangeability of the calibration and test
lineages, or under the weighted version's covariate-shift assumption. The catalogue can only lower the
rate further.

### External serovars

Laboratory MICs for *Salmonella* (taxon 590) were retrieved from BV-BRC with the evidence field equal to
laboratory method and units of mg/L, filtering in the query and keeping the evidence column, with
paginated retrieval checked against the reported total (83,241 records, 5,276 genomes). Pairs of
genome and drug with conflicting records were dropped entirely, as were genomes already in the cohort or
sharing a BioSample with one. Serovar labels were harmonised before counting: Typhimurium includes its
variant 5- and Copenhagen forms, and the three spellings of the monophasic variant were merged. A
serovar qualified if at least 60 genomes carried MICs for at least five study drugs, which ten did; the
next, Mbandaka, had 56. Unseen genomes of three cohort serovars served as a control for a change of
dataset without a change of lineage. Because AMRFinderPlus was not rerun, the thirty family indicators
were rebuilt for training and test genomes alike from BV-BRC's specialty-gene annotation against the
NCBI reference database, reading the gene family from the product text where the gene field is empty,
and a drug was kept only if its rebuilt family indicators agreed with the original matrix on the cohort
at kappa of at least 0.80. Streptomycin failed, because a chromosomal aadA-family copy is annotated in
almost every genome. The rules for building features and excluding drugs were fixed before any
agreement was measured, and the predictions, before any model was applied to a new serovar. The
pipeline was fitted once per drug on all eight cohort serovars and applied to each new serovar as one
batch; coverage was computed on exact readings in cells with at least twenty of them, and missed
resistance and confident calls on all readings.

### Reproducibility and self-checking

Every round is preregistered in a file written before the run, carrying numbered predictions with
stated confidences, explicit emptiness rules that declare in advance when a prediction is not a test,
and reading rules that say how to interpret particular outcome patterns, including at least one
internal-consistency check against an earlier round's stored results. Outcomes are appended to a
cumulative ledger (`results/du_doan_tat_ca.csv`) and scored without revision. Independent recomputation
of every reported figure runs in `code/gr1_catalog/verify.py`.

One preregistration was amended after being written, and we record it here rather than leave it to be
found. It had named Breslow-Day as the heterogeneity test while fixing the unit of analysis as a
continuous per-genome rate, so the dichotomisation of that rate was left unspecified, which is exactly
the degree of freedom that allows a result to be chosen afterwards. The gap was noticed four minutes
into a run whose output file is written only at the end, so no number from that round existed; the
amendment names the primary rule, requires the alternative rule to be printed alongside it, and
requires disagreement between them to be reported rather than resolved. The change, its reason and its
timestamp are written inside the preregistration file. No preregistration in this work was amended
after a number from its own round was visible.

A reference implementation gathers the three pieces of the recommended method behind one interface,
with each piece switchable, so that the factorial table can be reproduced from the same object. It
falls back to standard split conformal when no lineage qualifies, and to the unweighted likelihood
when no resistance labels are supplied, reporting either fallback on the fitted object.

The ledger makes the stated confidences auditable, and we audit them. Across 875 scored predictions
the stated figures are well calibrated and slightly conservative: in every confidence band the
realised accuracy exceeds the stated value, by 2.2 to 8.9 percentage points.

Within the work reported here the record divides in two, and we report both halves. The first eleven
rounds of this arc were **overconfident**: 53 predictions at a mean stated confidence of 62.3 realised
47.2, and above 55 percent confidence the gap reaches 21 points. Classifying those failures identifies
the cause: a quarter turn on a count of the form "improves on N of M drugs", which cannot be met
because several drugs have no headroom, their baseline error already being under two percent; three
more failed because a method worked better than we predicted. The twelve rounds that followed, after
those causes were named, are calibrated: 67 predictions at a mean stated confidence of 55.8 realised
61.2, and above 55 percent confidence the gap is **plus** 13.4 points. We report the earlier figure
rather than quietly re-tuning the thresholds, since the preregistered bars stand as written, and we
report the later one because the correction is the point of keeping a ledger at all.

## Data availability

All genomes and phenotypes are public (BV-BRC). The repository at [repository] holds the analysis
code; a reference implementation of the recommended pipeline as a single class; the preregistration
document for every round, each with numbered predictions, stated confidences, emptiness rules and
reading rules fixed before the round was run; the cumulative prediction ledger of 875 scored
predictions; the plotted values behind every figure as a CSV beside it; and an independent
recomputation script that recalculates every reported figure from the result files and passes more
than 1,600 checks.

## Figure and table legends

### Table 1

Per-drug summary for the 1,677 *Salmonella* genomes carrying at least one laboratory MIC. Columns:
number of genomes with a reading; dilution levels on that drug's grid; fraction of readings that are
censored; fraction resistant by CLSI breakpoint, blank where no breakpoint exists; essential agreement
of the base model under leave-one-serovar-out splits; coverage of standard split conformal; coverage
and mean width of the recommended method; and the missed-resistant rate before and after weighting the
likelihood by inverse class frequency, blank where fewer than twenty resistant genomes carry a
breakpoint. The spread across rows is the point: censoring from 0.3 to 80.1 percent and resistance
prevalence from 0.1 to 15.3 percent mean no single pooled figure describes these ten drugs.

### Figure 1

Missed resistance as a staircase in prevalence. Each point is one drug; the horizontal axis is the
percentage of tested genomes that are resistant by CLSI breakpoint, on a logarithmic scale, and the
vertical axis is the percentage of those resistant genomes that receive a confident susceptible call
from the one-sided conformal bound. The five drugs shown are the ones carrying both a breakpoint and
at least twenty resistant genomes. Nalidixic acid, the rarest at 1.4 percent, misses every one;
gentamicin, the most common at 15.3 percent, misses 1.6 percent.

### Figure 2

The repair options on the trade-off plane. The horizontal axis is the fraction of genomes given a
confident call, inverted so that better is to the left; the vertical axis is the fraction of resistant
genomes called confidently susceptible, so better is down. Points are averages over the five
qualifying drugs. The class-weighted likelihood lies below and to the left of the decision-layer guard,
that is, better on both axes; applying both is better again on the vertical axis.

### Figure 3

What more training lineages buy. Both panels vary the number of serovars available for training from
two to seven, with two random draws at each size, and plot observation-weighted means over all
lineage-by-drug cells, **without** the degeneracy filter. Left: coverage, close to flat, because a
distribution-free guarantee holds by construction at any calibration size; the dashed line is the
nominal 0.90. Right: the share of sets that cover the whole dilution grid and therefore carry no
information, which falls monotonically from 0.375 to 0.073 for the recommended method. Data buys
efficiency, not coverage.

### Figure 4

The two-by-two factorial. The horizontal axis is coverage and the vertical axis is the missed-resistant
rate, both averaged over the qualifying drugs; the dashed line is nominal coverage. Vertical arrows are
the objective change, which drops the missed rate without moving coverage; horizontal arrows are the
calibration change, which moves coverage and drops the missed rate by less. The separation is
one-sided: the objective change does not affect coverage, while calibration does affect the missed
rate, but by widening rather than by discriminating, and at 8.7 times the cost per unit.

### Figure 5

What a repair costs, against how much it widens the prediction sets. In both panels the horizontal axis
is the width ratio, the mean set width under the repair divided by the mean width under the baseline,
and the vertical axis is the cost per unit of missed resistance avoided, confident calls given up
divided by the reduction in the missed-resistant rate. Dashed lines are least squares fits. Note the
different vertical scales.

**Panel A, across four repairs.** Orange marks a repair that changes the model, blue a repair that
changes the objective or the calibration layer. The hollow marker is where the fit reaches a width
ratio of one, a hypothetical repair that does not widen the sets at all.

**Panel B, within one repair.** The class weight swept as balanced weights raised to a power of 0.5,
1.0, 1.5 and 2.0. The points plotted are the descriptive sweep over 22 cells under leave-one-serovar-out;
a preregistered replication over 107 cells under leave-two-serovars-out reproduces the same rank order,
Spearman rho 1.000, and the same monotone rise in cost, 0.128, 0.159, 0.780 and 2.067. Rank order is
perfect here, against 0.800 in panel A. The slope differs between panels, 4.103 against 0.712, because
panel B climbs a saturating benefit curve from one baseline while panel A spans four different ones; the
shape and direction transfer, the number does not. Half the balanced weight is the cheapest setting but
does not reach the same missed-resistant rate as the full weight, 0.0401 against 0.0285 on the
preregistered folds.

The two repairs that change the model sit at opposite ends, which is why the model against calibration
layer distinction fails and the width distinction replaces it. The relationship is close to linear,
Pearson r 0.993, and survives dropping any one point, r between 0.942 and 0.999. It is not a reliable
ranking: the two cheapest repairs are within 5.5 percent of each other on width and come out in the
wrong order, Spearman rho 0.800, p 0.200. Four points are four measurements rather than an estimated
law, and the leave-one-out prediction errors run from 0.032 to 0.140.

### Table 2

What the recommended pipeline reports for individual isolates from a lineage it has never seen. Two
cells are shown, each fitted on the seven remaining serovars: chloramphenicol with Newport held out,
and nalidixic acid with Infantis held out. Columns: the resistance gene families the isolate carries;
the prediction set, as a concentration range and as a count of dilution levels; the one-sided upper
bound; whether that bound sits at or below the CLSI susceptible breakpoint, which is the confident
susceptible call; the measured MIC as reported, with `>` marking a right-censored reading; and the
resulting outcome. Two rows are shown per outcome; the full listing of all 208 isolates is
`vi_du_dung_thu.csv`.

Chloramphenicol with Newport held out has no errors of either kind: 45 confident calls, all correct,
and 35 isolates flagged, all genuinely resistant. Nalidixic acid with Infantis held out has one
missed isolate in 128. That isolate carries no `gyrA`, while all nine correctly flagged isolates do,
and it is wild type at all four quinolone resistance determining positions, so its resistance is
represented neither by the gene matrix nor by the canonical point mutations.

### Figure 6

Which missed isolates a statistical repair can reach. All 868 resistant genomes on the seven drugs with
a CLSI resistant breakpoint, under the interval resistance label defined in the Methods, are split by
whether they carry any allele that the project's allele-level catalogue assigns to their drug, on
NCBI's `Subclass` field: 838 do, 30 do not. The vertical axis is the fraction of each group called
confidently susceptible by the recommended pipeline; the horizontal axis contrasts the baseline
censored likelihood with the class-weighted one. Weighting removes 71 percent of the misses among
isolates whose mechanism the feature matrix carries and 7 percent among isolates whose mechanism it
does not, so the risk ratio between the groups rises from 18.6 to 60.5, and the residual misses become
predominantly isolates the features cannot represent, thirteen of nineteen. The mechanism-absent group
is small, 30 genomes, 14 of them Saintpaul and 8 Enteritidis. An earlier version of this figure used a
coarse prefix-based drug map, which misfiled 22 gentamicin isolates carrying a gentamicin allele as
mechanism-absent, and a resistance label that read the recorded number rather than its interval, which
left sulfisoxazole with no resistant isolates at all; both are corrected here.

### Figure 7

The decision plane, on the seven drugs that carry a CLSI resistant breakpoint: 11,563 genome-drug
observations, 868 of them resistant under the interval label. The horizontal axis is the fraction of
observations given a confident susceptible call; the vertical axis is the fraction of resistant
isolates among those calls, so better is right and down. Orange is the rule genotype-based reporting
already uses, scored with the project's allele-level catalogue; blue is the conformal pipeline, the
circle for the baseline censored likelihood and the square for the class-weighted one; green is the
combination, which calls an isolate susceptible only when the rule and the pipeline both do. The rule
returns far more calls and misses more; the pipeline alone gives up 15.9 points of calls to miss 1.3
points fewer; the combination stays where the pipeline is horizontally and cuts its misses by a third,
19 to 13. Once the rule is in the loop the class-weighted objective adds little, 0.0161 to 0.0150,
because both correct the same kind of miss, an isolate whose mechanism the gene features carry.

### Figure 8

Operating points of the pipeline alone and of its combination with the gene-catalogue rule, on the seven
breakpoint drugs, 11,563 genome-drug observations and 868 resistant isolates under the interval label,
with leave-one-serovar-out splits. Numbers on the points are alpha; the pipeline is fitted once per
held-out serovar and only its threshold changes. Blue is the pipeline alone, green the combination,
orange the rule alone, which has no threshold. The pipeline alone breaks between alpha 0.20 and 0.30,
when it begins to call susceptible isolates that carry a resistance allele; the rule removes those
calls, so the combination stays between 12 and 17 missed isolates across the whole range while its
confident calls rise from 0.631 to 0.895. At alpha 0.20 the combination dominates the pipeline at the
recommended 0.10; at 0.40 it keeps 97 percent of the rule's confident calls with 17 missed isolates
against the rule's 30. At loose alpha the one-sided bound guarantees little, so the low miss rate there
rests on the catalogue.
