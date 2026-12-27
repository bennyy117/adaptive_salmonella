# Results (working draft, written 11:09 on 14/12/2026)

> **Audit-trail notice (updated 27/12/2026).** This file preserves the chronological long-form results
> under the original label convention (`t >= log2(R)`) through round HAK. After round HAH identified the
> right-censored CLSI breakpoint error (`> 256` for sulfisoxazole, `> 16` for cefoxitin), rounds HAM,
> HAN, HAO, HAL, HAP, HAQ, HAR, WL, HAS and HAT recomputed the affected analyses under the interval
> resistance label and extended the study to ten unseen serovars, conformal risk control, a graph
> network, and allele-level features. **The unified submission text is `KET_QUA_GON_EN.md` (assembled
> into `BAN_NOP_GHEP_EN.md`); do not quote pre-HAM/HAN figures from this audit trail.**

All sections are scored. The three sections added at 11:22 on 14/12/2026 cover the objective change
and the two standard-method comparisons.

## The ten drugs do not behave as one population

Table 1 gives the per-drug picture that the rest of this section depends on. Censoring runs from 0.3
percent of observations for azithromycin to 80.1 percent for ciprofloxacin. Resistance prevalence runs
from 0.1 percent to 15.3 percent. Grids hold six to eight dilution levels. Nothing about these drugs
licenses a single pooled figure, and several results below are visible only per drug.

## The base model is in the published range, and one drug shows why that must be checked per drug

Before asking what a calibration layer is worth, we check the predictor it wraps. Under
leave-one-serovar-out splits, essential agreement, the fraction of genomes whose modal predicted level
falls within one doubling dilution of the measured value, is **0.9428** pooled over isolates, in the
range published for *Salmonella* MIC models. Exact agreement is 0.604.

Nine of ten drugs lie between 0.907 and 0.998. Ciprofloxacin reads **0.003**, and the reason is not
the model but a systematic offset of exactly two doubling dilutions, traced on 14 December. Of its
1,677 observations, 1,344 are left-censored, 80.1 percent, so the likelihood places its mode at the
bottom of the panel: the modal prediction is 0.0078 mg/L for **308 of the 317** scored genomes. The
exact readings sit at 0.0312 mg/L for **283 of those 317**. Essential agreement allows one dilution,
so nearly every record fails by one step. Relaxing the tolerance to two dilutions raises the drug from
**0.003 to 0.8991**, and to three dilutions, 0.9369; mean absolute error is 2.22 dilutions and the
median is exactly 2. Removing that drug raises the per-drug mean to 0.9615.

This is the same phenomenon as the censoring result below, surfacing in a second place, and it
explains ciprofloxacin's behaviour throughout: degenerate calibration groups, and the widest pooled
cross-lineage sets of any drug. We keep it in every table and annotate it rather than removing it.

## A calibration layer that holds under random splits and fails across lineages

A conformal layer built on the censored ordinal model reaches nominal coverage under random splits on
all ten drugs, every drug within 0.03 of the nominal 0.90. Under leave-one-serovar-out splits,
coverage falls on nine of ten, by 0.033 on average, with nalidixic acid falling 0.139 and Kentucky
reaching 0.465 on that drug. The conformal sets are *narrower* than the model's own nominal 0.90
sets on eight of ten drugs, so the failure is not a width artefact.

The mechanism we first proposed, that held-out lineages carry gene profiles the model has not seen,
is refuted: the correlation between a lineage's novel-profile fraction and its coverage drop is
+0.019 across drugs. Two further readings we tried post hoc also failed across drugs, and the whole
exercise is reported as a cautionary case of selecting on ten points.

## Calibrating on one held-out lineage is worse than a size-matched mixed control

Calibrating on a single held-out serovar reaches nominal coverage on four of ten drugs against eight
of ten for a mixed control of identical size. The cause is measurable on all ten drugs: the
calibration threshold is 1.73 times more variable across repetitions, reaching 5.39 times for
ciprofloxacin. A single lineage does not estimate between-lineage variation; it estimates that
lineage's idiosyncrasy.

## Pooling nonconformity scores across lineages restores coverage, at a cost in width

Pooling the score sets from all seven remaining serovars, each scored by a model that excludes both
the held-out serovar and itself, beats standard split conformal on eight of ten drugs. Drugs at
nominal coverage rise from six to eight of ten; nalidixic acid rises from 0.801 to 0.915 and Kentucky
on that drug from 0.482 to 0.918. Sets widen by 0.280 dilution levels on average. (The 0.465 quoted
for Kentucky in the preceding section is that lineage's coverage under the *earlier* round's
calibration split; within this round's own comparison the matched baseline is 0.482.)

## Adaptive conformal does not help, and the reason is degenerate groups

Grouping nonconformity scores by the model's predicted modal level (Mondrian) narrows the spread of
coverage across groups on two of nine drugs, and widens it on average, because the groups are
degenerate: chloramphenicol splits 1 / 1366 / 1, nalidixic acid 108 / 1305, gentamicin 8 / 731 / 16 /
35 / 77. Normalising scores by a difficulty estimate tracks difficulty as designed, raising the
correlation between score and difficulty from 0.425 to 0.759, but widens sets 1.8-fold and improves
coverage on none of ten drugs.

This result is scoped to **predicted-level** grouping. The label-conditional variant is reported
below and fails for a different and more informative reason.

## Scoring on exact readings alone removes nearly three quarters of the resistant genomes

A preregistered round intended to read conformal sets into susceptible-or-resistant calls returned
*not a test* on all six of its predictions, because only three of a required four drugs qualified.
The reason the rule fired is the finding. Across the seven study drugs carrying a CLSI resistant
breakpoint, restricting any measure to exact MIC readings removes 72.6 percent of resistant genomes:
of 631 resistant genomes, 173 have an exact reading. Chloramphenicol keeps 2 of 66, nalidixic acid 4
of 23, ciprofloxacin 2 of 2, and sulfisoxazole 0 of 0. Resistant isolates are the ones whose MICs run
past the top tested concentration, so they are precisely the ones censored.

An earlier version of this figure read 79.5 percent, from 416 exact readings among 2,026 resistant
genomes. That calculation ran over every drug in our breakpoint table, which includes ampicillin,
ceftriaxone and tetracycline, three drugs outside the ten studied here; ceftriaxone in particular is
almost never censored, 156 of 157 exact. Restricted to the study drugs the figure is 72.6 percent.
The qualitative claim is unchanged, and the number has been corrected throughout.

## The censoring-inclusive measure is nearly vacuous

Counting a right-censored observation as covered when the set intersects its interval makes coverage
almost automatic: the set contains the top level of the grid, so the criterion is satisfied
trivially for 96.8 percent of right-censored observations, on seven of seven drugs. The single drug
where this does not happen, nalidixic acid at 0.278, is also the drug where coverage restricted to
resistant genomes collapses to 0.278. A measure that cannot fail is not a measure.

## A one-sided bound can fail, and failing is informative

Replacing the two-sided region with a one-sided upper bound removes the trivial-satisfaction route,
because a bound equal to the top level is useless and uselessness is countable. Coverage is 0.9029,
the bound is non-vacuous on nine of ten drugs (mean vacuity 0.101), and 84.9 percent of genomes
receive a confident susceptible call with an error between 0.4 and 3.5 percent.

The headline number appears only at this point. The fraction of genuinely resistant genomes receiving
a confident susceptible call forms a staircase in resistance prevalence (Figure 1): nalidixic acid,
1.4 percent resistant, misses 100 percent; chloramphenicol, 3.9 percent, misses 56.25 percent;
cefoxitin, 7.9 percent, misses 2.3 percent; amoxicillin-clavulanic acid, 9.4 percent, 1.4 percent;
gentamicin, 15.3 percent, 1.6 percent.

**How this number is aggregated decides whether the failure is visible.** Averaging over drugs, one
vote each, gives 32.3 percent. Pooling all resistant genomes gives 10.3 percent, a threefold
difference, because gentamicin contributes 255 resistant genomes and nalidixic acid 18. The pooled
figure is the one conventionally reported, and it hides a drug that fails completely.

## The signal is present; the pipeline discards it

A plain class-balanced logistic regression on the *same* 30-gene matrix reaches an area under the ROC
curve of 1.000 and recovers 100 percent of resistant genomes for chloramphenicol, driven by `floR`
(correlation 0.968 with the resistance label), where the ordinal pipeline misses 56.25 percent. The
feature the pipeline is accused of lacking for nalidixic acid, `gyrA`, is in fact present and is that
drug's strongest correlate (0.858), refuting our own mechanistic assumption for the third time.

The plain classifier is not uniformly better: where resistance is common it is worse, reaching 0.750
for gentamicin against the pipeline's 0.984. The two failure profiles are complementary, which is
what motivates combining them.

## The failure is in the objective, not the features

Supplying the classifier's score to the ordinal model as an additional feature, computed out of fold,
improves resistant coverage on two of five drugs and degrades overall coverage on two of five. A
decision-layer guard using the same score at its 95-percent-specificity threshold cuts the
missed-resistant rate from 0.323 to 0.085 on average, chloramphenicol from 0.5625 to 0.000 and
nalidixic acid from 1.000 to 0.389, for 2.9 percentage points of confident calls.

A signal that cannot be used as a feature but can be used as a decision rule points at the objective:
the likelihood is dominated by the susceptible majority across the whole dilution grid, so a
coefficient carrying the right information is shrunk regardless.

## Changing the objective works, and works better than the decision rule

Weighting the censored ordinal likelihood by inverse class frequency, computed inside each training
fold, cuts the missed-resistant rate from 0.323 to **0.039**, against 0.085 for the decision-layer
guard. It is also *cheaper*: 0.878 of genomes still receive a confident call, against 0.858 under the
guard. The two combined reach 0.0297. Figure 2 places the four options on the trade-off plane; the
weighted likelihood sits below and to the left of the guard, that is, better on both axes. Four of this round's six predictions failed, all in the
direction of the method working better than we expected.

The mechanism is measurable and it explains why the conformal layer does not absorb the change. For
chloramphenicol with Kentucky held out, the fitted thresholds move by **+0.0016** on average, while
the coefficient on `floR` rises from 4.897 to **6.206** and the coefficient norm from 5.47 to 6.85.
Class weighting does not shift the intercept, which is the classical concern with weighted maximum
likelihood; it widens the discriminative slopes. Conformal prediction is invariant to monotone
recalibration, so an intercept shift would be absorbed, and a slope change is not.

The contrast within the same round makes the point sharper. An asymmetric penalty on the probability
mass below the observation, which shifts the whole predictive distribution upward, leaves the
missed-resistant rate **identical to the baseline on all 25 cells**, while changing coverage on 13 of
80 cells and the confident-call rate on 9, by as much as 0.518 on one. It moves the decision boundary
for genomes that were never the problem.

## The standard covariate-shift fix works, and combining is better than either alone

Weighted conformal prediction, reweighting calibration scores by an out-of-fold density ratio from a
domain classifier, raises coverage on nine of ten drugs, from 0.8644 to **0.9158**, taking drugs at
nominal coverage from zero to eight of ten. It therefore *beats* pooled cross-lineage calibration
(0.9014), contrary to our prediction. It is expensive: sets widen by 0.887 levels against 0.371 for
pooling.

Applying both gives the best result at the cost of pooling alone: coverage **0.9220**, nine of ten
drugs at nominal, sets wider by 0.400 levels. This is the configuration we recommend.

| method | coverage | mean levels | width cost | drugs at nominal |
|---|---|---|---|---|
| split conformal | 0.8644 | 2.2835 | baseline | 0 of 10 |
| pooled cross-lineage | 0.9014 | 2.6544 | +0.371 | 5 of 10 |
| weighted conformal | 0.9158 | 3.1706 | +0.887 | 8 of 10 |
| **pooled + weighted** | **0.9220** | 2.6832 | **+0.400** | **9 of 10** |

The cost has a measurable cause: the Kish effective sample size of the weight vector is below 50
percent of the calibration set on all ten drugs, with a median of 0.21, so a 240-point calibration set
behaves like about 51 points. Pooling across lineages enlarges the score set and offsets exactly that
loss, which is why the combination is cheap.

Effective sample size explains the *average* cost but does not rank cells: its correlation with the
per-cell coverage gain is -0.198, the wrong sign.

This round also settles the order-statistic question raised in the Methods by running both threshold
rules on the same arm. The numpy form, one order statistic above the textbook one, gives coverage
0.8579 against 0.8511 and differs on 13 of 74 cells: **0.68 percentage points**, in the conservative
direction. It changes no conclusion here, and it favours the arms that lose.

## Set width and coverage are driven by different things

Post hoc, two measures were tried against the mean set width of the recommended method across ten
drugs. Width tracks the **within-lineage** spread of MICs (rho 0.770, p 0.009) rather than the
**between-lineage** spread (0.491, p 0.150). Width therefore reflects irreducible uncertainty that the
gene matrix cannot resolve even within a single lineage, so a wide set is correct rather than broken.
Streptomycin is the widest at 4.065 levels and is highest on both measures. Two measures on ten points
makes this a hypothesis for a preregistered round, not a test.

This separates the two phenomena the paper discusses. Lineage shift breaks **coverage**; MIC spread
sets **width**. A repair for one does not touch the other.

> **Corrected 14:48 on 14 December 2026.** The paragraph above is kept as written because this file is
> the audit trail. Its *contrast* between within-lineage and between-lineage spread did not survive a
> preregistered test on fresh folds: see "A preregistered replication on fresh folds" below, where the
> two measures come out at 0.588 and 0.577 with a bootstrap interval straddling zero. What survives is
> that width tracks MIC spread; the claim that the spread is specifically within-lineage is withdrawn.
> The submission text carries the corrected wording.

## Label-conditional calibration does not transfer to this problem

Mondrian conformal with calibration grouped by the true susceptible-or-resistant label, the repair
reported for minority-class under-coverage in molecular classification, leaves the missed-resistant
rate **identical to the baseline on all five drugs, to the last digit**. It is not inert: it lowers the
confident-call rate for amoxicillin-clavulanic acid from 0.729 to 0.437 and raises the share of
vacuous sets from 0.089 to 0.311. It moves the decision boundary for many genomes, and for no
resistant one. Grouping by true dilution level instead produces degenerate groups on nine of ten
drugs.

Together with the asymmetric-penalty arm above, this gives the demarcation that organises the paper.
**A calibration layer redistributes caution; it does not create discrimination.** (A later section
sharpens this: the criterion is not where the repair sits but whether it widens the sets. A
calibration layer always does, which is why it always lands on the cautious side.) A missed resistant
genome is one the model is confidently wrong about: the predicted mass below its true level is close
to one, so no quantile, marginal or group-conditional, can raise the bound. Only changing the model or
importing an outside signal moves those cases.

## A factorial test shows the separation is one-sided

The two repairs were crossed in a two-by-two design on the drugs that carry a resistant breakpoint,
measuring both outcomes on the same folds (Figure 4: vertical arrows are the objective change, which
drops the missed rate without moving coverage; horizontal arrows are the calibration change, which
moves coverage and drops the missed rate less).

| | baseline objective | class-weighted objective |
|---|---|---|
| **split conformal** | coverage 0.843, missed 0.331 | coverage 0.842, missed 0.038 |
| **pooled plus weighted** | coverage 0.917, missed 0.147 | coverage **0.919**, missed **0.028** |

The objective change leaves coverage alone: its cross-effect is **+0.0005** against a main effect of
+0.0754 for the calibration factor, seven tenths of one percent. That direction is clean.

The calibration change does *not* leave the missed-resistant rate alone: it cuts it from 0.331 to
0.147, which contradicts our prediction and would contradict the simplest reading of the earlier
rounds. The resolution is in how it does so. The calibration repair widens sets from 2.15 to 2.68
levels and gives up 0.0437 of confident calls; the objective repair gives up 0.0080. Per unit of
missed-resistant reduction, the objective repair is **8.7 times cheaper**. Calibration buys fewer
misses with caution; the objective buys them with discrimination. The earlier repairs that left the
rate untouched, an asymmetric loss and label-conditional Mondrian, are exactly the calibration
changes that do *not* widen.

The two repairs are sub-additive, with an interaction of +0.1746 on the missed-resistant rate, so
applying both gains less than the sum of their separate gains. It is still worth applying both: that
cell is best on both outcomes.

**This cell is also the single clearest statement of what the whole pipeline is worth**, because both
corners are measured on one run over one set of folds. Against an unrepaired baseline, applying both
repairs moves coverage from 0.843 to 0.919, taking drugs at nominal from one of seven to six of
seven, and the missed-resistant rate from 0.331 to 0.028, a twelvefold reduction. The price is 5.3
percentage points of confident calls and 0.78 of a dilution level in width.

## More training lineages buy usefulness, not coverage

How many lineages does a laboratory need before the guarantee is worth having? We varied the number
of training serovars from two to seven, drawing two random subsets at each size, and ran three
calibration schemes on each.

Coverage is close to flat (Figure 3, left). The recommended method reaches 0.958 with two lineages
and 0.936 with seven. What falls, monotonically across all five sizes, is the share of sets that
cover the entire dilution grid and therefore say nothing: **0.375, 0.303, 0.145, 0.129, 0.073**
(Figure 3, right). Mean width falls with it, from 4.13 levels to 2.68.

This is what conformal theory predicts and we did not: the guarantee holds by construction at any
calibration size, so there is no coverage curve to find. Data buys efficiency. Five of this round's
six predictions failed because they were written as though coverage were the quantity that improves.

A preregistered reading rule required us to check the easy explanation, that with few lineages the
calibration set is too small and the threshold collapses to its maximum. It does not: no cell holds
fewer than nineteen calibration scores, the minimum for a non-vacuous threshold, and the median at
two lineages is 311. The rule then led to the correct reading. A degeneracy filter that drops cells
where any arm is vacuous on more than half the genomes removes 40 of 106 cells at two lineages and 2
of 74 at seven, so a filtered table reports the survivors. The figures above are unfiltered.

Streptomycin is the clearest single case. With two training lineages it reaches 0.992 coverage while
**88.7 percent** of its sets cover the whole grid; by seven lineages the vacuous share is 13.7 percent
and coverage is 0.906. The near-perfect coverage at two lineages is a consequence of refusing to
answer, not an achievement.

The practical statement is therefore not "you need N lineages for the guarantee to hold". It is:
**the guarantee holds at any N; N decides how often you get an answer worth acting on.**

## A richer feature map does not settle whether a stronger model would do

A reviewer will ask whether any of this survives a better base model. We enriched the feature map with
pairwise interactions among the eight gene families most correlated with the outcome, selected inside
each training fold, giving 58 features under a stronger penalty, while keeping the censored
likelihood intact.

**The enriched map is not a stronger model.** Pooled essential agreement falls from 0.9428 to 0.9261
and improves on two of ten drugs. A preregistered reading rule committed us in advance to the
conclusion that follows: this round does not answer the question. The prevalence staircase survives
(nalidixic acid 1.000 against gentamicin 0.031) and the lineage coverage break survives (eight of ten
drugs below nominal), but as evidence these are weak, because the comparison arm is not stronger than
the baseline.

The round does contribute something else. The enriched map makes point predictions *worse* while
making two-sided coverage *better*, on seven of ten drugs, and it does so by widening sets. That is
the same pattern as the factorial above, arriving from a different direction, and it generalises the
statement: **anything that flattens the predictive distribution raises coverage without touching
discrimination.** A calibration layer does this. So does an over-parameterised model. A reader given
a coverage figure without a width and a point-accuracy figure cannot tell which they are looking at.

As a check on the feature selection itself, the in-fold procedure recovers the gene families that an
earlier round identified by global correlation on all five drugs where the comparison is possible,
and the overfitting guard fires on none of the ten.

## Relaxing proportional odds does not produce a stronger model either, and fails the same way

The second attempt at a stronger base model drops the model's tightest constraint. Instead of one
cumulative-logit sharing a coefficient vector across thresholds, we fit K minus one independent
binary classifiers, one per cumulative threshold, each trained only on the observations for which the
indicator "level at or below j" is determined. Both censoring directions land in the right place: a
left-censored reading is determined for thresholds at or above its value, a right-censored reading for
thresholds at or below. Fitted cumulative probabilities are made monotone by a running maximum.

**This model is also weaker, and more so.** Pooled essential agreement falls from 0.9428 to **0.7935**,
improving on two of ten drugs. Having now tried two directions and weakened the model both times, we
report the reviewer's question as a limitation rather than an open thread.

The informative part is that both attempts fail the same way. This one lowers the missed-resistant
rate, 0.108 to 0.033, and it does so by nearly doubling set width, 2.11 to 4.05 levels, with 19 of 74
cells becoming vacuous for most genomes. **Cost per unit of missed-resistant reduction**, measured as
confident calls given up:

| repair | located in | cost per unit |
|---|---|---|
| class-weighted likelihood | the objective | **0.027** |
| pooled cross-lineage plus weights | the calibration layer | 0.237 |
| relaxed proportional odds | the model | **0.677** |

These three come from three different cell sets, so the ranking is indicative rather than a direct
comparison, but the spread is too wide to be accidental. Three very different interventions, a
calibration layer, an over-parameterised feature map, and a model with a constraint removed, all buy
fewer misses by flattening the predictive distribution. Exactly one intervention in this work buys
them by discriminating better.

## Coverage failure cannot be certified in advance from unlabelled genomes

Five quantities computable from the held-out genomes alone, without their MICs, were tested against
the realised coverage gap across 74 lineage-by-drug cells. None reaches the preregistered threshold
of 0.30: the standard covariate-shift test (a domain classifier's out-of-fold area under the curve)
is the weakest at 0.099, the model's own mean uncertainty the strongest at 0.272, nearest-neighbour
gene distance 0.258, novel gene family fraction 0.205, predicted-mean displacement 0.231.

The novel-gene-family figure deserves a word, because an earlier section reports that the same
mechanism was refuted at +0.019. The two are different quantities: the earlier figure correlates a
lineage's novel-profile fraction with its coverage drop across ten drugs, while this one pools 74
lineage-by-drug cells. Within drugs the pooled figure is 0.237, correctly signed. So the mechanism is
real and too small to act on, explaining about six percent of variance, rather than absent. The
earlier refutation was of the mechanism as the *explanation*, not of its existence.

Two controls matter. The domain classifier is correctly implemented: splitting the training set at
random returns 0.4975. And lineages are strongly separable even on 30 resistance gene families alone,
with median area under the curve above 0.80 on all ten drugs, ranging to 0.996. Separability and
coverage failure are different things.

The strongest raw predictor is strong for a mechanical reason: model uncertainty correlates 0.594
with set width, so a more uncertain model produces wider sets and therefore higher coverage. Its sign
is the opposite of the proposed mechanism.

**This is not a power problem.** The coverage gap is a highly reliable quantity. Treating genomes
within a cell as independent gives a reliability of 0.947 and a ceiling of 0.973 on any correlation;
treating the number of distinct gene profiles per cell as the effective sample size, a deliberately
harsh lower bound given a median of 12 distinct profiles per 120 genomes, gives 0.647 and a ceiling of
0.804. The strongest predictor reaches 0.272, far below either.

Cells are not independent, coming from eight lineages and ten drugs, so the reported p-values are
optimistic. This strengthens a null result rather than weakening it; the two nominally significant
correlations should not be read as significant.

## What the two worst cells actually are

Post hoc, and reported as a hypothesis for a future preregistered round rather than a result: the two
worst cells are label-distribution shifts invisible in the covariates. Enteritidis on streptomycin, at
0.037 coverage, has 26 of 27 genomes at a dilution level the seven training serovars almost never
occupy. Kentucky on chloramphenicol, at 0.472, sits one dilution below the training mode, with 196 of
231 genomes at that level, while that level is common enough in training (21 percent) that a rarity
measure sees nothing.

Five labelled measures were tried post hoc; the best reaches 0.299, itself below the threshold set
for the unlabelled ones. A total-variation alarm at its strongest threshold gives a 2.8-fold lift
over chance at 27 percent recall, which is not an alarm anyone should act on.

## A preregistered replication on fresh folds, and what it changed

Three claims above were post hoc maxima: that width tracks within-lineage rather than between-lineage
MIC spread, that a labelled rarity measure reaches 0.299 against the coverage shortfall, and the
central negative, that no unlabelled diagnostic clears 0.30. A preregistered round tested all three on
a different fold structure, holding out every **pair** of serovars in turn rather than one. This gave
**278 workable cells** against 74, of which **258** survive the degeneracy guard, across ten drugs and
28 serovar pairs. It is a semi-independent replication, not a fully independent one: the training sets
overlap those of the first design. What is new is every test set and every fitted model, each of which
now sees six lineages rather than seven.

Six predictions were registered with stated confidences before running, expecting 2.45 to fail. One
did.

**The central negative replicates.** All five unlabelled diagnostics stay below the 0.30 threshold on
the new folds. The strongest is the model's own uncertainty at minus 0.282, and its sign is reversed
from the first round, so even its direction is unstable. The standard covariate-shift test is again
the weakest of the five, at minus 0.024 with p 0.70. The reliability ceiling on these folds is
**0.969**, far above anything measured, because each cell now carries a larger test set and therefore
less sampling noise. The gap between 0.282 and the ceiling is not a shortage of data.

**The labelled measure clears the threshold, and we predicted it would not.** The fraction of test
observations landing on dilutions rare in training reaches rho **0.336**. This was registered as a
prediction that it would stay below 0.30, with confidence 55, and it failed. The two sets of
diagnostics are measured on the same 258 cells, against the same outcome, at the same threshold; the
only thing separating them is whether phenotypes for the new lineage are available. The result is
therefore not that coverage failure is unpredictable, but that it is unpredictable from covariates.

**The within-lineage claim does not survive.** Width still tracks MIC spread, rho 0.588 against a
preregistered bar of 0.40. But within-lineage spread, 0.588, and between-lineage spread, 0.577, are
separated by 0.011. A bootstrap over 4,000 resamples of the 258 cells puts the difference between
minus 0.079 and 0.104, and the direction holds in 57.3 percent of resamples. The two measures
themselves correlate at 0.66. The registered reading rule said that passing both tests would promote
the claim; it passed by the letter and we do not promote it, because the margin is noise. The post hoc
value of 0.770 regressing to 0.588 is the ordinary cost of a maximum chosen after the fact.

**A reading rule caught a comparison error of ours.** The rule required that split-conformal coverage
on the new folds be no higher than the 0.8579 of the first design, since the training sets are one
lineage smaller, and that anything higher be treated as a setup fault until explained. The first
scoring printed 0.8619. The fault was in the scorer: the first design pooled cells **unweighted and
unfiltered**, while the new scorer pooled them **weighted and after the degeneracy guard**. Matched,
the two read 0.8579 and 0.8581; matched the other way, weighted and unfiltered, they read 0.8686 and
0.8629, with the new folds lower as predicted. The preregistered threshold was left strict rather than
widened, so the warning still prints beside its explanation.

## How strong a repair should be, and what that reveals about the width criterion

A descriptive sweep, not a preregistered test, varied the strength of a single repair by raising the
balanced class weights to a power between zero and two. On 22 cells and five drugs under
leave-one-serovar-out, pooled missed resistance falls from 0.1131 at no weighting to 0.0269 at **half**
the balanced weight, and stays at 0.0269 at the full balanced weight. The widening differs sharply:
1.5 percent at half against 14.3 percent at full, with 1.1 against 1.7 percentage points of confident
calls given up. Cost per unit is 0.129 against 0.196. Beyond the balanced weight the cost climbs to
0.780 at one and a half times and 2.262 at twice, for a further 0.014 of missed resistance.

Both findings were then put to a preregistered test on the leave-two-serovars-out folds, 115 workable
cells of which **107** survive the degeneracy guard across five drugs, with six predictions registered
in advance expecting 2.25 to fail. One did, and it was the one that mattered.

**The free-improvement reading does not survive.** On 107 cells, half the balanced weight reaches a
missed-resistant rate of **0.0401** where the full weight reaches **0.0285**, a gap of 0.0116 against a
registered threshold of 0.01. The descriptive sweep's "exactly the same rate" was an artefact of 22
cells. What does survive is that half the weight is **cheaper**, 0.128 per unit against 0.159, and
barely widens the sets, ratio 0.999 against 1.066. It is a different point on the trade-off, cheaper and
less cautious. The reading rule written before the run specified this exact rewording for this exact
outcome.

**The within-repair criterion replicates exactly.** Rank correlation between width ratio and cost is
again **1.000**, now on 107 cells rather than 22, against 0.800 across the four repairs. Cost rises
monotonically through 0.128, 0.159, 0.780 and 2.067, a factor of **16.1** from gentlest to strongest.
The slope does not transfer, 4.103 within against 0.712 across, because the within-repair curve climbs
a saturating benefit from one baseline while the across-repair comparison spans four. The shape and the
direction transfer; the number does not.

The baseline agrees closely between the two designs, pooled missed resistance 0.1162 on the new folds
against 0.1131 on the old, which the preregistration required to fall between 0.05 and 0.25 before any
result was read. Two of the seven breakpoint drugs, sulfisoxazole and ciprofloxacin, yield no cell with
five resistant isolates once two serovars are held out, so this round runs on five drugs.


## Correction, 14 December 2026: the drug-to-mechanism map, and the combination it led to

Two rounds above (the mechanism split of missed isolates and its stratified replication) and the
gene-rule comparator used a drug-to-family map that groups genes by a three-letter prefix. An internal
note dated 8 December had already recorded that this map assigns `aph` genes, strA and strB of
streptomycin resistance, to gentamicin and omits `ant(2'')-Ia`, which is a gentamicin mechanism. We
recomputed every affected number with the project's allele-level catalogue, which assigns each
AMRFinderPlus allele to a drug from NCBI's `Class` and `Subclass` fields. The pipeline's calls do not
depend on the map, so no model was refitted; only the grouping and the rule changed, and the
recomputation was preregistered before its outcomes were computed.

The mechanism-absent group falls from 46 to **24** resistant genomes: 22 gentamicin-resistant isolates
carrying a gentamicin allele, 21 of them `ant(2'')-Ia` and 17 of them Saintpaul, and one
amoxicillin-clavulanic acid isolate carrying `blaFOX-5` had been misfiled, while one gentamicin isolate
carrying only `aph(3')-Ia` moved the other way. The direction of the main finding
survives and strengthens: missed-resistant rates of 0.0099 against 0.333 under the recommended
pipeline, a ratio of 33.7 rather than 22.9, and class weighting removes 71 percent of misses among
isolates carrying a determinant against 11 percent among those without. The stratified round's
conclusion that Saintpaul was the weakest stratum was an artefact of the misfiled genomes; with the
allele-level catalogue the Saintpaul ratio is 128, on 13 mechanism-absent genomes, below the stratum
floor that round had set.

The gene rule is much stronger under the correct catalogue: confident susceptible calls 0.9286 and
missed resistance 0.0380, against 0.9035 and 0.0729 under the coarse map. Against it the pipeline alone
buys each additional caught resistant isolate with 178 susceptibility tests, not 48. Because the rule
and the pipeline miss different isolates, a preregistered combination that calls an isolate susceptible
only when both agree misses 8 of 631 resistant isolates, 0.0127, for 17 confident calls out of 9,999,
and dominates the pipeline alone on all six drugs. It is the configuration the submission text now
recommends.
