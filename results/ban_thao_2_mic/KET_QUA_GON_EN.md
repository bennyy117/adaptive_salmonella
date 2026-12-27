# Results, consolidated (working draft, written 12:55 on 14/12/2026)

Thirteen sections in place of the twenty-four of `KET_QUA_EN.md`, which is kept as the earlier long
version and audit trail, extended through the external-serovar, risk-control, graph-network,
interval-label unification, and expanded-feature rounds.

## 1. The ten drugs are not one population, and the base model is an ordinary one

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

## 2. The guarantee holds under random splits and breaks across lineages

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

## 3. Repairing the lineage failure: three options on a frontier, and the best is a combination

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

## 4. The conventional scoring rule deletes most of the resistant genomes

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

## 5. A one-sided bound makes the real failure visible, and aggregation hides it again

Replacing the two-sided region with a one-sided upper bound removes the trivial-satisfaction route,
because a bound equal to the top level is useless and uselessness is countable. Coverage is 0.9029,
the bound is non-vacuous on nine of ten drugs, and 84.9 percent of genomes receive a confident
susceptible call with an error between 0.4 and 3.5 percent.

The headline appears only here. The fraction of genuinely resistant genomes receiving a confident
susceptible call forms a staircase in resistance prevalence across the six qualifying drugs (Figure 1):
nalidixic acid, 1.4 percent resistant, misses 100 percent; chloramphenicol, 3.9 percent, 56.25 percent;
cefoxitin, 8.5 percent, 2.1 percent; amoxicillin-clavulanic acid, 9.4 percent, 1.4 percent;
sulfisoxazole, 14.5 percent, 1.4 percent; gentamicin, 15.3 percent, 1.6 percent.

**How this is aggregated decides whether the failure is visible at all.** Averaging over drugs, one
vote each, gives 27.1 percent. Pooling all resistant genomes in qualifying cells gives 7.8 percent, a
3.5-fold difference, because gentamicin contributes 255 resistant genomes, sulfisoxazole 221 and
nalidixic acid 18. The pooled figure is the one conventionally reported, and it hides a drug that fails
completely. Report per drug, alongside prevalence for that drug.

## 6. Repairing the class failure: four interventions, one of which discriminates

The signal is present and the pipeline discards it. A plain class-balanced logistic regression on the
*same* 30-gene matrix reaches an area under the curve of 1.000 and recovers 100 percent of resistant
genomes for chloramphenicol, driven by `floR` at correlation 0.968, where the ordinal pipeline misses
56.25 percent. The feature we had assumed missing for nalidixic acid, `gyrA`, is present and is that
drug's strongest correlate at 0.858. The plain classifier is not uniformly better: where resistance is
common it is worse, 0.750 for gentamicin against the pipeline's 0.984.

Supplying that classifier's score to the ordinal model as a feature improves resistant coverage on two
of five drugs and degrades overall coverage on two of five (under the earlier label). The same score as
a decision-layer guard cuts the missed-resistant rate from 0.271 to 0.073 across the six qualifying
drugs (chloramphenicol 0.5625 to 0.000, nalidixic acid 1.000 to 0.389) for 4.6 percentage points of
confident calls. A signal usable as a decision rule but not as a feature points at the objective.

**Changing the objective works, and works better than the decision rule.** Weighting the censored
likelihood by inverse class frequency inside each fold cuts the rate to **0.035** and costs *fewer*
confident calls than the guard, 0.874 against 0.836 (Figure 2); both together reach 0.0269. The
mechanism explains why the conformal layer cannot absorb it: for chloramphenicol with Kentucky held
out the fitted thresholds move by **+0.0016** while the coefficient on `floR` rises from 4.897 to
**6.206**. Class weighting does not shift the intercept, the classical concern with weighted maximum
likelihood; it widens the discriminative slopes, and conformal prediction is invariant to monotone
recalibration but not to a change in ranking.

Three other interventions fail in the same instructive way, and two of them were attempts at a
stronger base model that produced a weaker one. An asymmetric penalty on the mass below the
observation leaves the missed-resistant rate **identical on all 25 cells** where it was defined under
the earlier label, while changing coverage on 13 of the round's 80 cells and the confident-call rate on
9. Label-conditional Mondrian calibration, the repair reported for minority-class under-coverage in
molecular classification, leaves it **identical to the baseline on all six qualifying drugs, to the
last digit**, while lowering the confident-call rate for amoxicillin-clavulanic acid from 0.729 to
0.437; on sulfisoxazole every one of the 227 resistant isolates is right-censored (greater than 256
mg/L), leaving zero exact-reading resistant calibration points in all eight folds and forcing fallback
to the marginal threshold. Enriching the feature map
with pairwise interactions raises coverage on seven of ten, but by widening, and lowers pooled
essential agreement from 0.9428 to 0.9261. Relaxing proportional odds, with K minus one independent
classifiers per cumulative threshold, *does* lower the pooled missed rate from 0.081 to 0.027 under the
interval label (0.108 to 0.033 under the earlier label), but by nearly doubling set width, 2.11 to 4.05
levels, leaving 19 of 74 cells vacuous for most genomes, and it lowers essential agreement further, to
**0.7935**. By a preregistered reading rule committed to in advance of each, we therefore report as a
limitation, rather than as a closed question, whether some stronger censored model would remove the
need for any of this.

**Cost per unit of missed-resistant reduction**, measured in confident calls given up under the
interval resistance label, separates them:

| repair | located in | cost per unit |
|---|---|---|
| class-weighted likelihood | the objective | **0.027** |
| pooled cross-lineage plus weights | the calibration layer | 0.275 |
| relaxed proportional odds | the model | **0.948** |

These come from three cell sets, so the ranking is indicative, but the spread is too wide to be
accidental. A calibration layer, an over-parameterised feature map and a model with a constraint
removed all buy fewer misses by flattening the predictive distribution. Exactly one intervention here
buys them by discriminating better.

The fourth attempt, gradient boosting directly on the censored likelihood with an analytic gradient
checked against numerical differentiation, sharpens the rule in a more nuanced way once evaluated under
the interval resistance label. It is not uniformly stronger either: held-out log-likelihood improves on
four of ten drugs, so by the same preregistered rule the limitation stands after four independent
attempts (including the graph network of Section 12). It **does not widen the sets**, width ratio 1.011.
Under the earlier label it halved the missed-resistant rate (0.108 to 0.054) at a cost of 0.053; under
the interval label, however, it lowers the pooled missed rate only from **0.081 to 0.068** and its cost
per unit jumps fourfold to **0.229**, second to class weighting in rank but close to pooled
cross-lineage calibration (0.275).

The reason is visible per drug. For chloramphenicol, held-out log-likelihood rises from -0.894 to
-0.816, coverage from 0.826 to 0.912, and the missed rate falls from 0.5625 to **0.0469** — the same
value class weighting reaches, by a completely different route. Where there is no structure to find it
hurts: gentamicin's log-likelihood falls and its missed rate rises from 0.0157 to 0.0235, and under the
interval label boosting misses **0.109** of sulfisoxazole-resistant isolates against **0.014** for the
linear model, erasing most of the aggregate reduction.

**It cannot be switched on selectively.** Held-out gain is uncorrelated with training-set gain
(-0.083, p 0.48) and with the number of rounds retained (-0.125, p 0.29); tightening a threshold on
training gain lowers the average held-out gain rather than raising it, from 0.0067 to 0.0020. A
leave-one-cell-out simulation of per-drug selection is right on 41 of 74 cells, 55.4 percent, below
the 56.8 percent achieved by never boosting at all. The gain lives in individual cells, not in drugs:
chloramphenicol has the largest mean gain, 0.115, with a standard deviation of 0.251 and half its
cells negative. This parallels Section 9: there, coverage failure cannot be anticipated from
unlabelled genomes; here, a model improvement cannot be anticipated from labelled ones.

**This revises the criterion.** How much a repair widens the sets still tracks what it costs across
the four repairs under the interval label (Figure 5A):

| repair | width ratio | cost per unit |
|---|---|---|
| gradient boosting | 1.011 | 0.229 |
| class-weighted likelihood | 1.066 | 0.027 |
| pooled cross-lineage plus weights | 1.247 | 0.275 |
| relaxed proportional odds | 1.922 | 0.948 |

The two are related in magnitude rather than in rank, and the interval label exposes a fragility at the
narrow end. As a *ranking*, width ratio gets one adjacent pair the wrong way round, Spearman rho 0.800,
p 0.200; the two repairs whose width ratios sit near one (1.011 and 1.066) now differ **8.4-fold** in
cost (0.229 against 0.027), showing that not widening sets is necessary for a cheap repair but not
sufficient when a model hurts a single drug like sulfisoxazole. As a *magnitude*, the linear
relationship remains strong across the full span, Pearson **r 0.965, p 0.035**, with fitted line
`cost = 0.920 × width_ratio - 0.837` (predicted cost **0.083** at width ratio 1, no longer the cheapest
measured). Crucially, that linear correlation rests on the high-width anchor: dropping any of the first
three points leaves r between 0.965 and 0.998, whereas dropping relaxed proportional odds drops r to
**0.458**, and leave-one-out prediction errors run from 0.047 to 0.373. Four points are four
measurements, not an estimated law; they support the qualitative claim that large widening is always
expensive, not a calibrated slope.

**The same relationship holds inside a single repair, and holds more cleanly there.** Sweeping the
strength of one repair, the class weight, as balanced weights raised to a power between zero and two,
gives four more points (Figure 5B). On a preregistered rerun under the interval resistance label over
135 cells across all six qualifying breakpoint drugs (143 before a degeneracy guard), their rank order
is perfect, Spearman **rho 1.000** (Pearson **r 0.996**), against 0.800 across the four repairs, and
cost rises monotonically through **0.146, 0.182, 0.945 and 2.488**, a factor of **17.0** from the
gentlest setting to the strongest. The slope is not transferable, 4.819 within against 0.920 across,
because the within-repair curve climbs a saturating benefit from one baseline while the across-repair
comparison spans four. What transfers is the shape and the direction: a repair pushed harder widens
the sets and costs more per unit, in that order, every time. The relationship is therefore a property
of the trade-off rather than a coincidence of four heterogeneous repairs.

**The sweep also locates our own configuration on that curve, and it is not the cheapest point.** Half
the balanced weight costs 0.146 per unit of missed resistance avoided against 0.182 for the full
balanced weight, and it does not widen the sets at all, width ratio **0.999** against **1.045**. But
it stops at a missed-resistant rate of **0.0357** where the full weight reaches **0.0276**, a gap of
0.0081. It is a different point on the trade-off, cheaper and less cautious, not a better version of
the same thing. Past the balanced weight the cost rises steeply, to 0.945 at one and a half times and
2.488 at twice, buying a further 0.005 of missed resistance (0.0221 and 0.0223). The balanced weight
is therefore not a knob that rewards turning up.

A descriptive leave-one-serovar-out sweep (22 cells under the earlier label, and 28 cells under the
interval label, where rho is also 1.000 and costs run 0.148, 0.227, 0.880 and 2.547) had suggested
that half the weight reaches the *same* missed rate as the full weight (0.0229 for both under the
interval label), which would have made it a free improvement. The preregistered leave-two-serovars-out
rerun on 135 cells confirms it does not, by 0.0081, and we registered that comparison and its
threshold before running precisely because the first result was a minimum located after seeing the
data. We report the full balanced weight throughout, because that is what was preregistered and scored
everywhere else in this paper.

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

## 7. The two failures are separable, but only in one direction

Crossing the two repairs in a two-by-two design on the drugs carrying a resistant breakpoint (seven
drugs for coverage, six with at least twenty resistant genomes under the interval label), with both
outcomes measured on the same folds (Figure 4):

| | baseline objective | class-weighted objective |
|---|---|---|
| **split conformal** | coverage 0.843, missed 0.278 | coverage 0.842, missed 0.034 |
| **pooled plus weighted** | coverage 0.917, missed 0.124 | coverage **0.918**, missed **0.025** |

The objective change leaves coverage alone: cross-effect **-0.0001** against a main effect of +0.0749,
about a tenth of one percent. The calibration change does *not* leave the missed rate alone, cutting it
from 0.278 to 0.124, which contradicts the simplest reading of the sections above. The resolution is in
how: calibration widens sets from 2.15 to 2.68 levels and gives up 0.0424 of confident calls, where the
objective repair gives up 0.0067, so per unit it is **10.0 times** more expensive (0.275 against
0.027). The repairs that left the rate untouched entirely are exactly the calibration changes that do
not widen. The two are sub-additive, interaction +0.1453.

**This cell is the clearest single statement of what the pipeline is worth**, because both corners are
measured on one run over one set of folds. Against an unrepaired baseline, applying both moves coverage
from 0.843 to 0.918, drugs at nominal from one of seven to six of seven, and the missed-resistant rate
from 0.278 to 0.025, an elevenfold reduction, for 5.3 percentage points of confident calls and 0.78 of a
dilution level.

## 8. What a laboratory actually sees, on one drug that works and one that fails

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
the level of binary calls, and on serovars outside the cohort the pipeline alone is worse than the rule
on misses too, 70 against 49 of 2,172 (Section 10).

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
empirical property of these data, not the conformal layer. **A preregistered rerun on the ten new
serovars of Section 10 keeps the direction and shrinks the margin.** There the combination at alpha 0.20
misses 42 of 2,172 resistant observations with confident calls on 0.758, against 70 and 0.683 for the
pipeline at 0.10, and at 0.40 it misses 43 against the rule's 49 while keeping 94 percent of the rule's
confident calls. The pipeline alone falls apart as alpha loosens out of cohort, missing 73, 158 and then
629 resistant observations at 0.20, 0.30 and 0.40. We keep 0.10 as the recommended level and report the
curve so that a laboratory can choose its own point, never without the rule.

What the conformal layer still adds beyond any rule is the one thing a rule cannot provide: a stated
error rate, and a mechanism for holding it when the lineage changes.

## 9. The failure cannot be anticipated from unlabelled genomes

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


## 10. On ten serovars the cohort has never seen, coverage transfers and missed resistance does not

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

**Coverage transfers (Table 3).** Averaged over cells, two-sided coverage on the new serovars is **0.927**,
against 0.930 when the same code holds out a cohort serovar, while standard split conformal falls to
**0.876**. The pipeline is ahead of split conformal in every one of the ten serovars, by the most in
Typhimurium, 0.937 against 0.795. Three of the 82 cells fall below the lowest coverage the same drug
reached when a cohort serovar was held out, two of them in subspecies *arizonae*, the most distant
lineage in the set. Unseen genomes of three cohort serovars, a control for a change of dataset rather
than of lineage, reach 0.945.

**Missed resistance does not transfer intact.** Pooled over 2,172 resistant observations on the
breakpoint drugs, the pipeline misses 70, **0.032**, against 81 for split conformal. Typhimurium holds
1,508 of those observations, most of them sulfonamide resistance and blaCMY-mediated resistance to
amoxicillin-clavulanic acid and cefoxitin, which the model catches easily. Without Typhimurium the
pipeline misses 48 of 664, **0.072**, three times its rate of 0.022 when a cohort serovar is held out.
The misses have the shape of Figure 6, with one twist. None of the 175 gentamicin-resistant genomes
carrying an aac or ant gene is missed, and every one of the 23 that are missed lacks both; but 18 of
those 23 carry grdA or armA, gentamicin alleles in the catalogue that are not among the thirty families,
so their mechanism is known and merely invisible to the features. Senftenberg alone contributes 15.

**Against the rule, the ordering of the cohort reverses, and the combination still wins.** On the same
serovars the allele-catalogue rule, with alleles read from BV-BRC's annotation through the reference
protein of each hit (kappa of at least 0.80 against AMRFinderPlus on all seven drugs in the cohort),
misses 49 of the 2,172 resistant observations and gives confident calls on 0.846 of observations. **Out of
cohort the pipeline alone misses more than the rule, 70 against 49**, the opposite of the cohort, where it
missed 19 against 30. The combination misses **41, 0.019**, fewer than either, because its misses are by
construction those that both components make. It costs 32 confident calls out of 14,683 relative to the
pipeline alone, and 29 of those 32 are resistant isolates correctly withheld, so three susceptible
isolates are sent for testing to catch 29 resistant ones. It is at least as good as the pipeline alone
on all seven drugs and in all ten serovars. More than half of what it adds is gentamicin, 18 of the 29,
through the grdA and armA genomes above. Every one of the 41 isolates it still misses carries no
catalogued allele for its drug, and out of cohort the pipeline catches only 8 of the 49 such isolates,
against 17 of 30 in the cohort; 17 of the 41 are sulfisoxazole readings of greater than 256 mg/L in
genomes with no sul gene, which may be an uncatalogued mechanism or a misread top well. On unseen
genomes of the three cohort serovars, the combination misses 24 of 502 against 25 for the pipeline.

**The price of safety is higher on new lineages.** The pipeline gives a confident susceptible call on
0.683 of observations against 0.831 for split conformal, below the 0.70 we had predicted, and on
Typhimurium on 0.508. A post hoc ablation locates the cost in the density-ratio weights. Switching them
off alone, in a run under the earlier label, raises confident calls to 0.792 at a cost of 0.019 of
coverage, and in Typhimurium coverage falls from 0.934 to 0.853. The weights respond to a batch as a
whole, and Typhimurium, with blaCMY in 43 percent of its genomes, sul in 85 and tet in 84, is unlike
any cohort serovar; they widen sets exactly where the new lineage differs most, which protects coverage
and costs calls.

The round is external in lineage and not in source. The genomes come from the same database, largely
from the same surveillance programme and the same broth-microdilution panel, so it tests transfer
across serovars rather than across laboratories. All counts use the interval label, under which
sulfisoxazole has 1,088 resistant observations in these serovars; under the earlier label it had none.

## 11. A direct guarantee on missed resistance does not survive a change of lineage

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

A preregistered pilot tested the obvious lineage-aware remedy on the same saved predictions under the
interval label (six drugs, 46 cells feasible for both arms, 848 resistant isolates): setting the
threshold to the worst-case empirical $(1-\alpha)$ quantile across training lineages holding at least
five resistant calibration isolates. That worst-lineage rule cuts pooled risk control's missed rate by
31 percent — from 0.129 to **0.088** at target 0.05 (109 to 75 misses) and from 0.165 to 0.107 at
target 0.10 — for 2.8 percentage points of confident calls (0.782 to 0.754), rescuing gentamicin
(0.125 to 0.016). Yet it **still fails its nominal 0.05 target** and remains more than four times worse
than the recommended coverage pipeline on the same cells (17 of 848, 0.020, at 0.809 confident calls):
cefoxitin with Heidelberg held out still misses 27 of 35 resistant isolates because the held-out
lineage is harder than every training lineage.

## 12. A graph over gene families makes the model worse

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
a sign test over serovars does not separate it from chance, p 0.18. Combined with the gene-catalogue rule
on the new serovars, the network misses 43 resistant observations against 41 for the linear pipeline,
with confident calls on 0.710 against 0.680, about what the linear combination buys by loosening alpha.
The recommended configuration stays linear; the network is an option for a laboratory that values more
decisive calls, not a gain in safety.

## 13. Allele-level features expose a dimensionality trap in density weighting; catalogue columns avoid it, yet decision-layer conjunction still wins

Section 10 traced more than half of the combination's extra catches on ten unseen serovars (18 of 29)
to gentamicin-resistant isolates carrying `grdA` (17) or `armA` (1), which lie outside the 30-family
matrix. Two questions follow directly: whether moving the ordinal predictor itself to allele-level
features closes that gap without a decision-layer rule, and whether feeding the seven binary
drug-catalogue indicators directly into the ordinal model beats applying the same catalogue as a hard
conjunction at the decision layer.

A preregistered round compared four arms on the seven breakpoint drugs under the interval resistance
label, using the same BV-BRC annotation source and the same recommended pipeline (`BoDuDoanMIC` at
alpha 0.10): the 30-family baseline (`A`, reproducing all 20,684 outputs of Section 10 with zero
discrepancies); 30 families plus all 37 NDARO allele symbols occurring in 3 to N-3 of the 1,677
training genomes (`B`, 67 features, selected strictly on training genomes without drug maps or MIC
labels); a diagnostic arm fitting the 67-feature ordinal model while computing density-ratio weights on
the 30 families (`B_w30`), to separate discrimination from covariate-shift reweighting; and 30
families plus the seven binary drug-catalogue indicators (`C`, 37 features). Each arm was evaluated
on the ten unseen serovars (14,683 observations, 2,172 resistant, 62 coverage cells), the three
control serovars (6,001 observations, 502 resistant, 19 cells), and leave-one-serovar-out folds of the
eight-serovar cohort (11,563 observations, 868 resistant, 51 cells).

| arm (ten unseen serovars) | confident calls | missed / 2,172 | VME | coverage (62 cells) | mean width |
|---|---|---|---|---|---|
| allele-catalogue rule | 0.8456 | 49 | 0.0226 | — | — |
| `A` (30 families) | 0.6826 | 70 | 0.0322 | 0.9344 | 2.834 |
| `A` + rule | 0.6804 | **41** | **0.0189** | — | — |
| `B` (67 allele features) | 0.4603 | 43 | 0.0198 | 0.9508 | 4.043 |
| `B` + rule | 0.4591 | 32 | 0.0147 | — | — |
| `B_w30` (67 model, 30-family weights) | 0.6510 | 57 | 0.0262 | 0.9166 | 2.874 |
| `B_w30` + rule | 0.6497 | 42 | 0.0193 | — | — |
| `C` (30 families + 7 catalogue columns) | **0.7108** | 43 | 0.0198 | 0.9306 | **2.730** |
| `C` + rule | 0.7107 | 42 | 0.0193 | — | — |

**Raw allele expansion (`B`) buys half of its apparent safety by collapsing density-ratio sample size.**
Viewed on missed resistance alone, `B` appears to close the out-of-cohort gap, cutting total misses
from 70 to 43 (gentamicin from 23 to 4; outside Typhimurium from 48 to 20) while holding two-sided
coverage at 0.951. Printing set width and effective calibration size shows what happened. Doubling
feature dimensionality lets the domain classifier separate unseen serovars much more sharply: median
normalised Kish effective sample size across the 70 serovar-by-drug batches drops more than twofold,
from 0.162 (`A`) to **0.075** (`B`), mean set width jumps from 2.834 to **4.043 levels**, and
confident calls fall by 22.2 percentage points, from 0.683 to **0.460** (collapsing to 0.119 in
Agona, 0.134 in Derby and 0.194 in Hadar).

**`B_w30` separates the two mechanisms cleanly.** Holding density-ratio weights fixed on the 30
families recovers confident calls to 0.651 (width 2.874, coverage 0.917) and reveals the genuine
allele-level discrimination gain: `B_w30` catches 15 of the 17 `grdA` gentamicin-resistant isolates
from the 13 `grdA` genomes present in training, reducing gentamicin misses from 23 to 10 and total
misses from 70 to 57 (34 outside Typhimurium). It cannot catch mechanisms absent from training: it
still misses the single `armA` gentamicin isolate and all six non-`floR` chloramphenicol misses
(chloramphenicol stays at 8 misses in `A`, `B` and `B_w30`). The remaining drop from `B_w30` to `B`
— from 57 to 43 alone, and from 42 to 32 when combined with the rule — is density-ratio over-caution:
eight of the nine extra mechanism-absent isolates withheld by `B` plus rule over `A` plus rule sit in
Agona and Hadar, where `B` withholds more than four fifths of all calls (and our preregistered
prediction that `B` plus rule would miss 38 to 44 isolates failed for that reason; `B_w30` plus rule
misses 42). Cohort leave-one-serovar-out confirms the same split: `B` reduces misses from 19 to 16
only by widening sets from 3.001 to 3.447 levels and giving up 11.0 percentage points of confident
calls (0.779 to 0.669), whereas `B_w30` leaves misses completely unchanged at **19** (calls 0.739,
width 3.042).

**Putting the seven catalogue indicators inside the model (`C`) avoids the dimensionality trap, yet
hard conjunction at the decision layer remains safer.** Adding the seven binary drug-catalogue columns
to the 30 families avoids sparse high-dimensional separation (median Kish 0.111) and groups
zero-training-count alleles with seen mechanisms of the same drug: `C` catches all 18 `grdA`/`armA`
gentamicin isolates (gentamicin misses 23 to 6, all six mechanism-absent) and all six extra
chloramphenicol isolates (8 to 2), cutting total out-of-cohort misses from 70 to **43** (22 outside
Typhimurium) while **narrowing** sets (2.730 against 2.834 levels, coverage 0.931) and **raising**
confident calls from 0.683 to **0.711**. The same pattern holds on the three control serovars (24
misses against 25, calls 0.832 against 0.827, width 2.324 against 2.399) and on cohort
leave-one-serovar-out (17 misses against 19, calls **0.804** against 0.779, width 2.950 against
3.001, coverage 0.927). Yet `C` alone still does not beat decision-layer conjunction `A` plus rule on
missed resistance (**43** against **41** out of cohort; **17** against **15** in cohort), because a
finite L2-penalised linear weight on a binary indicator can still be overridden on a borderline
isolate (one nalidixic-acid isolate in Muenchen), whereas decision-layer conjunction hard-blocks
every catalogued determinant. Combining `C` with the rule eliminates that miss at the cost of a
single call in 14,683 (**42** misses at **0.711** confident calls out of cohort; **16** misses at
**0.804** in cohort), giving a sharper operating option alongside the recommended `A` plus rule.
