# Introduction, Discussion and Limitations (working draft, written 11:26 on 14/12/2026)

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

## Discussion

Measured on one run over one set of folds under the interval resistance label, applying both repairs
moves coverage from 0.843 to 0.918, taking drugs at nominal from one of seven to six of seven, and cuts
the fraction of resistant isolates called confidently susceptible from 0.278 to 0.025. It costs 5.3
percentage points of confident calls and 0.78 of a dilution level. That is what the pipeline is worth;
the rest of this section is about which part of it does what, and why that matters more than the
headline.

Two things fail, and they are not the same thing.

**Lineage shift is a calibration problem, and calibration solves it.** Marginal coverage holds under
random splits and breaks under lineage splits. Three repairs sit on a coverage-width frontier, and
the best is a combination: pooling nonconformity scores across training lineages, then reweighting
them by an estimated density ratio. Each alone is worse than both together, and the reason is
legible. Reweighting collapses the effective calibration sample to about a fifth of its nominal size,
which is what makes it expensive; pooling across lineages enlarges the score set and pays that cost
back. A practitioner holding seven lineages should do both.

**The repair travels, and its price rises on the way.** Applied without change to ten serovars the
cohort does not contain, the pipeline kept two-sided coverage at 0.927 while split conformal fell to
0.876, and it led in every one of the ten. What did not travel was the rest. Outside Typhimurium it
missed 7 percent of resistant observations, three times its rate on the cohort, and it made confident
calls on 68 percent of observations rather than the three quarters it makes on held-out cohort
serovars, because the density-ratio weights widen sets in proportion to how
different the new batch is. Coverage is the property the method guarantees and it is the one that held;
a laboratory adopting the pipeline for a lineage it has not seen should expect to pay more for it.

**Class imbalance is a calibration problem only in the weak sense that caution helps.** A two-by-two
factorial separates the two repairs cleanly in one direction and not the other. The objective change
does not touch coverage: its cross-effect is about a tenth of one percent of the calibration factor's
main effect. The calibration change does touch the missed-resistant rate, more than halving it, but it
pays for that with width and with confident calls, and per unit of improvement it is **ten times** more
expensive than changing the objective. The repairs that leave the rate untouched entirely are precisely
the calibration changes that do not widen. The honest summary is therefore not that calibration cannot
help, but that it can only help by being more cautious, while the objective helps by discriminating
better.

**Class imbalance is not a calibration problem in the strong sense.** Overall coverage
can sit at its nominal level while the fraction of genuinely resistant isolates called confidently
susceptible runs from 1.4 percent to 100 percent, tracking how rare resistance is for that drug. An
asymmetric loss (under the earlier label) and label-conditional Mondrian calibration (across all six
qualifying drugs under the interval label) leave that fraction identical to the baseline to the last
digit, while visibly moving the decision boundary for other genomes; on sulfisoxazole, because every
resistant isolate is right-censored, exact-reading Mondrian calibration has zero resistant calibration
points in every fold and falls back to the marginal threshold. The reason is simple once stated: a missed resistant isolate is one the model is
confidently wrong about, with almost all predicted mass below its true level, and no quantile can
raise a bound past that.

What does work is changing the model or importing an outside signal. Weighting the censored
likelihood by inverse class frequency cuts the missed-resistant rate nearly eightfold (0.271 to 0.035)
and costs *fewer* confident calls than a decision-layer guard built on a separate classifier (0.874
against 0.836). The mechanism is measurable: weighting leaves the fitted thresholds where they were and
widens the discriminative coefficients. Conformal prediction is invariant to monotone recalibration, so
an intercept shift would have been absorbed; a slope change is not.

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
the pipeline alone on every drug. It learns nothing and has nothing to tune. Because it misses only what both components miss, it can
never miss more than either, and that matters out of cohort: on ten serovars the cohort does not contain,
the pipeline alone missed more resistant isolates than the rule, 70 against 49 of 2,172, and the
combination missed 41. It also frees the threshold:
because the rule blocks the calls that a loose pipeline gets wrong, the combination at alpha 0.20 makes
more confident calls than the pipeline at 0.10 and misses fewer, and at 0.40 it keeps 97 percent of the
rule's confident calls while missing 17 resistant isolates against the rule's 30 (Figure 8). On the new
serovars the same holds with a smaller margin, 43 against 49 at alpha 0.40, while the pipeline alone at
that level misses 629 of 2,172; a threshold should never be loosened without the rule in the loop.
**We recommend the combination**, and we note
that its value comes from the catalogue as much as from the conformal layer; what the conformal layer
contributes that no rule can is a stated error rate and a mechanism for holding it across lineages.

**The same width–caution principle governs feature expansion, and reveals a dimensionality trap in
weighted conformal prediction (Section 13).** Expanding the 30-family matrix with 37 training-selected
NDARO allele symbols (`B`) cuts out-of-cohort misses from 70 to 43, which looks like a feature-space
remedy until width and effective sample size are inspected. Holding density-ratio weights fixed on
the 30 families (`B_w30`) shows that genuine allele-level discrimination — mostly catching 15 of 17
`grdA` gentamicin isolates — accounts for only 13 of those 27 catches (70 to 57) and zero catches on
cohort leave-one-serovar-out (19 unchanged). The remaining gain comes from high-dimensional covariate
separation collapsing median normalised Kish sample size from 0.162 to 0.075, widening sets from 2.83
to 4.04 levels and wiping out 22 percentage points of confident calls (0.683 to 0.460). Conversely,
adding the seven compact drug-catalogue indicators inside the model (`C`) avoids the dimensionality
trap, captures zero-training-count alleles such as `armA` and `catA`, narrows sets (2.73 levels), and
raises confident calls both out of cohort (0.711) and in cohort (0.804); yet even `C` alone misses
slightly more resistant isolates than hard decision-layer conjunction `A` plus rule (43 against 41
out of cohort; 17 against 15 in cohort). For weighted conformal pipelines, sparse feature expansion
should not be passed unchecked into the density-ratio estimator, and compact catalogue signals belong
at the decision layer — or in both layers (`C` plus rule) — rather than inside the linear model alone.

**Guaranteeing missed resistance directly is worse, not better.** A reader will ask why we repair
coverage at all when conformal risk control can bound the very major error rate itself. We ran it, and
on held-out lineages it missed 12 to 16 percent of resistant isolates at nominal levels of 5 and 10
percent, against 2.2 percent for the pipeline that promises nothing about them (Section 11). Even a
worst-lineage pilot that sets the threshold from the hardest training lineage still misses 8.8 percent
at a 5 percent target against 2.0 percent for the coverage pipeline on the same cells. The reason
generalises beyond this dataset. A loss that charges only for missed resistance lets the threshold
fall to the lowest value the calibration isolates allow, and under lineage shift the calibration
isolates are the easy ones. The coverage criterion is chosen by every genome, most of them susceptible,
so it places the threshold mid-distribution and leaves a margin it never promised; that margin is what
absorbs a change of lineage. Any method that tunes a threshold to a resistance-only loss on
exchangeable calibration data inherits the same weakness, and a laboratory should not read its
nominal level as protection on a lineage it has not calibrated on.

**A reporting recommendation follows directly.** Aggregated very major error rates hide the failure
they are meant to expose. On our own data under the interval label, the same measure reads 27.1 percent
averaged over six drugs and 7.8 percent pooled over isolates, a 3.5-fold gap, because the drugs with
abundant resistance dominate the pool. The pooled figure is the one conventionally reported, and it
conceals a drug that fails completely. Report per drug, alongside the prevalence of resistance for that
drug.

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
calibration layer. Boosting refutes that: it changes the model, as relaxing proportional odds does, yet
the two sit far apart on the cost scale. What tracks cost across the full range is how much a repair
widens the sets: width ratios 1.011, 1.066, 1.247 and 1.922 against costs 0.229, 0.027, 0.275 and 0.948
under the interval label, Pearson r 0.965 (p 0.035). It is neither a reliable *ranking* — the two
narrowest repairs sit within 5.5 percent on width yet differ 8.4-fold in cost because boosting misses
10.9 percent of sulfisoxazole-resistant isolates, Spearman rho 0.800 — nor independent of its
high-width anchor (dropping relaxed proportional odds drops r to 0.458). **Avoiding large widening is
necessary for a cheap repair, not sufficient on its own, and the within-repair sweep gives the cleaner
proof of the width–cost trade-off.** A calibration layer always lands on the cautious side because
widening is the only move available to it.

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
serovars in BV-BRC with enough laboratory MICs (Section 10): coverage held, at 0.927 against 0.876 for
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

**No uniformly stronger base model was found, after four attempts.** Enriching the feature map,
removing the proportional-odds constraint, boosting directly on the censored likelihood, and training a
graph convolutional network over gene-family co-occurrence each failed to improve the model across
drugs: pooled essential agreement fell to 0.9261, 0.7935 and 0.9359, and held-out log-likelihood
improved on four of ten drugs for both boosting and the graph network. Each round's reading rule
committed us in advance to recording this rather than reinterpreting it. Whether a stronger censored
model exists is therefore open, and the two failure signatures reported here survive all four attempts
only as weak evidence, since none of the comparison arms was stronger than the baseline. The one partial
success, boosting on chloramphenicol, is reported as an observation and not as a deployment option,
because it hurts sulfisoxazole (0.109 missed against 0.014 linear) and we could find no signal that
identifies in advance where boosting will help: held-out gain is uncorrelated with training gain and
with the number of rounds the inner validation retained, and a leave-one-cell-out simulation of per-drug
selection is right 55.4 percent of the time against 56.8 for never boosting at all.

**One learned representation and two expanded feature representations were tried for the ordinal
problem itself.** A graph network over co-occurrence of the thirty families, trained on the same
censored likelihood, was no better than the linear model and worse than the same network without its
graph (Section 12); earlier work on this cohort had found the same at the level of binary calls,
where a bipartite graph network reached F1 0.519 against 0.724 for the family matrix. A graph-free
hidden-layer network, confirmed on unseen serovars, was no safer and somewhat more decisive.
Allele-level expansion (Section 13) caught `grdA` gentamicin resistance but collapsed effective
calibration size inside density-ratio reweighting, while adding compact drug-catalogue columns
narrowed sets and raised confident calls yet still did not beat hard decision-layer conjunction on
missed resistance. Reference-free representations at the level of k-mers or raw sequence remain
untested for the censored ordinal problem.

**Hyperparameters were fixed, not tuned, with one exception that we did sweep.** The penalty was held
at one throughout and the asymmetric penalty at a single value, so that comparisons between calibration
schemes were not confounded by tuning. The most consequential hyperparameter, the strength of the class
weight, was swept afterwards in a preregistered run across 135 cells under the interval resistance
label. Cost per unit rises monotonically with the weight, 0.146, 0.182, 0.945 and 2.488 (a 17.0-fold
span), so strengths above balanced are poor value. Half the balanced weight is the cheapest setting
and barely widens the sets at all (width ratio 0.999 against 1.045), but it reaches a missed-resistant
rate of 0.0357 against 0.0276 for the full weight, so it is a different point on the trade-off rather
than a free improvement; which of the two a laboratory should use depends on what it is willing to
pay. The rest of the hyperparameters remain untuned, and a tuned version of any arm might do better. The
boosting learning rate, depth and patience were fixed on simulated data before any fit to the cohort,
where the chosen setting slightly *worsened* held-out likelihood when no nonlinearity was present,
confirming it does not manufacture signal.

**The central criterion was assembled from four rounds, not preregistered as a comparison.** Each of
the four repairs was preregistered and scored on its own, but the comparison that orders them by width
ratio was constructed afterwards, from four cell sets that are not identical, and the four points are
four measurements rather than an estimated relationship. We did two things about this. We tested the
same relationship *within* a single repair, sweeping its strength, in a round preregistered before the
sweep was run, and it holds there with a perfect rank order on 135 cells under the interval resistance
label. And we report the across-repair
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
