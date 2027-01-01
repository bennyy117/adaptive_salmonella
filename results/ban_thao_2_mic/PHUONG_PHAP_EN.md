# Methods (working draft, written 11:04 on 14/12/2026)

Numbers in this section are structural (cohort sizes, grids, splits) and do not depend on any result.
Every figure traces to a file under `results/` and is independently recomputed in
`code/gr2_catalog/verify.py`.

## Cohort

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

## Censoring

MICs are recorded on a doubling grid. Writing `t` for log2 of the reported concentration, an exact
reading `v` means the true MIC lies in `(t-1, t]`; a reading `<= v` means `(-inf, t]`; a reading
`> v` means `(t, inf)`. Every likelihood and every nonconformity score below respects these
intervals; no step substitutes a point value for a censored reading.

## Resistance labels

A genome is resistant to a drug when its MIC interval lies entirely at or above the CLSI resistant
breakpoint R. For an exact reading that is the familiar `t >= log2(R)`. For a right-censored reading `> v`
the true MIC is at least the next doubling dilution, 2v, so the genome is resistant when 2v reaches R,
that is when `t + 1 >= log2(R)`. A left-censored reading is never labelled resistant. Reading the
recorded number instead of the interval, as an earlier stage of this work did, misses every isolate
recorded one dilution below R as a right-censored reading: 227 sulfisoxazole isolates recorded as
greater than 256 mg/L against R = 512, and 10 cefoxitin isolates recorded as greater than 16 mg/L
against R = 32. With the interval label the seven breakpoint drugs hold 868 resistant genomes rather
than 631, and sulfisoxazole holds 227 rather than none. All core results in this manuscript — the per-drug summary, prevalence staircase, repair comparison,
two-by-two factorial, across- and within-repair width–cost analyses, label-conditional Mondrian
calibration, conformal risk control, gene-catalogue comparison, combination, and external serovar
validation — are reported with the interval label; only two secondary sensitivity checks completed
earlier (the asymmetric loss penalty and the classifier-as-feature arm) and the descriptive sweep
plotted in Figure 5B use the earlier label, and each is marked explicitly where reported.

## Base model

The base predictor is a cumulative-logit ordinal model over the observed dilution levels, with
thresholds parameterised by positive increments and an L2 penalty on the coefficients but not on the
intercepts. Its log-likelihood sums the probability mass over each observation's censored interval.
Features are the 30 binary gene-family indicators. The penalty is fixed at lambda = 1 throughout, so
that comparisons between calibration schemes are not confounded by tuning.

## Model variants tried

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

## Splits

Evaluation is leave-one-serovar-out except where stated. A serovar is held out when it contributes at
least twenty exact test readings and the remaining data holds at least 120 observations at two or more
distinct levels. This yields 74 usable serovar-by-drug cells out of a possible 80.

**Three rounds use a second fold structure, leave-two-serovars-out**, holding out every pair of
serovars in turn so that each model sees six lineages rather than seven and every test set is a
combination the first design never produced. The same admissibility conditions apply. This yields 278 cells across ten drugs and 28 pairs for the replication of the diagnostic null, 143
(135 after a degeneracy guard) for the interval-label sweep of class-weight strength across the six
qualifying breakpoint drugs, and six or seven held-out folds per genome for the stratified analysis of
missed isolates. Training sets under the two designs overlap, so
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

## Conformal layers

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
coverage arms differ only in their threshold. A preregistered pilot on the same saved predictions
tested a worst-lineage threshold: for each training serovar holding at least five resistant
calibration isolates, the empirical (1-alpha) quantile of m was computed within that serovar and the
maximum across qualifying training serovars was deployed on the held-out lineage.

## Decision layer

Clinical calls use CLSI breakpoints, available for seven of the ten drugs. A genome is called
confidently susceptible when the upper bound's level lies at or below the susceptible breakpoint. The
missed-resistant rate is the fraction of genomes whose measured MIC is at or above the resistant
breakpoint that nonetheless receive a confident susceptible call. This measure is computable on
censored readings, which matters: restricting any measure to exact readings removes 80.1 percent of
resistant genomes from the cohort, and for two drugs leaves fewer than five.

## Comparator from current practice, and the combination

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

## External serovars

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

## Expanded allele-level and catalogue-in-model features

To test whether moving past the 30 gene families removes the need for a decision-layer rule, four
feature-and-weighting arms were compared on the seven breakpoint drugs under the interval resistance
label using the same BV-BRC NDARO annotations and the recommended pipeline (`BoDuDoanMIC`, alpha 0.10):
(A) the 30-family matrix; (B) the 30 families augmented with all NDARO allele symbols present in at
least 3 and at most N-3 of the 1,677 training genomes (37 additional binary columns, 67 total),
selected strictly on training genomes without drug mappings or MIC labels; (`B_w30`) a diagnostic
control fitting the censored ordinal model on the 67 columns of B while estimating the covariate-shift
density-ratio weights on the 30 columns of A; and (C) the 30 families augmented with the seven binary
drug-catalogue indicators (37 total). All four arms and their conjunctions with the allele-catalogue
rule were evaluated on the ten unseen serovars (14,683 observations, 2,172 resistant), the three
control serovars (6,001 observations, 502 resistant), and leave-one-serovar-out folds of the
eight-serovar cohort (11,563 observations, 868 resistant).

## Reproducibility and self-checking

Every round is preregistered in a file written before the run, carrying numbered predictions with
stated confidences, explicit emptiness rules that declare in advance when a prediction is not a test,
and reading rules that say how to interpret particular outcome patterns, including at least one
internal-consistency check against an earlier round's stored results. Outcomes are appended to a
cumulative ledger (`results/du_doan_tat_ca.csv`) and scored without revision. Independent recomputation
of every reported figure runs in `code/gr2_catalog/verify.py`.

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

The ledger makes the stated confidences auditable, and we audit them. Across 993 scored predictions
the stated figures are well calibrated and slightly conservative: in every confidence band the
realised accuracy exceeds the stated value, by 3.8 to 9.5 percentage points.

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
