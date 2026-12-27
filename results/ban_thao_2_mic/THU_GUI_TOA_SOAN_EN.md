# Cover letter (working draft, written 12:51 on 14/12/2026)

Square brackets mark decisions only the project owner can make.

---

[Date]

To the Editors,
*[Journal]*

Dear Editors,

We submit for your consideration **"Calibration redistributes caution but does not create
discrimination: distribution-free uncertainty for genome-based MIC prediction in *Salmonella*"**.

Genome-based susceptibility prediction is moving toward clinical use, and predictions are
increasingly reported with an interval rather than a point. Conformal prediction is the natural tool,
and it has been applied to antimicrobial resistance from MALDI-TOF spectra, where the authors are
explicit that their guarantee is marginal. We ask what such a guarantee is worth when the thing that
changes at deployment is the bacterial lineage, which is exactly what exchangeability forbids.

On 1,677 *Salmonella* genomes across eight serovars and ten antimicrobials we find that a conformal
layer reaches nominal coverage on all ten drugs under random splits and loses it on nine of ten under
leave-one-serovar-out splits. Two failures follow and they need different repairs. We establish which
repairs work, which do not, and at what price, and we show that the failure cannot be anticipated from
unlabelled genomes.

Our central result is a criterion that we did not expect and that reorganises the rest. We had
attributed the difference between a repair that helps and one that merely hedges to where it sits,
inside the model or in the calibration layer. That is wrong: two repairs that both change the model sit
far apart on the cost scale. What tracks cost across the full range is **how much a repair widens the
prediction sets**, Pearson r 0.965 across four repairs under the interval resistance label and a perfect
rank order within a single repair swept across strengths (135 cells, Spearman rho 1.000). The same
criterion also exposes a dimensionality trap when expanding to allele-level features inside density-ratio
weighting: sparse allele columns halve effective calibration sample size and wipe out 22 points of
confident calls, whereas compact drug-catalogue indicators narrow sets and raise calls yet still do not
beat hard decision-layer conjunction on missed resistance. It is answerable by printing one more column.

Five features may interest your reviewers in particular.

**Negative results with measured causes.** Five of twenty-five claims are negative and controlled, each
with a mechanism rather than an absence of significance: calibrating on a single lineage is worse
because its threshold is 1.73 times more variable; adaptive conformal fails because its groups are
degenerate; a censoring-inclusive coverage measure is satisfied trivially 96.8 percent of the time;
label-conditional calibration, the repair reported for minority-class under-coverage elsewhere, leaves
the missed-resistant rate unchanged to the last digit.

**A reporting problem that is not specific to our method.** Restricting any measure to exact MIC
readings deletes 80.1 percent of resistant genomes, because resistant isolates are the ones censored
above. And the conventional pooled very-major-error rate hides complete failure on drugs where
resistance is rare: on our data under the interval label the same measure reads 27.1 percent averaged
over six drugs and 7.8 percent pooled over isolates, a 3.5-fold gap. We recommend reporting per drug
alongside prevalence.

**A worked example, and a concrete answer to what should be done next.** We run the recommended
pipeline on two held-out lineages and list what would be reported for individual isolates. One cell
has no errors of either kind in 80 isolates; the other misses one isolate in 128, and that isolate
carries no `gyrA` where all nine correctly flagged isolates do, and is wild type at all four
quinolone resistance determining positions. Classifying all 868 resistant genomes with an allele-level
catalogue, the objective repair removes seven tenths of the misses among isolates whose mechanism the
feature matrix carries and very few among isolates whose mechanism it does not. A statistical repair reaches
only the isolates whose mechanism the features represent; the remainder is a data problem, and we say
so rather than reporting an aggregate that hides it.

**Against current practice, an honest comparison and a combination that wins.** We compare the
pipeline with the rule genotype-based susceptibility reporting already uses, calling an isolate
susceptible when it carries no catalogued determinant for that drug. Alone, the pipeline does not pay
its way against that rule: the rule returns an actionable answer on 91.8 percent of observations
against our 75.9 and misses 3.5 percent of resistant isolates against our 2.2, so the pipeline buys each
extra resistant isolate with 167 additional susceptibility tests. But the two miss different isolates,
and calling an isolate susceptible only when both agree misses 1.5 percent, 13 of 868, for 17 actionable
answers out of 11,563 relative to the pipeline alone. That combination has no parameters, is at least
as good as the pipeline alone on every drug, and is what we recommend.

**A preregistered protocol with an audited track record.** Every round was preregistered with numbered
predictions, stated confidences, explicit rules declaring in advance when a prediction would not be a
test, and reading rules fixing how particular outcome patterns must be interpreted. Outcomes were
appended to a cumulative ledger and scored without revision; several predictions failed and are
reported as such, including four that failed because a method worked better than we expected. The
stated confidences are themselves audited in the Methods. An independent recomputation script covers
every reported figure.

We declare no competing interests. The manuscript is not under consideration elsewhere. All genomes
and phenotypes are public; code, preregistrations, ledger and verification script are at
[repository].

Suggested reviewers: [names], chosen for [reason].

Yours sincerely,

[Author], on behalf of the authors
[Affiliation]
