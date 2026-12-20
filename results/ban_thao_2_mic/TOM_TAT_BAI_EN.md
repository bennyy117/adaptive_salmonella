# Abstract and title (working draft, written 11:27 on 14/12/2026)

## Title

Calibration redistributes caution but does not create discrimination: distribution-free uncertainty
for genome-based MIC prediction in *Salmonella*

## Abstract (limit 250 words)

Genome-based minimum inhibitory concentration (MIC) predictions increasingly carry uncertainty
estimates, usually validated by random splitting, while deployment presents new lineages. Using 1,677 *Salmonella* genomes, eight serovars and ten antimicrobials, we show that a
conformal layer on a censored ordinal model reaches nominal 90 percent coverage on all ten drugs
under random splits and loses it on nine of ten under leave-one-serovar-out splits.

Two failures need different repairs. Lineage shift is a calibration problem: pooling
nonconformity scores across training lineages and reweighting them by density ratio reaches 0.922
coverage, nine of ten at nominal, beating either, because pooling offsets the collapse in
effective calibration size that reweighting causes. On ten unseen serovars it holds 0.927.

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

## Importance paragraph (150 words, limit 150)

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

## Data statement

All genomes and phenotypes are public (BV-BRC). The repository at [repository] holds the analysis
code; a reference implementation of the recommended pipeline as a single class; the preregistration
document for every round, each with numbered predictions, stated confidences, emptiness rules and
reading rules fixed before the round was run; the cumulative prediction ledger of 875 scored
predictions; the plotted values behind every figure as a CSV beside it; and an independent
recomputation script that recalculates every reported figure from the result files and passes more
than 1,600 checks.
