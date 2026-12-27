# Figure and table legends (working draft, written 12:33 on 14/12/2026)

Figures are drawn by `code/gr1_mic/hinh_bai2.py` (Anaconda Python; matplotlib). Each figure is
accompanied by a CSV of the plotted values, named `hinh_N_data.csv`. Table 1 is `bang_1.csv`, built by
`code/gr1_mic/bang_1_bai2.py`.

## Table 1

Per-drug summary for the 1,677 *Salmonella* genomes carrying at least one laboratory MIC. Columns:
number of genomes with a reading; dilution levels on that drug's grid; fraction of readings that are
censored; fraction resistant by CLSI breakpoint, blank where no breakpoint exists; essential agreement
of the base model under leave-one-serovar-out splits; coverage of standard split conformal; coverage
and mean width of the recommended method; and the missed-resistant rate before and after weighting the
likelihood by inverse class frequency, blank where fewer than twenty resistant genomes carry a
breakpoint. The spread across rows is the point: censoring from 0.3 to 80.1 percent and resistance
prevalence from 0.1 to 15.3 percent mean no single pooled figure describes these ten drugs.

## Figure 1

Missed resistance as a staircase in prevalence. Each point is one drug; the horizontal axis is the
percentage of tested genomes that are resistant by CLSI interval breakpoint, on a logarithmic scale, and
the vertical axis is the percentage of those resistant genomes that receive a confident susceptible call
from the one-sided conformal bound. The six drugs shown are the ones carrying both a breakpoint and at
least twenty resistant genomes under the interval label (now including sulfisoxazole at 14.5 percent
resistant, 1.4 percent missed). Nalidixic acid, the rarest at 1.4 percent, misses every one; gentamicin,
the most common at 15.3 percent, misses 1.6 percent.

## Figure 2

The repair options on the trade-off plane. The horizontal axis is the fraction of genomes given a
confident call, inverted so that better is to the left; the vertical axis is the fraction of resistant
genomes called confidently susceptible, so better is down. Points are averages over the six qualifying
drugs under the interval label. The class-weighted likelihood (0.035 missed, 0.874 confident) lies below
and to the left of the decision-layer guard (0.073, 0.836), that is, better on both axes; applying both
reaches 0.0269 on the vertical axis.

## Figure 3

What more training lineages buy. Both panels vary the number of serovars available for training from
two to seven, with two random draws at each size, and plot observation-weighted means over all
lineage-by-drug cells, **without** the degeneracy filter. Left: coverage, close to flat, because a
distribution-free guarantee holds by construction at any calibration size; the dashed line is the
nominal 0.90. Right: the share of sets that cover the whole dilution grid and therefore carry no
information, which falls monotonically from 0.375 to 0.073 for the recommended method. Data buys
efficiency, not coverage.

## Figure 4

The two-by-two factorial. The horizontal axis is coverage (seven drugs) and the vertical axis is the
missed-resistant rate (six qualifying drugs under the interval label), both averaged over drugs; the
dashed line is nominal coverage. Vertical arrows are the objective change, which drops the missed rate
(0.278 to 0.034) without moving coverage; horizontal arrows are the calibration change, which moves
coverage (0.843 to 0.917) and drops the missed rate by less (0.278 to 0.124). The separation is
one-sided: the objective change does not affect coverage, while calibration does affect the missed rate,
but by widening rather than by discriminating, and at 10.0 times the cost per unit.

## Figure 5

What a repair costs, against how much it widens the prediction sets. In both panels the horizontal axis
is the width ratio, the mean set width under the repair divided by the mean width under the baseline,
and the vertical axis is the cost per unit of missed resistance avoided, confident calls given up
divided by the reduction in the missed-resistant rate. Dashed lines are least squares fits. Note the
different vertical scales.

**Panel A, across four repairs.** Orange marks a repair that changes the model, blue a repair that
changes the objective or the calibration layer. The hollow marker is where the fit reaches a width
ratio of one, a hypothetical repair that does not widen the sets at all.

**Panel B, within one repair.** The class weight swept as balanced weights raised to a power of 0.5,
1.0, 1.5 and 2.0. The plotted points show the initial descriptive leave-one-serovar-out sweep (22
cells under the earlier label); rerunning that leave-one-serovar-out sweep under the interval label
(28 cells across six drugs) gives the same perfect rank order, Spearman rho 1.000, and monotone costs
of 0.148, 0.227, 0.880 and 2.547. A preregistered replication under leave-two-serovars-out with the
interval label (135 cells across six drugs) reproduces the same rank order, Spearman rho 1.000 and
Pearson r 0.996, and monotone rise in cost, 0.146, 0.182, 0.945 and 2.488 (a 17.0-fold span). Rank
order is perfect here, against 0.800 in panel A. The slope differs between panels, 4.819 on the
135-cell interval-label sweep against 0.920 in panel A, because panel B climbs a saturating benefit
curve from one baseline while panel A spans four different ones; the shape and direction transfer, the
number does not. Half the balanced weight is the cheapest setting (width ratio 0.999 against 1.045)
but does not reach the same missed-resistant rate as the full weight, 0.0357 against 0.0276 on the
preregistered folds.

The two repairs that change the model sit far apart on the cost scale, which is why the model against
calibration layer distinction fails and the width distinction replaces it. Under the interval label the
relationship across all four points is linear, Pearson r 0.965 (p 0.035), though driven by the
high-width anchor (dropping relaxed proportional odds lowers r to 0.458; dropping any of the other three
leaves r between 0.965 and 0.998). It is not a reliable ranking: the two narrowest repairs sit within
5.5 percent on width yet differ 8.4-fold in cost (0.229 against 0.027), Spearman rho 0.800, p 0.200.
Four points are four measurements rather than an estimated law, and leave-one-out prediction errors run
from 0.047 to 0.373.

## Table 2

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

## Figure 6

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

## Figure 7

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

## Figure 8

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
rests on the catalogue. On the ten serovars of Table 3 the combination stays between 39 and 43 missed
resistant observations of 2,172 across the same range of alpha, against 49 for the rule, while the
pipeline alone rises from 66 to 629.

## Table 3

The recommended pipeline on ten serovars absent from the cohort, fitted once on the eight cohort
serovars and applied without change (`bang_3.csv`). Coverage is the mean over serovar-by-drug cells with
at least twenty exact readings of the two-sided set's coverage at nominal 0.90; resistant, missed and
confident counts use all readings on the seven breakpoint drugs and the interval resistance label.
"Split" is standard split conformal with a random quarter of the training data as calibration set. The
last row is a control: unseen genomes of three cohort serovars, a change of dataset without a change of
lineage. Features for training and test genomes were rebuilt from BV-BRC's resistance-gene annotation.

