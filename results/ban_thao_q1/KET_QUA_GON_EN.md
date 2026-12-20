# Results, concise version for submission (draft text, English)

> Condensed from `KET_QUA_EN.md`, which keeps every analysis and becomes the Extended Results of the supplement; the public-database rounds
> are given in full in Supplementary Text S4. Numbers are unchanged and traced in `KHUNG_BAN_THAO_EN.md` (C1 to C49). Results not
> preregistered are labelled post hoc or descriptive.

## No learned model improves on the gene lookup

A lookup of 30 acquired resistance gene families, with the catalogue audited on the other cohort, misclassified 49 of 8,078 labelled
cells in the internal cohort (0.61 percent) and 125 of 12,071 in the external cohort (1.04 percent; Table 1; C2). Learned models did not
add to it (C1): a graph network retrained on the same genomes, scored at the lookup's calling budget on five drugs in 234 test genomes,
selected the same genomes as the lookup to within one or two, and among external genomes the lookup called susceptible, a logistic
regression on the same gene families, trained on the internal cohort, ranked the 41 resistant cells of three
drugs no better than chance (ROC area 0.481) and recovered none of them.

## The residual is not measurement noise

Genomes with identical resistance genotypes that disagree in phenotype do not sit one dilution apart (C3). Of 29,906 discordant internal
pairs sharing serovar and exact allele set, 0.14 percent were adjacent on the observed MIC grid (0.40 percent of 2,970 external pairs), and
99.93 percent differed by two or more doublings, where a model of one-step reading error at 2.5 to 15 percent per direction produces
2.6 to 17.6 percent (Figure 1). The pairs rest on 42 minority-side genomes, and for 34 of them even the nearest opposite-label twin is two
or more doublings away, against fewer than one expected (0.35 at p = 0.15); all eight exceptions are sulfisoxazole, where 8 of 10 such
genomes have a twin within one doubling (post hoc). Where genuine one-step noise exists, it is confined to the intermediate band, which holds 50.8 percent of
three-class discordance in 0.78 percent of pairs on the four drugs with intermediate results (preregistered; C4). On the two drugs whose
scale resolves resistant values, nine of ten missed cells sit at the top of the scale (C19, descriptive).

## The sequenced DNA lacks the resistance genes

Sixteen of the 21 internal genomes with a missed cell carry no acquired resistance allele at all (C7). In the raw reads of all 21, no gene
of the drug's class was present in 34 of 38 missed cells, at normal coverage and without even a trace, while all ten resistant controls
showed the rule's gene at 0.83 to 2.61 times single-copy depth (C8, Figure 2); the other four cells carried blaCARB-2 with
amoxicillin clavulanate, a catalogue gap. Under predictions fixed before the internal result was known, the external allele-free missed
genomes gave the same answer in 21 of 21 cells. In external genomes carrying other genes, screened later, 19 of 27 screenable missed cells
lacked any gene of the class (C23). Across both cohorts, 74 of 86 screened missed cells lacked any known gene of the drug's class; one Kentucky genome
carried blaVIM in its reads that its assembly had not called, the only candidate assembly dropout, although contamination is not excluded (Figure 4). A mechanism outside the
reference database is not excluded, but 9 of 16 internal and 5 of 11 external allele-free missed genomes were missed in two or more unrelated
classes, one in seven drugs across four classes (descriptive; C14), which is easier to reconcile with a whole multidrug element present in the tested
culture and absent from the sequenced one.

Because a 31-base nucleotide screen is nearly blind to a distant homologue, we repeated it on the protein level over the same runs, translating
each read in six frames and matching amino-acid 7-mers (C48). The measure is sensitive: 91 of 92 runs reached the single-copy anchor, and in 18 of 19
correctly called resistant genomes it recovered every family of the four classes that the assembly had called. As registered it is not
specific enough to answer the question. **Two of its four preregistered
predictions failed**, and the reason is the measure rather than the biology. Four families fire in almost every genome whatever its phenotype,
including 31 of 32 gene-free susceptible twins for blaCSR and tetA, 29 of 32 for tmexD and 13 of 32 for floR, so no gene-free negative control
is clean and all 49 cells that drove the failure come from those four. Our threshold had been calibrated on random reads, which contain no
intrinsic homologue, and that was the wrong null. Comparing each family instead with its own highest count across the 32 gene-free twins, 5 of
73 cells exceed that background and all by between 1.06 and 1.20 times (post hoc). On that corrected measure the missed cells are
indistinguishable from gene-free twins while the acquired families of truly resistant genomes stand out, so the absence of the class gene from
the sequenced DNA holds at protein level too. We report both predictions as failed, and we do not apply the reading rule we had fixed for the second
of them, which would have read the failure as evidence of distant variants, because the negative controls contradict it.

The protein screen sees only relatives of acquired genes, so we also tested the best-described mechanism that is not acquired (C49): loss
of function in the efflux regulators ramR, acrR, marR or soxR, or in the porins ompF, ompC or ompD, which between them act on the
beta-lactams, chloramphenicol and tetracycline. Rebuilding these loci and seven regulatory regions from the raw reads of the 46 Typhimurium
genomes of the internal read set, with a caller calibrated beforehand on three public genomes carrying an annotated ramR change (all three
recovered, one a codon off, and no false positive on a genome of the reference's serovar), we found no loss of function in any of the seven
genes in any of the 17 missed genomes or the 19 susceptible twins, and all four preregistered predictions held. A regulatory SNP in marO
occurred in 2 of 17 missed genomes and, three bases away, in 2 of 19 twins (post hoc). For five of the seven genes the standard catalogue
already screens for disruptions, so this is largely a cross-check, and the measure does not read expression.

## Internally, the missed genomes look like other strains

Lineage and specimen order indicate that the sequenced culture was often a different strain rather than the same strain after losing
an element; timing locates the problem in one batch. In an analysis on six drug classes including gentamicin, of 11 internal genomes
resistant to two or more classes without any resistance gene, a preregistered mixture model on core-genome SNP clusters placed
0.07 (95 percent interval 0.00 to 0.28) in resistant lineages, with valid controls; their ten nearest neighbours held 0.18 resistant genomes
on average, as for susceptible genomes (0.20) and unlike resistant ones (7.83; C15).

Those genomes are also closely related to each other, which we report because it admits a reading we had not tested (C47). Eleven of the 16
fall in one core-genome SNP cluster and nine in one finer cluster; against draws from the 2015-16 genomes that carry a resistant label,
where that cluster holds 19.2 percent, eleven or more in one cluster occurs with probability 0.001 in 200,000 permutations (post hoc, and
not blind: the cluster labels of these genomes had been printed in an earlier round). The concentration is sharper than the batch
concentration: among resistant-labelled 2015-16 genomes, 10 of 23 in that cluster are gene-free against 5 of 97 outside it
(one-sided p = 0.000017), while within the cluster the era contrast, 10 of 23 against 1 of 10 later, does not reach significance
(p = 0.066) on the ten later genomes available. A clade carrying a mechanism outside the catalogue would produce this pattern. Two things
argue against that reading without closing it. The cluster is the cohort's large susceptible lineage: 33 of its 411 genomes carry a
resistant label (8.0 percent, against 28.4 percent elsewhere) and 24 carry any resistance gene at all (5.8 percent, against 30.0 percent),
whereas a clade with a hidden mechanism should be enriched for resistant labels rather than depleted three and a half times over. And the reads of these
genomes contain no gene of the drug's class at any depth. The pattern instead fits this lineage being the pool a misattached genome is most
likely to come from, since it is the commonest gene-free lineage in the cohort. It does mean that the lineage result above and this
clustering are probably one fact seen twice rather than two independent lines of evidence, and we do not count them separately.

The external cohort does not show the same concentration, which is what we would expect if the internal clustering reflects one programme
and one serovar rather than a clade. Its 13 gene-free resistant genomes, 12 with a sequence type, span six serovars and seven types. Within
their own serovar, five of the 12 sit in a type holding under a tenth of that serovar's resistant genomes, three of them in a type with a
single resistant genome among 210 to 282; the rest sit in their serovar's commonest resistant type and say nothing either way. Drawing
resistant genomes of the same serovar at random reaches a median share this low with probability 0.011 (post hoc). A clade carrying a hidden
mechanism should place these genomes in resistance-associated lineages, and externally it does the opposite.

Fifteen of the 16 allele-free missed genomes are 2015 or 2016 isolates sequenced two to three years after collection (C16, Table 2).
Across the cohort, 15 of 416 retrospectively sequenced genomes were allele-free with a resistant label against 1 of 751 sequenced promptly,
while false alarms did not concentrate there (2 of 416 against 5 of 751; Figure 3). The direction was known before any prediction was
written, and the concentration is specific to that batch rather than to late sequencing in general; the lookup missed 29 of 413 resistant
cells (7.0 percent) in 2015 and 2016 against 9 of 508 (1.8 percent) in 2017 to 2022. Correctly called genomes of that batch showed no
sign of gradual plasmid loss in storage: none of 59 carried its resistance genes below single-copy depth, against 8 of 61 promptly sequenced genomes
(preregistered, though our predictions of more such genes in the retrospective batch failed in the opposite direction; post hoc
two-sided p 0.0061; C27), although batch, era and sequencing laboratory coincide.

One upstream event at a single submitting laboratory would produce all of these observations at once, so we tested the era effect inside
submitting regions, the finest unit the data record: NARMS groups state public health laboratories into ten regions (C45, Figure 7b). Stratifying the
921 resistant cells by region and keeping the seven regions with cells in both eras and at least one missed cell (326 early cells, 372 late,
all 38 missed cells), the Mantel-Haenszel odds ratio for the early era is 3.41 (95 percent interval 1.56 to 7.46, one-sided p = 0.0012;
preregistered, held), below the crude 4.19 as predicted, and in six of the seven regions the early rate is at least the late rate
(preregistered, held). Missed cells of the early era occur in six different regions rather than one; that spread is not a test, because an earlier round had already printed the per-region counts of the 16 allele-free genomes and our preregistration says so. A Breslow-Day test does not reject a
common odds ratio (chi-square 11.4 on 6 degrees of freedom, p = 0.077; preregistered, held), so the effect has a similar size everywhere,
as expected of a programme-wide change in how stored isolates were sequenced rather than of scattered local accidents. The 38 missed cells rest on 21 genomes, so cells of one
genome are not independent; counting each genome once instead gives a stronger estimate on a smaller denominator (odds ratio 6.8, 1.8 to
24.9, p = 0.0018, Breslow-Day p = 0.46), and a permutation test that shuffles the era label within each region puts the observed 18 early
genomes with a missed cell at p = 0.0012 in 200,000 draws (post hoc). Because a region
contains many laboratories, this excludes a single laboratory accounting for the whole effect, not laboratory error in general.

Nine of the 16 genomes fall in four runs of consecutive specimen numbers (post hoc), and a specimen within two numbers whose genotype
exactly matched the seven-drug phenotype was found for four of the 16, against 0.26 expected (p 0.0002; preregistered, but not counted as new
because two had been noticed before the prediction was written; for the other 14, post hoc, two against 0.25, p 0.021). One matched pair
shares all seven MIC values, and in two of the four the neighbour belongs to another lineage (C17, C18). The neighbour-match test on the external cohort did not
reach its preregistered threshold (3 of 28 against 1.13 expected, p 0.09). Internally, no allele-free genome had a cohort neighbour with a
false alarm on the same drug, as an exchange between two neighbouring cohort members would leave (preregistered, failed).

## Externally, genomes contradict their records

On 456 external assemblies described by 200,000 k-mers of the LT2 chromosome, so that shared plasmids could not pull resistant genomes
together, 8 of 11 allele-free resistant genomes in the four serovars where neighbourhoods separate lineages sat among susceptible strains,
and the mean number of resistant neighbours of all 13 (4.08) was lower than in matched resistant genomes in each of 1,000 draws
(preregistered; C26). Across all 2,518 external genomes, 26 records (1.0 percent) carried a genome far from every genome of their recorded
serovar or with fewer than half the sampled LT2 k-mers, and such records were seven times more common among genomes with a wrong call (5 of
83 against 21 of 2,435, p 0.0013; preregistered, not fully blind; the blind version without the allele-free genomes held at p 0.028;
C28). Seven-gene MLST reported by BV-BRC agreed: every resolvable flagged record had a sequence type dominated by another serovar (10 of 10;
4 of 2,377 unflagged records; C30), although MLST alone did not reproduce the association with wrong calls (preregistered, failed), because the relevant sequence
types, such as ST19 and ST869, belong to serovars outside the cohort. The two genomes tested among those below the k-mer threshold are
*Salmonella* subspecies IIIa (post hoc); our preregistered guess that they were *Escherichia coli* failed. Internally, a read-level check
found no sign that any of the 16 allele-free missed genomes belongs to another serovar, although the planned comparison (round FV)
failed as written because its resistant controls carried plasmids absent from the reference. In the external retrospective batch the concentration of allele-free genomes could not be separated
from the age of the isolates (C21).

## Genome offsets: a rotated batch, its recurrence and its limits

Mismatched records cluster in consecutive database numbers (30 pairs within ten numbers against 1.9 expected, post hoc, counted on a
post hoc set of 36 records flagged by a majority-of-neighbours rule rather than on the 26 above), 28 of those pairs
in one 2012 batch of retail meat isolates sequenced by the FDA arm of NARMS. A model in which each genome had slipped one position along
that batch predicted, before we opened them, that two records outside our cohort would carry Enteritidis genomes, and both did
(preregistered; each had about a 5 percent chance); a third prediction failed as written, because the genome it relied on is a
Typhimurium genome that our eight-serovar rule could only call Saintpaul. The run list then showed the whole pattern (post hoc; C29, Table 3, Figure 5): in 13
consecutive runs, the genome of each matched the serovar recorded for the next run, 13 of 13 when the last is compared with the first,
and its own record once; random reassignment of the same 13 genomes to the 13 runs never reproduced the pattern in 200,000
permutations (at most 11 matches; post hoc). Each of the eight runs checked sits under its own BioSample with the same serovar as BV-BRC, so the databases kept
the links they were given: either the libraries or the metadata sheet slipped one position, and public data cannot tell which. Two
checks that do not use serovar agree (preregistered): the deposited reads carry these genomes, which argues against an assembly mix-up at the database for the runs it can speak to (the measure separates subspecies IIIa from
subspecies enterica, so it is informative for three of the four runs we typed, out of the 13 in the batch), and the
record of strain N39849, whose results we had not examined, was resistant to ampicillin, amoxicillin clavulanate, ceftriaxone, cefoxitin,
sulfisoxazole and tetracycline and susceptible to chloramphenicol, exactly as the blaCMY-2, sul2 and tet(A) of the genome one run earlier
predict, while the record carrying that genome was susceptible to every drug tested (scored after correcting a script that read blank
phenotype fields as susceptible). Within the set, the offset accounts for three genomes with wrong calls and nine wrong cells, seven of
them false alarms.

Serovar conflicts do not always mean an offset (C32). In the same project, six nearby pairs had exchanged serovars (post hoc), but in the
four pairs whose records differ in susceptibility the genes followed each record's own results in 10 of 12 comparisons, so our
preregistered prediction that they would follow the partner failed; this is consistent with exchanged labels rather than genomes, and
none of the three cohort records among them carries a wrong call. Among our cohort's other mismatched records, the preregistered neighbour test did not detect a second rotation
(6 matches against 4.4 expected; C31).

Offsets do recur elsewhere (C33). A scan of the 24,002 *Salmonella* genomes with laboratory panels in BV-BRC (14,933 resolvable) recovered
the rotated set (11 of its 12 links), found 2.85 percent of resolvable records discordant with the serovar of their sequence type, a new three-record chain and 14 further
reciprocal pairs against 0.62 expected (preregistered; ten of the pairs in one project; the first scoring dropped sequence types stored as
bare numbers, which the independent recomputation exposed, and was redone). We chose candidates from the scan post hoc and tested
them (preregistered); two in a project of 2010 and 2011 behaved as genome offsets: the record next to the allele-free genome 590.12643 carries
a genome with sul1 and tet(B), which would explain the missed sulfisoxazole and tetracycline resistance of 590.12643, while its own record
tested susceptible to every drug tested (observed); and in the chain, the record that follows the false-alarm genome 590.12691 was resistant to sulfisoxazole and
tetracycline, as that genome's sul2 and tet(A) predict, although the chain's first record, resistant to three drugs with a gene-free genome, is not
explained by it. These two offsets would account for two missed and two false-alarm cells of our
cohort. In a third project (isolates collected 2014 to 2019), genes in ten candidate pairs fitted the partner's phenotype in 19 of 28
comparisons, and the five cells, in four pairs, where the two genomes' genes differed all fitted the partner, against our prediction of
label swaps. For the seven remaining allele-free external genomes with run
accessions, a neighbour carried matching genes in every case, but correctly called resistant genomes had a neighbour resistant to the same drugs
almost as often (18 of 26, post hoc), so that test does not separate offsets from batch structure, and a search within five runs for the other half of
an exchange found one weak candidate, as chance predicts (preregistered: at least one candidate, held; an excess over chance, failed).


Outside the external cohort the association between a discordant record and a wrong call is real but modest (C35, Figure 6a). Among 936
public records with laboratory panels for at least five of the seven drugs, 180 of them discordant and 756 matched-serovar controls, 22.2
percent of the discordant records carried at least one wrong call against 13.0 percent of the controls (rate ratio 1.71, odds ratio 1.92,
one-sided p = 0.0017); our preregistered bar was a twofold odds ratio and was not met. The association survives removing PRJNA292661,
PRJNA284276 and PRJNA817369, the three projects whose incidents are described above (odds ratio 1.75, p = 0.012; preregistered, held), but not
the further removal of PRJNA183848 (odds ratio 1.15, p = 0.35; post hoc). Because projects differ in era, laboratory and panel, we also
compared discordant with matched records inside each project (C44, Figure 7a). Across the nine strata with at least five records on each side, eight BioProjects and one group of records
BV-BRC files under no project, holding 169 discordant and 592 matched records, the Mantel-Haenszel odds ratio is 1.75 (95 percent interval 1.12 to 2.75, one-sided p = 0.0088; preregistered,
held), and it is below the crude 1.92 as we had predicted. The association is therefore not an artefact of comparing one project with another.
But it is not uniform: a Breslow-Day test rejects a common odds ratio (chi-square 24.2 on 8 degrees of freedom, p = 0.0021), and our
preregistered prediction of homogeneity failed. Per-project odds ratios run from 0, 0.56 and 0.63 up to 1.85, 11.0 and 23.0, the two highest
being PRJNA183848 and PRJNA284276, the two projects in which earlier rounds found a specific displaced genome. By the rule we set before
looking, a failed homogeneity test means the magnitude may not be reported as one pooled number. In public data the signal is therefore a
few incidents inside a few projects, not a diffuse background rate. Discordant records are 407 of the 13,080 resolvable records outside the cohort, or 3.11 percent, and at that prevalence a
rough attributable fraction puts their contribution to records carrying a wrong call at 2 to 3 percent, still computed
from the class-level gene rule of this round, which is cruder than the catalogue behind our own error rates. That fraction now has an
interval (C46, Figure 7c). Resampling the 936 records 20,000 times puts it at 0.6 to 3.8 percent when discordant records are taken as 2.85 percent of
the database, and the upper bound stays under 6 percent for all three prevalences we report (both preregistered, held). But records inside a
project are not independent, as the heterogeneity above shows, and resampling whole projects instead widens the interval to minus 0.2 to 5.4
percent, which **contains zero** (preregistered, held, at confidence 55). Both intervals hold the prevalence fixed, since it comes from a
census of the database rather than from this sample. The honest statement is therefore an estimate of 2 to 3 percent with an upper bound near
5 percent, and public data that cannot exclude no contribution at all once project structure is respected.

In the scan as a whole the discordance is not disappearing (C34): across collection years 2010 to 2022 we could detect no trend in either
direction, so a preregistered prediction of a decline failed, and in 2021 and 2022 the rate is 3.11 percent of 2,184 records
(preregistered, held). Rates differ widely between projects, from none of 328 to 6.25 percent of 432 among projects of at least 200
resolvable records, and higher in smaller ones (post hoc; Figure 6c). Supplementary Text S4 gives the year and project analyses in full.

What those records are is the more useful result (C37, Figure 6b). On discriminating cells, drugs where a record and a record within two run
accessions of it disagree, the genome of a discordant record fits its own record's result 478 times and the neighbour's 97: most discordant
records still predict their own phenotype, so their error is the serovar label, as in the exchanged pairs above. Controls fit themselves 3,133
times against 142 (preregistered, held), so the measurement has no baseline bias, and the displaced minority is four times commoner among
discordant records (16.9 against 4.3 percent of discriminating cells, odds ratio 4.48, p below 0.00001). Two preregistered predictions failed
here: that the discordant group as a whole would lean toward the neighbour, which it does not, and that the gap to controls would reach 15
points, where it reaches 12.5. Among the 112 discordant records with at least one discriminating cell against some neighbour, 12 fit
one neighbour on every discriminating cell they share with it, against 4 of 550 controls (odds ratio 16.4, p below 0.0001; post hoc). A
different rule, counting records all of whose discriminating cells fit a neighbour across every neighbour and which have at least two such
cells, gives 9 and 6; the two counts are not nested and neither is a subset of the other. Under the second rule the enrichment is carried by
genomes with no resistance gene at all, which fit any susceptible record: of the nine, seven are gene-free and all 52 of their fitting cells
have a susceptible neighbour. Requiring in addition that the genome carry a gene and that the matched neighbour be resistant on at least one
of those cells leaves 2 of 112 against 2 of 550 (odds ratio 5.0, p = 0.13; post hoc). Both were already among the nine. One is record 590.17313, an offset we had
identified in an earlier round; the other is record 590.16236 of PRJNA183848, the project we decline to call an incident. The filter
therefore recovered one known offset and one record of that project, and no case unknown to us. The public data support individual
displaced genomes, which public phenotypes corroborate one at a time, but not a population-level excess of them once positive evidence is
required. The errors differ in kind as well: among wrong calls, false alarms are 29.4 percent in discordant records against 8.9
percent in controls (odds ratio 4.28, p = 0.0001; preregistered, held; 15 of 180 records against 8 of 756 at record level, post hoc), the
direction expected when the sequenced culture carries genes the tested culture lacked, although missed calls remain the majority of the
discordant group's own errors.

The gene screen behind these counts agrees with an annotation we did not run (C36): on the 917 of these genomes that BV-BRC annotates,
its NDARO calls and ours agree on 3,666 of 3,668 class cells (99.95 percent; preregistered, held). Both pipelines read the same
assemblies, so this is concordance between two callers over four drug classes, not accuracy about the isolates. The two exceptions are one
sul1 gene interrupted at a contig boundary in two DT104 genomes (post hoc; Text S4).

The association replicates in a second project, though not blind on both sides (C39). PRJNA183847, the project with the next highest
discordance rate among those of at least 200 resolvable records, was screened in full after preregistering four predictions; an earlier
console had already shown that 7 of its 18 sampled discordant records carried a wrong call, so the first prediction was blind only for the
matched records. Discordant records there carry a wrong call in 9 of 21 against 53 of 328 matched records, 2.65 times as often (one-sided
p = 0.005; preregistered, held), and none of 100 matched-serovar
records fits a nearby record on every discriminating cell (preregistered, held); a post hoc count of 100 controls in PRJNA183848 gave the same
floor of none, so across the two projects the second step fired on none of 200 controls, one half preregistered and one half not. But it fires on only 2 of 21 discordant records here, against 8 of 27 there, below our
preregistered 15 percent, so the association replicates while the neighbour-fitting account of it does not: in this project most of the extra
wrong calls carried by discordant records remain unexplained.

The flag is not a proxy for gene content (C42). Discordant records carry fewer resistance genes than controls (9 of 180 with four or more
families against 131 of 756), and gene-rich genomes are more often wrong, so gene content masks the association rather than creating it:
adjusted for the number of families present, the flag's odds ratio rises from 1.92 to 2.17 (95 percent interval 1.41 to 3.34, p = 0.0004),
and it remains 1.78 (1.03 to 3.07, p = 0.039) when the number of resistances on the record is added as well (both preregistered, held). Gene
content is the stronger predictor (likelihood-ratio chi-square 38.7 against 11.7; preregistered, held), but the flag carries information
that gene content does not. The cleanest form of the displacement signal is a record that says resistant over a genome carrying no
resistance gene at all, and among gene-free genomes discordant records do this four times as often as controls, 17 of 76 against 13 of 253
(odds ratio 5.32, one-sided p = 3.0 by 10 to the minus 5; preregistered, held). Gene-free genomes therefore cut both ways: under a resistant
record they are the signal, while their agreement with a susceptible neighbour, shown above, is not. As before, both results survive
removing the three named projects (odds ratios 1.96 and 5.59) and weaken without significance once PRJNA183848 is also removed (1.33 and
2.67; post hoc).

One alternative reading can be narrowed, though not closed (C41). If the missed cells were caused by a mechanism our catalogue does not
contain, a broader annotation might see it. We therefore took BV-BRC's own CARD annotation of all 2,518 external genomes, 279,071 rows over
164 distinct elements, and asked for each drug whether any element is commoner in genomes that are resistant but carry no catalogue family
for that drug than in genomes that are susceptible and likewise carry none. Across 289 testable drug-element pairs not one passed a
Bonferroni threshold (preregistered, held), and in the ten largest rate differences no element is an acquired gene of the drug's own class
(preregistered, held). The smallest p value is a sulfonamide gene among tetracycline-resistant genomes (5 of 19 against 105 of 1,226,
p = 0.02 uncorrected), which we read as a cassette carried for other drugs rather than a tetracycline mechanism, though we did not test that reading (post hoc); the rest are intrinsic efflux pumps, regulators and
housekeeping proteins, carried by 52 to 100 percent of genomes in both groups, six of them by every resistant genome and about 96 percent of
susceptible ones. A broader catalogue run by someone else therefore offers no candidate, which does not
exclude a mechanism nobody has described.

## False alarms and what cannot be audited

Externally, false alarms dominate the residual: 71 of 125 wrong cells (C10, Table 1), 84.5 percent of them on a genome whose serovar and
allele set had never appeared in the archive. Narrowing the catalogue helps only where it is audited: dropping blaHERA for ceftriaxone
removes 23 external false alarms at no cost, while the narrowing chosen internally, carried outward, adds 17 wrong cells (C12); whether a
catalogue pair can be audited at all is set by how rare its carriers are (C11). In 66 of 77 screenable false-alarm cells the triggering gene
was present at single-copy depth, so the error lies on the phenotype side, in the catalogue entry, the biology of the gene or the tested
culture (C22, Figure 4); our preregistered prediction that at least 90 percent would be at single-copy depth failed. In three internal genomes the triggering genes sat
at 12 to 44 percent of single-copy depth (post hoc), and four of these cells were at trace level, which none of 190 randomly chosen correct
calls reached (C24); their reads showed no excess of DNA from another species, though the planned instrument check failed and contamination
is not excluded (C25).

## The intermediate policy is a hidden parameter

The two cohorts handle intermediate results in opposite ways, and scoring one cohort's catalogue under the other's policy moves the error
rate between 0.61 and 1.65 percent (C13).
