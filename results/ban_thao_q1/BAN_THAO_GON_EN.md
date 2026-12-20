# What remains after the gene catalogue: residual genotype-phenotype discordance in non-typhoidal *Salmonella* surveillance points to divergence between the sequenced and the tested culture

*Concise submission draft assembled from the `_GON_` section files; the full draft `BAN_THAO_DAY_DU_EN.md` becomes the Supplementary Methods and Extended Results.*

## Abstract

*Submission version, at most 250 words including headings; an extended summary keeping every number with its source follows below.*

**Objectives.** Genomic resistance prediction in non-typhoidal *Salmonella* agrees with phenotypic testing about 99 percent. We asked
whether the residual is biology, noise, or divergence between sequenced and tested cultures.

**Methods.** We analysed 1,167 Typhimurium genomes from US surveillance and 2,518 BV-BRC genomes of eight serovars, scored a cross-audited
gene lookup, screened the reads behind its wrong calls, and examined lineage, batch, specimen order and serovar. Rounds were preregistered.

**Results.** Discordant genotype twins differed by two or more doublings in 99.93 percent of pairs, far beyond one-step noise. Reads behind
74 of 86 screened missed cells lacked the drug's class genes. Fifteen of 16 gene-free missed genomes came from one batch sequenced years
after collection, and four sat beside a specimen whose genotype matched their phenotype against 0.26 expected, two of them noticed first. Records whose genome contradicted
their serovar were seven times commoner among genomes with wrong calls; in one batch the genomes of 13 consecutive runs each matched the next
run's record. In 936 other public records sampled case-control, discordant ones carried a wrong
call 1.71 times as often, their errors false alarms three times as often, though a project-level interval on their
contribution includes zero.

**Conclusions.** For part of missed resistance the sequenced culture differs from the tested one; our data do not apportion the rest. The
same signature appears in public records outside our cohorts, concentrated in particular projects. Programmes should check genome-inferred
serovar against records and report batch structure.

## Importance

Resistance prediction from genomes is replacing phenotypic testing in surveillance, and the small residual disagreement is the target of a
growing machine learning literature. Our results indicate that, for missed resistance, the residual is largely a property of the samples
rather than of the bacteria: the genes are absent from the sequenced DNA, and for some of those genomes the lineage and neighbour evidence points to a different strain. This changes how concordance
should be reported, how retrospective sequencing should be quality controlled, and what models trained on surveillance phenotypes can
legitimately learn.

## Introduction

Whole-genome sequencing now underpins antimicrobial resistance surveillance of non-typhoidal *Salmonella*. In the United States, the
National Antimicrobial Resistance Monitoring System sequences isolates and predicts resistance from acquired genes and point mutations, and
agreement with broth microdilution is about 99 percent [1, 2]. The remaining one percent is usually described as unknown mechanisms,
low-level expression or technical error, and laboratory guidance treats each discordant result as a case to be resolved by repeating both
tests [1, 3]. Part of it is not even a property of the isolate: given identical sequence data, different laboratories and pipelines return
different resistance calls [4]. In parallel, a growing literature trains machine learning models on genomes and phenotypes in the hope of closing that gap.

Whether the gap can be closed depends on what it is made of. If the residual is biology the catalogue does not yet describe, better models
should recover it. If it is measurement noise around the breakpoint, it sets a floor that no genotypic method can pass. If it is divergence
between the culture that was sequenced and the culture that was tested, the genome holds no information about the phenotype at all. These
alternatives make different predictions about the MICs of discordant isolates, about what their raw reads contain, about their lineage,
and about when and in what order they were processed, and surveillance data allow each prediction to be checked.

Here we dissect the residual in 1,167 *Salmonella* Typhimurium genomes from United States surveillance and 2,518 genomes of eight serovars
from a public resistance database. We find no learned model that improves on a gene lookup, that the residual is not measurement noise,
that missed resistance corresponds to genes absent from the sequenced DNA, and that for some of those genomes the lineage and neighbour
evidence points to a different strain; we also describe, post hoc, a batch in which genomes and records are offset by one run, and how such
offsets differ from harmless label errors. Analysis rounds were preregistered; exceptions and
post hoc results are labelled where they occur, and the full record of predictions, including 230 failures in 734 real tests, is in the
supplement.

## Methods

### Cohorts and labels

The internal cohort comprises 1,167 *Salmonella enterica* serovar Typhimurium genomes from the CDC NARMS human isolate programme
(2015 to 2022), each with broth microdilution MICs and NARMS interpretations for ampicillin, amoxicillin clavulanate, ceftriaxone,
chloramphenicol, sulfisoxazole, cefoxitin and tetracycline; intermediate interpretations (91 cells) were excluded. Panel composition,
testing and interpretation follow the published NARMS protocols [5]. In this programme state
laboratories sequence the isolate and CDC tests it, then matches the two records. The external cohort comprises 2,518 genomes of eight
serovars from BV-BRC with laboratory phenotypes, intermediate merged into resistant.

### Gene lookup, audit and genotype twins

AMRFinderPlus calls were collapsed into 30 gene families, and a family-by-drug catalogue was audited on the other cohort before scoring,
so that no catalogue was evaluated on the data that shaped it. Two genomes are genotype twins when they share serovar and exactly the same
set of acquired alleles; distances between MICs were counted on a ladder of all observed values, including intermediate ones, and are lower
bounds because NARMS MICs are censored.

### Read-level screen

Raw Illumina reads were linked through BioSamples to the European Nucleotide Archive and streamed without storage (first 800,000 R1
reads). Canonical 31-mers of each read were matched against all beta-lactam, phenicol, sulfonamide and tetracycline genes of the NCBI
AMRFinderPlus database (version 2026-10-29.1) and the single-copy genes mdsA and mdsB; a read supported a gene family when 15 of its 70
k-mers matched, and depth was expressed relative to mdsA and mdsB. A drug-class gene was present at relative depth 0.2 or more with at least
10 reads and a trace at 0.01 to 0.2 with at least 3. We screened every missed and false-alarm cell with reads, correctly called and
susceptible controls, 190 randomly chosen correct calls as background, and 80 further internal genomes, pooled with the 40 internal background genomes and split by sequencing delay; reads
sharing fewer than 7 of their 70 k-mers with the LT2 reference were counted as foreign. Genes in assemblies outside our cohort were found by
tiling contigs into 100-base windows (step 5) scored with the same screen.

A protein-level repeat of the same screen translated each read in six frames and counted amino-acid 7-mers against the same four classes,
a read supporting a family at four or more matches in one frame and a family counted present at 15 supporting reads, with mdsA and mdsB
again as the single-copy anchor and a floor of 50 anchor reads per run; the four-match threshold was fixed in advance on 600,000 random
reads. Because four families register in nearly every genome, we also compared each family with its own highest count across the 32
gene-free susceptible twins (post hoc).

The chromosomal locus screen rebuilt seven efflux-regulator and porin genes and seven regulatory regions of LT2 from the first 600,000 R1
records of each run, placing reads by 21-mers unique in LT2. A loss of function was a frameshift or break point inside the coding sequence
supported by at least five reads and a fifth of local depth, a premature stop before 90 percent of the protein, or a lost start codon, in
genes reaching median depth 10 over 90 percent of their length; all thresholds were fixed after calibration on three public genomes with an
annotated ramR change and before any cohort run was opened.

Internal lineages used for the clustering of allele-free missed genomes are the same core-SNP clusters described above. Their concentration
was tested by drawing, 200,000 times, sets of the same size from the resistant-labelled genomes of 2015 and 2016 and recording the largest
cluster; two-by-two comparisons of lineage and era used a hand-written one-sided Fisher exact test.

### Lineage, batch and order

Internal lineages were clusters built by average linkage on a 126,087-position core-SNP alignment of the cohort, not NCBI SNP clusters, and the share of allele-free resistant genomes resembling resistant lineages was
estimated with a two-component mixture validated on control draws. Externally, assemblies were described by the presence of 200,000
k-mers sampled from the LT2 chromosome, and resistant genomes were counted among each genome's ten nearest neighbours. A genome was
retrospective when its sequencing record came two or more years after collection. Specimen order used NARMS specimen numbers internally;
for each allele-free missed genome we asked whether a specimen within two numbers carried a genotype matching its seven-drug phenotype,
against random placement among gene-free genomes of the same year.

### Records whose genome contradicts them

A record was mismatched when its genome lay more than 0.05 (share of differing k-mers) from every genome of its recorded serovar or held
fewer than 100,000 of the 200,000 k-mers (preregistered); a post hoc variant used the serovar holding the majority of its ten nearest
genomes. Sequence types reported by BV-BRC served as an independent check, a type being assigned the serovar held by most other genomes of
that type. For the rotation, BV-BRC records around the cluster and the ENA run list of the project were retrieved, genomes outside the
cohort were profiled, and each genome was compared with the recorded serovar of its own and the next run; raw reads of four runs and
laboratory MICs of records outside the cohort (CLSI breakpoints, intermediate counted as resistant) tested it without serovar. Neighbour
matches elsewhere were scored against the serovar mix of the surrounding 25 runs and calibrated on random records that were not
mismatched. The database scan covered every BV-BRC *Salmonella* genome with a laboratory panel, a run accession, a recorded serovar and a
sequence type, ordered by run accession; it counted discordant records, chains of three or more neighbours in which each genome matched the
next record's serovar, and reciprocal pairs within five positions, against shuffled genome types. Candidates were tested by asking whether
each genome's genes fitted its own record's phenotype or a neighbour's.

To ask whether discordant records carry more wrong calls outside the external cohort, every resolvable record of the scan that was not in that
cohort was taken, all 407 discordant ones and 2,400 matched-serovar controls drawn at random (two draws with fixed seeds, the second added
before any comparison because few records carry a full panel). A record entered the comparison when BV-BRC held an assembly for it and a
laboratory phenotype for at least five of the seven drugs. Genes were called from the assembly by a faster screen: for each allele of the
four relevant classes in the AMRFinderPlus reference catalogue, the share of its canonical 31-mers present in the assembly, a family counted
present when its best allele reached half. On the 76 genomes already screened with the 100-base window rule the two screens agreed on all
380 class cells at thresholds 0.3 and 0.5, and on 379 of 380 at 0.7 and 0.9, the exception being one beta-lactam call the window rule made and
the k-mer rule did not. The 380 cells are five per genome: the four classes and, within beta-lactams, the AmpC subgroup that carries the
rule's cephalosporin calls. Class rules, breakpoints and the intermediate policy were those used above, and a wrong call was
a drug where the gene rule and the phenotype disagreed. Year, project and isolation-source analyses used the same scan: a logistic trend on
collection year, a permutation of discordance labels across records for project clustering, and a one-sided Fisher test for the source
field. As an external check of the gene screen, BV-BRC's own specialty-gene annotation was retrieved for these genomes and restricted to its
NDARO rows, the acquired-gene set comparable with ours; its CARD and PATRIC rows cover the broad resistome and were excluded. Classes were
read from the product text, and a genome counted as annotated when any resistance row was returned, so that no NDARO row means no acquired
gene rather than no annotation.

### Preregistration and recomputation

Every analysis round was preregistered with numbered predictions, confidences, a reading rule and an emptiness rule before its data were
examined; four amendments were saved after a download had started but before any outcome was examined. Predictions are reported as passed,
failed, not a test, or withdrawn where a round's target was later found unsound; across all rounds 230 of 734 real tests failed. An independent script using different code paths recomputed most
reported numbers (1,365 checks, no mismatch), and it exposed one scoring error, which we corrected and report. A separate check confirms
that each of the 493 numbers in the main text above appears in a machine-written console, a results table, or a parameter of the measuring
code; that establishes provenance, not that a number is attached to the right claim, which is what the manuscript audits tested.

## Results

### No learned model improves on the gene lookup

A lookup of 30 acquired resistance gene families, with the catalogue audited on the other cohort, misclassified 49 of 8,078 labelled
cells in the internal cohort (0.61 percent) and 125 of 12,071 in the external cohort (1.04 percent; Table 1; C2). Learned models did not
add to it (C1): a graph network retrained on the same genomes, scored at the lookup's calling budget on five drugs in 234 test genomes,
selected the same genomes as the lookup to within one or two, and among external genomes the lookup called susceptible, a logistic
regression on the same gene families, trained on the internal cohort, ranked the 41 resistant cells of three
drugs no better than chance (ROC area 0.481) and recovered none of them.

### The residual is not measurement noise

Genomes with identical resistance genotypes that disagree in phenotype do not sit one dilution apart (C3). Of 29,906 discordant internal
pairs sharing serovar and exact allele set, 0.14 percent were adjacent on the observed MIC grid (0.40 percent of 2,970 external pairs), and
99.93 percent differed by two or more doublings, where a model of one-step reading error at 2.5 to 15 percent per direction produces
2.6 to 17.6 percent (Figure 1). The pairs rest on 42 minority-side genomes, and for 34 of them even the nearest opposite-label twin is two
or more doublings away, against fewer than one expected (0.35 at p = 0.15); all eight exceptions are sulfisoxazole, where 8 of 10 such
genomes have a twin within one doubling (post hoc). Where genuine one-step noise exists, it is confined to the intermediate band, which holds 50.8 percent of
three-class discordance in 0.78 percent of pairs on the four drugs with intermediate results (preregistered; C4). On the two drugs whose
scale resolves resistant values, nine of ten missed cells sit at the top of the scale (C19, descriptive).

### The sequenced DNA lacks the resistance genes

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

### Internally, the missed genomes look like other strains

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

### Externally, genomes contradict their records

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

### Genome offsets: a rotated batch, its recurrence and its limits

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

### False alarms and what cannot be audited

Externally, false alarms dominate the residual: 71 of 125 wrong cells (C10, Table 1), 84.5 percent of them on a genome whose serovar and
allele set had never appeared in the archive. Narrowing the catalogue helps only where it is audited: dropping blaHERA for ceftriaxone
removes 23 external false alarms at no cost, while the narrowing chosen internally, carried outward, adds 17 wrong cells (C12); whether a
catalogue pair can be audited at all is set by how rare its carriers are (C11). In 66 of 77 screenable false-alarm cells the triggering gene
was present at single-copy depth, so the error lies on the phenotype side, in the catalogue entry, the biology of the gene or the tested
culture (C22, Figure 4); our preregistered prediction that at least 90 percent would be at single-copy depth failed. In three internal genomes the triggering genes sat
at 12 to 44 percent of single-copy depth (post hoc), and four of these cells were at trace level, which none of 190 randomly chosen correct
calls reached (C24); their reads showed no excess of DNA from another species, though the planned instrument check failed and contamination
is not excluded (C25).

### The intermediate policy is a hidden parameter

The two cohorts handle intermediate results in opposite ways, and scoring one cohort's catalogue under the other's policy moves the error
rate between 0.61 and 1.65 percent (C13).

## Discussion

For missed resistance, the residual discordance in *Salmonella* surveillance is mostly not a property of the bacteria's genomes.
Discordant isolates with identical resistance genotypes differ by two or more doublings, which test noise would rarely produce; in 74 of 86
screened missed cells no gene of the drug's class is present in the reads; and internally the genomes carry the marks of a sample that is not
the one tested, through susceptible lineages, a retrospectively sequenced batch and neighbouring specimens whose genotype matches the
phenotype; externally, records whose genome contradicts their serovar carry wrong calls of both kinds, most of them false alarms. Each line of evidence alone admits other readings,
including a mechanism outside the reference database; together they are best explained by a sequenced culture that was not the tested one.
In one external batch the divergence can be traced to single runs (post hoc), with the raw reads and the susceptibility results agreeing
and a one-position model having predicted two genomes in advance, and similar offsets recur in other projects, where two of them would
account for two missed and two false-alarm cells of our cohort.

The idea is not new. The original NARMS validation repeated sequencing and susceptibility testing for every discordant isolate [1],
laboratory guidance lists plasmid loss and mixed cultures among the causes of discordance [3], and the isolate-level NARMS download carries
a column for isolates that lost resistance on retest. What has been missing is a measurement of how much of the residual this explains and
of what it looks like in data. The two-step gap, the absence of genes from the reads, the lineage, the batch, the specimen order and the
genome-record checks are each simple to compute and together give a signature that does not require the original cultures.

Three consequences follow. Published concordance probably understates agreement in the bacteria themselves: internally the lookup missed
7.0 percent of resistant cells in the 2015 and 2016 isolates, nearly all sequenced retrospectively, and 1.8 percent in 2017 to 2022. Machine learning
studies that train or evaluate on surveillance phenotypes should expect the hardest cases not to be learnable from the genome. And
programmes should check identity before using a genome and a phenotype as a pair: an in silico serovar or sequence type compared with the
record costs nothing once the genome exists and contradicts the record in 12 of the 13 runs of the offset batch. The same check also
flags label errors that do no harm to resistance prediction, and in public data those are the common case: across 575 discriminating cells the
genome of a flagged record fits its own phenotype 478 times and a neighbour's 97. A programme that stops at the flag will therefore spend most
of its effort on records that predict resistance correctly. A second step costs nothing once the first has run: classify each flagged record
by whether its genes fit its own phenotype or a neighbour's, which separates the two wherever neighbouring records differ. It is a filter, and a
blunt one: of the 112 flagged records with at least one discriminating cell against a neighbour, 12 fit one neighbour on all the cells they share
with it against 4 of 550 controls. A different rule, every discriminating cell against every neighbour and at least two of them, selects nine records,
neither set containing the other, and seven of those nine have genomes carrying no resistance gene at all, which fit any susceptible
record.
Requiring the genome to carry a gene and the matched neighbour to be resistant leaves two flagged records and two controls, so the step
identifies individual cases worth checking rather than a measurable excess, and it leaves 68 flagged records untestable for want of a
differing neighbour.

False alarms have a different anatomy. Most carry the triggering gene at single-copy depth on genotypes without precedent in the archive,
which is exactly where audits that rely on precedent go blind; catalogue narrowing helps only where it is audited on the population it is
applied to, so programmes should state for each catalogue entry whether it was audited. A minority, in three internal genomes, carry their
genes well below single-copy depth (post hoc), consistent with a plasmid in part of the sequenced culture or with a second strain; flagging genes called at trace depth would
catch four of their seven cells without flagging any correct call we sampled. Finally, the policy for intermediate results must accompany any error rate,
since it alone moves the rate between 0.61 and 1.65 percent.

How much does this explain? Discordant records are 3.11 percent of the resolvable public records outside our cohort and carry a wrong call
1.71 times as often as matched-serovar controls, which puts their contribution to records with a wrong call at about 2 to 3 percent, a rough
figure with no interval and computed from a cruder gene rule than the one behind our own error rates. The association is real and points the
way we expected; it is not where most of the residual lives, and it is not evenly spread. Outside the three projects whose incidents we
describe, the association survives only while PRJNA183848 is in the data, and that project holds five of the nine records whose genes fit a
neighbour's phenotype on every discriminating cell, although seven of those nine have genomes with no resistance gene at all, which fit any
susceptible record. Our preregistered tests of that project all failed, so by the rule we set we do not call
it an incident. Comparing discordant with matched records inside each project leaves the association standing (Mantel-Haenszel odds ratio
1.75, p = 0.009), so it is not made by differences between projects; but the same analysis rejects a common magnitude across projects
(Breslow-Day p = 0.002, per-project odds ratios from 0 to 23), so what the public data support is a few incidents inside a few projects
rather than a diffuse
background. The check is not
flagging noise everywhere: among projects of at least 200 records it returns none of 328 and 4 of 1,916 at one end and 6.25 percent at the
other, so it has a low floor, and we could detect no fall across collection years. The practical reading is that the check is cheap, that where
it fires it fires in clusters, and that a programme's own rate is the number that matters, because the spread between projects is far wider
than any average over them.

## Limitations

The internal cohort is a single serovar from one programme, and much of the mechanism evidence comes from it; the external lineage result
rests on 11 genomes in four serovars, and the external batch effect could not be separated from isolate age. The internal era effect holds
within submitting regions with a homogeneous size, which excludes one laboratory accounting for all of it, but a region groups many
laboratories, so laboratory error itself is not excluded, and the data carry no laboratory or sequencing-run identifier. A further confounder emerged post hoc and we report it against ourselves: the allele-free
missed genomes are also concentrated in one core-genome lineage, more sharply than in one era, and within that lineage the era contrast does
not reach significance on the genomes available, so a clade carrying a mechanism our
catalogue does not hold remains a live alternative for the internal cohort; it is argued against by that lineage being comparatively
susceptible and by the absence of any class gene from the reads, but it is not excluded, and the lineage and nearest-neighbour results are
one observation rather than two. The read-level screen covered
86 of 92 missed cells; absence of every known gene fits plasmid loss, a mix-up of cultures and a mechanism outside the reference database,
and our data cannot assign each genome to one of these. Our storage test measures gene depth in correctly called genomes, so it constrains
gradual or partial plasmid loss and cannot exclude complete loss, which leaves no depth signature; the lineage and neighbour
analyses favour other strains for some genomes but not for all. Discordant twin pairs share genomes, and for sulfisoxazole 8 of 10
minority-side genomes have a twin within one doubling. Foreign-read counts argue against contamination by another species without
excluding it, and cannot detect a second *Salmonella* strain. For the offsets, public data cannot tell whether libraries or metadata moved,
no laboratory has confirmed any of them, and of the 13 external allele-free genomes two would be explained by offsets while 11 remain
unexplained (four lacked run accessions in BV-BRC). Sixteen preregistered predictions in the public-database and read-level rounds failed; Supplementary Text S4 lists them, and each one bounds a
claim made above. Four preregistration amendments were
saved after a download had started but before any outcome was examined, one round, on storage (C27), was scored once on an interim subset after a machine
interruption, with the same direction in the final result, and six coding errors are disclosed, with the faulty console kept beside the corrected one wherever the error had
produced a scored console: one scoring error found by the
independent recomputation, a negated boolean column that inflated two denominators, genome keys read as floating point, a database
filter whose value needed quotes and silently returned nothing, blank phenotype fields read as susceptible, and a set of marker genes not
matched to the drug class. Two of the six changed a preregistered outcome, both from failed to held: predictions GC1 and GS4; the clock times written inside the later
preregistrations are estimates, and file creation times are the record. NARMS MICs are censored, limiting the analysis of where missed cells
sit on the scale, and the CDC flag for resistance lost on retest could not be joined because the public copy requires a login.

## Data and code availability

All genomes are public: internal genomes under the NCBI BioSample accessions listed in the supplement (NARMS isolate data from NARMS Now),
external genomes under their BV-BRC identifiers, and raw reads under the ENA run accessions listed in `results/doc_tho_20261222`, `doc_tho_20261224`,
`doc_tho_20261225`, `doc_tho_20261226`, `lech_ban_ghi_20261228`, `lech_mot_20261229`, `xoay_20261230`, `quet_du_an_20261231`, `trao_20270101` and
`lang_gieng_kh_20270102`; external assemblies were read from the public BV-BRC API. The read screen uses the NCBI AMRFinderPlus reference database version 2026-10-29.1. All analysis code,
preregistration files, consoles and the independent recomputation script are in the project repository.

## References

1. McDermott PF, Tyson GH, Kabera C, Chen Y, Li C, Folster JP, Ayers SL, Lam C, Tate HP, Zhao S. Whole-genome sequencing for detecting
   antimicrobial resistance in nontyphoidal *Salmonella*. *Antimicrob Agents Chemother* 2016;60:5515-5520. doi:10.1128/AAC.01030-16.
   PMID:27381390
2. Neuert S, Nair S, Day MR, Doumith M, Ashton PM, Mellor KC, Jenkins C, Hopkins KL, Woodford N, de Pinna E, Godbole G, Dallman TJ.
   Prediction of phenotypic antimicrobial resistance profiles from whole genome sequences of non-typhoidal *Salmonella enterica*.
   *Front Microbiol* 2018;9:592. doi:10.3389/fmicb.2018.00592. PMID:29636749
3. Yee R, Dien Bard J, Simner PJ. The genotype-to-phenotype dilemma: how should laboratories approach discordant susceptibility results?
   *J Clin Microbiol* 2021;59:e00138-20. doi:10.1128/JCM.00138-20. PMID:33441396
4. Doyle RM, O'Sullivan DM, Aller SD, Bruchmann S, Clark T, Coello Pelegrin A, Cormican M, Diez Benavente E, Ellington MJ, McGrath E,
   Motro Y, Phuong Thuy Nguyen T, Phelan J, Shaw LP, Stabler RA, van Belkum A, van Dorp L, Woodford N, Moran-Gilad J, Huggett JF,
   Harris KA. Discordant bioinformatic predictions of antimicrobial resistance from whole-genome sequencing data of bacterial isolates:
   an inter-laboratory study. *Microb Genom* 2020;6:e000335. doi:10.1099/mgen.0.000335. PMID:32048983
5. NARMS methods documentation (FDA) and NARMS technical workshop transcript; NARMS Now isolate-level data dictionary.

References 1 to 4 were taken from their PubMed records on 13/12/2026 (real clock), fetched through the NCBI E-utilities interface: author
lists, titles, journal, year, volume, pages or article number, DOI and PMID are as that record gives them, and each DOI was confirmed by
searching PubMed for the DOI we already held and recovering the same record. Publisher pages returned HTTP 403 to an automated fetch, so
the journal pages themselves were not read; anyone preparing the final submission should confirm the four entries against the journal
pages in a browser, in particular the page range of reference 1, which PubMed gives as 5515-20.

## Figures and tables

Figures are drawn by `code/gr1_era/hinh_ban_thao.py` (run with the Anaconda interpreter, which has matplotlib); each figure has a data
table with the same name (`hinh_1_data.csv` and so on) so every plotted value can be checked.

**Figure 1. Discordant genotype twins are too far apart to be measurement noise.** Share of discordant pairs of internal genomes with the
same serovar and the same acquired allele set whose MICs differ by two or more doublings. Blue: both cells carry a resistant or susceptible
label (29,906 pairs). Green: one cell of the pair is intermediate, by drug. Orange: expected share if both genomes had the same true MIC
and each measurement were off by one doubling with probability p in each direction. Source: `mo_hinh_nhieu_console.txt`.

**Figure 2. The resistance gene is absent from the sequenced DNA of missed cells, and present, sometimes sub-clonally, in false alarms.** Each dot is one cell (genome and drug). Vertical axis:
read depth of the most abundant gene of the drug's class in the NCBI reference database, relative to the single-copy genes mdsA and mdsB;
cells with no supporting read are drawn in the grey band. Missed cells: resistant label, rule calls susceptible (all 38 internal; the 21
external cells in allele-free genomes). Correct calls: resistant label, rule calls resistant (the 19 positive controls of the first screen
and 190 cells chosen at random in 60 further genomes). Negative controls: susceptible genotype twins of missed genomes. The four internal
missed cells with a gene are amoxicillin clavulanate with blaCARB-2 at or above single-copy depth, which the catalogue does not list for
that drug; two internal negative controls are twins of two of those genomes and carry the same gene. False alarms: resistant call,
susceptible label. For correct calls drawn at random and for false alarms the vertical axis is the depth of the gene that triggered the
call. Sources: `results/doc_tho_20261222/fg_moi_o.csv`, `fl_moi_o.csv`, `results/doc_tho_20261224/fo_moi_o.csv`,
`results/doc_tho_20261225/fq_moi_o.csv`.

**Figure 3. Batch concentration of allele-free resistant genomes is specific internally and confounded externally.** Share of genomes that
carry no acquired resistance allele yet have a resistant label on at least one primary drug, and share of genomes with at least one
false-alarm cell, by whether the genome was sequenced two or more years after collection (BioSample registration internally; earliest public
read run, or assembly date, externally). The same definitions are used in both cohorts (internal: 416 retrospective and 751 prompt genomes;
external: 1,530 and 782). Externally, 86 percent of retrospective genomes were collected before 2015 (`part_fn_hau_nghiem_console.txt`), so
sequencing delay and isolate age cannot be separated there. Sources: `results/doc_tho_20261224/part_theo_lo_console.txt`, `results/gr1_era_20261223/part_fm_fn_console.txt`,
`part_fn_hau_nghiem_console.txt`.

**Table 2. The 21 internal genomes with a missed cell.** Group A carries no gene family of the catalogue for any drug; group B lacks only
the gene for the missed drug. Delay: years from collection to BioSample registration. Run: four runs of consecutive specimen numbers.
Neighbour: a specimen within two numbers whose genotype matches the seven-drug phenotype exactly (round AR). Reads: missed cells with a gene
of the drug's class in the raw reads. Source: `results/gr1_era_20261223/bang_21_bo_gen.csv`.

| group | specimen | year | delay | run | missed drugs | phenotype | neighbour match | reads: cells with gene |
|---|---|---|---|---|---|---|---|---|
| A | 2015AM-0169 | 2015 | 2 | C1 | AMP TET | AST |  | 0 of 2 |
| A | 2015AM-0170 | 2015 | 2 | C1 | AMP TET | AT |  | 0 of 2 |
| A | 2015AM-0171 | 2015 | 2 | C1 | AMP TET | AST |  | 0 of 2 |
| A | 2015AM-0361 | 2015 | 2 | C2 | FIS | SSu |  | 0 of 1 |
| A | 2015AM-0362 | 2015 | 2 | C2 | TET | T |  | 0 of 1 |
| A | 2015AM-1935 | 2015 | 2 |  | AMP | ASGen |  | 0 of 1 |
| A | 2015AM-2808 | 2015 | 2 |  | FIS TET | SSuT |  | 0 of 2 |
| A | 2015AM-3013 | 2015 | 2 |  | AMP CHL FIS TET | ACSSuT | 2015AM-3012 | 0 of 4 |
| A | 2015AM-3278 | 2015 | 2 |  | AMP FIS TET | ASSuT |  | 0 of 3 |
| A | 2015AM-3339 | 2015 | 2 |  | AMP | A |  | 0 of 1 |
| A | 2015AM-3587 | 2015 | 2 |  | AMP FIS | ASu |  | 0 of 2 |
| A | 2016AM-1392 | 2016 | 3 | C3 | AMP | AS |  | 0 of 1 |
| A | 2016AM-1393 | 2016 | 3 | C3 | FIS TET | SSuT |  | 0 of 2 |
| A | 2016AM-2416 | 2016 | 3 | C4 | AMP | A | 2016AM-2415 | 0 of 1 |
| A | 2016AM-2417 | 2016 | 3 | C4 | AMP | A | 2016AM-2415 | 0 of 1 |
| A | 2019AM-3554 | 2019 | 0 |  | AMP AUG AXO CHL FIS FOX TET | ACSSuTAuCxFox | 2019AM-3555 | 0 of 7 |
| B | 2015AM-0658 | 2015 | 2 |  | AUG | ACSSuTAu |  | 1 of 1 |
| B | 2016AM-2553 | 2016 | 0 |  | AUG | ASuAu |  | 1 of 1 |
| B | 2016AM-3908 | 2016 | 3 |  | CHL | ACSSuTAuCxFox |  | 0 of 1 |
| B | 2017AM-2318 | 2017 | 0 |  | AUG | ACSSuAuCxFoxCot |  | 1 of 1 |
| B | 2018AM-2717 | 2018 | 0 |  | AUG | ACSSuTAu |  | 1 of 1 |

**Table 3. Thirteen consecutive runs whose genomes match the serovar recorded for the next run.** Runs of BioProject PRJNA292661 (FDA arm of NARMS, 2012 retail
meat isolates) in run order. Recorded: serovar in the BV-BRC record, identical in the eight BioSamples checked. Genome: type of the assembled genome from its seven-gene
sequence type and chromosomal k-mer profile (IIIa: subspecies *arizonae* by ST869; the one genome of the set tested against the RSK2980 reference, under run SRR3664707, holds 0.80 of its k-mers). Each genome matches the
recorded serovar of the next run, and the last matches the first (13 of 13); it matches its own record once (run 7). Wrong cells: cells
where the gene lookup disagrees with the recorded phenotype (records outside the cohort were not scored). FW1 and FW2 were predicted before
the records were opened. The laboratory MICs of the record of strain N39849 (ampicillin above 32, amoxicillin clavulanate above 32,
ceftriaxone 16, cefoxitin above 32, sulfisoxazole above 256, tetracycline above 32, chloramphenicol 4) match the blaCMY-2, sul2 and tet(A)
of the genome under run SRR3664704, whose own record tested susceptible to every drug tested. Sources: `results/lech_mot_20261229/fw_ena_du_an_console.txt`, `part_fw_hau_nghiem_console.txt`, `part_fw_fz_console.txt`, `verify_console.txt`;
`results/doc_tho_20261224/giai_phau_moi_o_sai.csv`; `results/xoay_20261230/part_gc_console.txt`.

| run | strain | BV-BRC record | recorded | genome (ST) | next run recorded | wrong cells |
|---|---|---|---|---|---|---|
| SRR3664702 | CVM N39589 | 28901.8768 | Infantis | IIIa (869) | IIIa 18:z4,z23:- | 0 |
| SRR3664703 | CVM N39847 | 590.12892 | IIIa 18:z4,z23:- | Heidelberg (15) | Heidelberg | not scored |
| SRR3664704 | CVM N39848 | 590.12893 | Heidelberg | Typhimurium (19) | Typhimurium var. 5- | 5 false alarms |
| SRR3664705 | CVM N39849 | 590.12894 | Typhimurium var. 5- | Enteritidis (11), FW1 | Enteritidis | not scored |
| SRR3664706 | CVM N39850 | 590.12895 | Enteritidis | Heidelberg (15) | Heidelberg | 0 |
| SRR3664707 | CVM N39851 | 590.12896 | Heidelberg | IIIa (869) | IIIa 18:z4,z23:- | 0 |
| SRR3664708 | CVM N39852 | 590.12897 | IIIa 18:z4,z23:- | IIIa (869) | IIIa 18:z4,z23:- | not scored |
| SRR3664709 | CVM N39853 | 590.12898 | IIIa 18:z4,z23:- | Enteritidis (11), FW2 | Enteritidis | not scored |
| SRR3664710 | CVM N39854 | 590.12899 | Enteritidis | Saintpaul (27) | Saintpaul | 2 false alarms |
| SRR3664711 | CVM N39855 | 590.12900 | Saintpaul | Enteritidis (1973) | Enteritidis | 2 misses |
| SRR3664712 | CVM N39856 | 590.12901 | Enteritidis | Kentucky (152) | Kentucky | 0 |
| SRR3664713 | CVM N39857 | 590.12902 | Kentucky | Heidelberg (15) | Heidelberg | 0 |
| SRR3664714 | CVM N39858 | 590.12903 | Heidelberg | Infantis (32) | Infantis (first run) | 0 |

**Table 1. The two cohorts and the errors of the gene lookup (static scoring, catalogue audited on the other cohort).** Source:
`results/ban_thao_q1/bang_1.csv` (`code/gr1_era/part_bang1.py`).

| | Internal | External |
|---|---|---|
| Genomes | 1,167 | 2,518 |
| Serovars | Typhimurium | Anatum 349, Newport 347, Heidelberg 343, Enteritidis 341, Saintpaul 338, Infantis 331, Kentucky 250, Montevideo 219 |
| Collection years | 2015 to 2022 | 1949 to 2024 |
| Primary drugs | 7 | 7 |
| Labelled cells | 8,078 | 12,071 |
| Resistant cells | 921 | 2,143 |
| Genomes without any acquired resistance allele | 915 | 984 |
| Missed cells (rule susceptible, label resistant) | 38 | 54 |
| False-alarm cells (rule resistant, label susceptible) | 11 | 71 |
| Wrong cells, share of labelled cells | 49, 0.61 percent | 125, 1.04 percent |
| Intermediate results | dropped | merged into resistant |

**Figure 4. Anatomy of the residual.** Every wrong cell of the gene lookup in both cohorts (static scoring; 49 internal and 125 external),
split by direction and by what the raw reads show: no known gene of the drug's class; a gene of the class that the catalogue does not list
for that drug; the triggering gene at single-copy depth (0.5 or more relative to mdsA and mdsB); a gene below single-copy depth (partial or
trace); a gene in the reads that the assembly did not call; or reads not screened (no run, or excluded). Sources:
`results/doc_tho_20261224/giai_phau_moi_o_sai.csv`, `hinh_4_data.csv`.

**Figure 5. The rotation: each genome matches the serovar recorded for the next run.** Schematic of the 13 consecutive runs of Table 3
(SRR3664702 to SRR3664714, BioProject PRJNA292661). Upper row: the serovar in the BV-BRC record of each run. Lower row: the type of the
assembled genome, from its seven-gene sequence type and chromosomal k-mer profile. Arrows run from each genome to the record it matches,
which is the record of the next run in 13 of 13 cases, counting the last against the first; a genome matches its own record once (run 7,
where consecutive records carry the same serovar). No random reassignment of the 13 genomes to the 13 records reached 13 matches in 200,000
permutations (post hoc). Abbreviations: Ent *Enteritidis*, Hei *Heidelberg*, Inf *Infantis*, Ken *Kentucky*, Sai *Saintpaul*, Typ
*Typhimurium*, IIIa subspecies *arizonae* (serovar 18:z4,z23:-). Drawn by `code/gr1_era/hinh_5.py`; data `hinh_5_data.csv`. The figure shows
the same 13 runs as Table 3, which adds the strain and record identifiers, sequence types and wrong cells; if the journal limits displays,
Table 3 is the one to move to the supplement.

**Figure 6. Discordant records in the public database: how often they are wrong, whose phenotype their genome fits, and how unevenly they
are spread.** (a) Share of records carrying at least one wrong call, among 180 records outside the external cohort whose genome disagrees
with the recorded serovar and 756 matched-serovar controls, all with laboratory panels for at least five of the seven drugs (rate ratio 1.71,
odds ratio 1.92, one-sided p = 0.0017; preregistered, the twofold bar not met). (b) Discriminating cells, that is drugs where a record and a
record within two run accessions of it disagree, split by whether the genome's genes fit its own record or the neighbour's. Most discordant
cells still fit their own record; the neighbour-fitting share is four times the control share (16.9 against 4.3 percent, odds ratio 4.48,
p below 0.00001). (c) Share of records discordant with their sequence type's serovar, for the 13 projects of the 24,002-genome scan holding at
least 200 resolvable records; blue marks the projects named in the text (A, PRJNA292661; D, PRJNA183848). Projects of fewer than 200 records
reach higher rates and are not drawn. Drawn by `code/gr1_era/hinh_6.py`; data `hinh_6_data.csv`; sources `results/csdl_sai_goi_20270108/`,
`results/lang_gieng_csdl_20270111/`, `results/quet_csdl_20270103/`.

**Figure 7. The same stratified comparison in both cohorts, and what is left of the size estimate.** (a) Odds ratio for carrying a wrong
call, discordant against matched-serovar records, within each of the nine strata of the 936 public records that hold at least five records on
each side: eight BioProjects and one group of records BV-BRC files under no project. (b) Odds ratio for a missed cell in 2015 and 2016 against
2017 to 2022, within each of the seven NARMS submitting regions that have resistant cells in both eras and at least one missed cell, over the
1,167 internal genomes. In both panels the marker area is proportional to the number of records or cells in the stratum, the horizontal line
is a 95 percent Woolf interval, the dashed line is no effect and the solid line is the Mantel-Haenszel estimate. Strata with an empty cell are
drawn with a Haldane-Anscombe correction of 0.5 added to every cell, which is why panel b shows finite values where the console prints an
infinite odds ratio; the pooled estimates and the tests are computed without that correction. The contrast between the panels is the point:
across projects a common odds ratio is rejected and two projects sit apart from the rest, while across regions it is not rejected and every
interval covers the pooled value. (c) The share of public records with a wrong call attributable to discordant records, at the three
prevalences of discordant records we report, with the prevalence held fixed as a census quantity. Blue intervals resample the 936 records,
grey intervals resample whole BioProjects; 20,000 draws each. Every project-level interval crosses zero. Drawn by `code/gr1_era/hinh_7.py`;
data `hinh_7_data.csv`; sources `results/trong_du_an_20270118/`, `results/theo_vung_20270120/`, `results/khoang_tin_20270121/`.
