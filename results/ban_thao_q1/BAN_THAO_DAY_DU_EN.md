# What remains after the gene catalogue: residual genotype-phenotype discordance in non-typhoidal *Salmonella* surveillance points to divergence between the sequenced and the tested culture

*Draft assembled from the section files in this folder; edit those, then rerun `code/gr1_era/ghep_ban_thao.py`.*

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
National Antimicrobial Resistance Monitoring System sequences isolates submitted through PulseNet and predicts resistance from acquired genes
and point mutations, and agreement between those predictions and broth microdilution is about 99 percent [1, 2]. The remaining one percent is
usually described as unknown mechanisms, low-level expression or technical error, and laboratory guidance treats each discordant result as a
case to be resolved by repeating both tests [1, 3]. Part of the disagreement is not a property of the isolate at all: given identical
sequence data, different laboratories and analysis pipelines return different resistance calls [4]. In parallel, a growing literature trains
machine learning models on genomes and phenotypes in the hope of closing that gap.

Whether the gap can be closed depends on what it is made of. If the residual is biology the catalogue does not yet describe, better models or
richer genomic features should recover it. If it is measurement noise around the breakpoint, it sets a floor that no genotypic method can
pass. If it is divergence between the culture that was sequenced and the culture that was tested, then the genome holds no information about
the phenotype at all, and a model that appears to learn it is learning the history of the samples. These alternatives make different
predictions about the minimum inhibitory concentrations of discordant isolates, about what their raw reads contain, about their lineage, and
about when and in what order they were processed, and surveillance data allow each prediction to be checked.

Here we dissect the residual in two cohorts: 1,167 *Salmonella* Typhimurium genomes from the United States surveillance system, 2015 to 2022,
and 2,518 genomes across eight serovars from a public resistance database. We find no learned model that improves on a gene lookup, that the
residual is not measurement noise, that missed resistance corresponds to resistance genes absent from the sequenced DNA itself, and that
for some of those genomes the lineage and neighbour evidence points to a different strain, concentrated in one batch sequenced retrospectively. We then
describe the false alarms, which have a different anatomy and mostly cannot be audited away, and we derive practical rules for programmes that use
sequencing in place of phenotypic testing. Analysis rounds were preregistered with numbered predictions; the exceptions (a direction known in
advance, two matches seen before a prediction was written, a composition known before a test) are declared where they occur, descriptive and
post hoc results are labelled as such, and the full record of predictions, including 230 failures in 734 real tests, is part of the
supplement.

## Methods

### Cohorts and phenotype labels

**Internal cohort.** 1,167 *Salmonella enterica* serovar Typhimurium genomes from the CDC National Antimicrobial Resistance Monitoring
System (NARMS) human isolate programme, collection years 2015 to 2022, each with a broth microdilution MIC and a NARMS interpretation (S, I
or R) for ampicillin (AMP), amoxicillin-clavulanate (AUG), ceftriaxone (AXO), chloramphenicol (CHL), sulfisoxazole (FIS), cefoxitin (FOX)
and tetracycline (TET). In this programme participating state public health laboratories sequence the isolate and ship it to CDC, where
susceptibility testing is performed; CDC then matches the two records. Panel composition, testing and interpretation follow the published
NARMS protocols [5]. Intermediate interpretations were excluded
from binary labels ("drop" policy); 91 cells were affected (AUG 68, CHL 11, FOX 8, TET 4).

**External cohort.** 2,518 genomes from eight serovars in BV-BRC (Anatum 349, Newport 347, Heidelberg 343, Enteritidis 341, Saintpaul 338,
Infantis 331, Kentucky 250, Montevideo 219) with laboratory phenotypes; intermediate phenotypes were merged into resistant ("merge" policy).
Collection years were available for 2,463 genomes (1949 to 2024).

### Gene catalogue and audit

Resistance genes were called with AMRFinderPlus and collapsed into 30 gene families. A family-by-drug catalogue was revised by an audit on
the cohort it was learned from: a listed pair was removed when at least 10 genomes carried that family alone (no other listed family for the
drug) and at most 25 percent of them were resistant; an unlisted pair was added when at least 10 genomes carried it alone, at least 75 percent
were resistant, and at most 25 percent of genomes carrying no listed family were resistant. When scoring one cohort, the catalogue was
audited on the other, so that no catalogue was evaluated on the data that shaped it.

### Identical-genotype pairs

Two genomes form an identical-genotype pair when they share serovar and exactly the same set of acquired resistance alleles (intrinsic mdsA
and mdsB removed). A pair is discordant for a drug when the two binary labels differ.

### MIC ladder and distances

For each drug the ladder is the sorted set of distinct MIC values observed among **all** genomes with an MIC, including those with
intermediate interpretations. Building it from labelled genomes only removes the step occupied solely by intermediate values (16 mg/L for
AUG, CHL and FOX; 8 mg/L for TET) and makes two-step gaps look adjacent. The distance between two MICs is the absolute difference of their
positions on this ladder. NARMS MICs are censored at both ends of the tested range, so all distances are lower bounds.

### Assembly statistics (supplementary analysis)

Assembly length, contig count and N50 for internal genomes were taken from NCBI assembly records. Each genome missed by the catalogue was
compared with the median of its identical-genotype twins (at least two other genomes), and differences were tested with a one-sided
Wilcoxon signed-rank test.

### Read-level screen

Internally we screened the 21 genomes with at least one missed cell, 10 randomly chosen correctly called resistant genomes (positive
controls) and 19 susceptible identical-genotype twins of missed genomes (negative controls). Externally, where the screen was preregistered
before any internal result was seen, we screened the 13 missed genomes that carry no acquired resistance allele (six serovars), 10 positive
controls and 13 susceptible twins. Reads were linked through the BioSample of each assembly to its Illumina run in the European
Nucleotide Archive and streamed without local storage, resuming interrupted transfers with HTTP range requests. We used the first 800,000
R1 reads of each run, or the whole run when it was shorter; a run cut off by the archive was accepted when at least 300,000 usable reads
had been read. The first 100 bases of each read of at least 100 bases and without ambiguous bases were decomposed into canonical 31-mers
and matched against all AMR genes of the beta-lactam, phenicol, sulfonamide and tetracycline classes in the NCBI AMRFinderPlus reference
database (version 2026-10-29.1, 465 gene families), plus the chromosomal single-copy genes mdsA and mdsB. A read supported a family when at
least 15 of its 70 k-mers matched that family. Relative depth was the number of supporting reads per base of median family length, divided
by the same quantity for mdsA and mdsB. A drug-class gene was called present at relative depth of at least 0.2 with at least 10 supporting
reads, and as a trace at 0.01 to 0.2 with at least 3. Genomes with fewer than 50 reads supporting mdsA and mdsB were excluded, since absence
cannot be read without a single-copy anchor. Families found in the reads but not in the assembly were compared with the assembly's calls at
the level of the project's gene families, because the reference database splits or renames some of them (floR and floR2; blaCARB-2 is
listed as blaPSE). Drugs map to classes as ampicillin, amoxicillin clavulanate, ceftriaxone and cefoxitin to beta-lactam, chloramphenicol to
phenicol, sulfisoxazole to sulfonamide and tetracycline to tetracycline.

The same screen was applied to the 82 false-alarm cells (rule resistant, label susceptible) of both cohorts: 11 internal cells in 7 genomes
and 71 external cells in 51 genomes; 53 of these 58 genomes had Illumina reads, giving 77 screened cells. For these cells the depth of
interest was the largest relative depth among the database families corresponding to the catalogue families that triggered the call, and
cells were classed as full (0.5 or more), partial (0.2 to 0.5), trace (0.01 to 0.2) or absent. The 19 positive controls of the first screen
served as the reference for single-copy depth.
A last screen covered the 29 external missed cells in genomes carrying some other resistance allele (20 genomes, 19 with reads), with
the presence and trace rules above; a gene found in the reads was called a dropout if its family is listed for that drug in the base
catalogue (so the assembly or annotation had missed it) and a catalogue gap otherwise.
A background sample of 190 correctly called resistant cells (40 internal and 20 external genomes chosen at random among those not yet
screened) gave the rate of sub-single-copy genes outside false alarms. In the same pass, every read was scored for how many of its 70
k-mers occur in the *S.* Typhimurium LT2 reference (chromosome NC_003197.2 and plasmid pSLT NC_003277.2; 4,881,178 canonical 31-mers);
reads with fewer than 7 matching k-mers were called foreign, and each target genome's share of foreign reads was compared with the
background genomes of its own cohort (40 internal, 20 external).
A further 80 internal genomes with correct resistant calls (40 retrospectively sequenced and 40 promptly sequenced, chosen at random)
were screened in the same way, and pooled with the 40 internal background genomes to compare the two batches.

### Lineage, batch and specimen order

A protein-level repeat of the read screen used the same runs and the same four classes. Each read was translated in all six frames, stop
codons breaking a frame, and its amino-acid 7-mers were matched against the translated reference set; a read supported a gene family when at
least four of its 7-mers fell in that family within one frame, and a family was called present at 15 or more supporting reads, the same read
count the nucleotide screen uses. mdsA and mdsB again served as the single-copy anchor and a run was dropped below 50 anchor reads. The
four-match threshold was fixed before any cohort run was opened, on 600,000 random reads, where it yielded five supporting reads across all
families. Sensitivity against divergence was calibrated on simulated reads at 30-fold depth. Four families (blaCSR, tetA, tmexD and floR)
register in nearly every genome, so a post hoc comparison measured each family against its own highest count across the 32 gene-free
susceptible twins.

The chromosomal locus screen (round GW) rebuilt seven efflux-regulator and porin genes (ramR, acrR, marR, soxR, ompF, ompC, ompD), three
activator genes and seven regulatory regions of LT2 from the first 600,000 R1 records of each run. Reads were placed by 21-mers unique in the
whole LT2 genome and a consensus base was called at depth 4 or more. Coding coordinates were taken by exact match of each annotated coding
sequence to LT2, not from the feature start and end fields, which are offset by one to three bases for some genes. A gene was analysable at
median depth 10 over at least 90 percent of its length, and a loss of function was a frameshift or break point inside the coding sequence
supported by at least five reads and a fifth of local depth, a premature stop before 90 percent of the protein, or a lost start codon. All
thresholds were fixed after calibration on three public genomes with an annotated ramR change and before any cohort run was opened. Two runs
ended below 590,000 reads, and in both the archived file is that short.

For the clustering of the allele-free missed genomes, lineages are the core-SNP clusters described above. The concentration was assessed by
drawing 200,000 random sets of the same size from the resistant-labelled genomes of 2015 and 2016 and recording the size of the largest
cluster and the number of distinct clusters; comparisons of gene-free frequency by lineage and by era used a hand-written one-sided Fisher
exact test. The external counterpart used BV-BRC sequence types within each serovar, with the same permutation drawing resistant genomes of
the same serovar.


Lineage of allele-free resistant genomes was assessed with a two-component mixture: for each target genome, the probability of its lineage
under the lineage distribution of resistant genomes carrying a catalogue gene and under that of susceptible genomes carrying none, with
add-one smoothing toward the cohort frequency of the lineage; the mixing share resembling resistant genomes was estimated by maximum
likelihood on a 0.01 grid with a 2,000-sample bootstrap interval. The procedure was declared valid only if 200 control draws from the
resistant reference returned a median share of at least 0.80 and draws from the susceptible reference at most 0.20. Internally, lineages
were clusters built by average linkage on a 126,087-position core-SNP alignment of the cohort, not NCBI SNP clusters; externally, MLST types, either pooled with serovar or conditioned within serovar with
serovar-matched control draws. A second external test used assemblies from BV-BRC for 456 genomes in six serovars (all allele-free resistant
genomes, and up to 40 resistant and 40 susceptible genomes per serovar chosen at random), each described by the presence of 200,000
canonical 31-mers sampled from the LT2 chromosome (plasmids excluded); genomes were compared by the share of these k-mers whose presence
differs, and each genome's ten nearest resistant or susceptible neighbours in its serovar were counted. The same profiles were then
computed for all 2,518 external genomes; a record was called mismatched when its genome lay more than 0.05 from every genome of its
recorded serovar or contained fewer than 100,000 of the 200,000 sampled k-mers (a post hoc variant used the serovar holding the majority
of its ten nearest genomes). Internally, the reads of the 16 allele-free missed genomes were scored for their mean share of k-mers in
the LT2 reference and compared with the correctly called background genomes. Seven-gene MLST sequence types reported by BV-BRC served as an
independent check: a genome was MLST-mismatched when at least three other cohort genomes shared its sequence type and at least 70 percent of
them carried one recorded serovar different from its own. For the rotation analysis, BV-BRC records numbered 590.12870 to 590.12930 and (post hoc) the
ENA run list of their project (PRJNA292661) were retrieved, chromosomal profiles were computed for records outside the cohort, and each
genome was compared with the recorded serovar of its own run and of the next run. Subspecies was checked, post hoc except for the *E. coli* references, by the share of the 31-mers of
reference genomes (*S. enterica* subsp. *arizonae* RSK2980, NC_010067.1; LT2; *E. coli* K-12 MG1655, NC_000913.3; *E. coli* ATCC 25922,
CP009072.1) present in an assembly. To test the rotation without serovar, the first 800,000 R1 reads of four runs in the set were scored for their mean
share of LT2 k-mers, and laboratory MICs of the records outside the cohort were read with CLSI breakpoints, intermediate counted as
resistant; the gene rule of the genome under each run was compared with the phenotypes of its own and the next record. To test whether
neighbour mix-ups explain other mismatched records, the 25 runs around each record's run were retrieved from ENA, and the genome type was
compared with the recorded serovar of the nearest run on each side within the same project; the chance of a match was taken from the
serovars of the other runs in that window, and the model was calibrated on 100 random records that were not mismatched (88 eligible). For the project scan, every run of PRJNA292661 was matched
by its run accession to a BV-BRC record with a sequence type; a sequence type was assigned the serovar held by at least 80 percent of at
least five other runs, and runs whose recorded serovar differed were called discordant; reciprocal pairs (defined post hoc) were two discordant runs within five
positions whose sequence-type serovars each matched the other's recorded serovar. Without using serovar, we also asked whether a cohort
genome with a wrong call fitted the full susceptibility profile of the nearest run on either side, all shared drugs agreeing over at
least five, against a chance expectation from the profiles of runs within 12 positions. Genes of genomes outside our cohort were found by tiling each
contig into 100-base windows (step 5) and scoring them with the read-level screen; a gene family was present when at least half of its
expected windows were supported, and drugs were assigned by class (any beta-lactamase for ampicillin; AmpC families for amoxicillin
clavulanate and cefoxitin; AmpC or cephalosporinase families for ceftriaxone; phenicol, sulfonamide and tetracycline classes for the
other three). Phenotypes came from the recorded interpretation where BV-BRC gave one and otherwise from the laboratory MIC with CLSI
breakpoints, intermediate counted as resistant. The database scan covered the BV-BRC *Salmonella* genomes with a laboratory panel, a run
accession, a recorded serovar and a sequence type, ordered by run accession; neighbouring records were consecutive in that order and at
most five run numbers apart; a chain was three or more neighbouring records in which the sequence-type serovar of each matched the
recorded serovar of the next and differed from its own; the null for reciprocal pairs shuffled sequence-type serovars among all
discordant records of the collection.

Sequencing delay was the year of BioSample registration (internal) or of the earliest public read run, falling back to the assembly
completion date (external), minus the year of collection; genomes with a delay of two years or more were called retrospective. Externally
the primary comparison was a Mantel-Haenszel test within collection years 2013 to 2018, using only the years that contained both
retrospective and prompt genomes (2014 to 2018), with a crude Fisher test over all years as secondary.

Specimen order used the year prefix and serial number of the NARMS specimen identifier internally and the numeric part of the BioSample
accession externally. For each anomalous genome we asked whether a specimen within two numbers carried a genotype whose seven-drug
predicted profile matched the anomalous genome's observed profile exactly (seven drugs internally; 16 drugs externally, where the anomalous
set was the 28 allele-free genomes with a resistant label on any drug), and compared the count of such genomes with a null distribution in
which each anomalous genome was placed at a random position among gene-free genomes of the same year prefix (internal) or of the same region
and year (external), 10,000 draws. Runs were
counted as anomalous genomes with another anomalous genome within two numbers, against a null that permuted anomaly labels within year
prefix (20,000 permutations; post hoc internally, preregistered externally with collection year as the stratum).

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

### Prospective scoring

Time-ordered analyses used, for each scored year, only genomes collected in earlier years as the archive, and scored every year after the
first year that contained any scorable cell.

### Preregistration and independent recomputation

Every analysis round was preregistered with numbered predictions, stated confidences, a fixed reading rule and an emptiness rule before
any code was run on the data it concerned. Predictions are reported as passed, failed, not a test, or withdrawn where a round's target was later found unsound; across all rounds 230 of 734 real
tests failed (216 of 674 from the second night on). Reported numbers were recomputed by an independent script that uses different code paths (rank-based ROC areas in place
of library routines, explicit pair enumeration in place of count tables, long-format group-bys in place of nested loops); the final run
performed 1,365 checks with no mismatch. A separate check (`code/gr1_audit/soat_so_ban_thao.py`) confirms that each of the 493 numbers in
the main text of the concise version appears in a machine-written console, a results table, or a parameter of the measuring code. That
establishes where every figure came from; it does not establish that a figure is attached to the right claim, which is what the twelve
manuscript audits tested, and which is where the errors we report were found.

## Results

### No learned model improves on the gene lookup

Across seven drugs, a lookup of 30 acquired resistance gene families, with the catalogue audited on the other cohort, misclassified 49 of
8,078 labelled cells in the internal cohort (0.61 percent) and 125 of 12,071 in the external cohort (1.04 percent; Table 1), in line with
published concordance for non-typhoidal *Salmonella* (C2). Learned models did not add to it (C1). A graph convolutional network retrained
on the same genomes, scored at the lookup's own calling budget on five drugs in 234 internal test genomes, selected the same genomes as the
lookup to within one or two (the originally published run overlapped on only 44 of 98), and on the external cohort it made 88 expected
misses against the lookup's 24. In the external cohort, among genomes the lookup called susceptible for ampicillin, sulfisoxazole and
tetracycline, an L1-regularised logistic regression on the same gene families, trained on the internal cohort, separated the 41 resistant
cells from the rest with a pooled ROC area of 0.481 and, at a budget equal to the number of resistant cells, recovered none of them;
allele-level features gave 0.455 and again none of 41. On these cells, a model built from the same gene content does no better than chance.

### The residual is not measurement noise

If residual discordance were reading error around the breakpoint, genomes with identical resistance genotypes that disagree in phenotype
would sit one dilution step apart. They do not. Among 29,906 discordant pairs of internal genomes sharing serovar and exact allele set, 0.14
percent were adjacent on the observed MIC grid, and among 2,970 such pairs across eight external serovars, 0.40 percent (C3). Measured in
doublings, 99.93 percent of internal discordant pairs differ by two or more. A model in which twins share their true MIC and each measurement
is off by one doubling with probability between 0.025 and 0.15 in each direction produces two-step gaps in only 2.6 to 17.6 percent of
discordant pairs (Figure 1). Large twin groups share genomes, so the pairs are not independent: they come from 42 genomes on the minority
side of their group, and for 34 of those even the nearest twin with the opposite label is two or more doublings away, where the one-step
noise model expects fewer than one such genome (0.35 at p = 0.15); all eight exceptions are sulfisoxazole, where 8 of 10 such genomes
have a twin within one doubling (post hoc). Where genuine one-step noise exists, it is confined to the intermediate band: on the four drugs with intermediate results, that band holds 50.8 percent of
three-class discordance in 0.78 percent of pairs (preregistered), and 61.4 percent of discordant pairs involving an intermediate cell are
adjacent (post hoc; C4). Apart from two sulfisoxazole cells, the reported category is a fixed threshold on the reported MIC (C5).

The missed cells are also not weakly resistant (descriptive). On the two drugs whose public scale still resolves resistant values
(ceftriaxone and tetracycline), none of ten missed cells sits at the breakpoint and nine sit at the top of the scale (C19).

### The sequenced DNA lacks the resistance genes

Sixteen of the 21 internal genomes with a missed cell carry no acquired resistance allele at all (C7). We streamed the raw reads of all 21,
of 10 correctly called resistant genomes and of 19 susceptible genotype twins, and searched them for every gene of the four drug classes in
the NCBI reference database (C8, Figure 2). In 34 of 38 missed cells no gene of the drug's class was present in the reads, at a normalised
coverage 1.02 times that of the controls and without even a trace; at the median depth a gene carried by about two percent of the cells
would have left three supporting reads. None of the 16 allele-free genomes carried any gene of the four classes in its reads. The remaining
four cells were amoxicillin clavulanate with blaCARB-2 present at or above single-copy depth, a combination the catalogue does not list: a catalogue
gap, not a dropout. All ten positive controls showed the rule's gene at 0.83 to 2.61 times single-copy depth, and every gene that an
assembly called was present in its reads, so no internal missed cell arose from assembly or annotation losing a gene.

The external cohort, screened under predictions fixed before the internal result was known, gave the same answer for its allele-free
missed genomes: in 21 of 21 missed cells from 11 genomes of five serovars, no gene of the drug's class was present in the reads (C8). Nine of
nine positive controls showed the rule's gene and none of 13 negative controls carried a gene of the drug's class. Two allele-free missed
genomes could not be analysed, one because its linked read run contained not a single read matching mdsA or mdsB, which almost every
*Salmonella enterica* carries, and one because it had no read run; one positive control also had no read run.

Absence of every known gene of the class does not by itself exclude a mechanism outside the reference database. Two observations argue
against one (descriptive): 9 of the 16 internal and 5 of the 11 external allele-free missed genomes were missed in two or more unrelated
classes, one internal genome in seven drugs across four classes (C14), and on the two drugs whose scale resolves nine of ten missed cells sit
at its top. A single genome without any resistance gene that tests resistant to ampicillin, chloramphenicol, sulfisoxazole and tetracycline is hard
to reconcile with an unknown chromosomal mechanism, and easy to reconcile with a whole multidrug element present in the tested culture and
absent from the sequenced one.

A 31-base nucleotide screen is nearly blind to a distant homologue of a known gene, so we repeated the screen at the protein level over the
same read runs, translating every read in six frames and counting amino-acid 7-mers against the same four classes (C48). The measure is
sensitive: 91 of 92 runs reached the single-copy mdsAB anchor, and across 19 correctly called resistant genomes it recovered,
in 18 of them, every family of the four classes that the assembly had called, the single exception being one cat family. As registered it is
not specific enough to answer the question, which is what this round established. **Two of its four
preregistered predictions nevertheless failed**, and the cause is the measure, not the biology. Four families register in almost every genome
regardless of phenotype: among the 32 gene-free susceptible twins used as negative controls, blaCSR and tetA appear in 31, tmexD in 29 and
floR in 13, so not one negative control is clean, and all 49 cells that caused the failure are accounted for by those four. blaCSR and tmexD
are intrinsic chromosomal families of *Salmonella* and tetA cross-matches them at the 7-mer level. The threshold had been calibrated on
600,000 random reads, which contain no intrinsic homologue; real *Salmonella* is not random sequence, and that was the wrong null. Measuring
each family instead against its own highest count across the 32 gene-free twins, 5 of 73 cells exceed the background and all of them by
between 1.06 and 1.20 times (post hoc). On that corrected measure the missed cells are indistinguishable from gene-free twins, while the
acquired families of truly resistant genomes separate cleanly, so the absence of the drug class gene from the sequenced DNA survives at
protein level. We report the two predictions as failed, and we do not apply the reading rule we had fixed in advance for the second of them,
which would have read the failure as evidence of distant variants, because the negative controls contradict it. The protein screen still sees
only relatives of genes already in the reference database, so it does not bear on a mechanism nobody has described.

The protein screen sees only relatives of acquired genes, so we also tested the best-described resistance mechanism that is not acquired at
all (C49). Loss of function in a chromosomal regulator such as ramR, acrR or marR derepresses the AcrAB-TolC efflux pump, and loss of a porin
reduces drug entry; between them these act on the beta-lactams, chloramphenicol and tetracycline among the drugs in question. We rebuilt seven
loci (ramR, acrR, marR, soxR, ompF, ompC and ompD) and seven regulatory regions from the raw reads of the 46 Typhimurium genomes of the
internal read set: the 17 genomes with a gene-absent missed cell, 19 susceptible twins and 10 correctly called resistant genomes. The caller
had been calibrated beforehand on three public genomes whose ramR change was already annotated, recovering all three (one a codon off), and
it produced no false positive on a genome of the reference's own serovar; because it produced many on genomes of other serovars, the round was
restricted to the single-serovar internal cohort before any cohort run was opened. All 46 genomes met the depth floor in all seven genes. None
of the 17 missed genomes carried a loss of function in any of the seven genes, and neither did any of the 19 twins; all four preregistered
predictions held. Two missed genomes carried a regulatory SNP in marO that no twin carried, but two twins carried one three bases away, so the
stretch is variable in both groups (2 of 17 against 2 of 19, post hoc). For five of the seven genes the standard catalogue already screens for
disruptions, so for those genes the result is largely a cross-check; ompD and the regulatory regions are where it does not look. The measure
does not read expression, and it covers only these loci.

### The missed genomes look like other strains

Three further lines of evidence, mostly from the internal cohort, bear on where the sequenced culture came from. Lineage and specimen order
indicate that it was often a different strain rather than the same strain after losing an element; timing locates the problem in one batch.

First, lineage. In an analysis defined on six drug classes including gentamicin, 11 internal genomes were resistant to two or more classes
without any resistance gene. Under a preregistered mixture model on core-genome SNP clusters, the share of them resembling resistant
lineages was 0.07 (95 percent interval 0.00 to 0.28), with control draws from resistant and susceptible genomes returning 1.00 and 0.00, and
10 of the 11 resembled susceptible lineages (C15). Their ten nearest neighbours contained on average 0.18 resistant genomes, as for
susceptible genomes (0.20) and unlike resistant ones (7.83). None lay within 10 accessory genes of another genome of the cohort, and 2 of 11
retained the backbone of a known resistance element.

These genomes are also closely related to one another, which we report because it admits a reading we had not tested (C47). Eleven of the 16
allele-free missed genomes fall in one core-genome SNP cluster at the coarser of our two resolutions and nine in one cluster at the finer;
against draws from the 2015-16 genomes carrying a resistant label, among which that cluster holds 19.2 percent, eleven or more in a single
cluster occurs with probability 0.001 in 200,000 permutations, and nine or more at the finer resolution with probability 0.005. This is post
hoc and it is not blind: the cluster labels of these genomes had been printed by an earlier round and were read before the analysis was
written, so no prediction was made about them. The concentration is sharper than the batch concentration the paragraph below describes.
Among resistant-labelled genomes of 2015 and 2016, 10 of 23 inside that cluster are gene-free against 5 of 97 outside it (one-sided
p = 0.000017); within the cluster, the contrast between eras, 10 of 23 against 1 of 10, does not reach significance (p = 0.066), though only
ten later genomes of that cluster carry a resistant label and the comparison is correspondingly weak. A clade carrying a resistance mechanism
outside our catalogue would produce exactly this pattern. Two observations argue against that reading without closing it. The cluster is the
cohort's large susceptible lineage: of its 411 genomes only 33 carry a resistant label (8.0 percent, against 28.4 percent of the genomes
outside it) and only 24 carry any resistance gene of our catalogue (5.8 percent, against 30.0 percent), whereas a clade carrying a hidden
mechanism should be enriched for resistant labels rather than depleted three and a half times over. And the reads of these genomes contain no gene of
the drug's class at any depth. The pattern fits this lineage being the pool from which a misattached genome is most likely to be drawn,
because it is the commonest gene-free lineage in the cohort. What it does establish is that the lineage result above and this clustering are most likely one fact
observed twice rather than two independent lines of evidence, and we no longer count them separately.

The external cohort does not repeat the concentration, which is what we would expect if the internal clustering reflects one programme and
one serovar rather than a clade. Of its 13 gene-free resistant genomes, 12 carry a sequence type, and these span six serovars and seven
types. Measured inside their own serovar, five of the 12 fall in a type that holds under a tenth of that serovar's resistant genomes, and
three of those in a type with exactly one resistant genome among 210 to 282; the remaining seven fall in their serovar's commonest resistant
type, which is uninformative. Drawing resistant genomes of the same serovar at random gives a median share as low as the observed one with
probability 0.011 (post hoc). A clade carrying a mechanism outside the catalogue should concentrate these genomes in resistance-associated
lineages; externally they lean the other way, toward types in which resistance is rare. In the external cohort, with MLST types as lineages, the same preregistered estimate
for the 12 allele-free resistant genomes with a known type was 0.00 under both a pooled and a within-serovar model, with valid controls
(C21); the pooled model was not blind, because the serovar mix of these genomes was known before the test was written. That evidence is
thin: MLST separates resistant from susceptible genomes only in some serovars, and a post hoc breakdown shows that the estimate rests on two
Newport ST118 genomes, a lineage that holds 3 of 70 resistant and 33 of 81 susceptible Newport genomes, and more weakly on four Enteritidis
ST11 genomes; it stays at 0.00 when the two genomes decided only by smoothing and the genome with a doubtful read record are removed. A
preregistered test at chromosome-wide resolution then replaced the coarse types (C26). We described 456 external assemblies in six serovars
by the presence of 200,000 k-mers sampled from the LT2 chromosome, so that shared resistance plasmids could not pull resistant genomes
together, and counted resistant genomes among each genome's ten nearest neighbours. In four serovars these neighbourhoods separated the
lineages (median 9 to 10 resistant neighbours for resistant genomes, 0 to 2 for susceptible ones), and there 8 of 11 allele-free resistant
genomes sat among susceptible strains; across all 13, the mean number of resistant neighbours (4.08) was lower than in serovar-matched
resistant genomes in each of 1,000 draws. Post hoc, the genome of one record of a Saintpaul isolate, resistant to four drugs on the full
panel, differed by only 121 of the 200,000 k-mers from a susceptible Enteritidis genome, so genome and record describe different
serovars; it is one of the three exceptions above, because its neighbours were sought among Saintpaul genomes. The adjacent record
590.12899, recorded as Enteritidis, carries exactly the four genes of that phenotype (C18, C28). In this 456-genome panel 14 of 443
ordinary genomes also sit far from every genome of their recorded serovar, against 2 of 13 allele-free resistant genomes; across all
2,518 genomes the rate is 1.0 percent (C28).

Second, timing. Fifteen of the 16 allele-free internal missed genomes are 2015 or 2016 isolates whose BioSamples were registered two to
three years after collection, that is, sequenced retrospectively (C16, Table 2). Across the cohort, 15 of 416 retrospectively sequenced
genomes were allele-free with a resistant label against 1 of 751 genomes sequenced promptly, while genomes with a false alarm did not
concentrate there (2 of 416 against 5 of 751; Figure 3); an earlier count of genomes with any missed cell on six drug classes gave 18 of 416 against 2 of 751. The
direction was known before any prediction was written, and the concentration is specific to that batch rather than to late sequencing in
general. If storage and revival made isolates lose plasmids, correctly called genomes of the same batch would often carry their resistance
genes below single-copy depth; in a preregistered test they never did (C27; our predictions that the retrospective batch would carry more such genes
failed in the opposite direction): 0 of 59 retrospectively sequenced genomes against 8 of 61
promptly sequenced ones (post hoc, two-sided p 0.0061), with a higher median gene depth in the retrospective batch (1.26 against 0.94). That
argues against gradual plasmid loss in storage as the source of the batch's gene-free genomes, although batch, era and sequencing
laboratory coincide. The batch carries most of the internal misses: the lookup missed 29 of 413 resistant cells (7.0 percent) in 2015 and 2016 against
9 of 508 (1.8 percent) in 2017 to 2022.

One upstream event at a single submitting laboratory would produce all of these observations at once, so we tested the era effect inside
submitting regions, the finest unit the data record: NARMS groups state public health laboratories into ten regions (C45, Figure 7b). Stratifying the
921 resistant cells by region and keeping the seven regions with cells in both eras and at least one missed cell (326 early cells, 372 late,
all 38 missed cells), the Mantel-Haenszel odds ratio for the early era is 3.41 (95 percent interval 1.56 to 7.46, one-sided p = 0.0012;
preregistered, held), below the crude 4.19 as predicted, and in six of the seven regions the early rate is at least the late rate
(preregistered, held). Missed cells of the early era occur in six different regions rather than one; that spread is not a test, because an earlier round had already printed the per-region counts of the 16 allele-free genomes and our preregistration says so. A Breslow-Day test does not reject a
common odds ratio (chi-square 11.4 on 6 degrees of freedom, p = 0.077; preregistered, held), so the effect has a similar size everywhere, as
expected of a programme-wide change in how stored isolates were sequenced rather than of scattered local accidents. At genome level 18 of 120
genomes with a resistant cell in the early era carried a missed cell, against 3 of 128 later. The 38 missed cells rest on 21 genomes, so
cells of one genome are not independent; repeating the stratified analysis with each genome counted once gives a larger estimate on a smaller
denominator, 6.8 (1.8 to 24.9, p = 0.0018), with Breslow-Day p = 0.46, and a permutation test that shuffles the era label within each region
puts the observed count at p = 0.0012 in 200,000 draws (both post hoc). Because a
region contains many laboratories, this excludes a single laboratory accounting for the whole effect, not laboratory error in general. In the external cohort the preregistered within-year comparison could not be made, because only two
allele-free resistant genomes, one retrospective and one prompt, fell in the years 2014 to 2018 where both kinds of sequencing coexist. The
secondary comparison over all years found 11 of 1,530 retrospective against 1 of 782 prompt genomes (one-sided p 0.0499), but all eleven
retrospective ones were collected between 1977 and 2014, and genomes with a false alarm were even more concentrated among genomes sequenced
long after collection (47 of 1,530 against 3 of 782, post hoc), 22 of the 47 being blaHERA with ceftriaxone in 2006 to 2012 (C21). Externally, the concentration
therefore cannot be separated from the age of the isolates and is not specific to missed resistance; no two of these genomes were adjacent
in BioSample number.

Third, order. Nine of the 16 internal genomes fall in four runs of consecutive specimen numbers (C17, post hoc). In a preregistered test, a
specimen within two numbers whose genotype exactly matched the seven-drug phenotype was found for four of the 16 genomes, against 0.26
expected (p 0.0002); two of those four had been noticed before the prediction was written, so the project did not count the test as new,
and restricted post hoc to the other 14 genomes the count was two against 0.25 expected (p 0.021). One matched pair shares all seven MIC values, and in two of the four the neighbour belongs to another
lineage, so the match cannot be one strain before and after plasmid loss (C18). The neighbour-match test on the external cohort, defined on the 28
allele-free genomes with a resistant label on any of 16 drugs and using BioSample numbers, did not reach its preregistered threshold (3 of
28 against 1.13 expected, p 0.09); among phenotypes of three or more drugs it found
two of six against 0.24 (p 0.012, post hoc), including the record of a Saintpaul isolate adjacent to a record whose genome carries exactly
its four resistance genes. Internally, no allele-free missed genome had, within two specimen numbers, a cohort genome with a false alarm on
the same drug, the pattern an exchange of genomes between two neighbouring cohort members would leave (0 against 0.04 expected;
preregistered, failed), so the missed genomes are not one half of such an exchange.

Finally, the genome itself can contradict its record (C28). Across all 2,518 external genomes, 26 records (1.0 percent) carried a genome far
from every genome of their recorded serovar or with fewer than half the sampled LT2 k-mers. Such records were seven times more common among genomes with
a wrong call (5 of 83 against 21 of 2,435, p 0.0013; preregistered, though not fully blind because three of the five were known before
the test was written), and the blind version, which leaves out the 13 allele-free resistant genomes, also held (3 of 70, p 0.028). Counting a record as mismatched when most of its ten nearest genomes belong to another serovar (post
hoc), 27 of the 125 external wrong cells, 20 false alarms and 7 misses, sit in mismatched records. Two adjacent records show the
consequence in both directions (post hoc): the record of an Enteritidis isolate carries a Saintpaul genome with blaTEM-1 and tet(A) and a susceptible
phenotype (two false alarms), while the record of a Saintpaul isolate carries a gene-free Enteritidis genome and an ampicillin and
tetracycline resistant phenotype (two misses). In the internal cohort, a read-level check found no sign that any of the 16 allele-free missed genomes
belongs to another serovar, but the planned comparison (round FV) failed as written, because the resistant control genomes carry plasmids
absent from the reference and match it less well than gene-free genomes do.

The clustering has a concrete origin in one batch (C29, Table 3, Figure 5). Mismatched records gather in consecutive BV-BRC numbers (30 pairs within
ten numbers against 1.9 expected, post hoc; this count uses a post hoc set of 36 records flagged by a majority-of-neighbours rule, not the
26 flagged by the preregistered rule above), 28 of those pairs among records of one 2012 batch of retail meat isolates sequenced by the FDA
arm of NARMS. A model in which each genome had slipped one position along that batch predicted, before we opened them, that two records
outside our cohort would carry Enteritidis genomes, and both did (preregistered; each had about a 5 percent chance, the share of
Enteritidis among the surrounding records). A third prediction failed as written, because the genome it relied on is a Typhimurium genome
that our rule over eight serovars could only call Saintpaul. The run list of the project then showed the whole pattern (post hoc): in 13
consecutive sequencing runs, the genome of each matched the serovar recorded for the next run, 13 of 13 when the last run is compared with
the first, and its own record in 1 of 13, a coincidence of two subspecies IIIa isolates in a row; random reassignment of the same 13 genomes
to the 13 runs never reproduced the pattern in 200,000 permutations (at most 11 matches; post hoc). The first run is a pork chop isolate
outside the strain numbering of the others, and the run after the set skips one strain number, consistent with 13 samples handled as one set;
runs just outside it matched their own records (8 of 8). Each of the eight runs checked sits under its own BioSample, and each of those eight
BioSamples records the same serovar as BV-BRC (preregistered), so the databases kept the links they were given: either each library holds the DNA of the next
isolate, or the metadata sheet slipped one row against the strain names, and public data cannot tell which. Resistance genes follow the
genome, so within the set the rotation accounts for three genomes with wrong calls and nine wrong cells, seven of them false alarms, including the
two adjacent records above. Two further checks that do not use serovar agree with it (preregistered). The deposited reads carry these genomes, which argues against an
assembly mix-up at the database for the runs it can speak to: reads of the two runs whose genome is subspecies IIIa matched the Typhimurium
reference at 0.20, those of two runs whose genome is Heidelberg at 0.74 (this measure separates subspecies IIIa from subspecies enterica, so
it is informative for three of these four runs, and we typed four of the 13 runs in the batch).
And the susceptibility results follow the rotation (scored after correcting a script that read blank phenotype fields as susceptible;
the MICs were then read with CLSI breakpoints): the record of strain N39849, whose results we had not examined, was resistant to
ampicillin, amoxicillin clavulanate, ceftriaxone, cefoxitin, sulfisoxazole and tetracycline and susceptible to chloramphenicol, exactly
what the blaCMY-2, sul2 and tet(A) of the genome one run earlier predict, while the strain whose record carries that genome was
susceptible to every drug tested; in the three pairs whose genome had gene calls, the genome agrees with the next record in 9 of 9 drug cells where the two records
differ and with its own in none (four of these cells were seen before the prediction was written). Among our cohort's other mismatched
records, the neighbour test did not detect a second rotation (C31): among 22 with neighbouring runs in the archive, the genome matched the
recorded serovar of an adjacent run in 6, against 4.4 expected from the serovars of the surrounding runs (p 0.24, preregistered), and the
chance model was calibrated on 88 eligible controls (22 matches against 17.7 expected); two of the six matches are members of the label
swaps described next, and one record the test missed, 590.12643, later behaved as an exchange of genomes with its neighbour, whose
serovar was written as an antigenic formula that our preregistered normalisation did not recognise (C33).

A scan of the whole project separates two kinds of record error (C32). Of the 11,038 runs of the FDA project, 1,730 could be typed by MLST
through BV-BRC. The scan recovered the rotated set (11 of its 12 links; preregistered instrument check), but its preregistered tests
elsewhere did not count as tests, because fewer runs could be resolved (1,635) than the 2,000 we had required; the instrument check's
threshold had been amended before the data were opened, to allow for two features of the set known from the earlier analysis. Descriptively, 43 of 1,635 resolvable
runs (2.6 percent) contradicted their recorded serovar, and the 32 outside the rotated set clustered (15 lay within two runs of another,
against 2.3 expected). Post hoc, six pairs of nearby runs had exchanged serovars: the genome of each matched the other's recorded serovar,
against 0.24 such pairs expected when genome types are shuffled among the discordant runs. In the four of these pairs whose two records
differ in susceptibility, unlike the rotated set, the resistance genes followed each record's own results in 10 of 12 comparisons; our
preregistered prediction that they would follow the partner failed. This is consistent with exchanged serovar labels rather than exchanged
genomes (the pairs themselves were selected post hoc), and fits the absence of wrong calls in the three of these records that belong to
our cohort. Descriptively, discordant runs outside the rotated set also matched an adjacent run's serovar more often than the local mix
predicts (13 against 6.3, a ratio of 2.1 against 1.5 for concordant runs; not a test). Conflicts between genome and
recorded serovar thus arise from at least two errors, and only the one that separates the genome from the strain's phenotype, as in the
rotated set, produced wrong calls. A check that does not use serovar had too few genomes for its planned test:
of the seven other cohort genomes in the project with a wrong call, one fitted the full susceptibility profile of an adjacent run, as
chance predicts (0.97 expected; the preregistered test needed ten genomes), which neither shows nor excludes further offsets; the chance
model was calibrated on 100 controls (55 fits against 43.5 expected).

Genome offsets are not confined to that batch (C33). A scan of the 24,002 *Salmonella* genomes with laboratory susceptibility panels
in BV-BRC (16,976 with a run accession, recorded serovar and sequence type; 14,933 resolvable) recovered the rotated set (11 of its 12
links), found 2.85 percent of resolvable records discordant with the serovar of their sequence type, one new three-record chain, and 14
further reciprocal pairs against 0.62 expected when genome types are shuffled across the whole collection (all preregistered; ten of
the 14 pairs lie in one project, and the first scoring dropped sequence types stored as bare numbers, which the independent
recomputation exposed, and was redone). We chose candidates from these results (post hoc) and tested them (preregistered). The record
next to 590.12643 (collected in 2010), the allele-free genome with missed sulfisoxazole and tetracycline resistance whose neighbour our
earlier normalisation had missed, carries a Heidelberg genome with sul1 and tet(B), as predicted, and its own record tested susceptible
to every drug tested (observed), as expected if the two records had exchanged genomes. In the chain (collected in 2011), the record that
follows the false-alarm genome 590.12691 tested resistant to sulfisoxazole and tetracycline, as predicted from that genome's sul2 and
tet(A), while 590.12691's own record was susceptible; the chain's first record, resistant to three drugs with a gene-free genome, is not
explained by it. These two offsets would account for two missed and two false-alarm cells of our cohort. In project PRJNA817369
(isolates collected 2014 to 2019), where 51 of 154 resolvable records were discordant (descriptive), genes in its ten candidate pairs
fitted the partner's phenotype in 19 comparisons and the record's own in 9, against our prediction; only five cells, in four pairs,
discriminated, because the two genomes gave the same call elsewhere, and all five fitted the partner. Genome offsets therefore recur
across projects, alongside the label swaps seen in the FDA project. For the seven remaining allele-free genomes with run accessions, a
neighbour within two runs carried genes covering the record's resistance in every case (preregistered, 7 against 3.2 expected from the
genotypes of the same projects), but correctly called resistant genomes of the same projects had a neighbour resistant to the same drugs
almost as often (18 of 26, post hoc), so this test does not separate offsets from the clustering of similar isolates in a batch. A search within five runs for the
other half of an exchange, a neighbour whose genome carries the missing genes while its own record is susceptible to those drugs, found one
weak candidate, at the rate chance predicts (1 against 1.9 expected; preregistered: at least one candidate, held; an excess over chance,
failed); the remaining allele-free misses are not
explained by close exchanges.

A standard typing method agrees with the k-mer calls (C30). Seven-gene MLST sequence types reported by BV-BRC for the same genome records placed every
resolvable mismatched record in a sequence type dominated by another serovar (10 of 10 by the preregistered rule, 14 of 14 by the neighbour
rule), against 4 of 2,377 records that the k-mer rule did not flag (preregistered). MLST did not reproduce the association with wrong calls
(1 of 68 against 13 of 2,319, preregistered, failed), because most mismatched records with wrong calls carry sequence types of serovars
outside the eight in the cohort, such as ST19 (Typhimurium) and ST869, which a rule built from the cohort cannot resolve. The two genomes
tested among those our threshold had placed outside subspecies *enterica* belong to subspecies IIIa (*arizonae*, post hoc): each contains
80 percent of the k-mers of an *arizonae* reference genome, against 18 percent of the Typhimurium reference and 1.5 percent of
*Escherichia coli* K-12, and two more genomes share their sequence type ST869; our preregistered guess that they were *E. coli*, possibly
the quality-control strain of the susceptibility test, failed. One further genome below the threshold is a single 317-kb contig and was not
typed. Four records of Enteritidis or Heidelberg isolates, three susceptible to every drug tested and one resistant to three drugs, carry
Typhimurium-like genomes with resistance genes (post hoc), accounting for 15 external false-alarm cells; one of them is in the rotated set.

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

In the scan as a whole the discordance is not disappearing (C34). Across collection years 2010 to 2022, in the 9,087 resolvable records that
carry a year, we could not detect a trend in either direction (logistic coefficient -0.013 per year, p = 0.43), so the preregistered
prediction of a decline failed; the yearly rates are themselves far from constant, from 0.17 percent in 2016 to 5.91 percent in 2019. In the
two most recent years the rate is 3.11 percent of 2,184 records (preregistered, held). Rates differ widely between projects: among the 13
projects holding at least 200 resolvable records they run from none of 328 to 6.25 percent of 432, and smaller projects reach higher still
(post hoc; Figure 6c). A preregistered prediction that records with a blank isolation source would be likelier to be discordant failed with
the opposite sign; post hoc, that field is near-constant within a project, so the comparison was between projects and its direction carries no
information.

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

The gene screen behind these counts agrees with an annotation we did not run (C36). On the 917 of these genomes that BV-BRC annotates, its
NDARO calls and ours agree on 3,666 of 3,668 class cells (99.95 percent; preregistered, held). Both pipelines read the same assemblies, so
this is concordance between two callers on one input over four drug classes, not accuracy about the isolates. The two exceptions are sul1 in
two genomes carrying the DT104 island, where the assembly holds one contiguous block covering the 3' 44 percent of the gene and ending at the
last k-mer position of its contig (post hoc); our half-the-gene rule calls the gene absent and BV-BRC's calls it present, although BV-BRC's
own row reports full identity and coverage for that gene on that assembly, which the public record does not let us reconcile. Both records are
matched-serovar controls genuinely resistant to sulfisoxazole, so an interrupted assembly rather than a metadata error is the likeliest
account of those two missed calls.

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

Externally, false alarms rather than misses dominate the residual: 71 of 125 wrong cells, and 71 of 100 among genomes that carry at least
one resistance allele (C10, Table 1). Of those, 84.5 percent sit on a genome whose serovar and allele set had never appeared in the archive
before, and three catalogue pairs account for most of them. Tools that rely on archive precedent, including a per-serovar catalogue audit and
a flag for weak gene calls, each recover two of 71. Narrowing the catalogue helps only where it is audited: dropping blaHERA for ceftriaxone
removes 23 external false alarms at no cost, while the narrowing chosen on the internal cohort, carried outward, adds 17 wrong cells because
blaHERA does confer ampicillin resistance there (C12). Whether a catalogue pair can be audited at all is set by rarity: 11 of 20 pairs were
auditable in these data, and for the one pair worth narrowing the sample needed followed the hypergeometric rarity curve to within 0.072; at
800 genomes, sampling the oldest isolates first detected it in every draw against 15 percent of random draws (C11).

The reads show what the false alarms are made of (Figure 2, Figure 4; C22). In 66 of 77 screenable false-alarm cells the gene that
triggered the call was present at single-copy depth, including all 23 cells of blaHERA with ceftriaxone (lowest 0.53); for these the error
lies on the phenotype side, in the catalogue entry, the biology of the gene or the tested culture. The other 11 carried the gene below
single-copy depth, and seven of them belonged to the internal cohort, where they made up most of its 11 false alarms. In three internal
genomes the triggering genes (sul2 with tet(A) in two, blaTEM, sul1 and tet(A) in the third) sat at 12 to 44 percent of single-copy depth,
consistent with a plasmid carried by part of the sequenced culture or with contamination of the sequenced DNA, and the surveillance
programme's own determinant calls omitted six of those seven genes, in agreement with the susceptible phenotype (post hoc). We had predicted
that at least 90 percent of false alarms would sit at single-copy depth, and that prediction failed; but only 5 of 77 cells were at trace
level and none was absent, below the share our preregistered reading rule required before treating sub-single-copy genes as a general
source of discordance. Below single copy, the false-alarm cells sit in six genomes, three internal and three external, and trace-level
cells in three of them. A random sample of 190 correctly called resistant cells sets the background (C24): 10 sat below single-copy depth,
all at 0.35 to 0.48, and none at trace level (a further 80 genomes added cells down to 0.20, still none at trace level). Internally, false
alarms were more often below single copy, 7 of 11 cells against 9 of 151 (one-sided p 6.0 × 10⁻⁶), though the cells cluster in genomes: 3
of 7 false-alarm genomes against 3 of 40 correctly called genomes (one-sided p 0.035). Trace-level depth occurred only among false alarms;
externally the two did not differ (4 of 66 against 1 of 39). The three internal genomes showed no excess of DNA from another species (C25): 2.4 to 4.1 percent of
their reads shared almost no k-mer with a Typhimurium reference genome, against a median of 7.6 percent in 40 control genomes, two of them
below every control; the planned instrument check, a control median below 5 percent, failed. The minority population is therefore more
likely *Salmonella*, a plasmid retained by part of the culture or a second *Salmonella* strain, which this test cannot tell apart, though
contamination is not excluded.

The same screen closed the remaining gap on the missed side (C23). In external genomes that carry other resistance genes, 19 of 27
screenable missed cells had no gene of the drug's class in the reads, as for the allele-free genomes. Five had a gene of the class that the
catalogue does not list for that drug: an AmpC gene of the FOX family with ampicillin and amoxicillin clavulanate, a plausible catalogue gap,
and blaTEM with ceftriaxone, which TEM-1 does not usually explain. One cell had only a trace, and two cells of one Kentucky genome carried
blaVIM at seven times single-copy depth although its assembly had not called the gene, the only candidate assembly dropout among all the
cells we screened. Its share of foreign reads (15.0 percent) lay between those of two other Kentucky genomes, so the blaVIM reads may
come from a multicopy plasmid of this culture that the assembly did not keep, although contamination is not excluded (C25). Across both cohorts, 74 of the 86 screened missed cells lacked any known
gene of the drug's class: 34 of 38 internal, 21 of 21 external cells in allele-free genomes and 19 of 27 in external genomes carrying other
genes (Figure 4).

### The intermediate policy is a hidden parameter

The two cohorts handle intermediate results in opposite ways, and scoring one cohort's catalogue under the other's policy moves the error
rate between 0.61 and 1.65 percent (C13).

## Discussion

The central finding is that residual discordance in *Salmonella* surveillance is, for missed resistance, mostly not a property of the
bacteria's genomes. Discordant isolates with identical resistance genotypes differ by two or more doublings, which the reproducibility of
broth microdilution would rarely produce; in 74 of 86 screened missed cells no known gene of the drug's class is present in the reads, and
the assembly missed a gene in at most one genome; and in the internal cohort the sequenced genomes look like susceptible strains, cluster in one batch sequenced years after
collection, come in runs of consecutive specimen numbers, and sit next to specimens whose genotype matches their phenotype more often than
chance. Each line of evidence alone admits other readings, including a mechanism outside the reference database. Together they are best
explained by a sequenced culture that was not the tested one. In one external batch the divergence can be traced to single runs: the
genomes of 13 consecutive runs each match the serovar recorded for the next run, the last matching the first, a pattern (post hoc) with which the raw
reads and the susceptibility results agree, and a one-position model had predicted two of these genomes before we examined them. Such offsets recur: a
scan of all genomes with laboratory panels found a second chain and an apparent exchange of genomes between neighbours in another project,
which would account for two false-alarm and two missed cells of our cohort, and candidate pairs in a third project whose genes, where
they differ, fit the partner's phenotype.

This reading is not new as an idea. McDermott and colleagues repeated both sequencing and susceptibility testing for every discordant isolate
in the original NARMS validation [1], laboratory guidance lists plasmid loss and mixed cultures among the causes of discordance [3], and the
isolate-level NARMS download carries a column for isolates that lost resistance on retest. What has been missing is a measurement of how
much of the residual this explains and of what it looks like in data, so that analysts and modellers can recognise it. The two-step gap,
the absence of genes from the reads, the lineage of the missed genomes, the batch, and the specimen order are each simple to compute and
together give a signature that does not require access to the original cultures.

The finding has three consequences. First, published concordance probably understates the agreement between genotype and phenotype in the bacteria
themselves, because part of the residual is sample divergence; in the internal cohort the lookup missed 7.0 percent of resistant cells in
the 2015 and 2016 isolates, nearly all sequenced retrospectively, and 1.8 percent in 2017 to 2022. Second, machine learning studies that train or evaluate on surveillance phenotypes should expect that the hardest cases are not
learnable from the genome, and a model that scores well on them deserves suspicion rather than credit. Third, programmes that sequence stored
isolates retrospectively should confirm the identity of the culture they sequence, for example by repeating a susceptibility test on it or by
checking a typing marker against the original record, before using the pair to validate genotypic prediction. In the rotated batch the
genome contradicts the recorded serovar in 12 of the 13 runs, so comparing an in silico serovar or sequence type with the record, which
costs nothing once the genome exists, would have exposed it. The same check also flags label errors that do no harm to resistance prediction:
in six nearby pairs of the same project, genes fitted each record's own phenotype in 10 of 12 comparisons where the records differed
(four pairs), as expected if only the serovar labels had been exchanged. In public data those harmless cases are the common one: across 575
discriminating cells, the genome of a flagged record fits its own phenotype 478 times and a neighbour's 97, so a programme that stops at the
flag spends most of its effort on records that predict resistance correctly. Checking whether a genome's genes fit its own record's phenotype
or a neighbour's separates the two wherever neighbouring records differ, but it is blunt: 12 of the 112 flagged records with at least one
discriminating cell fit one neighbour on all the cells they share with it against 4 of 550 controls. A different rule, every discriminating
cell against every neighbour and at least two of them, selects nine records instead, and seven of those nine carry no resistance gene at all,
so they fit any susceptible record. Requiring a gene-bearing genome and a resistant neighbour leaves two flagged records and two controls. The step
is a way to pick individual records worth a laboratory check, not a measurement of how many exist.

False alarms behave differently, although part of them may share the same origin: externally, a tenth of all wrong cells by the
preregistered rule, and a fifth by a post hoc neighbour rule, mostly false alarms, sit in records whose genome does not match the recorded
serovar. They do not concentrate in the internal retrospective batch, they dominate the external residual, and most sit on
genotypes with no precedent in the archive, which is exactly where every audit that relies on precedent goes blind. Catalogue narrowing
helps only where it is audited on the population it is applied to, and whether a catalogue entry can be audited at all is set by how rare
its carriers are. A surveillance programme can therefore state, for each entry, whether it was audited, and treat unaudited entries as
unknown rather than correct. The reads also suggest, post hoc, a second pattern: in three internal genomes the genes behind the false
alarms sat well below single-copy depth, consistent with a plasmid carried by part of the sequenced culture; correctly called genomes
never showed genes at trace level, and these genomes carried no excess of foreign DNA, although a second *Salmonella* strain cannot be
excluded. The surveillance programme's own calls, unlike the public annotation, left most of these genes out. Flagging genes called at trace depth, below a fifth of single-copy depth, would catch such calls without flagging correct ones; flagging
every gene below single copy would flag more correct calls than false alarms (34 of 444 correct internal cells). The policy for intermediate results must be stated alongside any error rate, since it alone moves the rate
between 0.61 and 1.65 percent.

How far these findings travel is mixed. The read-level absence of genes held for every screened allele-free missed genome of the external
cohort, and at chromosome-wide resolution 8 of 11 external allele-free resistant genomes sat among susceptible strains, and one of the
exceptions is a susceptible Enteritidis genome recorded as a resistant Saintpaul. The batch did not: external allele-free resistant genomes are old
isolates sequenced long after collection, but so are the external false alarms, and the age of an isolate carries older methods, older
breakpoints and older catalogue mismatches along with longer storage. The batch effect should therefore be read as a property of one
programme's retrospective sequencing of 2015 and 2016 isolates rather than as a general law of retrospective sequencing.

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

The internal cohort is a single serovar from one programme, and the mechanism evidence other than the read-level screen comes mostly from
it; the external lineage result rests on 11 genomes in four serovars. The internal era effect holds within submitting regions and with a
homogeneous size across them, which excludes a single laboratory accounting for all of it, but a NARMS region groups many laboratories, so
laboratory error itself is not excluded; the data carry no submitting-laboratory or sequencing-run identifier, and era and batch remain
confounded within a region. A further confounder emerged post hoc and we report it against ourselves: the allele-free missed genomes are
concentrated in one core-genome lineage more sharply than in one era, and within that lineage the era contrast does not reach
significance on the genomes available. A clade carrying a mechanism outside our catalogue would produce the same pattern. The lineage being
comparatively susceptible, and the complete absence of class genes from the reads, argue against that reading, but neither excludes it; and
the clustering is not independent of the lineage result reported earlier: that result's mixture model runs on the same core-SNP clusters,
and its nearest-neighbour measure, computed from accessory genes, reflects the same relatedness, so we treat them as one line of evidence
rather than two. The
read-level screen covered 86 of 92 missed cells and 77 of 82 false alarms; the rest had no read run or no single-copy anchor. Counting foreign
reads showed no excess over controls, which argues against contamination by another species without excluding it (the planned
instrument check failed), and it cannot detect a second *Salmonella* strain, for the three sub-single-copy genomes and for the blaVIM
genome. One analysis (round FS) was scored once on an interim subset after a machine interruption, before the full set was complete; the
final result had the same direction. In the rotated batch and in the later offsets, public data cannot tell whether the libraries or the
metadata moved, and no laboratory has confirmed any of them. Of the preregistered predictions in the public-database and read-level rounds, sixteen failed, and they are worth listing because they bound the claims
above. That the association outside the cohorts would be at least twofold: it was 1.92 as an odds ratio, 1.71 as a rate ratio. That
discordance would fall across collection years: we could detect no trend in either direction. That records with a blank isolation source
would be likelier to be discordant: the sign reversed, and that field turns out to be near-constant within a project, so its direction says
nothing. That our gene calls would agree with an independent annotation better for sulfonamide and tetracycline than for beta-lactams:
beta-lactam agreement was complete. That discordant records would fit a neighbour's phenotype more often than their own: they fit their own
five times more often. That the gap to controls on that measure would reach 15 points: it reached 12.5. All four predictions about
PRJNA183848, where we expected a batch displaced by a fixed step and found none. That at least 80 percent of BioSample serovars would match
the record: seven of nine did, and post hoc both exceptions are the same antigenic formula written two ways, so the shortfall was in our
normalisation code rather than in the data. That at least one BioSample would side with the genome: none did, which is the reading that
places the error upstream of both databases. That at least 15 percent of discordant records in the replication project would fit a
nearby record: 9.5 percent did. That the association would have the same size in every project: a Breslow-Day test rejected a common odds
ratio, which is why we do not report the within-project estimate as a single magnitude. And two predictions of the protein-level repeat of
the read screen: that at least 85 percent of the screened missed cells would show no protein signal for the class, where 24 of 73 did, and
that at most seven cells would show a signal the nucleotide screen had missed, where 49 did. Four preregistration amendments
(rounds GD, GH, GL and GN) were saved after the
corresponding data download had started but before any outcome was opened or scored, and the clock times written inside the later
preregistrations are estimates; the file creation times are the record. Six coding errors are disclosed, and the faulty console is kept beside the
corrected one wherever the error had produced a scored console: one scoring error found by the independent recomputation, a negated boolean
column that inflated two denominators, genome keys read as floating point, a database filter whose value needed quotes and silently returned
nothing, blank phenotype fields read as susceptible, and a set of marker genes not matched to the drug class. Two of the six changed a
preregistered outcome, both from failed to held: the blank phenotype fields turned prediction GC1, and the marker genes turned prediction
GS4.
Discordant genotype-twin pairs share genomes: the 29,906 internal pairs rest on 42 minority-side genomes, and for sulfisoxazole 8 of 10
of those have a twin within one doubling. Absence of every known gene of
the class from the reads fits plasmid loss, a mix-up of cultures or two different isolates, and also a resistance mechanism outside the
reference database; our data cannot assign each genome to one of these, and the lineage and neighbour analyses favour other strains for some
genomes but not for all. We did not verify how or when the retrospectively sequenced isolates were retrieved from storage. Our storage test is also
weaker than it first appears: it measures gene depth in genomes the lookup called correctly, so it can detect partial or gradual loss, and
complete loss of a plasmid leaves no depth signature at all, which is the pattern the missed cells show. It therefore constrains gradual loss
and does not exclude complete loss. NARMS reports MICs
censored at both ends of the dilution range, which limits the analysis of where missed cells sit on the scale to two drugs. We could not join the CDC flag for isolates
that lost resistance on retest because the public copy requires a login. Several observations were made after seeing the data (the runs of
specimen numbers, the external neighbour matches among multidrug phenotypes, the length difference restricted to allele-free genomes, the
false alarms in old external genomes), and several results are descriptive (adjacency in the intermediate band, the position of missed
cells on the scale, the multi-class misses); all are labelled as such. Years 2019 to 2022 were marked preliminary in the NARMS download. The assembly length signal reported in an earlier analysis did not replicate in the external cohort when pooled.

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
