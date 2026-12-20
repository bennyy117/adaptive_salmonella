# Methods (draft text, English)

## Cohorts and phenotype labels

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

## Gene catalogue and audit

Resistance genes were called with AMRFinderPlus and collapsed into 30 gene families. A family-by-drug catalogue was revised by an audit on
the cohort it was learned from: a listed pair was removed when at least 10 genomes carried that family alone (no other listed family for the
drug) and at most 25 percent of them were resistant; an unlisted pair was added when at least 10 genomes carried it alone, at least 75 percent
were resistant, and at most 25 percent of genomes carrying no listed family were resistant. When scoring one cohort, the catalogue was
audited on the other, so that no catalogue was evaluated on the data that shaped it.

## Identical-genotype pairs

Two genomes form an identical-genotype pair when they share serovar and exactly the same set of acquired resistance alleles (intrinsic mdsA
and mdsB removed). A pair is discordant for a drug when the two binary labels differ.

## MIC ladder and distances

For each drug the ladder is the sorted set of distinct MIC values observed among **all** genomes with an MIC, including those with
intermediate interpretations. Building it from labelled genomes only removes the step occupied solely by intermediate values (16 mg/L for
AUG, CHL and FOX; 8 mg/L for TET) and makes two-step gaps look adjacent. The distance between two MICs is the absolute difference of their
positions on this ladder. NARMS MICs are censored at both ends of the tested range, so all distances are lower bounds.

## Assembly statistics (supplementary analysis)

Assembly length, contig count and N50 for internal genomes were taken from NCBI assembly records. Each genome missed by the catalogue was
compared with the median of its identical-genotype twins (at least two other genomes), and differences were tested with a one-sided
Wilcoxon signed-rank test.

## Read-level screen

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

## Lineage, batch and specimen order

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

## Prospective scoring

Time-ordered analyses used, for each scored year, only genomes collected in earlier years as the archive, and scored every year after the
first year that contained any scorable cell.

## Preregistration and independent recomputation

Every analysis round was preregistered with numbered predictions, stated confidences, a fixed reading rule and an emptiness rule before
any code was run on the data it concerned. Predictions are reported as passed, failed, not a test, or withdrawn where a round's target was later found unsound; across all rounds 230 of 734 real
tests failed (216 of 674 from the second night on). Reported numbers were recomputed by an independent script that uses different code paths (rank-based ROC areas in place
of library routines, explicit pair enumeration in place of count tables, long-format group-bys in place of nested loops); the final run
performed 1,365 checks with no mismatch. A separate check (`code/gr1_audit/soat_so_ban_thao.py`) confirms that each of the 493 numbers in
the main text of the concise version appears in a machine-written console, a results table, or a parameter of the measuring code. That
establishes where every figure came from; it does not establish that a figure is attached to the right claim, which is what the twelve
manuscript audits tested, and which is where the errors we report were found.
