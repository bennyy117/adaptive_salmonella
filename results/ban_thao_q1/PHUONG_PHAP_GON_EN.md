# Methods, concise version for submission (draft text, English)

> Condensed from `PHUONG_PHAP_EN.md`, which becomes the Supplementary Methods with every parameter.

## Cohorts and labels

The internal cohort comprises 1,167 *Salmonella enterica* serovar Typhimurium genomes from the CDC NARMS human isolate programme
(2015 to 2022), each with broth microdilution MICs and NARMS interpretations for ampicillin, amoxicillin clavulanate, ceftriaxone,
chloramphenicol, sulfisoxazole, cefoxitin and tetracycline; intermediate interpretations (91 cells) were excluded. Panel composition,
testing and interpretation follow the published NARMS protocols [5]. In this programme state
laboratories sequence the isolate and CDC tests it, then matches the two records. The external cohort comprises 2,518 genomes of eight
serovars from BV-BRC with laboratory phenotypes, intermediate merged into resistant.

## Gene lookup, audit and genotype twins

AMRFinderPlus calls were collapsed into 30 gene families, and a family-by-drug catalogue was audited on the other cohort before scoring,
so that no catalogue was evaluated on the data that shaped it. Two genomes are genotype twins when they share serovar and exactly the same
set of acquired alleles; distances between MICs were counted on a ladder of all observed values, including intermediate ones, and are lower
bounds because NARMS MICs are censored.

## Read-level screen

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

## Lineage, batch and order

Internal lineages were clusters built by average linkage on a 126,087-position core-SNP alignment of the cohort, not NCBI SNP clusters, and the share of allele-free resistant genomes resembling resistant lineages was
estimated with a two-component mixture validated on control draws. Externally, assemblies were described by the presence of 200,000
k-mers sampled from the LT2 chromosome, and resistant genomes were counted among each genome's ten nearest neighbours. A genome was
retrospective when its sequencing record came two or more years after collection. Specimen order used NARMS specimen numbers internally;
for each allele-free missed genome we asked whether a specimen within two numbers carried a genotype matching its seven-drug phenotype,
against random placement among gene-free genomes of the same year.

## Records whose genome contradicts them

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

## Preregistration and recomputation

Every analysis round was preregistered with numbered predictions, confidences, a reading rule and an emptiness rule before its data were
examined; four amendments were saved after a download had started but before any outcome was examined. Predictions are reported as passed,
failed, not a test, or withdrawn where a round's target was later found unsound; across all rounds 230 of 734 real tests failed. An independent script using different code paths recomputed most
reported numbers (1,365 checks, no mismatch), and it exposed one scoring error, which we corrected and report. A separate check confirms
that each of the 493 numbers in the main text above appears in a machine-written console, a results table, or a parameter of the measuring
code; that establishes provenance, not that a number is attached to the right claim, which is what the manuscript audits tested.
