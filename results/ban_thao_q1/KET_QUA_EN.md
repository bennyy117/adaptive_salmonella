# Results (draft text, English)

> Every number is traced in `KHUNG_BAN_THAO_EN.md` (claims C1 to C49). Revised on night 36 and again on night 56, each time after an
> independent audit of every number against its source; results labelled descriptive or post hoc were not preregistered.

## No learned model improves on the gene lookup

Across seven drugs, a lookup of 30 acquired resistance gene families, with the catalogue audited on the other cohort, misclassified 49 of
8,078 labelled cells in the internal cohort (0.61 percent) and 125 of 12,071 in the external cohort (1.04 percent; Table 1), in line with
published concordance for non-typhoidal *Salmonella* (C2). Learned models did not add to it (C1). A graph convolutional network retrained
on the same genomes, scored at the lookup's own calling budget on five drugs in 234 internal test genomes, selected the same genomes as the
lookup to within one or two (the originally published run overlapped on only 44 of 98), and on the external cohort it made 88 expected
misses against the lookup's 24. In the external cohort, among genomes the lookup called susceptible for ampicillin, sulfisoxazole and
tetracycline, an L1-regularised logistic regression on the same gene families, trained on the internal cohort, separated the 41 resistant
cells from the rest with a pooled ROC area of 0.481 and, at a budget equal to the number of resistant cells, recovered none of them;
allele-level features gave 0.455 and again none of 41. On these cells, a model built from the same gene content does no better than chance.

## The residual is not measurement noise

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

## The sequenced DNA lacks the resistance genes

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

## The missed genomes look like other strains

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

## False alarms and what cannot be audited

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

## The intermediate policy is a hidden parameter

The two cohorts handle intermediate results in opposite ways, and scoring one cohort's catalogue under the other's policy moves the error
rate between 0.61 and 1.65 percent (C13).
