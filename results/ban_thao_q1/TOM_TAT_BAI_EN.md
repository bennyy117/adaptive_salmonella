# Abstract, importance and data availability (draft, English)

> Numbers are traced in `KHUNG_BAN_THAO_EN.md`.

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

## Extended summary (internal, not for submission)

**Objectives.** Genomic prediction of antimicrobial resistance in non-typhoidal *Salmonella* agrees with phenotypic testing about 99 percent
of the time. We asked what the remaining discordance is made of: unknown biology, measurement noise, or divergence between the culture that
was sequenced and the culture that was tested.

**Methods.** We analysed 1,167 *Salmonella* Typhimurium genomes from United States surveillance (2015 to 2022) and 2,518 genomes across eight
serovars from a public resistance database. We scored a lookup of acquired resistance gene families audited on the other cohort, compared it
with learned models, measured MIC distances between discordant genomes with identical resistance genotypes, screened the raw sequencing
reads behind the lookup's wrong cells (86 of 92 missed cells and 77 of 82 false alarms across both cohorts) and of controls for genes of the
drug's class, and examined the lineage, sequencing batch and specimen order of discordant genomes. Analysis rounds were preregistered, and an
independent script recomputed most reported numbers (1,365 checks).

**Results.** Neither learned model improved on the gene lookup: in the external cohort, among genomes the lookup called susceptible, a linear
model trained on the internal cohort ranked the 41 resistant cells of three drugs no better than chance (ROC area 0.481). Of 29,906
discordant internal genotype-twin pairs, resting on 42 minority-side genomes, 99.93 percent differed by two or more doublings, against at most 17.6 percent under a one-step noise
model. No known gene of the drug's class was present in the reads of 74 of 86 screened missed cells (34 of 38 internal; 21 of 21 external
cells in allele-free genomes; 19 of 27 in external genomes carrying other genes); nine cells carried a gene of the class that the catalogue
does not list, and one genome had a gene in its reads that its assembly did not call. In the internal cohort, allele-free genomes resistant
to two or more classes belonged to susceptible lineages, 15 of the 16 allele-free missed genomes came from a batch sequenced two to three years after
collection, and adjacent specimens carried genotypes matching their phenotypes more often than expected (4 of 16, p 0.0002, two matches
seen in advance; 2 of the other 14 post hoc, p 0.021). Externally, chromosome-wide k-mer neighbourhoods placed 8 of 11 allele-free resistant genomes among susceptible strains, and records whose genome contradicts
the recorded serovar were seven times more common among genomes with a wrong call. In one 2012 batch, the genomes of 13 consecutive runs
each matched the serovar recorded for the next run, the last matching the first (post hoc); a one-position model had predicted two of
these genomes before they were examined.
The retrospective batch could not be separated from isolate age externally. False alarms had a different anatomy: 84.5 percent of external false alarms sat on genotypes
without archive precedent, and 66 of 77 screened false-alarm cells carried the triggering gene at single-copy depth; seven of the remaining
11, in three internal genomes, carried it at 12 to 44 percent of single-copy depth (post hoc), and four of these cells, in two genomes,
were at trace level, which none of 190 randomly chosen correct calls reached.

**Conclusions.** Missed resistance in genomes without resistance genes is best explained by divergence between the sequenced and the tested
culture, not by biology a better model could learn, and in one batch it can be traced to a rotation of sequencing runs. Surveillance programmes should verify the identity of isolates sequenced from storage,
report batch structure with concordance, state their intermediate policy, and mark catalogue entries that could not be audited.

## Importance

Resistance prediction from genomes is replacing phenotypic testing in surveillance, and the small residual disagreement is the target of a
growing machine learning literature. Our results indicate that, for missed resistance, the residual is largely a property of the samples
rather than of the bacteria: the genes are absent from the sequenced DNA, and for some of those genomes the lineage and neighbour evidence points to a different strain. This changes how concordance
should be reported, how retrospective sequencing should be quality controlled, and what models trained on surveillance phenotypes can
legitimately learn.

## Data and code availability

All genomes are public: internal genomes under the NCBI BioSample accessions listed in the supplement (NARMS isolate data from NARMS Now),
external genomes under their BV-BRC identifiers, and raw reads under the ENA run accessions listed in `results/doc_tho_20261222`, `doc_tho_20261224`,
`doc_tho_20261225`, `doc_tho_20261226`, `lech_ban_ghi_20261228`, `lech_mot_20261229`, `xoay_20261230`, `quet_du_an_20261231`, `trao_20270101` and
`lang_gieng_kh_20270102`; external assemblies were read from the public BV-BRC API. The read screen uses the NCBI AMRFinderPlus reference database version 2026-10-29.1. All analysis code,
preregistration files, consoles and the independent recomputation script are in the project repository.
