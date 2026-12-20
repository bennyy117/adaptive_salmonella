# Introduction and Discussion, concise version for submission (draft text, English)

> Condensed from `BAN_LUAN_EN.md`; references are the same.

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
