# Introduction and Discussion (draft text, English)

> References marked with a number in square brackets are listed at the end; each was read or checked during the novelty search of
> 21/12/2026 (`results/tinh_moi_20261221/DANH_GIA_TINH_MOI_VI.md`).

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
