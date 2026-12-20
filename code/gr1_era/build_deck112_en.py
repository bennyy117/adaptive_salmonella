"""Deck 112, English: a summary of everything researched. Findings that held or look promising get their own slides; every direction that failed goes on one slide.
Per the request of 13/12/2026: black text on white, one text colour, no dashes and no bullet dots (build_newgap_deck.clean blocks those characters).
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/112_what_we_found.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 3.05, 11.9, 1.4, ["What the research found"], size=BIG, bold=True)
    for sh in list(s.shapes):  # slide dau chi giu tieu de, bo so trang
        if sh.has_text_frame and sh.text_frame.text.strip() == "01":
            sh._element.getparent().remove(sh._element)


def data(prs):
    s = blank(prs, "Data and approach")
    table(s, [
        ["Group", "Genomes", "Source"],
        ["Internal cohort", "1,167 Typhimurium", "CDC NARMS programme, 2015 to 2022"],
        ["External cohort", "2,518, eight serovars", "BV BRC database"],
        ["Database scan", "24,002 records", "Every Salmonella record with a laboratory panel in BV BRC"],
    ], top=1.35, first_col=3.6, row_h=0.50)
    body(s, ["For each genome I called resistance genes with a lookup of 30 gene families, compared the calls with the laboratory phenotype, and "
             "then looked for the cause in every cell where the two disagreed.",
             "Every round of analysis was preregistered before its data were opened: the question, numbered predictions with a stated confidence, "
             "and a rule for reading the result written in advance. Predictions that failed are reported as failed, never rewritten."],
         top=3.75, height=3.0)


def lookup(prs):
    s = blank(prs, "No learned model beats the gene lookup")
    body(s, ["I tried two classes of learned model on the same data: the graph network from the GR1 project and an L1 regression. Neither "
             "improved on the 30 family lookup. The published graph network had a collapsed output layer; once repaired, it called exactly the "
             "genomes the lookup called, which means it had learned the lookup back.",
             "The hardest test: looking only at genomes the lookup calls susceptible, a model trained on one cohort and tested on the other gave a "
             "ROC area of 0.481, worse than a coin, and caught 0 of 41 resistant cases. There is nothing left in the genes for a model to find.",
             "So the residual is not a modelling failure. Its cause lies elsewhere, and the next slides go looking for it."], top=1.45, height=5.2)


def not_noise(prs):
    s = blank(prs, "The residual is not measurement noise")
    body(s, ["If the disagreement were only noise in reading the MIC, two strains with the same genotype but opposite labels would sit one "
             "doubling apart. Among 29,906 such discordant pairs in the internal cohort, 99.93 percent sit two or more doublings apart, while a "
             "model of one step noise produces only 2.6 to 17.6 percent.",
             "One step noise does exist, but it lives inside the intermediate band, the 91 cells that surveillance discards. For the two drugs "
             "whose MIC scale still resolves, nine of ten missed cells sit at the top of the scale: these are strongly resistant strains, not "
             "strains near the breakpoint.",
             "One limit I must state: the pairs share genomes, 29,906 pairs resting on 42 genomes on the smaller side, and sulfisoxazole is "
             "the exception."], top=1.45, height=5.2)


def gene_absent(prs):
    s = blank(prs, "The gene is absent from the sequenced DNA")
    body(s, ["This is the central finding. I read the raw sequencing reads of each missed cell directly, bypassing the assembly. In 74 of 86 "
             "cells that could be screened, there is no gene of that drug class at all, not even a trace, while every positive control shows its "
             "gene at single copy depth.",
             "So this is not bioinformatics dropping a gene: the gene is not there. A resistant strain with no resistance gene is hard to explain "
             "with biology and easy to explain if the culture that was tested is not the culture that was sequenced. Many of these genomes are "
             "missed in several drug classes at once.",
             "I checked again at protein level, to catch distant relatives of known genes. After correcting for background, only 5 of 73 cells "
             "rise above it, and only just. The measure is genuinely sensitive: in 18 of 19 truly resistant genomes it recovered every family "
             "the assembly had called."], top=1.45, height=5.2)


def locus(prs):
    s = blank(prs, "No mutation in efflux regulators or porins")
    body(s, ["The rival reading still standing was a mechanism that is not acquired at all: a broken regulator such as ramR, acrR or marR opens "
             "the AcrAB TolC efflux pump, and a broken porin lets less drug into the cell. These act on beta lactams, chloramphenicol and "
             "tetracycline, most of the drugs in question, and before this round no analysis had looked there.",
             "I rebuilt seven chromosomal loci from the raw reads of 46 Typhimurium genomes. Calibrated first on three public genomes with an "
             "annotated ramR mutation, the method recovered all three, one of them a codon off, with not one false positive on a genome of the "
             "reference's own serovar.",
             "The result: none of the 17 missed genomes carries a loss of function change in any of the seven genes, and neither do the 19 twins. "
             "All four preregistered predictions held. Two missed genomes carry a marO regulatory SNP that no twin carries, but two twins carry "
             "one three bases away, 2 of 17 against 2 of 19, so this is a variable stretch, not a signal.",
             "The limits: for five of the seven genes the standard annotation already looks, so for them this is a cross check, and the method "
             "does not measure expression."],
         top=1.45, height=5.2)


def batch(prs):
    s = blank(prs, "One retrospective batch, and not one laboratory")
    body(s, ["15 of the 16 gene free missed genomes are 2015 and 2016 isolates sequenced retrospectively, two to three years after collection. The "
             "lookup missed 29 of 413 resistant cells in those two years, against 9 of 508 in 2017 to 2022. Four of the sixteen sat beside a "
             "specimen whose genotype matched their phenotype, against 0.26 expected.",
             "A mishap at one submitting laboratory would produce exactly this picture. So I stratified by the ten NARMS submitting regions: the "
             "era effect holds inside every region, Mantel Haenszel odds ratio 3.41 with p 0.0012, its size is uniform across regions, and the "
             "missed cells fall in six different regions.",
             "The limit: a region contains many laboratories, so this rules out one laboratory explaining everything, not laboratory error in "
             "general."], top=1.45, height=5.2)


def rotation(prs):
    s = blank(prs, "Thirteen sequencing runs rotated by one position")
    body(s, ["This is the one place I caught the mechanism directly. In a 2012 FDA batch, the genome of each of thirteen consecutive runs matches "
             "the serovar recorded for the next run, thirteen of thirteen, the last wrapping round to the first. In 200,000 random arrangements "
             "none reached thirteen.",
             "A one position model predicted the genomes of two records before anyone had opened them, and both were right. The raw reads confirm "
             "those genomes. And the susceptibility results follow the rotation: the next record is resistant to exactly the six drugs that the "
             "genes of the previous run explain.",
             "Offsets of this kind recur in a few other BV BRC projects. Public data cannot tell whether the reads or the metadata sheet moved, "
             "and no laboratory has confirmed any of them."], top=1.45, height=5.2)


def two_kinds(prs):
    s = blank(prs, "Two kinds of record error, only one harmful")
    body(s, ["Records whose genome contradicts the serovar on the label gather where the lookup is wrong: 5 of 83 genomes with a wrong call, "
             "against 21 of 2,435 genomes called correctly.",
             "But a contradicting record is not always a misplaced genome. Over 575 discriminating cells across the whole database, the genome "
             "fits its own record's phenotype 478 times and a neighbour's 97 times: most are simply a mislabelled serovar, harmless for "
             "predicting resistance. The misplaced genomes are a minority, but they are 4.48 times as common among contradicting records as "
             "among controls.",
             "Hence a two step check: compare the serovar inferred from the genome with the record to raise a flag, then ask whose phenotype the "
             "genes fit, to separate a harmless label error from a genome attached to the wrong strain."], top=1.45, height=5.2)


def outside(prs):
    s = blank(prs, "Beyond both cohorts")
    body(s, ["Across 936 public records outside both cohorts, records whose genome contradicts their serovar carry a wrong call 22.2 percent of "
             "the time, against 13.0 percent for matched controls, 1.71 times as often. The kind of error differs too: false alarms are far "
             "commoner, odds ratio 4.28, the direction expected when the genome carries genes the tested culture lacked.",
             "Compared inside each project the association still holds, Mantel Haenszel 1.75, so differences between projects do not create "
             "it. But its size is not uniform across projects: this is a few incidents in a few projects, not a background rate of the database.",
             "And the serovar flag is not an indirect count of genes: adjusted for gene content, its odds ratio rises, from 1.92 to 2.17."],
         top=1.45, height=5.2)


def external_check(prs):
    s = blank(prs, "The gene finder was checked from outside")
    body(s, ["The whole argument rests on my own gene finder, so I compared it with an annotation that is not mine: NDARO, run by BV BRC on the "
             "same 917 assemblies. The two agree on 3,666 of 3,668 drug class cells.",
             "The only two disagreements are one sul1 gene truncated exactly at the edge of a contig, measured rather than assumed. My fast screen "
             "also matched the 100 base window method on 380 of 380 cells.",
             "The manuscript was held to the same standard: every number in its main text traces to a file written by a machine, and an "
             "independent recomputation runs 1,328 checks with no mismatch."], top=1.45, height=5.2)


def small(prs):
    s = blank(prs, "The mechanism is real, and small")
    body(s, ["In public data, contradicting records account for about 2 to 3 percent of records with a wrong call. I bootstrapped that figure "
             "two ways. Resampling records gives 0.6 to 3.8 percent. Resampling whole projects, because records in one project are not "
             "independent, gives minus 0.2 to 5.4 percent, which contains zero.",
             "This number weakens the paper, and I keep it because it is true. It stops anyone reading this work as saying that sample "
             "provenance explains most of the gap between genotype and phenotype.",
             "The contribution is therefore not the size of the mechanism but the anatomy of the residual: showing that part of it is an error of "
             "sample provenance rather than biology, measurable in public data, and separable by one cheap check."], top=1.45, height=5.2)


def false_alarms(prs):
    s = blank(prs, "Promising: false alarms carry a trace signature")
    body(s, ["False alarms, where the lookup calls resistance and the laboratory measures susceptibility, have a different anatomy from misses. "
             "66 of 77 false alarm cells carry the gene at single copy depth: the gene is real, so the error lies with the phenotype or the "
             "catalogue, including all 23 ceftriaxone cells with blaHERA.",
             "Most striking: 7 of 11 internal false alarms carry the gene at only 12 to 44 percent of single copy depth, a plasmid present in only "
             "part of the culture. Among 190 randomly chosen correct calls, none sits at trace level. So trace level is a signature that could be "
             "used to screen false alarms.",
             "Still open: a plasmid in part of the population cannot yet be told apart from a mixed sample."], top=1.45, height=5.2)


def one_lineage(prs):
    s = blank(prs, "The open question most worth pursuing: one lineage")
    body(s, ["11 of the 16 missed genomes fall in a single lineage cluster built from core genome SNPs. Against genomes of the same era with a "
             "resistant label, the chance probability is 0.001. And lineage beats era: inside the cluster 10 of 23 resistant labelled genomes "
             "carry no gene, outside it 5 of 97, while the era contrast inside the cluster does not reach significance.",
             "That opens a reading I had not tested: a clade carrying a mechanism outside the catalogue. Two things argue against it. The cluster "
             "is the cohort's large susceptible lineage, three and a half times poorer in resistant labels. And in the external cohort the "
             "matching genomes do not concentrate: they span six serovars and seven sequence types, nearly half in types where resistance is rare.",
             "I report this although it weakens the batch story. It is not blind: the cluster labels had been printed before."],
         top=1.45, height=5.2)


def method(prs):
    s = blank(prs, "How the work was done, and why it can be trusted")
    table(s, [
        ["Record", "Count"],
        ["Real tests from the second night, of which failed", "674 and 216"],
        ["Real tests in all rounds, of which failed", "732 and 229"],
        ["Checks in the independent recomputation", "1,328, no mismatch"],
        ["Independent audits of the manuscript text", "thirteen"],
    ], top=1.35, first_col=7.0, row_h=0.48)
    body(s, ["Every round was preregistered before its data were opened, and every failed prediction appears in the paper with its reason. The "
             "audits found and fixed every overstatement, including errors introduced by the previous round of corrections."],
         top=4.15, height=2.4)


def failures(prs):
    s = blank(prs, "Directions that failed")
    table(s, [
        ["Direction tried", "Why it failed"],
        ["The graph network from GR1", "Collapsed output; repaired, it only relearned the lookup"],
        ["A twin based recheck as a product", "NARMS already retests every discordant cell, more cheaply"],
        ["Narrowing the gene catalogue", "Pays in one cohort, hurts in the other"],
        ["A tool to catch false alarms", "84.5 percent sit on genotypes never seen before"],
        ["Missed genomes shorter than twins", "Did not replicate in the external cohort"],
        ["A retrospective batch externally", "Did not replicate, confounded with isolate age"],
        ["A storage plasmid loss test", "Cannot detect complete loss"],
        ["A twofold association outside", "Only 1.92, below the bar set in advance"],
        ["Four predictions on PRJNA183848", "All four failed"],
        ["Fitting a neighbour as a criterion", "Gene free genomes fit any susceptible record"],
        ["The protein screen threshold", "Calibrated on random sequence, the wrong null"],
        ["A uniform size across projects", "Breslow Day rejected it, p 0.0021"],
    ], top=1.2, first_col=5.0, row_h=0.405)
    text(s, 0.72, 6.6, 11.9, 0.4, ["Overall, 229 of 732 preregistered predictions failed, and every one of them is in the paper."])


def status(prs):
    s = blank(prs, "Where the paper stands")
    body(s, ["The submission draft is finished, aimed at Microbial Genomics: an abstract under 250 words, seven figures, a complete reference "
             "list, and a source for every claim. Every finding above is in the paper, including the ones that weaken it.",
             "Three things remain that only the owner of the project can do: a confirmation from the laboratory that holds the strains, author "
             "and funding details, and depositing the code and result files in a public repository.",
             "The scientific question most worth pursuing is the single lineage: a third cohort with standard SNP clusters would show whether it "
             "is a biological clade or simply the pool from which a misattached genome is most likely to come."], top=1.45, height=5.2)


ORDER = [title, data, lookup, not_noise, gene_absent, locus, batch, rotation, two_kinds, outside, external_check,
         small, false_alarms, one_lineage, method, failures, status]


def build():
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    vi.PAGE["n"] = 0
    for f in ORDER:
        f(prs)
    prs.save(OUT)
    print(f"wrote {OUT} with {len(prs.slides)} slides")


if __name__ == "__main__":
    build()
