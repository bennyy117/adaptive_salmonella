"""Deck 96, English: the thirty sixth night, every wrong cell read, and an independent audit of the drafts (24/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/96_every_wrong_cell.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Missed genes are absent, false alarm genes are present,", "sometimes in only part of the culture"],
         size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Tonight I read the raw reads behind every remaining wrong cell of the lookup in both cohorts. On the missed side, 74 of 86 screened "
        "cells have no known gene of the drug class at all. On the false alarm side, 66 of 77 carry the gene that triggered the call at single "
        "copy depth, so the error lies with the phenotype or the catalogue.",
        "The surprise is in the internal cohort: 7 of its 11 false alarms carry the genes at 12 to 44 percent of single copy depth, as if a "
        "plasmid were held by only part of the sequenced culture, or the DNA were contaminated. Before that, an independent audit found about twenty errors in my manuscript drafts.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["24 December 2026, thirty sixth night"])


def giai_phau(prs):
    s = blank(prs, "What the reads say about every wrong cell")
    table(s, [
        ["Wrong cells of the gene lookup", "Internal missed", "Internal false alarms", "External missed", "External false alarms"],
        ["No known gene of the drug class in the reads", "34", "", "40", ""],
        ["Gene of the class, not listed for this drug", "4", "", "5", ""],
        ["Triggering gene at single copy depth", "", "4", "", "62"],
        ["Gene below single copy depth", "", "7", "1", "4"],
        ["Gene in the reads, not called by the assembly", "", "", "2", ""],
        ["Reads not screened", "", "", "6", "5"],
    ], top=1.3, first_col=4.6, row_h=0.43)
    body(s, ["This is Figure 4 of the paper. Every one of the 49 internal and 125 external wrong cells is now classed by what the "
             "sequenced DNA contains. Absence dominates the missed cells in both cohorts; presence at single copy dominates the false "
             "alarms, and all 23 blaHERA ceftriaxone false alarms carry the gene at single copy depth, which makes them a catalogue matter."],
         top=5.15, height=1.7)


def ba_bo_gen(prs):
    s = blank(prs, "Three internal genomes carry the genes below single copy")
    table(s, [
        ["Specimen", "Genes behind the false alarms, depth relative to single copy", "Called by NARMS"],
        ["2016AM 3081", "sul2 0.13, tet(A) 0.12", "none"],
        ["2016AM 3206", "sul2 0.19, tet(A) 0.13", "neither"],
        ["2017AM 0246", "tet(A) 0.44, sul1 0.40, blaTEM 0.27", "sul1 only"],
    ], top=1.45, first_col=2.6, row_h=0.50)
    body(s, ["Within each genome the genes sit at similar depths, the shape of one plasmid carried by a fraction of the cells, though "
             "contamination of the sequenced DNA would look the same. The "
             "programme's own determinant calls left out six of these seven genes, in agreement with the susceptible phenotype, while "
             "the public annotation called them. This is a post hoc reading. It is the mirror image of the missed cells: there the "
             "sequenced culture lacked an element the tested one had, here the sequenced culture partly carried one the tested culture did "
             "not show. Reporting each called gene's depth relative to single copy genes would flag such calls."], top=3.7, height=3.0)


def fp_slide(prs):
    s = blank(prs, "Missed cells are mostly empty here too")
    table(s, [
        ["External missed cells in genomes that carry other resistance genes", "Cells"],
        ["No gene of the drug class in the reads", "19"],
        ["Gene of the class not listed for the drug", "5"],
        ["Trace only", "1"],
        ["blaVIM at 7.04 times single copy, not called by the assembly", "2"],
    ], top=1.45, first_col=9.0, row_h=0.50)
    body(s, ["All three FP predictions failed. Of the five not listed cells, two are a FOX family AmpC with ampicillin and amoxicillin "
             "clavulanate, a plausible catalogue gap, and three are blaTEM with ceftriaxone, which TEM 1 does not usually explain. The "
             "blaVIM genome, a Kentucky, is the only assembly dropout among all screened cells, and at that depth I cannot tell an "
             "unassembled multicopy plasmid from contamination."], top=4.3, height=2.4)


def audit(prs):
    s = blank(prs, "An independent audit caught my own errors")
    table(s, [
        ["What the drafts said", "What the sources say"],
        ["The GCN ranked residual cells at ROC 0.481", "That was an L1 logistic regression"],
        ["Neighbour test led by its strongest p value", "Two matches were seen in advance; lead with 2 of 14"],
        ["Lineage share 0.07 for the 16 missed genomes", "It was 11 genomes under an older definition"],
        ["Sequenced years after testing, revived from storage", "Registered years after collection; storage not verified"],
        ["False alarms are 71 of 100 external wrong cells", "71 of 125; 71 of 100 only among gene carriers"],
    ], top=1.35, first_col=6.0, row_h=0.47)
    body(s, ["I gave a separate agent the drafts and the sources, not my conclusions, and checked every point it raised before changing "
             "anything. Almost all were right, including rounding slips and a sentence that said the opposite of its source. All are "
             "fixed, deck 95 included."], top=4.85, height=1.9)


def tally(prs):
    s = blank(prs, "Eight predictions, six wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["FO, the false alarms in the reads", "5", "FO1, FO2, FO5"],
        ["FP, missed cells in gene carrying external genomes", "3", "FP1, FP2, FP3"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Stated confidence averaged 64.4 percent and predicted 2.85 misses; I made 6, so tonight I was overconfident, the opposite "
             "of last night. Across nights two to thirty six: 567 real tests, 182 wrong. My worst assumption was that a false alarm means a "
             "full copy of the gene; I had not thought of a sensitive pipeline calling a plasmid that only part of the culture carries."],
         top=3.1, height=2.6)


def conclusion(prs):
    s = blank(prs, "What the paper now claims about the residual")
    body(s, ["For missed resistance, the sequenced DNA lacks any known gene of the drug class in 74 of 86 screened cells across both "
             "cohorts, and the internal evidence points to other strains. For false alarms, the gene is usually there at single copy, so "
             "the error is the phenotype or the catalogue, except for genes below single copy in three internal genomes.",
             "Both directions may therefore carry a culture divergence signal, in opposite senses, and both are visible only at the level "
             "of reads. A second independent audit of the full manuscript caught further overstatements, now fixed."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["The CDC lost on retest column, which needs a manual download, and the provenance of the blaVIM reads."],
         top=5.7, height=0.6, spacing=6)


ORDER = [title, giai_phau, ba_bo_gen, fp_slide, audit, tally, conclusion]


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
