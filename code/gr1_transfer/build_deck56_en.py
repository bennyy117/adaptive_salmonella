"""Deck 56, English: the model's one win was a catalog bug (07/12/2026).

  python code/gr1_transfer/build_deck56_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/56_catalog.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The one place the model won",
                                    "was a bug in the catalog"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "With Saintpaul finally labelled, the cross serovar comparison can be redone on eight serovars. "
        "The model beat the lookup on exactly one drug, and that turned out to have a cause.",
        "Predictions written down before each run. Nothing downloaded, nothing retrained.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["7 December 2026"])


def setup(prs):
    s = blank(prs, "What the expanded labels let us redo")
    table(s, [
        ["Leave one serovar out", "With the 29 November labels", "With the expanded labels"],
        ["Eligible cells", "21", "32"],
        ["Serovars evaluated", "6", "8"],
        ["Saintpaul", "no labels at all", "4 drugs"],
        ["Missed by the lookup", "0.023", "0.020"],
        ["Missed by the model", "0.081", "0.041"],
    ], top=1.6, first_col=4.6, row_h=0.5)
    body(s, ["Same protocol as 18 November, unchanged: logistic regression on unified gene families, "
             "at least ten resistant and ten susceptible per cell.",
             "The lookup still misses half as often as the model, on every drug. That is the third time "
             "this has replicated, but the first time with Saintpaul in the evaluation."], top=4.8, height=1.8)


def axo(prs):
    s = blank(prs, "The model beat the lookup on one drug only")
    table(s, [
        ["Average precision", "Cells", "Model ahead by", "Lookup ahead by", "Interval"],
        ["AXO", "5", "0.0996", "", "0.0069 to 0.2004"],
        ["CHL", "2", "0.0374", "", "0.0000 to 0.0747"],
        ["FIS", "6", "0.0368", "", "0.0023 to 0.0930"],
        ["TET", "8", "", "0.0041", "crosses zero"],
        ["FOX", "4", "", "0.0159", "0.0030 to 0.0357"],
        ["AMP", "7", "", "0.0199", "0.0006 to 0.0456"],
    ], top=1.6, first_col=3.2, row_h=0.45)
    body(s, ["Pooled across all 32 cells the model is ahead by 0.0175, but the interval crosses zero, so that "
             "settles nothing. AXO is the one drug where it clearly wins.",
             "That is also the one drug where the lookup raises 25 false alarms. Every other drug raises 4 to 10.",
             "A number in the model column means the model ranks better on that drug."],
         top=4.9, height=2.0)


def hera(prs):
    s = blank(prs, "The reason: blaHERA is in the wrong drug list")
    body(s, ["17 external genomes carry blaHERA and no other beta lactamase. Their measured results:"],
         top=1.5, height=0.6)
    table(s, [
        ["Genomes carrying only blaHERA", "AMP", "AXO", "FOX"],
        ["Measured labels available", "17", "17", "17"],
        ["Resistant", "17", "0", "0"],
    ], top=2.3, first_col=5.0, row_h=0.45)
    body(s, ["So blaHERA causes ampicillin resistance and not cephalosporin resistance, but the project catalog "
             "lists it as a cause of ceftriaxone resistance. The rule calls those 17 genomes resistant to AXO and "
             "the lab says they are not.",
             "Remove it from the AXO list and keep it in the AMP list, which is the pharmacologically correct fix.",
             "I did not edit canon.py. It is the path every published number ran through, so the fix is measured "
             "here and handed over."], top=4.0, height=2.4)


def fixed(prs):
    s = blank(prs, "Fix the catalog and the win disappears")
    table(s, [
        ["Average precision, model against lookup", "Original catalog", "blaHERA removed from AXO"],
        ["AXO, 5 cells", "model ahead 0.1009, 0.0057 to 0.2119", "crosses zero, lookup ahead 0.0039"],
        ["All 32 cells", "model ahead 0.0175, crosses zero", "crosses zero, model ahead 0.0008"],
        ["AXO false alarms by the lookup", "25", "2"],
    ], top=1.6, first_col=4.6, row_h=0.55)
    body(s, ["With a correct catalog the model and the lookup cannot be told apart on ranking, anywhere, and the "
             "lookup still misses half as many resistant cases.",
             "The honest reading: on this data, what a learned model buys over a gene lookup is the catalog's own "
             "mistakes. That is worth something, but it is not biology, and curating the catalog is cheaper.",
             "One drug, one gene family, one cohort. I am not saying catalogs are generally wrong."],
         top=4.0, height=2.4)


def narms(prs):
    s = blank(prs, "The NARMS prediction column is the lookup")
    body(s, ["The sample table shipped with the paper has a column called Predictive Resistance Pattern. "
             "The project has been treating it as an independent second opinion. It is not."], top=1.5, height=1.0)
    table(s, [
        ["Agreement with my gene lookup, 1,167 genomes", "Cells that differ"],
        ["AMP, AXO, CHL, FIS, FOX, TET, STR", "0"],
        ["GEN, COT", "2 each, one rare allele"],
        ["AUG, against blaCMY alone", "1"],
    ], top=2.7, first_col=6.0, row_h=0.5)
    body(s, ["So every comparison in this project between the catalog rule and the official NARMS prediction has "
             "been comparing one thing with itself. Deck 53 slide 9 and the 29 November summary both do it.",
             "76 differing cells out of 11,670."], top=4.8, height=1.8)


def aug(prs):
    s = blank(prs, "And that column already knew about the intermediate level")
    table(s, [
        ["NARMS AUG prediction against what the genome carries", "Genomes"],
        ["Matches carrying blaCMY", "1,166 of 1,167"],
        ["Genomes carrying only blaCARB, predicted not resistant", "73"],
        ["Intermediate AUG cases, all predicted not resistant", "68"],
    ], top=1.6, first_col=6.4, row_h=0.5)
    body(s, ["Deck 54 presented blaCARB meaning intermediate as a new finding. The number is right and the "
             "three level accuracy of 0.988 is new, but the rule itself was sitting in the source table from "
             "the first day, in a column nobody read.",
             "What deck 54 genuinely adds: the measurement, and catching that two branches of our code read the "
             "label differently. Not the rule."], top=4.0, height=2.2)


def era(prs):
    s = blank(prs, "A leak nobody had measured")
    table(s, [
        ["Predicting collected in 2015 or 2016 from 4,073 accessory columns", "AUC"],
        ["Random five fold split", "0.959"],
        ["Holding whole lineages out", "0.930"],
    ], top=1.6, first_col=7.4, row_h=0.5)
    body(s, ["The era is almost perfectly readable from the gene content, and it stays readable across lineages, "
             "so it is not just population structure.",
             "That matters because era is tied to label quality: the 2015 and 2016 batch holds 18 of the 20 "
             "genomes that are resistant with no gene to explain it.",
             "Any random split therefore tells the model which era a genome came from. Whether that changes "
             "any published number is not measured yet, and it is the next thing to do."], top=3.3, height=2.6)


def streptomycin(prs):
    s = blank(prs, "Streptomycin, with the untested years dropped")
    table(s, [
        ["Internal cohort, 153 resistant", "Genomes", "Missed", "False alarms", "F1"],
        ["Lookup, all eight years, as in deck 53", "1,167", "29", "38", "0.787"],
        ["Learned model, all eight years, as in deck 53", "1,167", "58", "28", "0.688"],
        ["Lookup, 2015 to 2019 only", "872", "29", "7", "0.873"],
        ["Learned model, 2015 to 2019 only", "872", "32", "6", "0.864"],
    ], top=1.6, first_col=4.8, row_h=0.5)
    body(s, ["Deck 53 reported the learned model missing 61 cases. On the years that actually have results it "
             "misses 32. The three untested years were being counted as susceptible.",
             "The conclusion does not change: the model still does not beat the lookup, 32 misses against 29.",
             "This corrects the denominator, not the finding."], top=4.1, height=2.2)


def conclusion(prs):
    s = blank(prs, "Where this leaves us")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Settled"], bold=True, spacing=0)
    body(s, ["On clean measured labels and a corrected catalog, the learned model and the gene lookup cannot be "
             "told apart on ranking, and the lookup misses half as many resistant cases.",
             "The official NARMS prediction column is our own lookup, so several comparisons in this project "
             "compared one thing with itself.",
             "Saintpaul, labelled for the first time, is an ordinary serovar, and adding it to training buys "
             "about 0.006 average precision."], top=1.9, height=2.2, spacing=10)
    text(s, 0.72, 4.2, 11.9, 0.5, ["Next"], bold=True, spacing=0)
    body(s, ["Hand the two catalog fixes to whoever owns canon.py: blaHERA does not cause ceftriaxone resistance, "
             "and the aac(6')II family does cause gentamicin resistance.",
             "Measure whether the era leak matters, by splitting on era instead of at random.",
             "And still the cheapest question: ask whoever holds the cohort about the 2015 and 2016 batch."],
         top=4.7, height=2.0, spacing=10)


ORDER = [title, setup, axo, hera, fixed, narms, aug, era, streptomycin, conclusion]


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
