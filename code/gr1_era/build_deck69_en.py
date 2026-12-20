"""Deck 69, English: the tenth night, rounds BE, BF, BG (08/12/2026).

Moi con so chep tu part_be_console.txt, part_bf_console.txt, part_bg_console.txt va khoi "dem thu muoi"
cua verify.py.

  python code/gr1_era/build_deck69_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/69_asymmetry.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The one way street of round P",
                                    "runs the other way under L1"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "A sentence copied all over this project says the old era teaches the new one and not the reverse. "
        "Ten of twelve configurations say the opposite, and the two that agree are both L2.",
        "I also failed to replicate last night's cleanest result in the second cohort, for a reason that "
        "turns out to be good news, and I broke my own measurement of how close the errors sit to the "
        "breakpoint.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, tenth night"])


def bg_table(prs):
    s = blank(prs, "The asymmetry changes sign")
    table(s, [
        ["Penalty on the old era minus penalty on the new", "At 0.5", "Oracle", "Training rate cut", "True rate cut"],
        ["L2 at C of 1", "+0.1108", "0.0011 below", "0.0205 below", "+0.0151"],
        ["L1 with C chosen honestly", "0.0412 below", "0.0591 below", "0.0153 below", "0.0503 below"],
        ["L1 at C of 3", "0.0538 below", "0.0762 below", "0.0173 below", "0.0669 below"],
    ], top=1.5, first_col=5.0, row_h=0.52)
    body(s, ["Round P reported the gap as about +0.164 and read it as a statement about the data: 454 old "
             "genomes teach about the new era, 713 new ones do not teach about the old. Ten of these twelve "
             "cells are negative, and the two positive ones are both the dense L2 model.",
             "The largest value in the table sits exactly at L2 with threshold 0.5, which is the configuration "
             "round P used. So what that round measured is mostly one model carrying the threshold of a low "
             "base rate into a higher one."], top=3.8, height=2.8)


def bg_data(prs):
    s = blank(prs, "The data leans that way, by one tenth as much")
    table(s, [
        ["Measured without any model", "Old era", "New era", "Difference"],
        ["Resistant genomes whose gene pattern is absent from the other era", "0.2333", "0.2031", "+0.0302"],
        ["The same for susceptible genomes", "0.0090", "0.0154", "0.0064 below"],
        ["Resistance rate pooled over seven drugs", "0.1321", "0.1026", "+0.0295"],
        ["Gene lookup miss rate", "0.0702", "0.0177", "+0.0525"],
    ], top=1.45, first_col=6.2, row_h=0.56)
    body(s, ["Both model free measures do lean in the direction round P claimed, so the eras are not "
             "interchangeable. But they lean by about 0.03, where the reported gap was 0.164.",
             "The resistance rate line is the one that matters: a model trained where 10 percent are resistant "
             "and tested where 13 percent are will under call, and that is the whole of the effect for L1 and "
             "most of it for L2."], top=4.6, height=2.4)


def be_fail(prs):
    s = blank(prs, "Last night's result does not replicate inside")
    table(s, [
        ["Internal genomes carrying an allele, resistant cells in both halves", "Misses in half B", "None"],
        ["Missed in half A", "0", "4"],
        ["Did not", "0", "179"],
    ], top=1.5, first_col=6.6, row_h=0.52)
    body(s, ["Not one of the 183 genomes misses in half B, so there is nothing for half A to predict and the "
             "test is degenerate. Outside, the same test gave an odds ratio of 33.",
             "The reason is not that the phenomenon is absent. It is that the lookup barely errs here: of the "
             "45 missed cells in the whole internal cohort, 38 are in genomes carrying no allele at all, and "
             "all 17 misses in half B are in that group. If even one of the four genomes had missed in both "
             "halves, Fisher would have given 0.022."], top=3.8, height=2.8)


def bf_near(prs):
    s = blank(prs, "A cell just under the breakpoint is a trap")
    table(s, [
        ["Susceptible cells with a measured MIC", "Cells", "False alarms", "Rate"],
        ["One dilution below the resistant breakpoint", "11", "5", "0.4545"],
        ["Two dilutions below or further", "9,348", "46", "0.0049"],
    ], top=1.5, first_col=6.0, row_h=0.52)
    body(s, ["Ninety three times the rate, on only eleven cells. The lookup is not wrong about these genomes "
             "in any biological sense: they carry the gene and they sit one doubling dilution from being "
             "called resistant, which is inside the ordinary error of a susceptibility test.",
             "That is the clearest case in the project of an error that belongs to the measurement rather than "
             "to the rule or to the sample."], top=3.8, height=2.6)


def bf_broken(prs):
    s = blank(prs, "I broke my own measurement")
    body(s, ["I defined the distance to the breakpoint in doubling dilutions and asked whether misses pile up "
             "at zero. They do not, quite: 0.0351 against 0.0190, and 29 percent of misses rather than the "
             "half I predicted. Two predictions fail.",
             "Then the per drug table showed why the statistic is wrong. Each drug's dilution panel stops at a "
             "different place relative to its breakpoint. Sulfisoxazole has 187 of 187 resistant cells at "
             "distance zero because the panel stops at 512, which is the breakpoint. Ampicillin has 393 of 394 "
             "at distance one because its panel stops at 64. Pooling eight drugs by that distance is pooling "
             "eight different rulers.",
             "The repaired version compares, within each drug, the lowest resistant dilution that drug actually "
             "shows against its higher ones: 6 misses in 126 cells, 0.0476, against 27 in 1,420, 0.0190. Two "
             "and a half times, and five of seven drugs agree. Had I preregistered that, the prediction would "
             "have passed. I did not, so it does not count.",
             "One more limit: 25 of the 38 missed cells carry a greater than sign, so their true MIC is only "
             "known to be at least the next dilution. Every distance above is a lower bound."],
         top=1.45, height=5.4)


def bf_two(prs):
    s = blank(prs, "The gene free misses are not extreme")
    table(s, [
        ["Missed cells with a measured MIC", "Cells", "Median dilutions above the breakpoint"],
        ["In genomes carrying no allele", "20", "1.0"],
        ["In genomes carrying at least one allele", "18", "1.5"],
    ], top=1.5, first_col=6.4, row_h=0.52)
    body(s, ["I predicted the gene free group would sit higher, which would have meant they are genuinely and "
             "strongly resistant by a mechanism the lookup cannot see. They sit slightly lower instead.",
             "So those cells are ordinary resistant results attached to a genome that carries nothing at all. "
             "That is the shape of a sample and a genome that do not belong together, and it fits what rounds "
             "BA, BC and AR have been saying from three other directions."], top=3.8, height=2.8)


def tally(prs):
    s = blank(prs, "Ten nights of predictions")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["BE, the second cohort", "7", "BE1 to BE4", "BE5 unscorable"],
        ["BF, distance to the breakpoint", "6", "BF1, BF2, BF5, BF6", "none"],
        ["BG, the one way street", "6", "none", "BG3"],
        ["Ten nights, every round", "186", "51", "30"],
        ["Counting genuine tests only", "156", "49", ""],
    ], top=1.5, first_col=5.0, row_h=0.5)
    body(s, ["Eight wrong out of nineteen, the worst night of the ten, and two of the three rounds failed for "
             "reasons I could have seen in advance: one cohort too clean to test, one statistic that pooled "
             "eight different dilution panels.",
             "Both failures left something behind. The clean cohort is a fact about the lookup, and the "
             "repaired distance measure is the question the next night should preregister."], top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "What changes in the hand over")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Rewritten tonight"], bold=True, spacing=0)
    body(s, ["The one way reading of round P is a property of L2 at threshold 0.5, not of the data. Say that "
             "the eras differ in base rate by 0.03 and in unseen gene patterns by 0.03, and that the rest was "
             "the model."], top=1.75, height=1.3, spacing=8)
    text(s, 0.72, 3.2, 11.9, 0.5, ["Narrowed tonight"], bold=True, spacing=0)
    body(s, ["The screen for suspect genomes is demonstrated on the external cohort only. Internally the "
             "lookup errs too rarely for the test to run at all, which is worth saying as a fact about the "
             "lookup."], top=3.65, height=1.2, spacing=8)
    text(s, 0.72, 4.9, 11.9, 0.5, ["Still open"], bold=True, spacing=0)
    body(s, ["Preregister the per drug version of the breakpoint distance. Rounds W to AA are still unaudited. "
             "Spectinomycin still has no rule, and the gene lookup still beats every model configuration at "
             "both eras."], top=5.35, height=1.7, spacing=8)


ORDER = [title, bg_table, bg_data, be_fail, bf_near, bf_broken, bf_two, tally, conclusion]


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
