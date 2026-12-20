"""Deck 93, English: the thirty third night, rounds FC to FF (20/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/93_how_many_labels.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["How many of your own labels", "before auditing in place pays"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Last night said: audit the catalogue on the population you will apply it to. The obvious next question has no "
        "population independent answer. The size you need is set by how rare the family is in your cohort, and it moves by a "
        "factor of six depending on how you sample.",
        "For the one family that matters here, a random sample needs about 1200 genomes to succeed half the time. A sample "
        "accumulated oldest first needs 800 to succeed every time. A sample of 200 from the right single serovar sometimes "
        "succeeds where 200 drawn at random never does.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["20 December 2026, thirty third night"])


def fc_slide(prs):
    s = blank(prs, "It is rarity, and nothing else")
    table(s, [
        ["Random sample of this size, 50 draws", "Found the family", "Hypergeometric expectation"],
        ["600", "0.00", "0.03"],
        ["800", "0.16", "0.16"],
        ["1000", "0.36", "0.43"],
        ["1200", "0.74", "0.73"],
        ["1500", "0.96", "0.96"],
    ], top=1.35, first_col=6.6, row_h=0.44)
    body(s, ["The audit will only drop a pair once ten genomes carry that family and nothing else for that drug. Across the "
             "whole external cohort just 23 of 2518 genomes qualify, so the question reduces to drawing ten of them.",
             "FC1, FC3 and FC4 held. The measured curve tracks the hypergeometric line to within 0.072 everywhere, so there is "
             "no second mechanism. FC2 failed on the boundary: I said the 90 percent point would be above 1500 and it is "
             "exactly 1500, three fifths of the cohort for one gene family."], top=4.25, height=2.4)


def fd_slide(prs):
    s = blank(prs, "The threshold of ten is a cliff")
    table(s, [
        ["Ten different halves of the cohort used as the audit pool", "Count"],
        ["Halves holding ten or more of the 23 genomes", "7 of 10"],
        ["Halves where the audit then drops the family", "the same 7"],
        ["Median wrong cells, baseline catalogue", "53"],
        ["Median wrong cells after auditing", "42.5"],
    ], top=1.45, first_col=8.0, row_h=0.50)
    body(s, ["Scored on a fixed half and audited on the other, not one draw in 140 changed a single cell at any size. The "
             "reason is not that auditing is useless. That particular half held nine of the 23 genomes, one short of the "
             "threshold.",
             "Repeating over ten splits shows the real shape: seven halves clear the threshold and all seven then cut wrong "
             "cells. FD1, FD2 and FD4 held. FD3 I am not scoring, since it spoke about the improvements and there were none."],
         top=4.4, height=2.3)


def fe_slide(prs):
    s = blank(prs, "How you sample moves it by six fold")
    table(s, [
        ["Sample of 800 genomes", "Found the family"],
        ["Drawn at random", "0.150"],
        ["Accumulated oldest first", "1.000"],
        ["Where the 23 genomes actually sit", "Saintpaul 12, Heidelberg 10, Newport 1"],
        ["And when", "2006 to 2012, seventeen of them by 2009"],
    ], top=1.45, first_col=7.0, row_h=0.50)
    body(s, ["FE2 failed and failed hard. I expected a sample built up over time to need more genomes than a random one; it "
             "needs fewer, because the family sits in the early years. The 800 oldest genomes hold 20 of the 23 against 7.3 "
             "expected at random.",
             "Three of this round's four predictions I am not scoring, and that is my fault: I fixed the comparison at 800 "
             "genomes from a single serovar without checking that the largest serovar holds only 349. Rerun at 200, only "
             "Saintpaul ever finds it, and a random 200 never does."], top=4.4, height=2.4)


def ff_slide(prs):
    s = blank(prs, "Most of the catalogue cannot be audited here")
    table(s, [
        ["The twenty pairs in the catalogue", "Count", "Genomes needed"],
        ["Auditable, ten or more carry it alone", "11", "40 to 1770, median 250"],
        ["Not auditable at any sample size in this cohort", "9", "no size suffices"],
        ["Auditable and actually touched by the audit", "1", "1380"],
    ], top=1.45, first_col=6.8, row_h=0.50)
    body(s, ["FF2, FF3 and FF4 held. FF1 failed narrowly: I predicted fewer than half the pairs would be auditable and it is "
             "11 of 20. The median alone count across the twenty pairs is 20 genomes.",
             "The line for the handover is the second row. Nine pairs cannot be checked here at any sample size, and not "
             "checked is not the same as correct. A report that says the catalogue was audited should say which parts of it "
             "the audit could actually see."], top=4.2, height=2.4)


def tally(prs):
    s = blank(prs, "Sixteen predictions, three wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["FC, how large a sample finds it", "4", "FC2"],
        ["FD, does performance follow", "4", "FD3 not a test"],
        ["FE, how a real lab samples", "4", "FE2, and FE1, FE3, FE4 not tests"],
        ["FF, how much of the catalogue is auditable", "4", "FF1"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["Stated confidence averaged 60.6 percent over 12 real tests and predicted 4.7 misses; I made 3. Across nights two "
             "to thirty three: 532 real tests, 168 wrong, stated 61.5 percent against a pass rate of 68.4 percent.",
             "The four unscorable predictions are the thing to take away. I set a sample size of 800 per serovar without "
             "counting that the largest serovar has 349, which is the same mistake I wrote into my own notes after night "
             "twenty seven. A preregistered size now needs a line showing the data can supply it."], top=4.3, height=2.4)


def conclusion(prs):
    s = blank(prs, "What this says to anyone deploying it")
    body(s, ["There is no population independent answer to how many labelled genomes you need. The number is set by how rare "
             "the family is in your cohort, and by whether your sampling happens to concentrate on the group that carries it.",
             "For one family in this cohort: about 1200 genomes drawn at random to succeed half the time, 800 accumulated "
             "oldest first to succeed always, 200 from the right serovar to succeed sometimes.",
             "And say out loud which pairs the audit could not see. Here that is nine of twenty, and for those the honest "
             "word is unknown rather than correct."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["Whether lowering the threshold of ten would help or just add noise, which is a separate decision and is not "
             "measured."], top=5.7, height=0.6, spacing=6)


ORDER = [title, fc_slide, fd_slide, fe_slide, ff_slide, tally, conclusion]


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
