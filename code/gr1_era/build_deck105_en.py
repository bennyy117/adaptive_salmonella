"""Deck 105, English: nights fifty four and fifty five, which discordant records actually carry a displaced genome (11 and 12/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/105_two_kinds_of_error.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Most wrong serovar labels", "are only labels"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "I expected the genome of a record with the wrong serovar to fit a neighbour's susceptibility results. Across the database it fits its "
        "own record 478 times and a neighbour 97 times, so I had the direction backwards.",
        "The displaced genomes are a real minority: four times commoner than in controls. The project where they concentrate turned out not to "
        "be a rotation at all, and every prediction I made about it failed.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["11 and 12 January 2027, fifty fourth and fifty fifth nights"])


def go_design(prs):
    s = blank(prs, "The test, and why it is the central one")
    body(s, ["If a record carries a genome that belongs to a nearby record, then on any drug where the two records disagree, the genome's genes "
             "should fit the other record, not its own. That is the paper's mechanism stated so it can fail.",
             "I took the 936 records of the previous round, found every record within two run accessions that also has a laboratory panel, and "
             "counted only the drugs where the two records disagree. On such a drug the genes fit exactly one of the two."], top=1.45, height=4.0)


def go_result(prs):
    s = blank(prs, "The answer, and it is not what I predicted")
    table(s, [
        ["Discriminating cells", "Fits its own record", "Fits the neighbour", "Share fitting the neighbour"],
        ["Wrong serovar, 575 cells", "478", "97", "16.9 percent"],
        ["Matched serovar, 3275 cells", "3133", "142", "4.3 percent"],
    ], top=1.35, first_col=4.4, row_h=0.52)
    body(s, ["My prediction was that the first row would lean the other way. It leans five to one toward the record's own result, so most records "
             "with a wrong serovar still predict their own phenotype: the label is wrong, not the genome. GO1 failed.",
             "The enrichment is real: 16.9 against 4.3 percent, odds ratio 4.48, p below 0.00001. But I had set the bar at a 15 point gap and the "
             "gap is 12.5, so GO3 failed as well. The control row holding at 4.3 percent is what makes the comparison readable."],
         top=3.4, height=3.2)


def go_candidates(prs):
    s = blank(prs, "Nine records look like displaced genomes")
    body(s, ["Counting records rather than cells: nine of 112 records with a wrong serovar fit a neighbour on every discriminating cell, against "
             "six of 550 controls.",
             "Two of the nine are the two offsets I had already found by hand in an earlier round, so the measurement rediscovers them without "
             "being told. Five of the nine are in one project, PRJNA183848, which no one had opened.",
             "One of those five, record 590.15405, has 17 discriminating cells and fits the neighbour on all 17."], top=1.45, height=4.5)


def gp_design(prs):
    s = blank(prs, "Two measurements pointed at one project")
    body(s, ["PRJNA183848 was flagged twice, by analyses that were not designed to agree. It has the highest wrong serovar rate of any project "
             "outside the three incidents I already describe, 27 of 442. And it holds five of the nine candidate records above.",
             "So I screened the genes of all 442 genomes in it and preregistered four predictions, expecting a batch shifted by a fixed step, as "
             "in the 2012 rotation."], top=1.45, height=4.0)


def gp_result(prs):
    s = blank(prs, "Four predictions, four wrong")
    table(s, [
        ["Prediction", "Result"],
        ["Candidates beyond the five already known", "1, permutation p equal to 1.00"],
        ["A single offset direction in two thirds", "Six candidates, four directions"],
        ["A chain of three consecutive records", "Longest chain is two"],
        ["Project wrong call rate half again above control", "12.90 percent against 13.0"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["This is the cleanest negative of the whole stretch. The project is not a rotation, and its overall error rate is ordinary."],
         top=4.4, height=1.6)


def gp_posthoc(prs):
    s = blank(prs, "And yet the project is an incident")
    table(s, [
        ["Within PRJNA183848", "Records", "With a wrong call"],
        ["Wrong serovar", "27", "14, that is 51.9 percent"],
        ["Matched serovar", "415", "43, that is 10.4 percent"],
    ], top=1.35, first_col=5.6, row_h=0.50)
    body(s, ["Odds ratio 9.32, one sided p 4.2 times ten to the minus seven. Post hoc, widening the search from two positions to ten, eight of the "
             "27 records with a wrong serovar fit some nearby record on every discriminating cell, at distances from minus ten to plus eight. The "
             "same search on 100 matched serovar records of the same project finds none.",
             "So the genomes here are displaced, but not by a fixed step. It resembles the scrambled project more than the rotated batch."],
         top=3.4, height=3.2)


def meaning(prs):
    s = blank(prs, "What these two nights change")
    body(s, ["The serovar check flags two kinds of error, and the harmless kind is the common one. A paper that says otherwise would be wrong, and "
             "a reviewer would find it in an afternoon.",
             "The useful kind is still there and still measurable: four times commoner among flagged records, nine clean candidates, and a fourth "
             "incident found by measurement rather than by chance.",
             "A project level error rate sees none of this. PRJNA183848 looks ordinary at 12.90 percent while half its flagged records carry a "
             "wrong call. That is the argument for checking records one by one."], top=1.45, height=4.8)


def tally(prs):
    s = blank(prs, "Seven predictions, six wrong")
    table(s, [
        ["Round", "Real tests", "Held", "Failed"],
        ["GO, whose phenotype does the genome fit", "3", "1", "2"],
        ["GP, is the new project a rotation", "4", "0", "4"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Across nights two to fifty five: 639 real tests, 210 wrong. An independent audit of the manuscript text found twenty problems in the "
             "three nights before these, all recorded and fixed in the ninth audit file."], top=3.3, height=2.6)


ORDER = [title, go_design, go_result, go_candidates, gp_design, gp_result, gp_posthoc, meaning, tally]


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
