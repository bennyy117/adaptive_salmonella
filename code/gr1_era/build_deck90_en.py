"""Deck 90, English: the thirtieth night, rounds EQ to ET (17/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/90_eight_serovars.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["On eight serovars the procedure", "still works, and cuts half as much"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Night twenty seven measured the handover on one serovar and 1379 cells. Tonight it ran on 7742 cells from 2463 "
        "genomes, eight serovars, 2002 to 2024, in time order, with a catalogue audited on the other cohort so nothing leaks. "
        "It cuts 21 percent of wrong cells, not 40, at 12.6 retests per error rather than 3.8.",
        "The reason is visible once the errors are split. It catches 58.6 percent of the cells the rule misses and 5.6 percent "
        "of its false alarms, and on the external cohort false alarms are 71 of the 100 wrong cells against 11 of 49 "
        "internally. It is a check for one kind of error, and the other kind dominates here.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["17 December 2026, thirtieth night"])


def eq_slide(prs):
    s = blank(prs, "The flag transfers")
    table(s, [
        ["Run in time order, restricted version", "Internal, one serovar", "External, eight serovars"],
        ["Cells scored", "1379", "7742"],
        ["Share of cells flagged", "0.0167", "0.0342"],
        ["Rule misses caught", "14 of 16", "17 of 29"],
        ["Retests per error recovered", "3.8", "12.6"],
    ], top=1.45, first_col=6.4, row_h=0.47)
    body(s, ["All four EQ predictions held. Six of the eight serovars recover at least one wrong cell, which was my threshold "
             "exactly.",
             "One thing to say plainly about method. Every earlier external number used a catalogue audited on the external "
             "cohort itself, which would score a rule on the data that taught it. Here the catalogue is audited on the internal "
             "cohort. Doing it honestly costs 100 wrong cells instead of 77."], top=4.4, height=2.2)


def er_slide(prs):
    s = blank(prs, "It is a check for one kind of error")
    table(s, [
        ["Seven steps end to end", "Internal", "External"],
        ["Wrong cells before", "15", "100"],
        ["Retests", "23", "265"],
        ["Wrong cells after", "9", "79"],
        ["Share cut", "0.4000", "0.2100"],
        ["False alarms as a share of wrong cells", "0.2245", "0.7100"],
    ], top=1.45, first_col=7.4, row_h=0.47)
    body(s, ["ER2 and ER3 held. ER1 and ER4 failed: I expected at least a 30 percent cut and at least one clean serovar, and "
             "got 21 percent and none. The last row explains it. The twin check finds cells whose genome is identical to one "
             "labelled differently, which is what a miss looks like. A false alarm, where the catalogue calls a gene that does "
             "not confer resistance in that background, leaves no such trace.",
             "I should have counted the composition of the errors before predicting the cut, not just their number."],
         top=4.6, height=2.3)


def es_slide(prs):
    s = blank(prs, "Keep the serovar condition")
    table(s, [
        ["Same cells, same catalogue", "Cells flagged", "Wrong cells caught", "Retests per error"],
        ["Twins must share a serovar", "265", "21", "12.6"],
        ["Serovar condition dropped", "348", "21", "16.6"],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["ES2 and ES3 held, ES1 and ES4 failed on size: I expected the wider version to flag more than half again as many "
             "cells and it flags 31 percent more.",
             "The practical answer is sharper than the one night twenty eight gave from pairs. Dropping the serovar condition "
             "costs 83 extra retests and recovers exactly zero extra wrong cells. Keep it."], top=4.0, height=2.2)


def et_slide(prs):
    s = blank(prs, "Here a yearly refresh does help, barely")
    table(s, [
        ["7742 cells, 24 scored years", "Wrong cells"],
        ["Fixed catalogue, audited on the internal cohort", "100"],
        ["Re audited each year on the external archive", "94"],
        ["Pairs where the two catalogues differ, over all years", "1"],
    ], top=1.45, first_col=8.0, row_h=0.50)
    body(s, ["ET1, ET2 and ET4 held. I reversed my night twenty seven prediction here, because the external archive is larger "
             "and holds eight serovars, and the reversal was right. ET3 I am not scoring: my own emptiness rule asked for at "
             "least five differing pairs and there is one.",
             "That one pair is ceftriaxone with blaHERA, which the internal audit keeps and the external archive drops. The "
             "whole six cell improvement is that family. The revision last month removed the same pair when auditing "
             "externally, so three independent routes point at one place."], top=4.2, height=2.4)


def tally(prs):
    s = blank(prs, "Sixteen predictions, four wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["EQ, the flag on eight serovars", "4", "none"],
        ["ER, the whole procedure end to end", "4", "ER1, ER4"],
        ["ES, the serovar condition, prospectively", "4", "ES1, ES4"],
        ["ET, a yearly catalogue refresh", "4", "ET3 not a test"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["Stated confidence averaged 59.5 percent over 15 real tests and predicted 6.1 misses; I made 4. Across nights two "
             "to thirty: 489 real tests, 149 wrong, stated 61.6 percent against a pass rate of 69.5 percent.",
             "ER1 is the fifth time I have stated a comparison without first counting what it runs on. Here the thing to count "
             "was not the number of errors but their mix."], top=4.3, height=2.2)


def conclusion(prs):
    s = blank(prs, "What the handover has to say now")
    body(s, ["Quote both pairs of numbers. On one serovar with a catalogue audited elsewhere, the procedure cut wrong cells "
             "from 15 to 9 for 23 retests. On eight serovars it cut 100 to 79 for 265 retests.",
             "Say what it is. It is a check for cells the rule misses, where it recovers roughly three in five. It barely "
             "touches false alarms, and the share of false alarms grows when a catalogue is carried to a new population.",
             "Keep the serovar condition, since dropping it costs 83 retests and recovers nothing. Refresh the catalogue only "
             "where the archive is large and mixed, and even there expect one family's worth of difference."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["Whether anything at all catches false alarms, which no night in this project has found."], top=5.7, height=0.6, spacing=6)


ORDER = [title, eq_slide, er_slide, es_slide, et_slide, tally, conclusion]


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
