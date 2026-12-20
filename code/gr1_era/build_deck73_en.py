"""Deck 73, English: the fourteenth night, rounds BQ, BR, BS (08/12/2026).

Moi con so chep tu thr_yab_*_console.txt, xac_minh_bq_console.txt, part_br_console.txt,
part_bs_console.txt va khoi "dem thu muoi bon" cua verify.py.

  python code/gr1_era/build_deck73_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/73_audit.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The audit I said never ran",
                                    "had been on disk for a week"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "On the fifth night I listed four audit groups as never run. One of them had run, and nobody opened "
        "its folder. Every number it checked reproduces, and five of my readings do not.",
        "Then two preregistered tests of what it found, on configurations it never touched, and one of them "
        "reverses it for the model I recommend.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, fourteenth night"])


def bq_found(prs):
    s = blank(prs, "Every number reproduces, the readings do not")
    table(s, [
        ["Round", "What I wrote", "What stands"],
        ["W", "old genomes sit 26 percent closer", "0.7448, below 1 in 2,000 of 2,000 draws"],
        ["X2", "missed cases are not isolated in their own era", "a bug in my code: 2.22, not 0.79"],
        ["Y", "75 percent of the penalty is the cut", "40 to 77 percent, by how the cut is matched"],
        ["Z", "L1 beats L2 even at L2's best cut", "in AP and false alarms; misses are within noise"],
        ["AA", "with the true rate the penalty vanishes", "unequal cuts; 0.0295 remains"],
        ["AA", "the rate cannot be read off the data", "calibrated EM recovers 76 percent"],
    ], top=1.45, first_col=1.3, row_h=0.5)
    body(s, ["The auditor ran nine parts on 7 December and hit its quota before writing a report. I checked "
             "every disagreement through a third route of my own before believing either side.",
             "One more finding with no consequence: the lbfgs fits behind rounds P to AA stop after 20 to 61 "
             "iterations, with scores off by up to 0.42, yet no pooled count moves by more than three cells."],
         top=5.2, height=2.0)


def bq_x2(prs):
    s = blank(prs, "One of my own conclusions rested on a bug")
    table(s, [
        ["Missed against caught, distance to the same era's resistant genomes", "Old era", "New era"],
        ["What my code did: leave out every missed genome", "0.791", "0.897"],
        ["What it meant to do: leave out the genome itself", "2.223", "2.420"],
    ], top=1.5, first_col=7.4, row_h=0.52)
    body(s, ["The code measured each missed case only against caught ones, and each caught case only against "
             "the few missed ones, so the ratio compared two different things.",
             "Measured properly, missed cases are isolated even among their own era's resistant genomes, as far "
             "as they are from the other era. X2 is rescored as wrong, and its reading is withdrawn."],
         top=3.75, height=2.6)


def bq_cut(prs):
    s = blank(prs, "The penalty never vanished, I compared unequal cuts")
    table(s, [
        ["Old era, L2, missed resistant cells", "Across the era", "Random split", "Penalty"],
        ["Both at 0.5", "109", "61", "0.1162"],
        ["Across the era at the true rate, random at 0.5", "60", "61", "none"],
        ["Both at the true rate", "60", "47", "0.0315"],
        ["Both at the true rate, ten seeds", "", "", "0.0295"],
    ], top=1.5, first_col=6.4, row_h=0.5)
    body(s, ["Round AA called the top share for the model trained across the era and left the random split at "
             "0.5, then wrote that the penalty was gone. The figure it printed, 0.0073, used a second random "
             "draw; on round Y's draw the same comparison comes out 0.0024 under zero.",
             "Give both branches the same cut and 0.0295 remains in the old era and 0.0256 in the new, above "
             "zero in every seed. The cut removes about three quarters of the penalty, not all of it."],
         top=4.25, height=2.6)


def bq_errors(prs):
    s = blank(prs, "Counted as total errors, the asymmetry is a trade")
    table(s, [
        ["L2 at C of 1, ten seeds, against the random split", "Extra misses", "Extra false alarms",
         "Extra errors"],
        ["Trained on the new era, tested on the old", "46.6", "6.0 fewer", "40.6"],
        ["Trained on the old era, tested on the new", "2.7", "43.5", "46.2"],
    ], top=1.5, first_col=5.6, row_h=0.52)
    body(s, ["The penalty I spent ten nights explaining is mostly the model calling too few resistant genomes "
             "where the rate rose and too many where it fell. In total errors the two directions lose about "
             "the same.",
             "The night eight grid, already on disk, limits that: the symmetry holds for L2 near C of 1 to 3. "
             "The sparse model loses 45 to 51 cells forward in time and almost nothing backward, which is "
             "where the next round went."], top=3.75, height=2.8)


def bq_em(prs):
    s = blank(prs, "The rate can be read off the data after all")
    table(s, [
        ["Old era, L2, call the top share at an estimated rate", "Missed", "False alarms", "Rate error"],
        ["No estimate, threshold of 0.5", "109", "19", ""],
        ["EM on raw scores", "102", "23", "0.0254"],
        ["EM after calibration inside the training era", "72", "40", "0.0110"],
        ["BBSE", "80", "35", "0.0147"],
        ["The true rate, a bound", "60", "60", "0"],
    ], top=1.45, first_col=5.6, row_h=0.48)
    body(s, ["Round AA tried EM on raw scores and concluded the rate has to come from surveillance. Calibrated "
             "first, on cross validated predictions inside the training era, EM gets within 0.011 and recovers "
             "76 percent of what the true rate does. I had predicted under half.",
             "The same recipe in the other direction, where the rate fell, takes false alarms from 87 to 171."],
         top=4.6, height=2.4)


def br_table(prs):
    s = blank(prs, "For the model I recommend, the forward penalty is real")
    table(s, [
        ["Configuration", "Tested on", "Penalty at 0.5", "At an equal cut"],
        ["Internal, L1 with honest C", "the old era", "0.0145", "0.0000"],
        ["Internal, L1 with honest C", "the new era", "0.0472", "0.0650"],
        ["External, L2 at C of 1", "the old era", "0.0245", "0.0090"],
        ["External, L2 at C of 1", "the new era", "0.0307", "0.0058"],
        ["External, L1 with honest C", "the old era", "0.0292", "0.0165"],
        ["External, L1 with honest C", "the new era", "0.0219", "0.0012"],
    ], top=1.45, first_col=4.4, row_h=0.47)
    body(s, ["An equal cut means both branches call exactly as many resistant genomes as there are. Outside, "
             "the penalty is mostly the cut. Inside, the sparse model trained on 2015 and 2016 still misses 65 "
             "of 508 resistant cells forward in time, where its own random split misses 32."],
         top=5.0, height=1.6)


def br_forward(prs):
    s = blank(prs, "Forward in time is the direction that matters")
    body(s, ["BR1 predicted the two directions would land within 0.03 of each other. They land 0.0650 apart, "
             "further than at 0.5. For L1 the era cost is ranking, not the cut, and it sits in the one "
             "direction a deployment ever faces.",
             "In absolute terms L1 still beats L2 forward, 73 misses and 51 false alarms against 83 and 85, so "
             "the recommendation stands. What has to go is quoting L1's random split figures as deployment "
             "figures: they flatter it by about 33 misses in 508.",
             "And last night's closing line, that the large penalty lives in one combination, was wrong on "
             "round BN's own table. Forward in time, L1 already sat at 0.0472."], top=1.5, height=5.0)


def bs_table(prs):
    s = blank(prs, "The rate estimate transfers, the benefit does not")
    table(s, [
        ["Total errors, both directions pooled", "Threshold 0.5", "Calibrated EM", "True rate"],
        ["Internal, L1 with honest C", "183", "232", "206"],
        ["External, L2 at C of 1", "223", "237.4", "230.8"],
        ["External, L1 with honest C", "222", "244.4", "266.3"],
    ], top=1.5, first_col=5.2, row_h=0.5)
    body(s, ["Calibrated EM gets the deployment rate within 0.005 to 0.015 in all six cells, against 0.034 to "
             "0.046 for the training rate; raw EM once called over 430 false alarms. Calling the top share at that "
             "rate still raises total errors everywhere, even at the true rate.",
             "For the internal sparse model, misses fall from 124 to 98 while false alarms rise from 59 to 134, "
             "about three false alarms for each resistant case recovered. It is a trade, not a fix."],
         top=3.85, height=2.8)


def tally(prs):
    s = blank(prs, "Seventeen predictions tonight, three wrong")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["BQ, the forgotten audit", "10", "BQ6, BQ7", "all ten"],
        ["BR, equal cuts on new configurations", "3", "BR1", "none"],
        ["BS, the fix on new configurations", "4", "none", "none"],
        ["X2, rescored after the bug", "", "X2", ""],
        ["Fourteen nights, every round", "257", "75", "41"],
        ["Counting genuine tests only", "216", "71", ""],
    ], top=1.45, first_col=5.6, row_h=0.47)
    body(s, ["BR1 is the one that matters: I expected the auditor's finding to carry over to the sparse model, "
             "and it reversed. BQ6 and BQ7 fail because I still believed round AA, which the audit had "
             "overturned a week earlier, unread.",
             "Verify caught one cell of my own: a calibrator stopped early, rounded one call count the wrong "
             "way, and I reran it converged. No prediction changed."], top=4.95, height=2.2)


def conclusion(prs):
    s = blank(prs, "What changes in the record")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Withdrawn tonight"], bold=True, spacing=0)
    body(s, ["X2's reading, the penalty that vanished, the rate that cannot be estimated, and last night's one "
             "combination. Decks 60, 61 and 72 now carry correction slides."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["New tonight"], bold=True, spacing=0)
    body(s, ["For the recommended model the era cost is a ranking loss forward in time, 0.0650 at an equal cut. "
             "Calibrated EM reads the deployment rate within about 0.015."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Narrowed tonight"], bold=True, spacing=0)
    body(s, ["Cutting at the deployment rate is a stated trade of two to three false alarms per recovered "
             "miss, worth it only where the rate has risen since training."], top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Still open"], bold=True, spacing=0)
    body(s, ["One annotation version. The panel censoring. The questions for the strain archive."],
         top=6.55, height=0.5, spacing=8)


ORDER = [title, bq_found, bq_x2, bq_cut, bq_errors, bq_em, br_table, br_forward, bs_table, tally, conclusion]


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
