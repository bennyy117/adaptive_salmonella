"""Deck 61, English: the second night, rounds AC to AG (08/12/2026).

Dot AC, AD, AE, AF, AG. Dong bon trong bay dieu treo cua results/DEM_20261208_VI.md, va sua mot
cho noi qua cua deck 60.

  python code/gr1_era/build_deck61_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/61_closing.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The last things on the list were",
                                    "measurements, not mechanisms"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Five more rounds. Four of the seven open items close, and one of them closes because the gap "
        "I could not explain turned out to be my own comparison.",
        "The gene lookup comes out of this stronger than it went in.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026"])


def residual(prs):
    s = blank(prs, "The last quarter was my own comparison")
    table(s, [
        ["Missed at the oracle threshold, old era, 7 drugs", "Training genomes", "Missed"],
        ["Random split, full size", "about 933", "0.1259"],
        ["Random split, cut to the same size", "713", "0.1450"],
        ["Trained across the era", "713", "0.1550"],
    ], top=1.55, first_col=6.4, row_h=0.5)
    body(s, ["Deck 60 called the 0.029 that survives an oracle threshold real and unexplained. Round P "
             "already had a size matched branch, built for exactly this, and I compared against the full "
             "one instead.",
             "Against the size matched branch the gap is 0.0099, interval 0.0034 below zero to 0.0242 "
             "above, so it contains zero. With L1 it is 0.0010 the other way, which is nothing at all.",
             "So: 75 percent of the penalty is the cut, 16 percent more is training set size, and what "
             "is left cannot be measured. A hundred seed run moves the estimate by 0.005, which is the "
             "size of the thing being estimated."], top=3.75, height=2.9)


def honest(prs):
    s = blank(prs, "A few dozen labels beat knowing the prevalence")
    body(s, ["An oracle threshold reads the answers. This one does not: it fits the cut on half the old "
             "era cells and scores on the other half, twenty times per seed."], top=1.45, height=0.9)
    table(s, [
        ["Missed, old era, threshold fitted on half the cells", "L2", "L1"],
        ["Random split, full size", "0.1587", "0.1297"],
        ["Random split, cut to the same size", "0.1742", "0.1357"],
        ["Trained across the era", "0.1895", "0.1323"],
    ], top=2.6, first_col=6.8, row_h=0.5)
    body(s, ["With L2 the penalty left is 0.0153. With L1 the cross era branch beats the size matched "
             "one outright, so nothing is left.",
             "This is the cheaper of our two fixes. Cutting at the quantile for the local prevalence "
             "needs a surveillance figure; this needs a few dozen labels from wherever the model runs."],
         top=4.9, height=1.9)


def anatum(prs):
    s = blank(prs, "One year of sampling erased the model")
    table(s, [
        ["Anatum, tetracycline, external cohort", "Genomes", "Resistant", "Carry a tet gene", "Lookup misses"],
        ["Early half, 2002 to 2015", "215", "146", "143", "4"],
        ["Late half, almost all 2016", "130", "1", "1", "0"],
    ], top=1.55, first_col=4.6, row_h=0.56)
    body(s, ["Resistance runs at 67.9 percent in the early half and 0.77 percent in the late half, and "
             "the late half is 128 genomes from 2016 alone.",
             "Train on that batch and the model learns that Anatum is susceptible. It calls no genome "
             "resistant and misses all 146 cells. The lookup reads the same data and misses 4.",
             "This is the base rate: the hypothesis I buried at P5 by counting drugs instead of cells. "
             "It is also the strongest argument in the project for a rule that does not train."],
         top=3.5, height=3.0)


def outside(prs):
    s = blank(prs, "Outside our cohort it is worse, and it is all the cut")
    body(s, ["Seven external serovars split at their own median year, five with a scorable cell. "
             "Splitting at a fixed 2016 would have split by serovar instead."], top=1.45, height=0.9)
    table(s, [
        ["Missed, pooled, both directions", "Hard direction", "Easy direction"],
        ["Random split inside the serovar", "0.0481", "0.0247"],
        ["Trained across the era, threshold 0.5", "0.3508", "0.0899"],
        ["Trained across the era, oracle threshold", "0.0438", "0.0180"],
        ["Gene lookup, no training", "0.0311", "0.0135"],
    ], top=2.55, first_col=6.0, row_h=0.47)
    body(s, ["I predicted the 30 column family model would suffer less than 0.05 here, as it does inside "
             "our cohort. It suffers 0.2109, nearly twice what the 4,073 column model suffers internally. "
             "The penalty is not about the number of columns, and our cohort is the mild case.",
             "An oracle threshold removes 98 percent of it in the hard direction and 100 percent in the "
             "easy one. Outside our cohort the era penalty is almost entirely where you cut."],
         top=5.0, height=2.0)


def geneset(prs):
    s = blank(prs, "The gene set model has the same illness")
    table(s, [
        ["G3 gene set, 5 drugs", "AP", "Missed at 0.5", "Oracle cut", "Lookup"],
        ["Random split, 234 held out genomes", "0.9055", "0.1653", "0.1570", "0.1818"],
        ["Trained on the new era, tested on the old", "0.8777", "0.2454", "0.1599", "0.2230"],
        ["Trained on the old era, tested on the new", "0.8825", "0.2107", "0.1662", "0.1306"],
    ], top=1.55, first_col=5.2, row_h=0.5)
    body(s, ["Unlike the GCN this one is a real classifier: its probabilities reach 1.0 and its F1 runs "
             "from 0.81 up. Its published models had never been scored on the held out 234, so this is "
             "the first time.",
             "AP falls 0.0278, less than the logistic regression lost, so a bigger model is not hurt "
             "more. The oracle cut removes 96.4 percent of its miss gap, against 75 percent for the "
             "regression.",
             "The lookup still misses fewer in both directions, 60 against 66 and 44 against 71, and it "
             "is scored here on a label table that counts intermediate as resistant and so works "
             "against it."], top=3.75, height=2.9)


def union(prs):
    s = blank(prs, "The model cannot even help the lookup")
    body(s, ["The project has always asked whether the model replaces the lookup, never whether it adds "
             "to it. Keep every cell the lookup calls resistant, then add the k highest scoring cells "
             "among the ones it calls susceptible."], top=1.45, height=1.0)
    table(s, [
        ["Old era, the 29 cells the lookup misses", "Extra calls", "Recovered", "False alarms"],
        ["Budget equal to the lookup's own false alarms", "4", "0", "4"],
        ["Five times that budget", "20", "0", "20"],
        ["Of the 27 missed cells carrying no gene at all", "20", "0", "20"],
    ], top=2.8, first_col=6.4, row_h=0.5)
    body(s, ["Every extra call is a false alarm. Not one missed cell comes back, at either budget.",
             "So the cells the lookup misses carry no mechanism the 4,073 column accessory matrix can "
             "see either. That makes them a biology question, or a phenotyping error, and not a "
             "modelling one."], top=5.05, height=1.9)


def central(prs):
    s = blank(prs, "The central conclusion holds, with our best model")
    table(s, [
        ["Internal cohort, trained across the era", "Missed, old era", "Missed, new era"],
        ["Gene lookup, no training at all", "29 cells", "9 cells"],
        ["L1 at the lookup's own call budget", "42 cells", "57 cells"],
        ["L2 at the lookup's own call budget", "67 cells", "81 cells"],
        ["L2 at a threshold of 0.5, what we run", "109 cells", "84 cells"],
    ], top=1.55, first_col=6.4, row_h=0.48)
    body(s, ["Round AB reached this conclusion with L2, and L1 beats L2 on every number, so it had to be "
             "redone with L1.",
             "At a matched budget of resistant calls, which needs no labels at all, L1 still misses 42 "
             "cells against the lookup's 29, and 57 against 9. L1 closes two thirds of L2's deficit and "
             "does not close it.",
             "Out of 413 resistant cells in the old era and 508 in the new. The conclusion stands, and "
             "now it stands against the best configuration we know of rather than the one in the "
             "pipeline."], top=3.7, height=2.9)


def sulfa(prs):
    s = blank(prs, "Sulfisoxazole is four genomes in one serovar")
    table(s, [
        ["Leave one serovar out, external cohort", "Model AP", "Lookup AP", "Difference"],
        ["Montevideo", "0.9614", "0.8002", "0.1611"],
        ["Infantis", "0.9955", "0.9718", "0.0237"],
        ["Heidelberg", "0.9846", "0.9618", "0.0228"],
        ["Saintpaul", "0.9930", "0.9744", "0.0186"],
        ["Newport", "0.9772", "0.9845", "lookup ahead"],
    ], top=1.5, first_col=5.6, row_h=0.44)
    body(s, ["One cell carries 0.1611 while the mean of six is 0.0365, so Montevideo is 73 percent of "
             "the only advantage left to the model in ten drugs. Gentamicin was Infantis the same way.",
             "There the lookup misses nothing and false alarms on exactly 4 genomes that carry sul and "
             "test susceptible. The model scores them 0.776, 0.776, 0.956 and 0.956 against 0.897 to "
             "0.996 for the resistant ones, separating them by how many other resistance families they "
             "carry. That is why a counting scale reproduces 62 percent of the gap, and why there was "
             "no dose effect to find: one sul allele already gives 95.6 percent resistance."],
         top=4.35, height=2.5)


def narrow(prs):
    s = blank(prs, "One of my two recommendations was too broad")
    table(s, [
        ["At a matched call budget", "Missed cells", "False alarms"],
        ["External, 30 family columns, L2", "60", "83"],
        ["External, 30 family columns, L1", "79", "102"],
        ["Internal, 4,073 accessory columns, L2", "67", "42"],
        ["Internal, 4,073 accessory columns, L1", "42", "17"],
    ], top=1.55, first_col=6.4, row_h=0.48)
    body(s, ["I predicted L1 and L2 would differ by fewer than five cells on the family matrix. They "
             "differ by 19, and L1 is the worse one.",
             "On 4,073 columns L1 keeps 60 and drops 4,006, and that is where it earns its keep. On 30 "
             "columns every column carries a mechanism, and cutting them costs.",
             "The recommendation is now: L1 at C of 1 for the accessory matrix, and keep L2 for the "
             "family matrix."], top=3.7, height=2.6)


def conclusion(prs):
    s = blank(prs, "Where this leaves us")
    text(s, 0.72, 1.35, 11.9, 0.5, ["Settled"], bold=True, spacing=0)
    body(s, ["The era penalty in the miss rate is the cut plus training set size, with nothing "
             "measurable left, and it holds in a second model family and in a second cohort.",
             "The lookup is the product. It beats every learned configuration at a matched budget, it "
             "gains nothing when a model is bolted on, and a single year's sampling batch that destroys "
             "a model leaves it almost untouched.",
             "Two changes, both narrow: L1 at C of 1 for the accessory matrix only, and a threshold "
             "taken from a few dozen deployment labels instead of 0.5."], top=1.8, height=2.5, spacing=8)
    text(s, 0.72, 4.45, 11.9, 0.5, ["Open when this deck was built, closed in deck 62"],
         bold=True, spacing=0)
    body(s, ["Why the accessory matrix sees nothing in the 27 resistant cells that carry no gene. "
             "Round AH: because five independent routes say those genomes are susceptible. The lookup "
             "misses 4 of 870 cells, not 38 of 921.",
             "The AP half of the penalty. Round AI: it is real, but it is confined to recall 0.9 and "
             "above; at recall 0.50 the gap is 0.0004.",
             "And the cheapest question in the project, asked for the fifth round running: ask whoever "
             "holds the cohorts about the 2015 and 2016 batch, and about the 128 Anatum genomes from "
             "2016."], top=4.9, height=2.3, spacing=6)



def dinh_chinh(prs):
    """Them dem thu nam (08/12/2026): dinh chinh sau kiem toan doc lap, xem KIEM_TOAN_VI.md."""
    s = blank(prs, "Corrections from the fifth night's audit")
    body(s, ['Every number on the slides that follow reproduces. The readings below do not; deck 64 has the detail.'], top=1.2, height=0.5)
    table(s, [['Slide', 'Correction'], ['3', 'Training set size was 0.0191 of the 0.0291 at the 10 preregistered seeds; at 100 seeds it is 0.0138, about half'], ['4', 'Never tested at a few dozen: the cut was chosen on half the test era, about 220 genomes per drug, and with L1 it loses to 0.5'], ['5 and 6', 'The late Anatum half is one Oceania submission; without it the external penalty is 0.0850, 0.1222 in the hard direction, like ours'], ['7', 'G3 losing less AP than logistic regression compared two designs; in one design it loses at least as much'], ['10', 'The four Montevideo genomes are two isolates counted twice, and 62 percent depends on scoring rule and model with different tie rules'], ['11', 'L1 worse by 19 cells is one cell, AMP in Infantis; at 0.5 L1 misses 31 fewer than L2'], ['12', 'Withdrawn: thresholds from a few dozen labels, five independent routes, and the AP gap confined to recall 0.9']], top=1.75, first_col=1.5, row_h=0.48)


def dinh_chinh_14(prs):
    """Them dem thu muoi bon (08/12/2026): ban kiem toan nhom nguong da chay tu dem thu nam, xem deck 73."""
    s = blank(prs, "Corrections from the fourteenth night")
    body(s, ["Slide numbers count this deck as it was before this slide was added. Deck 73 has the detail."],
         top=1.2, height=0.5)
    table(s, [["Slide", "Correction"],
              ["3 and 7", "75 percent depends on how the cut is matched: 48 with false alarms held equal, 40 in total errors"],
              ["4 and 12", "The prevalence need not come from surveillance: calibrated EM reads it within 0.011"],
              ["4 and 12", "Cutting at that prevalence is a trade, about two to three false alarms per recovered miss"],
              ["all", "For the recommended L1 model the penalty forward in time is lost ranking, 0.0650 at an equal cut"]],
          top=1.75, first_col=1.5, row_h=0.5)


ORDER = [title, dinh_chinh, residual, honest, anatum, outside, geneset, union, central, sulfa, narrow, conclusion, dinh_chinh_14]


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
