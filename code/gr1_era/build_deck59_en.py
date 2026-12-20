"""Deck 59, English: why the era penalty happens, and a one word fix (08/12/2026).

  python code/gr1_era/build_deck59_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/59_sparse.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Changing one word in the model",
                                    "removes four fifths of the penalty"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "Deck 58 showed the accessory model loses badly when it has to predict backwards in time. "
        "I spent the night trying to explain why, failed three times, and then found the fix anyway.",
        "Nine more predictions written down first, four of them wrong.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026"])


def failed(prs):
    s = blank(prs, "Three explanations, none of them stands")
    table(s, [
        ["What I thought was going on", "How it died"],
        ["The era hands the model a free base rate", "only 3 of 7 drugs shift in resistance rate"],
        ["It memorises which lineages are resistant", "a lineage only model misses 0.53, against 0.17"],
        ["The markers it learns go stale across eras", "they hold as well as the mechanism columns do"],
    ], top=1.6, first_col=5.4, row_h=0.55)
    body(s, ["Each one was written down with a numeric threshold before the measurement, and each one came "
             "back no.",
             "What is left is a description rather than a cause: the model puts positive weight on between "
             "1,450 and 2,120 of its 4,073 columns, old era resistant genomes carry fewer of them, and the "
             "ones carrying fewest fall under the threshold."], top=4.0, height=2.4)


def markers(prs):
    s = blank(prs, "The markers did not go stale, they went missing")
    body(s, ["I took the 20 columns most associated with resistance in the new era and measured them again "
             "in the old era. Against a control that picks on half the new era and scores on the other half, "
             "so regression to the mean is accounted for."], top=1.45, height=1.1)
    table(s, [
        ["Association kept in the old era", "Raw", "Control", "Ratio"],
        ["Accessory columns", "0.777", "0.942", "0.823"],
        ["Gene family columns", "0.806", "0.978", "0.827"],
    ], top=2.8, first_col=6.0, row_h=0.5)
    body(s, ["0.823 against 0.827. The two vocabularies hold their markers equally well, so that hypothesis "
             "is dead.",
             "But the markers are far rarer among old era resistant genomes, in 7 drugs out of 7: for "
             "chloramphenicol the median frequency falls from 0.515 to 0.184, for ampicillin from 0.387 to "
             "0.247. Where a marker is present it still works. It is just often not there."],
         top=4.6, height=2.2)


def dilution(prs):
    s = blank(prs, "The model spreads its bet over two thousand columns")
    body(s, ["The accessory matrix contains the resistance genes themselves: the strongest tetracycline "
             "columns are tet(A), tetR(A) and sul2. So why does the model still miss?"],
         top=1.45, height=0.9)
    table(s, [
        ["Median positive weight collected", "Resistant, new era", "Resistant, old era", "The ones it misses"],
        ["Ampicillin", "22.50", "20.78", "15.52"],
        ["Ceftriaxone", "18.80", "16.07", "12.58"],
        ["Cefoxitin", "19.25", "15.18", "11.85"],
        ["Tetracycline", "22.25", "21.61", "14.74"],
    ], top=2.5, first_col=5.0, row_h=0.48)
    body(s, ["The mechanism column still fires. It just is not enough on its own, because it only carries a "
             "share of the score, and the companions that carried the rest are not there.",
             "Partial answer only: for cefoxitin and sulfisoxazole the missed genomes carry as many top "
             "columns as anyone. I am not claiming this is the whole story."], top=4.9, height=2.0)


def sparse(prs):
    s = blank(prs, "Make it sparse and the penalty nearly goes")
    body(s, ["The model is written as LogisticRegression(C=1.0), which is an L2 penalty and not sparse at "
             "all. I swept L1 next to it on the same data and the same splits."], top=1.45, height=0.9)
    table(s, [
        ["Pooled over 7 drugs, old era", "Random", "Cross era", "Gap", "Columns"],
        ["L2, C of 1, what we run now", "0.1477", "0.2639", "0.1162", "4,066"],
        ["L1, C of 1", "0.1041", "0.1259", "0.0218", "60"],
        ["L1, C of 0.1", "0.2252", "0.3075", "0.0823", "14"],
        ["L1, C of 0.01", "0.4770", "0.6828", "0.2058", "2"],
    ], top=2.5, first_col=5.0, row_h=0.48)
    body(s, ["L1 at C of 1 beats the current model on every number, not a trade: fewer misses on random "
             "splits, fewer misses across eras, 7 false alarms against 19, and 60 columns instead of 4,066. "
             "The era penalty drops by 81 percent.",
             "Squeeze harder and it falls apart, so this is not a case of sparser being better. The default "
             "is simply in the wrong place on the curve."], top=5.05, height=2.2)


def still(prs):
    s = blank(prs, "It still does not beat the lookup")
    table(s, [
        ["Pooled over 7 drugs", "Missed, old era", "Missed, new era", "F1, old", "F1, new"],
        ["Gene lookup, no training", "0.0702", "0.0177", "0.9588", "0.9842"],
        ["L1 accessory, cross era", "0.1259", "0.1614", "0.9245", "0.8838"],
        ["L2 accessory, cross era", "0.2639", "0.1654", "0.8261", "0.8322"],
    ], top=1.6, first_col=5.0, row_h=0.5)
    body(s, ["The order does not change. One word of code makes the learned model much less embarrassing "
             "and still leaves it behind a lookup table that trains on nothing.",
             "What it does change: the published random split numbers for this model are not just "
             "optimistic, they are also worse than they needed to be."], top=4.1, height=2.0)


def conclusion(prs):
    s = blank(prs, "Where this leaves us")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Do this one"], bold=True, spacing=0)
    body(s, ["Switch the accessory logistic regression from L2 to L1 at C of 1. It is one word, it needs no "
             "new data and no new labels, and it improves every number we report for that model while "
             "cutting the era penalty from 0.116 to 0.022."], top=1.9, height=1.4, spacing=10)
    text(s, 0.72, 3.3, 11.9, 0.5, ["Still open"], bold=True, spacing=0)
    body(s, ["Why the old batch is unreadable from the new one. Three explanations tested and buried; what "
             "is left is a description, not a cause.",
             "Whether the GCN and the G3 gene set behave like the L2 model or the L1 one, since both live "
             "in the same wide feature space.",
             "And the cheapest question in the whole project, asked for the fourth round running: ask "
             "whoever holds the cohort what happened in 2015 and 2016."], top=3.8, height=2.4, spacing=10)


ORDER = [title, failed, markers, dilution, sparse, still, conclusion]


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
