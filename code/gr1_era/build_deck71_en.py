"""Deck 71, English: the twelfth night, rounds BK, BL, BM (08/12/2026).

Moi con so chep tu part_bk_console.txt, part_bl_console.txt, part_bm_console.txt va khoi
"dem thu muoi hai" cua verify.py.

  python code/gr1_era/build_deck71_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/71_blind.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Every model in this project was blind",
                                    "to beta lactamases"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "The feature matrix has one beta lactamase column in eighteen thousand, carried by a single "
        "genome, and the frequency filter drops it. For four of the seven drugs the model had nothing to "
        "look at.",
        "The era penalty splits cleanly along that line, which after four dead hypotheses is the first "
        "mechanical explanation the project has had.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, twelfth night"])


def bk_select(prs):
    s = blank(prs, "What the sparse model actually picks")
    table(s, [
        ["Drug", "Nonzero columns", "Mechanism columns chosen", "Largest coefficient"],
        ["ampicillin", "139", "none", "CKP39 24515"],
        ["amoxicillin with clavulanate", "85", "none", "FKE51 24750"],
        ["ceftriaxone", "73", "none", "merT"],
        ["cefoxitin", "60", "none", "FKE51 24750"],
        ["chloramphenicol", "77", "floR", "merT"],
        ["sulfisoxazole", "120", "sul2, sul1", "CFE76 24815"],
        ["tetracycline", "168", "tet(A), tet(G), tet(B)", "tet(B)"],
    ], top=1.45, first_col=4.4, row_h=0.47)
    body(s, ["I predicted that the sparse model, using about 78 columns instead of two thousand, would "
             "rediscover the catalog. It does for three drugs and not at all for the other four, so the "
             "prediction fails.",
             "merT and merA are mercury resistance genes. They are not a mechanism for any of these "
             "antibiotics; they are a plasmid marker."], top=5.45, height=1.8)


def bk_blind(prs):
    s = blank(prs, "One beta lactamase column in 18,125")
    table(s, [
        ["The accessory matrix", "Value"],
        ["Columns in total", "18,125"],
        ["Columns whose name contains bla", "1, namely blaTEM"],
        ["Genomes carrying that column", "1 of 1,167"],
        ["Is it in the 4,073 filtered columns", "no, the frequency filter drops it"],
    ], top=1.5, first_col=6.6, row_h=0.52)
    body(s, ["No blaCMY, no blaCARB, no blaHERA, no blaFOX. Every model this project has trained, in every "
             "round from P onwards, has had to predict beta lactam resistance without being shown a beta "
             "lactamase.",
             "That is not a subtle feature engineering choice. It is the difference between reading the "
             "mechanism and guessing from the company the gene keeps."], top=4.4, height=2.5)


def bk_penalty(prs):
    s = blank(prs, "The era penalty splits along that line")
    table(s, [
        ["Drug", "Mechanism columns available", "Era penalty, L2 at 0.5"],
        ["sulfisoxazole", "2", "0.0700"],
        ["chloramphenicol", "1", "0.0816"],
        ["tetracycline", "3", "0.1183"],
        ["ampicillin", "0", "0.1340"],
        ["cefoxitin", "0", "0.2857"],
        ["amoxicillin with clavulanate", "0", "0.2963"],
        ["ceftriaxone", "0", "0.3077"],
    ], top=1.45, first_col=5.0, row_h=0.47)
    body(s, ["Drugs with a mechanism column average 0.0900. Drugs without average 0.2559. The two groups do "
             "not overlap.",
             "Plasmid backbones turn over between eras and mechanisms do not, so a model forced to use the "
             "plasmid as a proxy breaks when the backbone changes. This is after the fact, on seven drugs, "
             "and it carries no p value. It is also testable in one evening: add the beta lactamase columns "
             "and run it again, preregistered."], top=5.45, height=1.85)


def bl_table(prs):
    s = blank(prs, "Outside, with a serovar held out")
    table(s, [
        ["Pooled over eight held out serovars and nine drugs", "Misses", "False alarms", "Wrong cells"],
        ["The machine catalog", "0.0260", "0.0069", "157"],
        ["The patched catalog plus blaFOX", "0.0264", "0.0069", "158"],
        ["Learned model, L2, C chosen honestly", "0.0702", "0.0062", "257"],
        ["Learned model, L1, C chosen honestly", "0.0743", "0.0063", "268"],
        ["The original catalog", "0.0353", "0.0307", "501"],
    ], top=1.5, first_col=5.8, row_h=0.5)
    body(s, ["The model is given exactly what the lookup is given, the thirty gene family columns, and C is "
             "chosen by cross validation inside the seven training serovars. It loses by 64 percent.",
             "I expected it to trade misses for false alarms. It does not: it misses nearly three times as "
             "often and raises about as many false alarms. Learning beats a wrong catalog and not a right "
             "one."], top=4.4, height=2.5)


def bl_serovar(prs):
    s = blank(prs, "It breaks where it has to break")
    table(s, [
        ["Held out serovar", "Machine catalog", "Model L1", "Model L2"],
        ["Heidelberg", "16", "87", "73"],
        ["Infantis", "28", "60", "59"],
        ["Enteritidis", "32", "34", "36"],
        ["Saintpaul", "24", "26", "26"],
        ["Anatum", "30", "27", "28"],
        ["Kentucky", "5", "5", "7"],
    ], top=1.45, first_col=5.0, row_h=0.5)
    body(s, ["Anatum is the single serovar where the model wins, by three cells, and I had predicted it "
             "would be the model's worst. Heidelberg and Infantis are where it collapses: the seven training "
             "serovars did not teach it their mechanisms.",
             "The catalog does not care which serovar is held out. It reads the gene."], top=4.9, height=2.2)


def bm_table(prs):
    s = blank(prs, "A model adds nothing on top of the lookup")
    table(s, [
        ["Wrong cells, seven drugs pooled", "Old era", "New era"],
        ["The lookup alone", "34", "15"],
        ["Lookup and model combined, scores added", "34", "25"],
        ["Lookup and model, model may only flip susceptible calls", "38", "23"],
        ["Lookup and model, random split", "36", "19"],
    ], top=1.5, first_col=6.4, row_h=0.52)
    body(s, ["Round AF asked this once with L2 and got the same answer. Tonight it is asked with the sparse "
             "model at an honestly chosen C, and with three ways of combining. The combination reproduces the "
             "lookup exactly at the old era and is worse at the new one.",
             "When the lookup's own call is handed to the model as a column, that column takes the largest "
             "positive coefficient in seven drugs out of seven, with a size of 7.7 to 9.5 where the biggest "
             "accessory column reaches 1.4. The model, given the lookup, uses the lookup."],
         top=4.5, height=2.4)


def tally(prs):
    s = blank(prs, "Twelve nights of predictions")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["BK, what the sparse model selects", "6", "BK1, BK2, BK4, BK6", "none"],
        ["BL, outside cohort, serovar held out", "6", "BL2, BL5", "none"],
        ["BM, does the model add anything", "6", "BM5", "none"],
        ["Twelve nights, every round", "222", "65", "30"],
        ["Counting genuine tests only", "192", "63", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Seven wrong out of eighteen. BK is the night's lesson: I predicted the sparse model would "
             "rediscover the catalog, it did not, and chasing why produced the best finding of the twelve "
             "nights.",
             "A wrong prediction that sends you to look at the feature matrix is worth more than a right one "
             "that does not."], top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "What changes in the hand over")
    text(s, 0.72, 1.3, 11.9, 0.5, ["The finding to act on"], bold=True, spacing=0)
    body(s, ["The accessory matrix has no beta lactamase column. Add them and run the era comparison again, "
             "preregistered. Until that is done, every statement about why the model fails across eras is "
             "provisional."], top=1.75, height=1.3, spacing=8)
    text(s, 0.72, 3.2, 11.9, 0.5, ["Stronger tonight"], bold=True, spacing=0)
    body(s, ["The lookup beats the learned model in both cohorts, and on the outside cohort it does so with "
             "a serovar held out and with the model given identical input."], top=3.65, height=1.1, spacing=8)
    text(s, 0.72, 4.8, 11.9, 0.5, ["Still open"], bold=True, spacing=0)
    body(s, ["Re annotate with one AMRFinderPlus version. Say the panel censoring with every miss rate. "
             "Spectinomycin still has no rule. The 21 genomes still need a telephone call to the "
             "laboratory."], top=5.25, height=1.7, spacing=8)


def dinh_chinh(prs):
    s = blank(prs, "Correction, added the following night")
    body(s, ["The claim on the next slides, that the missing beta lactamase columns explain the era "
             "penalty, was tested the next night with a crossed design and it did not hold. Adding the "
             "eight beta lactamase columns to the accessory matrix changes the penalty by exactly 0.0000, "
             "for the four beta lactam drugs and for all seven pooled.",
             "Where I went wrong: the four beta lactam drugs are also the four with the fewest resistant "
             "cases in the old era, 21, 26, 27 and 97 against 49, 93 and 100. Rank correlation with the "
             "penalty is stronger for the number of resistant cases, 0.679 below zero, than for the number "
             "of mechanism columns, 0.571 below zero. I read the wrong variable as the cause.",
             "What survives: the accessory matrix really does lack beta lactamase columns; in the low "
             "dimensional space removing them raises the beta lactam penalty from 0.0000 to 0.0409; and "
             "the sparse model does select them with large weights. The penalty itself remains a property "
             "of L2 on a high dimensional space, as rounds AY, BB and BG found.",
             "The slides that follow are left exactly as they were sent."], top=1.4, height=5.5)


ORDER = [title, dinh_chinh, bk_select, bk_blind, bk_penalty, bl_table, bl_serovar, bm_table, tally, conclusion]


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
