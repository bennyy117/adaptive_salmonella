"""Deck 74, English: the fifteenth night, rounds BT, BU, BV (08/12/2026).

Moi con so chep tu part_bt_console.txt, part_bu_console.txt, part_bv_console.txt va khoi
"dem thu muoi lam" cua verify.py.

  python code/gr1_era/build_deck74_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
import sys as _sys  # noqa: E402
_sys.path.insert(0, str(ROOT / "code/gr1_era"))
import dinh_chinh_20_en as _DC20  # noqa: E402
OUT = ROOT / "slides/74_markers.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The forward penalty was markers,",
                                    "and the rule still wins every year"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Tonight explains why the model I recommend loses ranking forward in time, replays deployment one year "
        "at a time, and finally gives the paper's GCN the rule's own budget of calls.",
        "Thirteen preregistered predictions and none wrong, which is less flattering than it sounds.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, fifteenth night"])


def bt_cross(prs):
    s = blank(prs, "Given the gene families, the forward penalty disappears")
    table(s, [
        ["Forward, equal cut, missed: across the era against random", "Accessory", "Plus 30 families",
         "30 families alone"],
        ["Chloramphenicol, sulfisoxazole, tetracycline", "40 against 18", "7.9 against 8.0", "8.4 against 9.0"],
        ["The four beta lactams", "25 against 14", "15 against 10", "10.8 against 11.0"],
        ["All seven drugs", "65 against 32", "22.9 against 18.0", "19.3 against 20.0"],
    ], top=1.5, first_col=5.0, row_h=0.55)
    body(s, ["The three drugs in the first row were the real test: their mechanism genes were already in the "
             "accessory matrix, and they carried the largest forward penalty. Given the thirty family columns, "
             "it goes from 0.0800 to nothing.",
             "The beta lactams were informed by round BN's table, and they halve as it suggested, from 0.0472 to "
             "0.0215, just inside the line. On all seven drugs the penalty falls from 0.0650 to 0.0096."],
         top=4.0, height=2.6)


def bt_markers(prs):
    s = blank(prs, "What the sparse model was leaning on")
    table(s, [
        ["Trained on 2015 and 2016", "Largest weights on the accessory matrix"],
        ["Chloramphenicol", "CE329_21105 4.75, group_1740 2.75, GR980_004837 2.39"],
        ["Sulfisoxazole", "GR980_004996 4.39, CFE76_24815 2.81, tet(A) 2.76"],
        ["Tetracycline", "L4W31_004113 4.79, tet(B) 3.85, tetR(A) 3.43"],
    ], top=1.5, first_col=3.6, row_h=0.52)
    body(s, ["Plasmid locus tags that travelled with the resistance genes in 2015 and 2016, one of them on all "
             "three drugs, and a tetracycline gene standing in for sulfisoxazole. Forward in time those markers "
             "come apart from the mechanism.",
             "Given the family columns, the model weights its own drug's family in 7 of 7 drugs. And 56 of the "
             "65 forward misses were genomes carrying a gene that the lookup catches."], top=3.8, height=2.8)


def bu_table(prs):
    s = blank(prs, "Retrained every year, the penalty halves and still loses")
    table(s, [
        ["Test year", "Resistant", "Rule missed", "L1 missed", "L2 missed", "L1 penalty, equal cut"],
        ["2017", "98", "1", "13", "9", "0.0204"],
        ["2018", "130", "1", "22", "38", "0.0731"],
        ["2019", "116", "7", "18", "19", "0.0086"],
        ["2020", "81", "0", "3", "2", "0.0370"],
        ["2021", "52", "0", "4", "8", "0.0000"],
        ["2022", "31", "0", "4", "8", "0.0000"],
        ["Six years", "508", "9", "64", "84", "0.0305"],
    ], top=1.45, first_col=1.8, row_h=0.44)
    body(s, ["Training on every earlier year and testing the next cuts L1's forward penalty from 0.0650 to 0.0305, "
             "and to 0.0183 once the window holds five years. It does not close the gap to the lookup, which "
             "misses fewer in every single year: 0 against 11 over the last three."], top=5.25, height=1.5)


def bv_table(prs):
    s = blank(prs, "Given the rule's own budget, the GCN still misses 59 of 103")
    table(s, [
        ["234 published test genomes, five drugs, resistant only", "Missed of 103"],
        ["Gene lookup, 98 calls, no false alarms", "5"],
        ["L1, its top 98 genomes", "7"],
        ["Published GCN, its top 98 genomes", "59"],
        ["Published GCN at 0.5, 14 calls", "94"],
    ], top=1.5, first_col=8.4, row_h=0.5)
    body(s, ["Round Q showed the GCN's zero F1 was a threshold artefact on a ROC area of 0.65 to 0.85. Handed the "
             "rule's exact number of calls, that ordering catches 44 of 103 resistant cells, against 98 for the "
             "rule and 96 for the sparse model.",
             "Retrained across the era it misses 134 against the rule's 15 in the old era, and 220 against 7 in "
             "the new. The ordering carries information; it does not come near a lookup table."],
         top=4.25, height=2.6)


def tally(prs):
    s = blank(prs, "Thirteen predictions, none wrong, and that is a warning")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["BT, why L1 loses ranking forward", "5", "none", "BT2, BT5 informed"],
        ["BU, deployment one year at a time", "4", "none", "none"],
        ["BV, the GCN at the rule's budget", "4", "none", "none"],
        ["Fifteen nights, every round", "270", "75", "43"],
        ["Counting genuine tests only", "227", "71", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["By my own stated confidences I should have missed about four of thirteen. Missing none means I set "
             "them too low, most of all on BV, where a lookup that misses 5 of 103 was always going to win.",
             "Two passed by a hair: BU2 at 0.0305 against a line of 0.03, and BT2 at 0.0215 against 0.0236."],
         top=4.6, height=2.4)


def conclusion(prs):
    s = blank(prs, "What changes in the record")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Explained tonight"], bold=True, spacing=0)
    body(s, ["The forward ranking loss of the recommended model: plasmid markers that travel with the genes in one "
             "era and not the next. Thirty family columns remove it."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["Changed tonight"], bold=True, spacing=0)
    body(s, ["If a learned model is used, it gets the family columns: 22 forward misses in 508, 17 on the families "
             "alone, against the rule's 9."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Measured tonight"], bold=True, spacing=0)
    body(s, ["Yearly retraining halves the penalty and still loses to the rule every year. The paper's GCN, at the "
             "rule's budget, misses 59 of 103 against 5."], top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Still open"], bold=True, spacing=0)
    body(s, ["One annotation version. The panel censoring. The questions for the strain archive."],
         top=6.55, height=0.5, spacing=8)


def dinh_chinh_17(prs):
    """Them dem thu muoi bay (08/12/2026): GCN la cua GR1, khong phai cua bai bao."""
    s = blank(prs, "Correction, added on the seventeenth night")
    body(s, ["Slides 1 and 8 call the model the paper's GCN. It is the GR1 GCN: the architecture of the GR1 project, "
             "carried over to the paper's Salmonella data. The paper supplied the data, not the model.",
             "Every number on the slides stands and describes the GR1 GCN on Salmonella. Deck 75 explains why the "
             "difference matters: the GR1 pipeline filtered AMR and virulence proteins for Klebsiella, a step this "
             "data did not allow."], top=1.5, height=5.0)


def dinh_chinh_20(prs):
    """Them dem thu hai muoi (08/12/2026): GCN da cong bo co dau ra sup."""
    _DC20.slide(prs, blank, body, "74")


ORDER = [title, dinh_chinh_17, bt_cross, bt_markers, bu_table, bv_table, tally, conclusion, dinh_chinh_20]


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
