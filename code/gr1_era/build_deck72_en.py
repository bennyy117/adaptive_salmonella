"""Deck 72, English: the thirteenth night, rounds BN, BO, BP (08/12/2026).

Moi con so chep tu part_bn_console.txt, part_bo_console.txt, part_bp_console.txt va khoi
"dem thu muoi ba" cua verify.py.

  python code/gr1_era/build_deck72_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/72_refuted.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Last night's explanation did not",
                                    "survive one night of testing"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Adding the eight beta lactamase columns to the feature matrix changes the era penalty by exactly "
        "zero. The variable I read as the cause was standing in for a different one.",
        "The era story closes anyway, from the other side: the large penalty exists in exactly one "
        "combination, and outside the internal cohort it is a third of its size.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, thirteenth night"])


def bn_cross(prs):
    s = blank(prs, "A crossed design, and a flat refusal")
    table(s, [
        ["Era penalty, four beta lactam drugs, L2, old era", "With the bla columns", "Without"],
        ["High dimensional, about 4,000 columns", "+0.1754", "+0.1754"],
        ["Low dimensional, 30 or 22 columns", "+0.0000", "+0.0409"],
    ], top=1.5, first_col=6.4, row_h=0.52)
    body(s, ["Adding the eight columns to the accessory matrix moves the penalty by not one part in ten "
             "thousand, for the four beta lactam drugs and for all seven pooled. The prediction fails, and "
             "it fails flat rather than narrowly.",
             "The crossed design also measures the two effects against each other: dimension is worth "
             "+0.1550 and mechanism is worth +0.0205. Dimension dominates by seven to one, which is the "
             "reading round P had in the first place."], top=3.8, height=2.8)


def bn_why(prs):
    s = blank(prs, "What I mistook for the cause")
    table(s, [
        ["Drug", "Resistant cases, old era", "Era penalty", "Mechanism columns"],
        ["cefoxitin", "21", "0.2381", "0"],
        ["ceftriaxone", "26", "0.3077", "0"],
        ["amoxicillin with clavulanate", "27", "0.2963", "0"],
        ["chloramphenicol", "49", "0.0612", "1"],
        ["tetracycline", "93", "0.0968", "3"],
        ["ampicillin", "97", "0.0928", "0"],
        ["sulfisoxazole", "100", "0.0700", "2"],
    ], top=1.45, first_col=4.8, row_h=0.47)
    body(s, ["The four beta lactam drugs are also the four with the fewest resistant cases. Rank "
             "correlation with the penalty is 0.679 below zero for the case count and 0.571 below zero for "
             "the mechanism column count, on seven points that cannot separate them.",
             "The test could. Last night's finding about the feature matrix is still a fact about the data; "
             "last night's reading of it as a cause is withdrawn, and deck 71 now carries a correction "
             "slide."], top=5.45, height=1.85)


def bn_left(prs):
    s = blank(prs, "What survives the refutation")
    body(s, ["The accessory matrix genuinely contains one beta lactamase column in 18,125, carried by a "
             "single genome and dropped by the frequency filter. That remains true and remains worth "
             "fixing.",
             "In the low dimensional space the mechanism does matter: removing the eight columns from the "
             "thirty raises the beta lactam penalty from nothing to 0.0409. It is a real effect, just a "
             "small one, and smaller than the 0.05 I had committed to.",
             "The sparse model does select the columns when they are there: blaTEM at 6.91 for ampicillin, "
             "blaCMY at 4.32, 3.94 and 5.04 for the other three. But the sparse model already had almost "
             "no penalty, so its good taste rescues nothing.",
             "The penalty remains what rounds AY, BB and BG said it was: a property of L2 on a high "
             "dimensional space, mostly expressed as a misplaced threshold."], top=1.45, height=5.4)


def bo_table(prs):
    s = blank(prs, "Outside, the penalty is a third of the size")
    table(s, [
        ["Outside cohort, cut at the median year 2013", "Old era", "New era"],
        ["Model L2 at C of 1", "+0.0245", "+0.0307"],
        ["Model L1, C chosen honestly", "+0.0291", "+0.0219"],
        ["Model L2, C chosen honestly", "+0.0239", "+0.0219"],
        ["Internal cohort, accessory space, for comparison", "+0.1186", "+0.0079"],
    ], top=1.5, first_col=6.2, row_h=0.52)
    body(s, ["1,327 genomes before and 1,136 after. The largest penalty anywhere in the outside cohort is "
             "0.0307, against 0.1186 inside, and the asymmetry runs the other way.",
             "So the large era penalty lives in exactly one combination: the internal cohort, the high "
             "dimensional accessory space, and the L2 penalty. Change any one of the three and it falls "
             "below 0.04."], top=4.3, height=2.3)


def bo_rule(prs):
    s = blank(prs, "The lookup wins on the time axis too")
    table(s, [
        ["Wrong cells, nine drugs pooled, outside cohort", "Old era", "New era"],
        ["The machine catalog", "122", "34"],
        ["Model L2 at C of 1", "180", "43"],
        ["Model L1, C chosen honestly", "181", "41"],
        ["Model L2, C chosen honestly", "177", "39"],
    ], top=1.5, first_col=6.2, row_h=0.52)
    body(s, ["Round BL had the lookup winning with a serovar held out. This is the other axis of the same "
             "cohort, and it wins there as well, in both directions of time.",
             "Two predictions miss narrowly and both are mine to own: the resistance rate differs by 0.0220 "
             "where I said at least 0.03, and the catalog's own miss rate differs between eras by 0.0210 "
             "where I said under 0.02. The old era is harder outside too, just much less so than inside."],
         top=4.3, height=2.4)


def bp_table(prs):
    s = blank(prs, "Spectinomycin turns out to be perfect")
    table(s, [
        ["Outside cohort", "Labelled", "Resistant", "Misses v1", "Misses v2", "False alarms v2"],
        ["spectinomycin", "264", "16", "16", "0", "0"],
        ["azithromycin", "1,342", "3", "0", "0", "4, down from 7"],
        ["streptomycin, the control", "1,438", "608", "33", "33", "56, unchanged"],
    ], top=1.5, first_col=4.6, row_h=0.52)
    body(s, ["Version two adds two lines: count a gene for spectinomycin when its subclass says "
             "STREPTOMYCIN and its family stem is aadA or ant(3''), and require azithromycin to name "
             "azithromycin or erythromycin rather than any macrolide.",
             "Among the 264 genomes with a spectinomycin label, exactly 16 carry aadA, and those 16 are the "
             "16 resistant ones. The rule calls every cell right. The macrolide tightening drops estX, a "
             "tylosin esterase, and removes three false alarms.",
             "Both lines were suggested by round AW's own errors, so the gain is an upper bound. The part I "
             "could not know in advance was the false alarm cost, and it is zero."], top=3.9, height=2.8)


def tally(prs):
    s = blank(prs, "Thirteen nights of predictions")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["BN, testing last night's explanation", "6", "BN1, BN2, BN5", "none"],
        ["BO, the time axis outside", "6", "BO4, BO6", "none"],
        ["BP, the two missing catalog lines", "6", "BP4", "BP2 informed"],
        ["Thirteen nights, every round", "240", "71", "31"],
        ["Counting genuine tests only", "209", "69", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Six wrong out of eighteen, and the one that matters is BN1: a claim I made with some "
             "confidence twenty four hours ago, tested and refuted by the same method that produced it.",
             "BP4 fails on my own bookkeeping. The sixteen drug set of round BA excludes spectinomycin, "
             "because at the time it had no rule, so the gain there is three cells. Counting spectinomycin "
             "it is nineteen."], top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "What changes in the hand over")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Withdrawn tonight"], bold=True, spacing=0)
    body(s, ["The beta lactamase explanation for the era penalty. Deck 71 now carries a correction slide "
             "and the hand over note is marked withdrawn."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["Closed tonight"], bold=True, spacing=0)
    body(s, ["The era question. A large penalty exists only in the internal cohort, the accessory space and "
             "the L2 penalty together. Change one and it falls under 0.04."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["New tonight"], bold=True, spacing=0)
    body(s, ["Catalog version two: the spectinomycin line and the tightened macrolide line. Seventeen drugs "
             "pooled, wrong cells fall from 297 to 278, and spectinomycin goes from sixteen misses to a "
             "perfect score."], top=4.95, height=1.3, spacing=8)
    text(s, 0.72, 6.3, 11.9, 0.5, ["Still open"], bold=True, spacing=0)
    body(s, ["One annotation version. The panel censoring. The 21 genomes."], top=6.75, height=0.5, spacing=8)


def dinh_chinh_14(prs):
    """Them dem thu muoi bon (08/12/2026): cau mot to hop chi dung o chieu kiem thoi ky cu, xem deck 73."""
    s = blank(prs, "Correction, added the next night")
    body(s, ["The claim on slides 1, 6 and 10, that the large era penalty lives in exactly one combination, holds "
             "only for models tested on the old era. Trained on 2015 and 2016 and tested forward, the sparse L1 "
             "model is penalised 0.0472 at 0.5 in round BN's own table, and 0.0650 when both branches call "
             "exactly as many resistant genomes as there are: 65 misses in 508 against 32.",
             "So the large penalty lives in two places, L2 backward in time, mostly a misplaced cut, and L1 forward "
             "in time, mostly lost ranking. The almost no penalty of slide 5 is the backward direction only. The "
             "other slides stand; deck 73 has the detail."], top=1.5, height=5.0)


ORDER = [title, dinh_chinh_14, bn_cross, bn_why, bn_left, bo_table, bo_rule, bp_table, tally, conclusion]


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
