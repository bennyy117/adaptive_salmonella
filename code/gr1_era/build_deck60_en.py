"""Deck 60, English: the era penalty is a cut point, not lost knowledge (08/12/2026).

Thay cho deck 59: deck 59 ket o cho "chua co nguyen nhan", con dot Y da tim ra nguyen nhan cho
75 phan tram, va vai con so cua deck 59 da doi sau khi co dinh hat cua liblinear.

  python code/gr1_era/build_deck60_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/60_threshold.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The era penalty is a cut point,",
                                    "not knowledge the model lost"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "Deck 58 showed the accessory model losing half its recall predicting backwards in time. I tried "
        "four explanations and buried all four, then found I had buried one of them with the wrong statistic.",
        "This deck replaces deck 59, which stopped at no cause found.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026"])


def failed(prs):
    s = blank(prs, "Four explanations, and one bad verdict")
    table(s, [
        ["What I thought was going on", "How it died"],
        ["The era hands the model a free base rate", "only 3 of 7 drugs shift in resistance rate"],
        ["It memorises which lineages are resistant", "a lineage only model misses 0.53, against 0.17"],
        ["The markers it learns go stale across eras", "they hold as well as the mechanism columns do"],
        ["The old batch sits outside the new one's reach", "it sits 26 percent closer, not further"],
    ], top=1.6, first_col=5.4, row_h=0.52)
    body(s, ["The first verdict was wrong and the mistake was mine: I counted drugs. The three that do shift "
             "are ampicillin, sulfisoxazole and tetracycline, and between them they carry 290 of the 413 "
             "resistant cells in the old era, which is 70 percent.",
             "Counting drugs was the wrong statistic for that question, so the base rate idea should never "
             "have been buried. The rest of this deck is it coming back."], top=4.3, height=2.2)


def ranking(prs):
    s = blank(prs, "The ranking barely moves")
    body(s, ["If the model had lost knowledge its ordering of genomes would fall apart. It does not."],
         top=1.5, height=0.6)
    table(s, [
        ["Pooled over 7 drugs, tested on the old era", "Random split", "Across the era", "Change"],
        ["Average precision", "0.9328", "0.8910", "0.0418 down"],
        ["Area under the ROC curve", "0.9743", "0.9566", "0.0177 down"],
        ["Missed, at a threshold of 0.5", "0.1477", "0.2639", "0.1162 up"],
    ], top=2.3, first_col=5.6, row_h=0.5)
    body(s, ["Average precision falls by 0.042 and ROC area by 0.018, while the thresholded miss rate rises "
             "by 0.116. The model still knows which genomes are the resistant ones. What it has lost is "
             "where to draw the line.",
             "The random branch moves about 0.01 between fold draws, which is why deck 58 puts the same "
             "quantity at 0.1489 and this one at 0.1477."], top=4.3, height=2.0)


def oracle(prs):
    s = blank(prs, "Three quarters of it is where you cut")
    body(s, ["Let an oracle pick the threshold on the test set itself, for best F1. That is not a method, it "
             "reads the answers. It is an upper bound on what the cut point can be worth."],
         top=1.45, height=1.0)
    table(s, [
        ["Missed, pooled over 7 drugs, old era", "Random split", "Across the era", "Gap"],
        ["At a threshold of 0.5", "0.1477", "0.2639", "0.1162"],
        ["At the oracle threshold", "0.1259", "0.1550", "0.0291"],
    ], top=2.7, first_col=5.6, row_h=0.5)
    body(s, ["The gap falls from 0.116 to 0.029, so 75 percent of the era penalty is threshold placement.",
             "Corrected after round AC: the 0.029 left here is not real either. It compares a model "
             "trained on 713 genomes against one trained on about 933. Against a size matched branch it "
             "is 0.0099 with an interval that contains zero, and with L1 it is 0.0010 the other way. "
             "Deck 61 carries that measurement.",
             "Deck 58's line, that the model learned something era shaped and then lost it, is "
             "withdrawn."], top=4.4, height=2.5)


def undercall(prs):
    s = blank(prs, "It under calls in the old era, and that is all")
    table(s, [
        ["Trained across the era", "Calls resistant", "Actually resistant", "False alarms"],
        ["Tested on 2015 and 2016", "0.1024", "0.1312", "19 cells"],
        ["Tested on 2017 to 2022", "0.1029", "0.1023", "87 cells"],
    ], top=1.6, first_col=5.0, row_h=0.5)
    body(s, ["It calls resistance at almost the same rate in both directions, about 0.103, because that is "
             "the rate it was trained on. In the new era that is right. In the old era, where resistance "
             "runs at 0.131, it comes up short, and the shortfall is the misses.",
             "The false alarms run the other way, 19 against 87, which is the same fact from the other side. "
             "A model that had lost its grip would be wrong in both directions at once.",
             "A gene lookup cannot catch this, because it has no learned threshold to carry."],
         top=4.0, height=2.6)


def gcn(prs):
    s = blank(prs, "The GCN is the same illness at its limit")
    body(s, ["Our own published GCN predictions, 234 test genomes, random split. These are the project's "
             "saved files, not a rerun."], top=1.45, height=0.7)
    table(s, [
        ["Published GCN", "Highest probability", "Called resistant", "ROC area"],
        ["Ceftriaxone", "0.067", "0 of 234", "0.669"],
        ["Cefoxitin", "0.152", "0 of 234", "0.649"],
        ["Chloramphenicol", "0.434", "0 of 234", "0.848"],
        ["Ampicillin", "0.523", "12 of 234", "0.789"],
        ["Amoxicillin clavulanic", "0.501", "4 of 234", "0.835"],
    ], top=2.3, first_col=4.4, row_h=0.46)
    body(s, ["On three drugs it never crosses 0.5 for any genome, so it is a constant classifier and its F1 "
             "of zero is arithmetic. That the F1 is near zero we knew on 7 December. What is new is why: a "
             "ROC area of 0.65 to 0.85 says the ordering holds real information that the 0.5 cut throws away.",
             "Retrained across the era, both directions, it does the same thing: 0 resistant calls one way "
             "and 20 the other, on ROC areas averaging 0.73 and 0.71 against 0.76 published. The era split "
             "costs it 0.03 to 0.05, about what it costs the logistic regression. It was never usable at a "
             "fixed cut."], top=5.2, height=2.1)


def sparse(prs):
    s = blank(prs, "L1 is a better model, not just a better cut")
    table(s, [
        ["Old era, trained across the era", "L2, what we run", "L1, C of 1"],
        ["Missed at 0.5", "0.2639", "0.1259"],
        ["Missed at the oracle threshold", "0.1550", "0.1017"],
        ["Average precision", "0.8910", "0.9537"],
        ["False alarms", "19 cells", "8 cells"],
        ["Columns with a nonzero weight", "4,066", "60"],
    ], top=1.6, first_col=5.6, row_h=0.48)
    body(s, ["L1 beats L2 even when L2 is handed its best possible cut, 0.126 against 0.155, and its average "
             "precision is 0.063 higher. So this is not only calibration: the sparse model genuinely ranks "
             "better, on 60 columns instead of 4,066.",
             "On a random split it is better too, 0.1041 against 0.1477. One word of code, and nothing else "
             "changes."], top=4.6, height=2.0)


def fixit(prs):
    s = blank(prs, "You can fix the cut, but not from the data")
    body(s, ["The oracle above reads the answers, so it is a bound and not a method. I tried two things "
             "that are not."], top=1.45, height=0.7)
    table(s, [
        ["Old era, trained across the era", "Missed", "False alarms"],
        ["Threshold of 0.5, what we do now", "0.2639", "19 cells"],
        ["Reweighted by EM's own estimate of the local rate", "0.2615", "17 cells"],
        ["Reweighted by the true local rate", "0.2470", "22 cells"],
        ["Call the top share at the true local rate", "0.1453", "60 cells"],
        ["For reference, random split at 0.5", "0.1477", ""],
    ], top=2.3, first_col=6.4, row_h=0.47)
    body(s, ["EM reads the local rate off the scores. Its estimate is closer to the truth than the training "
             "rate, and reweighting by it recovers 0.002 of the 0.119 available. Handed the true rate, "
             "reweighting still only recovers 0.017: the missed genomes score far below 0.5 and rescaling "
             "does not carry them across.",
             "What works is cruder. Ignore the scale, call the top share, and the penalty is gone: 0.1453 "
             "against the random split's 0.1477. The cut it implies is 0.093, not 0.5.",
             "The cost: 41 more false alarms for 49 resistant cases recovered, per 454 genomes."],
         top=5.1, height=2.2)


def still(prs):
    s = blank(prs, "It still does not beat the lookup")
    table(s, [
        ["Pooled over 7 drugs", "Missed, old era", "Missed, new era"],
        ["Gene lookup, no training at all", "0.0702", "0.0177"],
        ["L1 accessory, across the era", "0.1259", "0.1634"],
        ["L2 accessory, across the era", "0.2639", "0.1654"],
    ], top=1.6, first_col=5.6, row_h=0.5)
    body(s, ["And this is not the threshold talking. Give the model exactly the same budget of resistant "
             "calls as the lookup makes, which needs no labels at all, and it still loses: 60 missed cells "
             "against 50 on the external cohort, 0.162 against 0.070 on the old era.",
             "What that budget does show is how much of the margin was the cut: on the external cohort the "
             "model's deficit falls from 76 cells to 10, so 87 percent of it was never knowledge.",
             "The lookup's own gap between the eras is entirely the 20 genomes resistant with no gene: drop "
             "those and it misses 2 of 371 in the old era against 2 of 499 in the new."],
         top=4.1, height=2.6)


def conclusion(prs):
    s = blank(prs, "Where this leaves us")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Settled"], bold=True, spacing=0)
    body(s, ["The era penalty is three quarters threshold. Ranking survives the era boundary almost intact, "
             "average precision down 0.042, and the model simply carries the base rate it was trained on.",
             "Two changes, both small: move the accessory model from L2 to L1 at C of 1, and stop reporting "
             "any of these models at a fixed 0.5 cut. The GCN's F1 of zero on three drugs is a threshold "
             "artefact sitting on a ROC area of 0.65 to 0.85."], top=1.9, height=2.2, spacing=10)
    text(s, 0.72, 4.2, 11.9, 0.5, ["Still open"], bold=True, spacing=0)
    body(s, ["Nothing from the last quarter: round AC traced 0.0191 of that 0.029 to training set size "
             "and could not measure the rest. See deck 61.",
             "A way to get the local prevalence without being told it. EM reads it off the scores and is not "
             "good enough, so for now the number has to come from surveillance.",
             "And the cheapest question in the project, asked for the fourth round running: ask whoever "
             "holds the cohort what happened in 2015 and 2016."], top=4.7, height=2.2, spacing=10)



def dinh_chinh(prs):
    """Them dem thu nam (08/12/2026): dinh chinh sau kiem toan doc lap, xem KIEM_TOAN_VI.md."""
    s = blank(prs, "Corrections from the fifth night's audit")
    body(s, ['Every number on the slides that follow reproduces. The readings below do not; deck 64 has the detail.'], top=1.2, height=0.5)
    table(s, [['Slide', 'Correction'], ['10', 'The rule was scored with a catalog derived on the whole cohort while the model left each serovar out; with fair catalogs the rule misses 72, the model 82, and 81.5 percent of the deficit is the cut'], ['11', 'Training set size explains about half of the last quarter at 100 seeds, not two thirds'], ['all', 'Rounds W, Y, Z and AA behind this deck were not audited; their numbers carry only my own checks']], top=1.75, first_col=1.5, row_h=0.5)


def dinh_chinh_14(prs):
    """Them dem thu muoi bon (08/12/2026): ban kiem toan nhom nguong da chay tu dem thu nam, xem deck 73."""
    s = blank(prs, "Corrections from the fourteenth night")
    body(s, ["Slide numbers count this deck as it was before this slide was added. Deck 73 has the detail."],
         top=1.2, height=0.5)
    table(s, [["Slide", "Correction"],
              ["2", "Rounds W to AA were audited after all; the results sat unread until the fourteenth night"],
              ["3", "Holds in 2,000 of 2,000 draws, but as a difference old resistant cases lose twice the proximity"],
              ["5 and 11", "75 percent is 77 at an equal budget, 48 with false alarms held equal, 40 in total errors"],
              ["8", "L1 wins on AP and on false alarms; on misses alone the gap is within noise"],
              ["9", "Not gone: the random split stayed at 0.5; cut both at the true rate and 0.0295 remains"],
              ["9 and 11", "The rate can be estimated: calibrated EM gets within 0.011, but adds false alarms where it fell"]],
          top=1.75, first_col=1.5, row_h=0.5)


ORDER = [title, dinh_chinh, failed, ranking, oracle, undercall, gcn, sparse, fixit, still, conclusion, dinh_chinh_14]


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
