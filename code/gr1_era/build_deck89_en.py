"""Deck 89, English: the twenty ninth night, rounds EM to EP (16/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/89_intermediate_band.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The noise at the breakpoint is real,", "and the project throws it away first"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Last night I found that twins which disagree are never adjacent on the MIC ladder, and concluded the disagreement is "
        "not reading noise. Tonight I looked at the 91 cells the project drops because the lab called them intermediate. Among "
        "pairs that involve one of those, 61.5 percent are adjacent, and for tetracycline 99 percent.",
        "So both readings are right. In the data that survives filtering, disagreement means a different isolate. In the band "
        "that is filtered out, disagreement is exactly one dilution of noise. And the gene rule cannot call that band at all: "
        "it says resistant to 5 of the 91, and to none of the 68 for amoxicillin clavulanate.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["16 December 2026, twenty ninth night"])


def em_slide(prs):
    s = blank(prs, "Genetically the band is susceptible")
    table(s, [
        ["Four drugs that have intermediate cells", "Cells", "Rule says resistant", "Carries a listed gene"],
        ["Intermediate", "91", "0.0549", "0.0549"],
        ["Labelled resistant", "444", "0.9595", "0.9595"],
        ["Labelled not resistant", "4133", "0.0010", "0.0010"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["All four EM predictions held. The intermediate cells sit between the two labelled groups and far over towards the "
             "susceptible side. The five the rule calls resistant are all cefoxitin. For amoxicillin clavulanate, all 68 "
             "intermediate cells carry no listed gene at all.",
             "That matters because the lab calls intermediate at the MIC step just below the resistant breakpoint, which is "
             "exactly the step the project removes from the grid."], top=4.2, height=2.2)


def en_slide(prs):
    s = blank(prs, "The two cohorts disagree, and it costs")
    table(s, [
        ["The catalogue is audited on one policy and applied on the other", "Cells", "Wrong", "Error rate"],
        ["Drop the intermediates, as the internal cohort does", "8078", "49", "0.0061"],
        ["Merge into resistant, as the external cohort and the paper do", "8169", "135", "0.0165"],
        ["Within those 91 cells alone", "91", "86", "0.9451"],
    ], top=1.45, first_col=6.8, row_h=0.50)
    body(s, ["All four EN2 predictions held. Merging turns 86 of the 91 into errors, 155.8 times the error rate of the labelled "
             "cells, and nearly triples the rule's total. Amoxicillin clavulanate alone contributes 68.",
             "This is the sentence the report needs: the gene rule is unusable where intermediates are merged into resistant, "
             "unless you state in advance that every intermediate cell will be called wrong. The project's own numbers are all "
             "measured under the drop policy."], top=4.2, height=2.4)


def eo_slide(prs):
    s = blank(prs, "Half the instability lives in that band")
    table(s, [
        ["Internal cohort, four drugs, three class comparison", "Share"],
        ["Pairs that involve an intermediate cell, out of all pairs", "0.0078"],
        ["Pairs that involve an intermediate cell, out of discordant pairs", "0.5085"],
        ["Fall in the discordance rate when intermediates are dropped", "0.5046"],
        ["Adjacent on the ladder, pairs involving an intermediate", "0.6145"],
        ["Adjacent on the ladder, pairs of labelled cells", "0.0014"],
    ], top=1.45, first_col=8.2, row_h=0.47)
    body(s, ["EO2 held, EO4 failed: I expected dropping the band to change the discordance rate by under 10 percent and it "
             "halves it. The last two rows close the loop with last night. Noise at the breakpoint does exist, it is this band, "
             "and the project removes it before anyone looks.",
             "EO1 and EO3 I am not scoring. Both say intermediate pairs disagree more, which the three class definition forces: "
             "intermediate cells are rare, so 92.7 percent of pairs that contain one are discordant by construction."],
         top=4.6, height=2.3)


def ep_slide(prs):
    s = blank(prs, "The procedure survives the other policy")
    table(s, [
        ["Seven years, restricted version", "Cells", "Wrong before", "Retests", "Wrong after", "Retests per error"],
        ["Drop policy", "1379", "15", "23", "9", "3.8"],
        ["Merge policy", "1435", "66", "54", "36", "1.8"],
    ], top=1.45, first_col=5.2, row_h=0.50)
    body(s, ["EP1 and EP4 held, EP2 and EP3 failed in the same direction. I assumed the check would get worse under the merge "
             "policy. It gets cheaper per error recovered, 1.8 against 3.8, because the errors the policy creates land exactly "
             "where the check looks. It does cost more in total, 54 retests against 23.",
             "EP4: re auditing the catalogue on the merged internal labels adds three pairs the external audit does not have, "
             "and two of them are pairs the revision deliberately removed last month. Auditing on merged labels pulls the "
             "catalogue wider."], top=4.1, height=2.4)


def tally(prs):
    s = blank(prs, "Sixteen predictions, three wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["EM, what the rule says about the band", "4", "none"],
        ["EN2, the cost of the policy mismatch", "4", "none"],
        ["EO, where the instability lives", "4", "EO4, and EO1 and EO3 not tests"],
        ["EP, the procedure under the merge policy", "4", "EP2, EP3"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["Stated confidence averaged 63.0 percent over 14 real tests and predicted 5.2 misses; I made 3. Across nights two "
             "to twenty nine: 474 real tests, 145 wrong, stated 61.7 percent against a pass rate of 69.4 percent.",
             "EO1 and EO3 repeat last night's mistake one night later. Counting the units is not enough. The question to ask "
             "before stating a prediction is whether the definitions allow it to be false."], top=4.3, height=2.2)


def conclusion(prs):
    s = blank(prs, "What this settles")
    body(s, ["The intermediate band is genetically susceptible, is where the measurement genuinely fails to repeat, and is "
             "where the two cohorts of this project disagree with each other.",
             "Dropping it, as the internal cohort does, gives the rule an error rate of 0.61 percent. Merging it into "
             "resistant, as the external cohort and the paper do, gives 1.65 percent, and 86 of the 91 cells are called wrong.",
             "The recommendation from night twenty seven does not change, but the handover gains one mandatory line: state the "
             "intermediate policy, because every number this project has produced was measured under the drop policy."],
         top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["Whether a three class rule could call the band at all, which would need a mechanism the catalogue does not have."],
         top=5.7, height=0.6, spacing=6)


ORDER = [title, em_slide, en_slide, eo_slide, ep_slide, tally, conclusion]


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
