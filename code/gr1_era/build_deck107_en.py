"""Deck 107, English: nights fifty eight and fifty nine, no hidden mechanism in a broader annotation, and the serovar flag is not a proxy for genes (15 and 16/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/107_two_reviewer_questions.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Two questions a reviewer will ask", "and the answers"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Could the missed resistance be a mechanism my catalogue does not contain? A much broader annotation, run by someone else, points to "
        "none, which narrows that reading without closing it.",
        "Is the serovar flag just a stand in for how many genes a genome carries? No. Adjusted for gene content, its association with wrong calls "
        "gets stronger, not weaker. Eight predictions, none wrong.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["15 and 16 January 2027, fifty eighth and fifty ninth nights"])


def gs_design(prs):
    s = blank(prs, "Looking for a mechanism I might have missed")
    body(s, ["The paper's central claim is that in most missed cells the resistance gene is simply absent from the sequenced DNA. The obvious "
             "objection is an unknown mechanism.",
             "I cannot rule out a mechanism nobody has described. I can ask a narrower question: in BV BRC's own CARD annotation, which also "
             "lists efflux pumps, regulators and intrinsic genes, is any element common in genomes that are resistant without a catalogue "
             "gene, and rare in genomes that are susceptible without one, for the same drug?"], top=1.45, height=4.4)


def gs_result(prs):
    s = blank(prs, "Nothing passes")
    table(s, [
        ["External cohort, all 2518 genomes", "Count"],
        ["CARD annotation rows", "279071"],
        ["Distinct elements", "164"],
        ["Drug and element pairs tested", "289"],
        ["Pairs passing the Bonferroni threshold", "0"],
    ], top=1.3, first_col=7.4, row_h=0.46)
    body(s, ["The smallest p value, 0.02 before correction, is a sulfonamide gene among tetracycline resistant genomes: a cassette carried for "
             "another drug, not a tetracycline mechanism. The rest are intrinsic proteins present in nearly every genome.",
             "All four predictions held. My first scoring of one of them used a crude marker list and called it failed; the rule I had written "
             "asked for genes of the drug's own class, so I corrected the code and kept the faulty console."], top=4.2, height=2.6)


def gt_question(prs):
    s = blank(prs, "Is the serovar flag only counting genes")
    table(s, [
        ["Families carried", "Wrong serovar", "Matched serovar"],
        ["none", "76", "253"],
        ["one", "40", "146"],
        ["two", "43", "172"],
        ["three", "12", "54"],
        ["four or more", "9", "131"],
    ], top=1.3, first_col=5.0, row_h=0.42)
    body(s, ["Records with the wrong serovar carry fewer resistance genes. Gene rich genomes are wrong more often, so if anything this difference "
             "should hide the association rather than create it. I preregistered a model that adjusts for it."], top=4.2, height=2.2)


def gt_result(prs):
    s = blank(prs, "Adjusted for genes, the flag gets stronger")
    table(s, [
        ["Model", "Odds ratio for the flag", "p"],
        ["No adjustment", "1.92", "0.0017"],
        ["Adjusted for gene content", "2.17", "0.0004"],
        ["Adjusted for genes and recorded resistances", "1.78", "0.039"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Gene content is the stronger predictor, but the flag carries information that gene content does not. It speaks about whether the "
             "genome and the record belong together, not about how many genes either holds."], top=3.8, height=2.4)


def gt_genefree(prs):
    s = blank(prs, "Where gene free genomes are the signal")
    table(s, [
        ["Gene free genomes only", "Record says resistant to something"],
        ["Wrong serovar", "17 of 76, that is 22.4 percent"],
        ["Matched serovar", "13 of 253, that is 5.1 percent"],
    ], top=1.35, first_col=5.6, row_h=0.50)
    body(s, ["Odds ratio 5.32, p 0.00003. A record claiming resistance over a genome that carries nothing is the cleanest form of the "
             "displacement signal, and it is four times commoner among records with the wrong serovar.",
             "So gene free genomes cut both ways. Fitting a susceptible neighbour, they prove nothing. Sitting under a resistant record, they are "
             "the signal. As before, the result holds without the three named projects and fades once PRJNA183848 is also removed."],
         top=3.5, height=3.2)


def tally(prs):
    s = blank(prs, "Eight predictions, none wrong")
    table(s, [
        ["Round", "Real tests", "Held", "Failed"],
        ["GS, a mechanism outside the catalogue", "4", "4", "0"],
        ["GT, is the flag a proxy for genes", "4", "4", "0"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Across nights two to fifty nine: 654 real tests, 213 wrong. The independent recomputation stands at 1231 checks with no mismatch, "
             "and it now counts its own checks."], top=3.3, height=2.2)


ORDER = [title, gs_design, gs_result, gt_question, gt_result, gt_genefree, tally]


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
