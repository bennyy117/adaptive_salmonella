"""Deck 97, English: the thirty seventh night, the background of sub single copy genes and a test for foreign DNA (25/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/97_background_and_foreign_reads.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Trace level genes mark the false alarms,", "with no excess of foreign DNA"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Last night left two questions from the audit. Are genes below single copy depth special to false alarms, or common in any call? And "
        "is the minority population in those genomes really another species contaminating the DNA?",
        "Among 190 correctly called resistant cells chosen at random, none carried its gene at trace level, against 4 of the 11 internal "
        "false alarms. And the three genomes carry fewer foreign reads than almost every control, so contamination by another species is "
        "unlikely, though a second Salmonella strain cannot be excluded.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["25 December 2026, thirty seventh night"])


def fq_slide(prs):
    s = blank(prs, "Correct calls almost always carry a full copy")
    table(s, [
        ["Cells", "Full copy", "Partial", "Trace or absent"],
        ["Correct calls, internal, 151 cells in 40 genomes", "142", "9", "0"],
        ["Correct calls, external, 39 cells in 20 genomes", "38", "1", "0"],
        ["False alarms, internal, night 36", "4", "3", "4"],
        ["False alarms, external, night 36", "62", "3", "1"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["All four FQ predictions held. Internally, false alarms sit below single copy far more often than correct calls, 7 of 11 against "
             "9 of 151, p 6.0 times ten to the minus six; externally they do not differ. Partial depth also occurs in correct calls, for "
             "example one internal genome carries blaCMY, floR and tet(A) all near 0.4 and still tests resistant, so only trace depth is "
             "specific to false alarms."], top=4.3, height=2.4)


def fr_slide(prs):
    s = blank(prs, "No excess of foreign reads in the target genomes")
    table(s, [
        ["Share of reads with almost no k mer in common with Salmonella LT2", "Share"],
        ["40 internal controls, median", "0.076"],
        ["2016AM 3081, false alarms at trace level", "0.027"],
        ["2016AM 3206, false alarms at trace level", "0.024"],
        ["2017AM 0246, false alarms at partial level", "0.041"],
        ["Kentucky genome with blaVIM in its reads", "0.150"],
        ["Two other Kentucky genomes, median", "0.168"],
    ], top=1.3, first_col=9.0, row_h=0.43)
    body(s, ["FR1 and FR2 held. Two of the three internal genomes have fewer foreign reads than every one of the 40 controls, and the third "
             "sits low in their range, so DNA from another species does not explain their minority genes. The Kentucky genome looks like "
             "other Kentucky genomes, so its blaVIM reads most likely come from a multicopy plasmid that the assembly did not keep."],
         top=4.85, height=1.9)


def tally(prs):
    s = blank(prs, "Seven predictions, one wrong")
    table(s, [
        ["Prediction", "Confidence", "Result"],
        ["FQ1 to FQ4, the background of sub single copy genes", "55 to 75", "all held"],
        ["FR1, FR2, no foreign DNA in the four targets", "55 to 60", "held"],
        ["FR3, control median below 5 percent", "80", "failed, 7.6 percent"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Stated confidence averaged 66.4 percent and predicted 2.35 misses; I made 1. FR3 failed because I guessed the background from "
             "a single test genome, while the internal cohort carries much DNA that LT2 lacks, such as large plasmids and phages. Across "
             "nights two to thirty seven: 574 real tests, 183 wrong."], top=3.6, height=2.4)


def conclusion(prs):
    s = blank(prs, "What the paper can now say about the false alarms")
    body(s, ["Most false alarms carry a full copy of the gene, so the error lies with the phenotype or the catalogue. A few internal ones "
             "carry their genes at trace level, a depth that correct calls never show, in genomes without excess foreign DNA, which points "
             "to part of the Salmonella culture carrying the plasmid.",
             "This answers two of the questions a reviewer would ask. It does not replace the laboratory confirmation that only the CDC "
             "retest data can give."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["The CDC lost on retest column, which needs a manual download, and contact with the NARMS laboratory."], top=5.7, height=0.6, spacing=6)


ORDER = [title, fq_slide, fr_slide, tally, conclusion]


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
