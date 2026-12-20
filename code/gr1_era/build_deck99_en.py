"""Deck 99, English: the fortieth night, records whose genome is another serovar (28/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/99_wrong_serovar_records.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Records whose genome is another serovar", "carry wrong calls seven times as often"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "If mix ups drive the residual, a record whose sequenced genome is plainly another serovar should often carry a wrong resistance call. "
        "Across all 2,518 external genomes, such records were seven times more common among genomes with a wrong call, and the test held "
        "even after leaving out the genomes I already knew about.",
        "Looking closer, one pair of neighbouring records had swapped genomes, which turns one mix up into two missed calls and two false "
        "alarms at once.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["28 December 2026, fortieth night"])


def fu_slide(prs):
    s = blank(prs, "Serovar mismatches gather where the calls go wrong")
    table(s, [
        ["External genomes", "With a wrong call", "Without"],
        ["Genomes", "83", "2435"],
        ["Genome contradicts the recorded serovar, preregistered rule", "5", "21"],
        ["Same, without the allele free resistant genomes", "3 of 70", "21"],
        ["Same, post hoc rule on the ten nearest genomes", "11", "25"],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["FU1 held, odds ratio 7.37 and p 0.0013, though not fully blind because I knew three of the five cases; the blind FU2 held at p "
             "0.028. The preregistered rule misses records that shield each other, so a post hoc rule using the serovar of the ten nearest "
             "genomes finds 36 mismatched records, and 27 of the 125 external wrong cells sit in them, 20 of those false alarms."],
         top=4.3, height=2.4)


def swap_slide(prs):
    s = blank(prs, "Two neighbouring records appear swapped")
    table(s, [
        ["Record", "Recorded as", "Genome resembles", "Wrong calls"],
        ["590.12899", "Enteritidis", "Saintpaul, with blaTEM 1 and tet(A)", "2 false alarms"],
        ["590.12900", "Saintpaul", "Enteritidis, no resistance gene", "2 misses"],
        ["590.12893", "Heidelberg", "Saintpaul, with blaCMY 2, sul2, tet(A)", "5 false alarms"],
    ], top=1.45, first_col=2.0, row_h=0.50)
    body(s, ["The first two records sit next to each other. The Saintpaul isolate, resistant through its genes, was sequenced under the Enteritidis "
             "record, whose test said susceptible; the susceptible Enteritidis was sequenced under the Saintpaul record, whose test said "
             "resistant. This is inferred from genomes and records, post hoc, and has no laboratory confirmation."], top=3.7, height=2.6)


def khoi_slide(prs):
    s = blank(prs, "Mismatched records come in runs")
    body(s, ["Mismatched records cluster in consecutive BV BRC numbers: 30 pairs lie within ten numbers of each other, against 1.93 expected "
             "when the same number of records is drawn at random. Most sit in one block collected in 2012, where eight of eleven consecutive "
             "records are mismatched.",
             "Inside that block, the genome of each record matches the recorded serovar of the next record in 7 of 9 cases and its own in "
             "only 3 of 9, as if genomes and records had slipped by one position. The swapped pair sits in this block. This is post hoc, and "
             "it mirrors the runs of specimen numbers in the internal cohort."], top=1.45, height=5.0)


def fv_slide(prs):
    s = blank(prs, "The internal gene free genomes are Typhimurium")
    body(s, ["None of the 16 internal genomes that test resistant without any resistance gene has reads less similar to the Typhimurium "
             "reference than the 120 controls; the lowest is 0.840 against a control minimum of 0.528, and none carries an excess of foreign "
             "reads. FV1 still failed as written: 8 of the 16 are more similar to the reference than every control, because the controls are "
             "resistant genomes that carry plasmids and islands absent from the reference. I chose the wrong controls for that measure.",
             "So internally the other strains are other Typhimurium, which fits the lineage test of 6 December."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Five predictions, one wrong")
    table(s, [
        ["Prediction", "Confidence", "Result"],
        ["FU1, mismatches gather in genomes with wrong calls", "55", "held, p 0.0013"],
        ["FU2, the same without the allele free resistant genomes", "35", "held, p 0.028"],
        ["FU3, one to six percent of records mismatched", "65", "held, 1.0 percent"],
        ["FV1, group A within the control range", "75", "failed, above it"],
        ["FV2, no excess foreign reads in group A", "85", "held"],
    ], top=1.35, first_col=6.4, row_h=0.47)
    body(s, ["Across nights two to forty: 586 real tests, 186 wrong."], top=4.6, height=0.8)


def conclusion(prs):
    s = blank(prs, "What this adds to the paper")
    body(s, ["A signal that has nothing to do with resistance, whether a genome matches its own record's serovar, gathers exactly where the "
             "gene lookup goes wrong, and a fifth of the external errors by the post hoc rule sit in such records. Part of the false alarms "
             "may therefore share the origin of the misses, a sequenced culture that was not the tested one.",
             "Laboratory confirmation is still the missing piece."], top=1.45, height=3.6)


ORDER = [title, fu_slide, swap_slide, khoi_slide, fv_slide, tally, conclusion]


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
