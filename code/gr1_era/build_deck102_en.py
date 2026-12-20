"""Deck 102, English: nights forty three and forty four, the project scan and the label swaps (31/12/2026 and 01/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/102_label_swaps.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Scanning the whole project", "finds label swaps, not genome swaps"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "I scanned every run of the FDA project that BV BRC could type by MLST. The scan found the rotated set again, and six pairs of nearby "
        "runs whose genomes each match the other's recorded serovar.",
        "I predicted the resistance genes would follow those swaps, as they follow the rotation. They did not: genes match each record's own "
        "susceptibility results, so only the serovar labels moved. Record errors come in at least two kinds, and only one produces wrong calls.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["31 December 2026 to 2 January 2027, forty third to forty fifth nights"])


def gd_slide(prs):
    s = blank(prs, "The scan recovers the rotation")
    table(s, [
        ["Project PRJNA292661", "Runs"],
        ["Runs in the project", "11038"],
        ["Typed by MLST through BV BRC", "1730"],
        ["Resolvable to a serovar", "1635"],
        ["Contradicting the recorded serovar", "43"],
        ["of which in the rotated set", "11"],
    ], top=1.35, first_col=8.0, row_h=0.46)
    body(s, ["GD5 held: 11 of the 12 links of the rotated set are found. GD1 to GD4 do not count as tests, because I required 2,000 resolvable "
             "runs. Descriptively, the 32 discordant runs outside the set cluster: 15 lie within two runs of another, against 2.33 expected."],
         top=4.35, height=2.2)


def swaps_slide(prs):
    s = blank(prs, "Six nearby pairs exchanged serovars")
    table(s, [
        ["Strains", "Recorded", "Genome", "Apart"],
        ["N29354 and N29359", "arizonae, Kentucky", "Kentucky, arizonae", "5"],
        ["N32762 and N32764", "Saintpaul, Kentucky", "Kentucky, Saintpaul", "2"],
        ["N37919 and N37920", "Kentucky, Enteritidis", "Enteritidis, Kentucky", "1"],
        ["N55860 and N55867", "Heidelberg, Enteritidis", "Enteritidis, Heidelberg", "3"],
        ["N55863 and N55864", "Saintpaul, Enteritidis", "Enteritidis, Saintpaul", "1"],
        ["N58646 and N58647", "Reading, Derby", "Derby, Reading", "1"],
    ], top=1.35, first_col=3.4, row_h=0.46)
    body(s, ["Post hoc. Shuffling genome types among the discordant runs gives 0.24 such pairs on average, and moving those runs to random places "
             "gives 0.07. Two pairs nest into a block of four samples in reverse order."], top=4.75, height=1.8)


def ge_slide(prs):
    s = blank(prs, "Genes follow each record's own results")
    body(s, ["Where the two records of a pair differ in susceptibility, I compared the genes of each genome with both records. The genes "
             "matched the record's own results in 10 of 12 comparisons and the partner's in 2, so GE1 and GE2 failed. Genome and phenotype "
             "come from the same strain; only the serovar label moved.",
             "The three of these records that belong to my cohort carry no wrong call at all, which fits. In the rotated set the opposite "
             "holds: genes match the next record's results in 9 of 9 cells."], top=1.45, height=5.0)


def kinds_slide(prs):
    s = blank(prs, "Two kinds of record error")
    table(s, [
        ["", "Rotated set", "Six label swaps"],
        ["Genome contradicts the recorded serovar", "yes", "yes"],
        ["Genes match the record's own susceptibility", "no", "yes"],
        ["Genes match a neighbour's susceptibility", "yes, 9 of 9", "no, 2 of 12"],
        ["Wrong calls in cohort records", "9 cells", "none"],
    ], top=1.45, first_col=5.6, row_h=0.50)
    body(s, ["A serovar check flags both. Only a check of whose phenotype the genes fit tells the harmless label error from the record whose "
             "genome is not the tested strain."], top=4.3, height=2.0)


def gf_slide(prs):
    s = blank(prs, "No other genome offset is visible")
    body(s, ["A check that does not use serovar asks whether a genome with a wrong call fits the full susceptibility profile of an adjacent "
             "run. Outside the rotated set, only seven cohort genomes in this project have a wrong call, fewer than the ten I required, so GF1 "
             "is not a test. Descriptively one of the seven fits a neighbour, exactly as chance predicts, 0.97.",
             "The chance model is calibrated on 100 controls, 55 fits against 43.45 expected (GF2 held). In the part of the project my cohort "
             "covers, the rotated set is the only genome offset I can see."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Nine predictions, two wrong, five not tests")
    table(s, [
        ["Round", "Predictions", "Held", "Failed", "Not a test"],
        ["GD, the project scan", "5", "1", "0", "4"],
        ["GE, genes follow the swaps", "2", "0", "2", "0"],
        ["GF, neighbours without serovar", "2", "1", "0", "1"],
    ], top=1.35, first_col=5.4, row_h=0.50)
    body(s, ["Across nights two to forty five: 610 real tests, 196 wrong."], top=3.75, height=0.8)


def conclusion(prs):
    s = blank(prs, "What this adds to the paper")
    body(s, ["The recommendation to compare each genome's serovar with its record stands as a screen, but it also catches label errors that "
             "do no harm to resistance prediction. The records that do harm are those whose genome is not the tested strain, and those show "
             "up when the genes fit a neighbour's phenotype better than their own.",
             "None of this is confirmed in a laboratory."], top=1.45, height=4.0)


ORDER = [title, gd_slide, swaps_slide, ge_slide, kinds_slide, gf_slide, tally, conclusion]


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
