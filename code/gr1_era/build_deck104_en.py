"""Deck 104, English: nights fifty one to fifty three, how far the record check generalises and whether the gene screen holds up (08 to 10/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/104_how_far_it_goes.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The record check works everywhere", "and explains little anywhere"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Outside both cohorts, records whose genome contradicts their serovar carry a wrong call 1.71 times as often as matched controls, an odds ratio of 1.92, and "
        "their errors are false alarms three times as often. I had predicted at least twofold, so that prediction failed.",
        "The problem is current, not historical, and its size differs widely between projects. My gene screen agrees with an annotation I did "
        "not run on 3666 of 3668 class cells.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["8 to 10 January 2027, fifty first to fifty third nights"])


def gl_design(prs):
    s = blank(prs, "What I tested outside the cohorts")
    table(s, [
        ["Public BV BRC records, neither cohort", "Records"],
        ["Resolvable to a serovar", "13080"],
        ["Contradicting the recorded serovar", "407"],
        ["Matched serovar controls drawn at random", "2400"],
        ["With an assembly and a panel of five or more drugs", "936"],
        ["   of those, contradicting", "180"],
        ["   of those, matched controls", "756"],
    ], top=1.3, first_col=8.0, row_h=0.44)
    body(s, ["Genes came from a faster screen: the share of each reference allele's 31 base words present in the assembly, a family counted "
             "present at half. On the 76 genomes screened both ways it agreed with the paper's window screen on all 380 class cells."],
         top=4.6, height=2.0)


def gl_result(prs):
    s = blank(prs, "Real, in the expected direction, and small")
    table(s, [
        ["Comparison", "Contradicting", "Controls", "Odds ratio", "p"],
        ["Any wrong call", "40 of 180", "98 of 756", "1.92", "0.0017"],
        ["Same, minus the three known projects", "34 of 136", "78 of 488", "1.75", "0.012"],
        ["False alarms among wrong calls", "30 of 102", "11 of 124", "4.28", "0.0001"],
    ], top=1.35, first_col=5.2, row_h=0.50)
    body(s, ["My threshold for the first row was twofold, set before I opened the data, so GL1 counts as failed even though the association is "
             "there. GL2 and GL3 held.",
             "The third row is the one that matters. A record whose genome is not its own does not simply make more mistakes; it makes a "
             "different kind, the genome carrying genes the tested culture never showed."], top=3.5, height=3.0)


def gl_size(prs):
    s = blank(prs, "How much of the public residual is this")
    body(s, ["Contradicting records are 3.11 percent of the resolvable records outside my cohort. With the rates above, a rough attributable "
             "fraction puts their share of records carrying a wrong call at about 2 to 3 percent, with no interval.",
             "So this mechanism is not where most of the residual lives. It is real, it points where the paper says it points, and a programme "
             "that fixes every one of these records still has most of its discordance left.",
             "Assembly size does not differ detectably, median 4.84 against 4.87 million words, Mann Whitney p 0.34, so the association is not an "
             "artefact of worse assemblies on one side."], top=1.45, height=4.5)


def gm_year(prs):
    s = blank(prs, "Not a residue of older practice")
    table(s, [
        ["Collection year", "Records", "Contradicting"],
        ["2010", "342", "5.8 percent"],
        ["2016", "584", "0.2 percent"],
        ["2019", "744", "5.9 percent"],
        ["2021 and 2022", "2184", "3.1 percent"],
    ], top=1.35, first_col=5.0, row_h=0.48)
    body(s, ["Across 2010 to 2022 I could not detect a trend: the logistic coefficient is minus 0.013 per year with p equal to 0.43, so GM1 failed. "
             "The yearly rates run from 0.2 to 5.9 percent, so they are not flat either. The rate "
             "moves with which project submitted that year, not with time. In the two most recent years it is still 3.1 percent, so GM2 held and "
             "the paper must describe this in the present tense."], top=4.2, height=2.6)


def gm_project(prs):
    s = blank(prs, "Project rates differ widely")
    table(s, [
        ["Project", "Records", "Contradicting"],
        ["PRJNA183848", "432", "6.25 percent"],
        ["PRJNA183847", "343", "6.12 percent"],
        ["PRJNA230403", "5362", "3.10 percent"],
        ["PRJNA319593", "1916", "0.21 percent"],
        ["PRJEB48506", "328", "none"],
    ], top=1.3, first_col=5.0, row_h=0.46)
    body(s, ["Outside the three projects already named, the five with the most contradicting records hold 252 of 294, against 211 expected when "
             "the labels are shuffled, p equal to 0.00005 (GM3 held), though 166 of those 252 are in one large project. Among projects of at least "
             "200 records the rate runs from none of 328 to 6.25 percent, and smaller projects go higher still, 6 of 7 in one case."], top=4.5, height=2.4)


def gm_fail(prs):
    s = blank(prs, "A prediction that failed backwards")
    body(s, ["I predicted that records with an empty isolation source would be likelier to contradict their serovar, on the idea that thin metadata "
             "travels together. The sign came out the other way: 1.96 percent against 4.16 percent.",
             "The post hoc reason is plain. That field is nearly all or nothing inside a project: 99.96 percent empty in one large project, zero "
             "percent in several others. Only one project had both kinds in any number. So the comparison was between projects, and its direction "
             "says nothing about the quality of a record. GM4 is recorded as failed and its direction is not read."], top=1.45, height=4.5)


def gn_slide(prs):
    s = blank(prs, "An annotation I did not run agrees")
    table(s, [
        ["Class", "Genomes", "Agreement"],
        ["Beta lactam", "917", "917"],
        ["Phenicol", "917", "917"],
        ["Tetracycline", "917", "917"],
        ["Sulfonamide", "917", "915"],
    ], top=1.35, first_col=5.0, row_h=0.48)
    body(s, ["BV BRC annotates these genomes with its own pipeline. Restricted to its acquired gene source, its calls and mine agree on 3666 of "
             "3668 class cells, 99.95 percent (GN1 held). Every result in the paper that rests on my gene screen now has an outside check.",
             "Two cautions I wrote down first: their pipeline is not truth, and agreement does not prove either of us right."],
         top=4.2, height=2.6)


def gn_two(prs):
    s = blank(prs, "The two disagreements are one broken gene")
    body(s, ["Both are the same case, in two genomes carrying the classic DT104 resistance island. Three genes agree exactly. The fourth, sul1, is "
             "present as 0.442 of its words, about 390 bases of a gene near 840, the signature of a gene cut at the edge of a contig.",
             "My rule asks for half the gene and says no. Theirs says yes. Neither is wrong; the thresholds differ on the same fragment.",
             "Both records are matched serovar controls, and both really are resistant to sulfisoxazole. So a broken assembly, not a metadata "
             "error, makes those two missed cells. That is a new entry in the anatomy of the residual, confirmed from outside."],
         top=1.45, height=4.8)


def tally(prs):
    s = blank(prs, "Nine predictions, four wrong")
    table(s, [
        ["Round", "Real tests", "Held", "Failed"],
        ["GL, wrong calls outside the cohorts", "3", "2", "1"],
        ["GM, year, project and metadata", "4", "2", "2"],
        ["GN, my screen against an outside one", "2", "1", "1"],
    ], top=1.35, first_col=6.0, row_h=0.50)
    body(s, ["Across nights two to fifty three: 632 real tests, 204 wrong. Two code errors are disclosed in the night fifty one record, and one "
             "silent query bug in the night fifty three record; the faulty consoles are kept beside the corrected ones."],
         top=3.6, height=2.4)


def conclusion(prs):
    s = blank(prs, "What this adds to the paper")
    body(s, ["Three sentences the paper could not say before. The record check finds real errors outside the cohorts it was built on. The problem "
             "is current and its size depends on who submitted the data, not on when. And the gene screen behind every number agrees with an "
             "independent pipeline.",
             "One sentence it must now say as well: this mechanism accounts for about 2 percent of public records with a wrong call, so it is a "
             "piece of the residual, not the residual."], top=1.45, height=4.5)


ORDER = [title, gl_design, gl_result, gl_size, gm_year, gm_project, gm_fail, gn_slide, gn_two, tally, conclusion]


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
