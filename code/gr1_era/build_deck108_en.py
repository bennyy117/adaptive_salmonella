"""Deck 108, English: nights sixty one and sixty two, the same test inside projects and inside regions, and what the two answers mean (18 and 20/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/108_inside_the_groups.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The same test twice", "and two different answers"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Both of my main results compare two groups that also differ in when and where they were produced. So I ran each comparison again "
        "inside the groups it could be confounded by: projects in the public data, submitting regions in my own cohort.",
        "Both associations survived. But one is the same size everywhere and the other is not, and that difference decides what each result is "
        "allowed to claim.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["18 and 20 January 2027, sixty first and sixty second nights"])


def why(prs):
    s = blank(prs, "Why a pooled number can mislead")
    body(s, ["When I say that records whose genome contradicts their serovar carry more wrong calls, the two groups are drawn from many "
             "sequencing projects at once. Projects differ in era, in laboratory and in which drugs they tested. A project that produces many "
             "mismatched records may also produce many wrong calls for reasons of its own, and then the association would be real in the "
             "database and absent inside every project in it.",
             "The same worry applies to my own cohort, in a sharper form. Almost all of the genomes that are missing their resistance genes come "
             "from one retrospective batch of 2015 and 2016 isolates. One mishap at one submitting laboratory, in one season, would produce "
             "every observation I have: the empty genomes, their clustering in consecutive specimen numbers, the neighbours whose genotype "
             "matches, and the era gradient itself."], top=1.45, height=5.0)


def method(prs):
    s = blank(prs, "What I did about it")
    body(s, ["I stratified each comparison and pooled with the Mantel Haenszel estimator, which averages the odds ratio within strata and never "
             "compares across them. Then I tested whether the strata agree, with a Breslow Day test. Both are written by hand in the project "
             "code, and both have a second path in the recomputation script.",
             "I preregistered the same four predictions each time: that the stratified estimate would stay above one, that it would come out "
             "below the unstratified one, that the strata would agree, and that most strata would point the same way. Writing the homogeneity "
             "prediction down in advance is what makes it costly: I was wrong about it once."], top=1.45, height=5.0)


def public(prs):
    s = blank(prs, "In public data, inside projects")
    table(s, [
        ["Nine projects, 169 flagged and 592 matched records", "Result"],
        ["Mantel Haenszel odds ratio", "1.75, from 1.12 to 2.75"],
        ["One sided p", "0.0088"],
        ["Unstratified odds ratio", "1.92"],
        ["Breslow Day test of a common size", "p 0.0021"],
    ], top=1.3, first_col=7.6, row_h=0.46)
    body(s, ["The association holds inside projects, so differences between projects do not create it. But the strata do not agree, and that "
             "prediction of mine failed. Per project the odds ratio runs from zero, 0.56 and 0.63 up to 1.85, then 11.0 and 23.0.",
             "The rule I wrote before looking says that when the sizes disagree I may not report one pooled number as the magnitude. So the "
             "honest reading is a few incidents inside a few projects, not a background rate of the database."], top=4.2, height=2.8)


def internal(prs):
    s = blank(prs, "In my own cohort, inside submitting regions")
    table(s, [
        ["Seven regions, 326 early and 372 late resistant cells", "Result"],
        ["Mantel Haenszel odds ratio for 2015 and 2016", "3.41, from 1.56 to 7.46"],
        ["One sided p", "0.0012"],
        ["Unstratified odds ratio", "4.19"],
        ["Breslow Day test of a common size", "p 0.077"],
    ], top=1.3, first_col=7.6, row_h=0.46)
    body(s, ["Here all four predictions held. The era effect survives inside regions, it is smaller than the crude figure, the regions agree on "
             "its size, and six of seven point the same way. The missed cells of the early era fall in six different regions, not one.",
             "An effect of the same size in six regions at once is what a programme wide change looks like, not a local accident. The stored "
             "isolates of those two years were sequenced retrospectively everywhere."], top=4.2, height=2.8)


def limit(prs):
    s = blank(prs, "What this does not settle")
    body(s, ["A NARMS region groups many state laboratories. So this excludes one laboratory accounting for the whole effect. It does not "
             "exclude laboratory error, and it cannot: the public data carry no laboratory identifier and no sequencing run identifier, so "
             "inside a region the era and the batch are still the same thing.",
             "I also have to say that the region table is not fresh evidence. An earlier round had already printed the counts of those sixteen "
             "genomes per region, and I had read it. My preregistration says so, and I made no prediction about how many regions they span. "
             "What was genuinely unopened, and what these numbers test, is the rate inside each region."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Eight predictions, one wrong")
    table(s, [
        ["Round", "Real tests", "Held", "Failed"],
        ["GV, inside projects", "4", "3", "1"],
        ["GX, inside regions", "4", "4", "0"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["The one that failed is the one I most wanted to hold, and it is the more informative of the two. Across nights two to sixty two: "
             "662 real tests, 214 wrong. The independent recomputation stands at 1258 checks with no mismatch.",
             "An independent audit of the whole draft this week found sixteen problems, including a claim that two cases had been recovered "
             "blind when one of them I had already opened. All sixteen are corrected and recorded."], top=3.3, height=3.2)


ORDER = [title, why, method, public, internal, limit, tally]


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
