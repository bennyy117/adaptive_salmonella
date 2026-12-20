"""Deck 109, English: night sixty three, an interval for the number that limits the whole paper, and the interval contains zero (21/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/109_the_interval_contains_zero.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The number that limits my paper", "now has an interval"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "One figure in the paper exists to keep me honest: the share of public records with a wrong call that this mechanism could account for. "
        "I had been quoting it as about two to three percent, with no interval at all.",
        "It has one now. Resampling records gives 0.6 to 3.8 percent. Resampling whole projects gives minus 0.2 to 5.4 percent, which contains "
        "zero, and the rule I wrote in advance says I have to tell you that.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["21 January 2027, sixty third night"])


def why(prs):
    s = blank(prs, "Why this number matters more than the big ones")
    body(s, ["Most of this project's numbers are there to show that something is real. This one is there to show how small it is. It is the "
             "sentence that stops a reader concluding that sample provenance explains the residual disagreement between genotype and phenotype.",
             "A number with no interval cannot do that job. If someone asks whether it is two to three percent or nought to eight percent, the "
             "honest answer until tonight was that I did not know. An audit of the whole draft listed this as one of the five things a referee "
             "would certainly demand, and it was right."], top=1.45, height=5.0)


def method(prs):
    s = blank(prs, "What I resampled, and what I held still")
    body(s, ["The estimate combines two things: how much likelier a flagged record is to carry a wrong call, which is measured on 936 records, "
             "and how common flagged records are in the database, which is a count over all 14,933 resolvable records. I bootstrapped the first "
             "and held the second fixed, because it is a census rather than a sample, and the paper now says so.",
             "Twenty thousand resamples, drawn separately within the 180 flagged and 756 matched records. Then the same again drawing whole "
             "projects instead of single records, because the night before last had shown the effect is not the same size in every project, "
             "which means records inside one are not independent."], top=1.45, height=5.0)


def result(prs):
    s = blank(prs, "Two intervals for the same number")
    table(s, [
        ["Flagged records as a share of the database", "Estimate", "Resampling records", "Resampling projects"],
        ["3.11 percent, outside my cohort", "2.17", "0.64 to 4.07", "minus 0.19 to 5.80"],
        ["2.85 percent, whole database", "2.00", "0.58 to 3.75", "minus 0.18 to 5.35"],
        ["4.31 percent, weighted for testing", "2.99", "0.88 to 5.56", "minus 0.27 to 7.87"],
    ], top=1.3, first_col=5.0, row_h=0.46)
    body(s, ["All figures are percentages. The rate ratio behind them is 1.714, from 40 of 180 flagged records against 98 of 756 controls.",
             "Four predictions, all held. That the record level intervals would exclude zero. That the upper bound would stay under six percent. "
             "That the project level intervals would be wider. And, at the lowest confidence I gave anything that night, that the project level "
             "interval would contain zero."], top=3.9, height=3.0)


def reading(prs):
    s = blank(prs, "The rule I wrote before I looked")
    body(s, ["I wrote it down in the preregistration: if the project level interval contains zero, the paper must report that beside the point "
             "estimate. It does contain zero, so the paper now says an estimate of two to three percent, an upper bound near five percent, and "
             "public data that cannot exclude no contribution at all once project structure is respected.",
             "That is a weaker claim than the one I had. I prefer it, for two reasons. It is true, and it closes the paper off from the "
             "misreading that worried me most: nobody can now take this work to mean that provenance errors explain most of the residual."], top=1.45, height=5.0)


def careful(prs):
    s = blank(prs, "What I am not claiming")
    body(s, ["The project level interval containing zero does not mean the association is absent. The association itself is measured directly "
             "and holds inside projects. What contains zero is the estimated share of all wrong call records that this mechanism accounts for, "
             "once the uncertainty between projects is carried through.",
             "The estimate is also still a rough one. It rests on the class level gene rule of that round, which is cruder than the audited "
             "catalogue behind the paper's own error rates, and it treats an observational contrast as if it were attributable. Both caveats "
             "stay in the text."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Where the record stands")
    table(s, [
        ["Count after the sixty third night", "Value"],
        ["Real tests scored since the second night", "666"],
        ["Of those, predictions that failed", "214"],
        ["Independent recomputation checks", "1277"],
        ["Mismatches in that recomputation", "0"],
    ], top=1.35, first_col=7.6, row_h=0.46)
    body(s, ["Two audits ran this week. The first read the whole submission draft for the first time and found sixteen problems. The second read "
             "only the passages I had just corrected, and found fourteen more, eleven of them created by my corrections. Both are written up, "
             "and the lesson is recorded: fix both versions of a sentence, and trace every new number to a console rather than to the audit "
             "report that prompted it."], top=4.0, height=2.8)


ORDER = [title, why, method, result, reading, careful, tally]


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
