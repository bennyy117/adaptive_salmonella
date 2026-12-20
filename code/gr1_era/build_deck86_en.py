"""Deck 86, English: the twenty sixth night, rounds EA to ED (13/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/86_missing_dna.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The genomes the rule misses", "are missing DNA their twins have"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Each genome the rule misses is about 10 kb shorter than the median of its own identical genotype twins, and has 12 "
        "fewer contigs. Sixteen of twenty are shorter, Wilcoxon p 0.0148. That is a clean assembly of a genome without the "
        "element, not a broken assembly hiding a gene.",
        "It also gives the first signal that needs no label at all: contig count separates the missed genomes at ROC area 0.761, "
        "and 0.866 among genomes that carry nothing. It survives both cheap explanations. But at an equal retest budget it "
        "catches 2 wrong cells where the post hoc twin check catches 9.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["13 December 2026, twenty sixth night"])


def ea_slide(prs):
    s = blank(prs, "Shorter than its own twins")
    table(s, [
        ["21 genomes the rule misses, compared with their twin group median", "Result"],
        ["Genomes with a twin group of two or more", "20 of 21"],
        ["Median difference in assembly length", "minus 10230 bp"],
        ["Shorter than their twins", "16 of 20"],
        ["Wilcoxon signed rank, one sided", "p 0.0148"],
        ["Median difference in contig count", "minus 12.0"],
        ["Fewer contigs than their twins", "17 of 20"],
    ], top=1.45, first_col=8.0, row_h=0.45)
    body(s, ["All four EA predictions held. Round A11 had shown in November that these genomes sit on the susceptible side by "
             "131 kb; this is the tighter comparison, against genomes with exactly the same allele set, and the gap is 10 kb. "
             "The direction of the contig count matters: a broken assembly would have more contigs, not fewer. What this looks "
             "like is a clean assembly of an isolate that genuinely lacks the element the tested isolate had."],
         top=4.8, height=2.2)


def eb_slide(prs):
    s = blank(prs, "A signal that needs no label")
    table(s, [
        ["Separating the 21 missed genomes inside the rule negative group", "Raw", "Standardised in the k150 lineage"],
        ["Assembly length", "0.584", "0.651"],
        ["Contig count", "0.761", "0.753"],
        ["N50", "0.712", "0.727"],
    ], top=1.45, first_col=7.0, row_h=0.47)
    body(s, ["EB1, EB2 and EB3 held. EB4 failed and failed usefully: I predicted contig count would be under 0.60 and it reaches "
             "0.761, in the direction fewer contigs means more likely missed.",
             "Two cheap explanations have to be ruled out. First, the rule negative group for one drug can still carry genes for "
             "another, so contig count might only be measuring whether a genome carries any mobile element. Restricting to "
             "genomes that carry nothing at all makes the signal stronger, 0.866 with 16 cases in 915 genomes, and inside the "
             "group that does carry something it is 0.538. Second, it might mark a sequencing batch: 15 of the 16 are from 2015 "
             "and 2016. Measured inside each year it is still 0.774 and 0.785."], top=4.0, height=2.6)


def ec_ed_slide(prs):
    s = blank(prs, "Real, but it does not replace the check")
    table(s, [
        ["Same budget of 48 retests on the internal cohort", "Wrong cells caught"],
        ["Post hoc twin check, restricted version", "9"],
        ["Ranking by the nine feature label free model", "2"],
        ["Half from each", "3"],
    ], top=1.45, first_col=7.4, row_h=0.50)
    body(s, ["Nine features that need no label, L1 with nested cross validation, reach ROC area 0.7510 against a permutation "
             "null whose 95th percentile is 0.6201. The signal is real. But it is no better than contig count alone at 0.7606, "
             "so EC3 held, and EC1 failed by one thousandth against my 0.75 line.",
             "All four ED predictions held. At the same retest budget the label free ranking catches 2 wrong cells where the "
             "post hoc check catches 9. The project still hands over one thing, and the assembly signal is at best a soft "
             "warning before testing."], top=3.9, height=2.6)


def tally(prs):
    s = blank(prs, "Sixteen predictions, two wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["EA, shorter than its twins", "4", "none"],
        ["EB, assembly as a label free signal", "4", "EB4"],
        ["EC, nine features combined", "4", "EC1"],
        ["ED, does it replace the check", "4", "none"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["Stated confidence averaged 61.6 percent and predicted 6.2 misses; I made 2. Both misses were underestimates of a "
             "real effect, which is the same direction I have been wrong in for most of the project."], top=4.2, height=1.6)


def conclusion(prs):
    s = blank(prs, "What this settles")
    body(s, ["The cells the rule gets wrong are cells where the sequenced genome lacks DNA that its identical twins carry. "
             "Together with night twenty four, that is the same story told twice: the genotype on file does not match the isolate "
             "that was tested.",
             "Open item 26 can close. The next input is not a finer vocabulary, it is the assembly itself, and the data on hand "
             "cannot go further than saying so.",
             "There is a label free signal in contig count, strong enough to beat a permutation null by a wide margin, and too "
             "weak to be worth acting on next to the post hoc check."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["Whether the same holds on the external cohort, where no assembly statistics are available, and AUG MIC values on "
             "the 46 external blaCARB genomes."], top=5.7, height=0.6, spacing=6)


ORDER = [title, ea_slide, eb_slide, ec_ed_slide, tally, conclusion]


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
