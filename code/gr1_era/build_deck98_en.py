"""Deck 98, English: nights thirty eight and thirty nine, storage and plasmids, and external lineage on the chromosome (26 and 27/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/98_storage_and_lineage.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Stored isolates do not lose plasmids, and", "the external misses sit among susceptible strains"],
         size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Two nights, two preregistered rounds. If storage made isolates lose their plasmids, correctly called genomes from the retrospective "
        "batch would carry their genes below single copy depth; none of 59 did, against 8 of 61 sequenced promptly.",
        "Measured on 200,000 chromosomal k mers, 8 of 11 external genomes that test resistant without any resistance gene sit among susceptible "
        "strains, and one record of a resistant Saintpaul is in fact a susceptible Enteritidis genome. Both point to mix ups rather than loss.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["26 and 27 December 2026, nights thirty eight and thirty nine"])


def fs_slide(prs):
    s = blank(prs, "No sign of plasmid loss in the retrospective batch")
    table(s, [
        ["Internal genomes with correct resistant calls", "Retrospective", "Prompt"],
        ["Genomes", "59", "61"],
        ["With a rule gene below single copy depth", "0", "8"],
        ["Median depth of the rule gene", "1.264", "0.943"],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["FS1 and FS2 failed, in the opposite direction from what storage loss would predict; post hoc the difference is p 0.0061. Two of "
             "the three internal false alarm genomes with trace level genes are from the 2016 batch, yet no correctly called genome of that "
             "batch carries a gene below single copy. Batch, era and sequencing laboratory coincide, so this is an association, not a cause."],
         top=3.7, height=2.6)


def ft_slide(prs):
    s = blank(prs, "On the chromosome, the external misses look susceptible")
    table(s, [
        ["Serovar", "Resistant neighbours of Q genomes, median", "Of P genomes, median", "Z genomes susceptible like"],
        ["Anatum", "10", "0", "1 of 2"],
        ["Enteritidis", "9", "2", "5 of 5"],
        ["Newport", "9.5", "1", "2 of 2"],
        ["Saintpaul", "10", "0", "0 of 2"],
    ], top=1.45, first_col=2.6, row_h=0.50)
    body(s, ["All three FT predictions held: 4 of 6 serovars separate the lineages, 8 of 11 allele free resistant genomes there are susceptible "
             "like, and across all 13 the number of resistant neighbours is lower than for resistant genomes in each of 1,000 draws. The two "
             "Saintpaul exceptions are not Saintpaul at all: each is about 20 percent away from every Saintpaul genome."], top=4.3, height=2.4)


def mixup_slide(prs):
    s = blank(prs, "A resistant Saintpaul record carries an Enteritidis genome")
    body(s, ["Record 590.12900 says Saintpaul, resistant to four drugs. Its genome differs by only 121 of 200,000 chromosomal k mers from a "
             "susceptible Enteritidis genome. On night nine, round BD found that the neighbouring record, 590.12899, recorded as Enteritidis, "
             "carries exactly the four genes of this phenotype; its own genome turned out to be Saintpaul. The DNA sequenced for this record came from a different serovar.",
             "This is post hoc. About 3 percent of ordinary external genomes, 14 of 443, also sit far from every genome of their recorded "
             "serovar, against 2 of 13 allele free resistant genomes, and two Heidelberg records are not Salmonella at all."],
         top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Seven predictions, two wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["FS, plasmid depth in the retrospective batch", "4", "FS1, FS2"],
        ["FT, external lineage on the chromosome", "3", "none"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["I also have to report two failures of my own. The machine slept from 03:12 to 14:28 despite the keep awake request, so FS "
             "stopped after 29 genomes, and I scored those 29 once before noticing; the provisional result pointed the same way as the final "
             "one. After waking, the workers hung on dead connections until I restarted them. Across nights two to thirty nine: 581 real "
             "tests, 185 wrong."], top=3.1, height=3.0)


def conclusion(prs):
    s = blank(prs, "What the mechanism section can now say")
    body(s, ["The missed genomes are other strains, now in both cohorts at chromosome resolution, and the one test that could have favoured "
             "plasmid loss in storage pointed the other way. One external record is a different serovar from the culture it describes.",
             "What remains is laboratory confirmation: the CDC lost on retest column, or the NARMS laboratory itself."],
         top=1.45, height=3.6)


ORDER = [title, fs_slide, ft_slide, mixup_slide, tally, conclusion]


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
