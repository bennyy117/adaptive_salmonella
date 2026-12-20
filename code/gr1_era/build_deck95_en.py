"""Deck 95, English: the thirty fifth night, mechanism evidence and two external tests (23/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/95_other_strains.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The missed genomes look like other strains,", "and the batch belongs to one programme"],
         size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Looking for tonight's question, I found that the manuscript outline I wrote yesterday left out most of the mechanism evidence "
        "the project already had: the missed genomes belong to susceptible lineages, sit in one retrospective batch, come in runs of "
        "specimen numbers, and sometimes sit next to the specimen whose genotype explains them. It is now in the outline as six claims.",
        "Then I tested two of those findings on the external cohort. The lineage finding holds where MLST can tell lineages apart. The "
        "batch finding does not separate from the age of the isolates, and false alarms concentrate there too.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["23 December 2026, thirty fifth night"])


def bang16(prs):
    s = blank(prs, "Four kinds of evidence point at the same 16 genomes")
    table(s, [
        ["Internal genomes missed by the rule that carry no catalogue gene family", "Genomes"],
        ["Missed genomes in this group", "16"],
        ["From 2015 or 2016 and registered for sequencing two to three years after collection", "15"],
        ["In one of four runs of consecutive specimen numbers", "9"],
        ["Next to a specimen whose genotype matches their phenotype exactly", "4"],
        ["Missed cells with any gene of the drug class in the raw reads", "0 of 33"],
    ], top=1.35, first_col=9.2, row_h=0.47)
    body(s, ["The lineage test of 6 December, preregistered on the 11 genomes resistant to two or more classes without any gene, put "
             "the share resembling resistant lineages at 0.07, with control draws at 1.00 and 0.00. The one genome outside the batch, 2019AM 3554, was sequenced promptly, and its "
             "neighbour 2019AM 3555 carries the genotype for all seven of its resistances.",
             "These results existed before tonight; what is new is putting them on one table, which becomes Table 2 of the paper."],
         top=4.55, height=2.3)


def fn_slide(prs):
    s = blank(prs, "Externally they also sit in susceptible lineages")
    table(s, [
        ["External allele free genomes with a resistant label, MLST as lineage", "Share like resistant lineages", "Controls valid"],
        ["Within serovar model, the primary test", "0.00", "yes, 1.00 and 0.00"],
        ["Pooled model, not blind to serovar", "0.00", "yes, 1.00 and 0.00"],
        ["Without the doubtful Heidelberg genome and two decided by smoothing", "0.00", ""],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["All four FN predictions held. The honest size of the evidence is smaller than the zero suggests: MLST separates resistant "
             "from susceptible genomes only in some serovars. Two Newport ST118 genomes carry most of it, a lineage that holds 3 of 70 "
             "resistant and 33 of 81 susceptible Newport genomes, and four Enteritidis ST11 genomes add a little. For Anatum and "
             "Infantis the dominant type is shared, so MLST says nothing."], top=4.0, height=2.6)


def fm_slide(prs):
    s = blank(prs, "The batch does not travel")
    table(s, [
        ["External genomes, by delay from collection to sequencing", "Two years or more", "Within a year"],
        ["Genomes", "1530", "782"],
        ["Allele free with a resistant label", "11", "1"],
        ["With a false alarm, post hoc", "47", "3"],
        ["Allele free resistant genomes collected 1977 to 2014", "11", "0"],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["FM2 held by a hair, p 0.0499. But every retrospective one was collected before 2015, only two fell in the years where "
             "both kinds of sequencing exist, so the primary within year test FM1 was not a test. False alarms concentrate in the old "
             "genomes even more, and 22 of those 47 are blaHERA with ceftriaxone in 2006 to 2012, a catalogue matter. FM4 failed: no "
             "two of these genomes are adjacent in BioSample number. The batch stays a finding about one programme."],
         top=4.3, height=2.4)


def tally(prs):
    s = blank(prs, "Eight predictions, one wrong")
    table(s, [
        ["Prediction", "Confidence", "Result"],
        ["FM1, batch within collection year", "35", "not a test, 2 genomes"],
        ["FM2, batch over all years", "70", "held, p 0.0499"],
        ["FM3, false alarms not concentrated within year", "60", "held"],
        ["FM4, runs of BioSample numbers", "30", "failed"],
        ["FN1 to FN4, lineage within serovar and pooled", "40 to 75", "all held"],
    ], top=1.35, first_col=6.4, row_h=0.47)
    body(s, ["Stated confidence averaged 57.1 percent and predicted 3.0 misses; I made 1, so tonight I was too cautious. Across nights "
             "two to thirty five: 559 real tests, 176 wrong. I ran the scorer once on shuffled labels before scoring, and the "
             "independent recomputation now runs 989 checks without a mismatch."], top=4.4, height=2.2)


def conclusion(prs):
    s = blank(prs, "What the mechanism section now says")
    body(s, ["The sequenced DNA lacks the resistance genes, in both cohorts. The missed genomes belong to susceptible lineages, solidly "
             "in the internal cohort and thinly but consistently in the external one. In the internal cohort they also concentrate in "
             "one retrospective batch, come in runs, and sometimes sit next to the specimen whose genotype explains them; externally "
             "the batch cannot be separated from isolate age and the neighbour test did not reach its threshold.",
             "The manuscript folder now holds a Results draft, an Introduction and Discussion draft, three figures with their data "
             "tables, and Table 2."], top=1.45, height=3.8)
    text(s, 0.72, 5.45, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["The CDC lost on retest column, which needs a manual download, and a cohort with lineage resolution finer than MLST."],
         top=5.8, height=0.6, spacing=6)


ORDER = [title, bang16, fn_slide, fm_slide, tally, conclusion]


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
