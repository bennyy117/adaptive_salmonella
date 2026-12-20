"""Deck 106, English: nights fifty six and fifty seven, where the record error sits and how weak the candidate test really is (13 and 14/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/106_how_weak_the_test_is.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Seven of my nine best candidates", "prove nothing"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "A genome carrying no resistance gene fits any susceptible record. Seven of the nine records I called displaced genomes have exactly "
        "that, so their fit to a neighbour is not evidence about which genome they carry.",
        "Tighten the test to require a gene and a resistant neighbour and the count falls to two flagged records against two controls. The "
        "association still replicates in a project I had not opened; the explanation does not.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["13 and 14 January 2027, fifty sixth and fifty seventh nights"])


def gq_biosample(prs):
    s = blank(prs, "Where the error sits")
    table(s, [
        ["For the nine candidate records", "Count"],
        ["BioSample entries with a readable serovar", "9 of 9"],
        ["BioSample serovar matching the database record", "7 of 9"],
        ["BioSample serovar matching the genome instead", "0 of 9"],
    ], top=1.35, first_col=7.4, row_h=0.48)
    body(s, ["The BioSample entry is filled in by the submitting laboratory and does not pass through the genome database. In no case does it "
             "side with the genome, so the error is upstream of both databases, exactly as in the 2012 rotated batch where eight of eight "
             "BioSamples were intact.",
             "The two apparent mismatches are the same antigenic formula written with and without the subspecies prefix, so under the "
             "normalisation I preregistered all nine agree. I still score that prediction as failed, because my code did not implement the "
             "rule I had written."], top=4.1, height=2.8)


def gq_reads(prs):
    s = blank(prs, "The reads agree with the assemblies, and both are empty")
    table(s, [
        ["Candidate run", "Reads used", "Single copy anchor", "Resistance families found"],
        ["590.15405, run SRR4019217", "539958", "380 reads", "none"],
        ["590.16351, run SRR1299356", "659082", "341 reads", "none"],
    ], top=1.35, first_col=4.6, row_h=0.50)
    body(s, ["I streamed the raw reads of the two candidates with the most discriminating drugs. Neither carries any resistance family at 15 "
             "reads or more, while the single copy anchor is strong in both. So these genomes are gene free in the sequenced DNA, not merely "
             "in the assembly.",
             "That is a clean result and it is also the problem: a gene free genome agrees with any susceptible record."], top=3.5, height=3.0)


def gq_weak(prs):
    s = blank(prs, "What the candidate test actually counts")
    table(s, [
        ["Criterion", "Flagged records", "Controls", "p"],
        ["Fits one neighbour on all shared cells", "12 of 112", "4 of 550", "below 0.0001"],
        ["Same, and genome carries a gene, and that neighbour is resistant", "2 of 112", "2 of 550", "0.13"],
    ], top=1.35, first_col=6.6, row_h=0.52)
    body(s, ["The first row is a strong enrichment and it is carried by absence. Seven of the nine strongest cases have gene free genomes, and "
             "all 52 of their fitting cells have a susceptible neighbour.",
             "The second row asks for positive evidence: a gene in the genome that matches a resistance the neighbour actually has. Two cases "
             "remain on each side, and they are not distinguishable.",
             "So public data can point at individual displaced genomes, two of which I confirmed with susceptibility results earlier, but it "
             "cannot measure how many there are."], top=3.5, height=3.2)


def gr_design(prs):
    s = blank(prs, "A preregistered replication")
    body(s, ["The post hoc finding from the previous project needed testing on data I had not seen. PRJNA183847 has the next highest wrong "
             "serovar rate among projects of at least 200 records, and I had screened only 61 of its genomes.",
             "I preregistered four predictions, then screened all 349."], top=1.45, height=3.6)


def gr_result(prs):
    s = blank(prs, "The association replicates, the explanation does not")
    table(s, [
        ["In PRJNA183847", "Records", "With a wrong call"],
        ["Wrong serovar", "21", "9, that is 42.9 percent"],
        ["Matched serovar", "328", "53, that is 16.2 percent"],
    ], top=1.35, first_col=5.6, row_h=0.50)
    body(s, ["2.65 times as often, one sided p 0.005, so that prediction held. And none of 100 matched serovar records fits a nearby record on "
             "every discriminating drug, the same floor as the previous project: none of 200 controls across the two.",
             "But only 2 of 21 wrong serovar records fit a nearby record, against my preregistered 15 percent and against 8 of 27 in the other "
             "project, so that prediction failed. Neither of the two carries a gene matching a resistant neighbour.",
             "By the rule I wrote beforehand: the association replicates, the neighbour explanation does not."], top=3.4, height=3.2)


def meaning(prs):
    s = blank(prs, "What I had to change in the paper")
    body(s, ["Three sentences came out. That the public data show a population level excess of displaced genomes. That nine records are "
             "candidates. That the second step of the check separates the two kinds of error cleanly.",
             "Three went in. The check is specific, firing on none of 200 controls across two projects, but blunt, explaining 2 of 21 records "
             "in one project and 8 of 27 in another. The strongest looking candidates are gene free genomes. And the error, wherever it "
             "happens, is already present in the submitting laboratory's own BioSample entry.",
             "An independent audit of the manuscript text found twenty problems, then a second audit after the fixes found eighteen more, "
             "including three I introduced while fixing. All are recorded."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Eight predictions, four wrong")
    table(s, [
        ["Round", "Real tests", "Held", "Failed"],
        ["GQ, where the error sits and what the reads say", "4", "2", "2"],
        ["GR, replication in an unopened project", "3", "2", "1"],
    ], top=1.35, first_col=6.6, row_h=0.50)
    body(s, ["Across nights two to fifty seven: 646 real tests, 213 wrong. The independent recomputation now stands at 1213 checks with no "
             "mismatch."], top=3.3, height=2.2)


ORDER = [title, gq_biosample, gq_reads, gq_weak, gr_design, gr_result, meaning, tally]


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
