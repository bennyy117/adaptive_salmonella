"""Deck 103, English: nights forty six and forty seven, the database scan and two confirmed genome offsets (03 and 04/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/103_database_scan.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Genome offsets recur", "and account for four wrong cells"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "I scanned every Salmonella genome on BV BRC that has a laboratory susceptibility panel. The scan found the rotated set again, one new "
        "chain and 14 more reciprocal pairs, far more than chance.",
        "Tested with susceptibility results, two candidates from a project of 2010 and 2011 behave as genome offsets, and would account for "
        "two missed and two false alarm cells of my cohort. In a third project, the candidate pairs fit the partner where their genes differ.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["3 to 7 January 2027, forty sixth to fiftieth nights"])


def gg_slide(prs):
    s = blank(prs, "The database scan")
    table(s, [
        ["BV BRC, Salmonella with a laboratory panel", "Records"],
        ["All", "24002"],
        ["With a run, a recorded serovar and a sequence type", "16976"],
        ["Resolvable to a serovar", "14933"],
        ["Contradicting the recorded serovar", "426"],
        ["Reciprocal pairs outside the known cases", "14"],
    ], top=1.35, first_col=8.0, row_h=0.46)
    body(s, ["All four predictions held: the rotated set is found again, 11 of 12 links; 2.85 percent discordant; one new three record chain; "
             "14 pairs against 0.62 expected, ten of them in one project. My first scoring dropped sequence types stored as bare numbers; the independent recomputation caught "
             "it, and I rescored."], top=4.35, height=2.2)


def gh1_slide(prs):
    s = blank(prs, "A neighbour's genome explains an allele free miss")
    table(s, [
        ["Record", "Recorded", "Genome under it", "Genes", "Susceptibility"],
        ["590.12643", "Heidelberg", "arizonae", "none", "resistant to FIS, TET, GEN"],
        ["590.17313", "arizonae", "Heidelberg", "sul1, tet(B)", "susceptible to all"],
    ], top=1.45, first_col=2.0, row_h=0.50)
    body(s, ["The two records sit next to each other. Serovar and genes both point the same way: each genome belongs to the other record. So one "
             "of the allele free misses in my external cohort now has a candidate explanation, an exchange of genomes between neighbours (GH1 held). "
             "Gentamicin is not covered by my gene screen."], top=3.3, height=3.0)


def gh2_slide(prs):
    s = blank(prs, "A chain explains a false alarm")
    body(s, ["In the new chain, the genome under record 590.12691, a Saintpaul record that tested susceptible to everything, is a Typhimurium "
             "genome with sul2 and tet(A); my lookup called it resistant, two false alarms. The next record, 590.12692, recorded as Typhimurium, "
             "tested resistant to sulfisoxazole and tetracycline, exactly what those genes predict (GH2 held).",
             "This is the same kind of offset as the rotated set, found in a different project and year. The chain's first record, resistant to three "
             "drugs with a gene free genome, is not explained by it."], top=1.45, height=5.0)


def gh3_slide(prs):
    s = blank(prs, "A third project points to exchanged genomes")
    body(s, ["In project PRJNA817369, 51 of 154 resolvable records contradict their serovar. I predicted its ten reciprocal pairs would be label swaps, as in "
             "the FDA project. They are not: where paired records differ in susceptibility, the genes fit the partner 19 times and the record's own "
             "9 times, so GH3 failed. Only five cells in four pairs discriminate, and all five fit the partner.",
             "Genome offsets therefore recur across projects, alongside the label swaps of the FDA project."], top=1.45, height=5.0)


def gi_slide(prs):
    s = blank(prs, "Neighbours do not settle the other misses")
    body(s, ["For the seven remaining allele free genomes with run accessions, a neighbour within two runs carries genes covering the record's "
             "resistance every time, against 3.17 expected from the genotypes of the same projects, so GI1 and GI2 held as written.",
             "But those neighbours' own records match their own genes, so they are not exchange partners, and correctly called resistant genomes of "
             "the same projects have a similarly resistant neighbour in 18 of 26 cases. Resistant isolates simply cluster in batches; this test "
             "cannot tell offsets from that, and the seven misses stay unexplained."], top=1.45, height=5.0)


def gj_slide(prs):
    s = blank(prs, "No close exchange partner for the rest")
    body(s, ["The signature of an exchange is two sided: the allele free record is resistant without genes, and a neighbour's genome carries "
             "those genes while the neighbour's own record is susceptible. Within five runs of the seven remaining allele free genomes, one "
             "candidate fits, against 1.88 expected by chance, so GJ1 held and GJ2 failed.",
             "The candidate is weak, because its blaCMY genome would also predict ampicillin resistance that the allele free record lacks. Beyond "
             "the two cases already found, close exchanges do not explain the remaining misses."], top=1.45, height=5.0)


def gk_slide(prs):
    s = blank(prs, "Internal misses have no partner in the cohort")
    body(s, ["Inside the internal cohort, an exchange of genomes between two neighbouring specimens would leave an allele free miss on one side "
             "and a false alarm on the same drug on the other. None of the 16 allele free missed genomes has such a partner within two specimen "
             "numbers, against 0.041 expected, so GK1 and GK2 failed.",
             "The test had little power, but within it the reading is clear: the internal missed genomes are not one half of an exchange between "
             "neighbouring cohort members, and the internal false alarms, mostly genes below single copy, look like a different phenomenon."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Thirteen predictions, four wrong")
    table(s, [
        ["Round", "Predictions", "Held", "Failed"],
        ["GG, the database scan", "4", "4", "0"],
        ["GH, the three candidates", "3", "2", "1"],
        ["GI, neighbours of the other misses", "2", "2", "0"],
        ["GJ, exchange partners within five runs", "2", "1", "1"],
        ["GK, internal complementary pairs", "2", "0", "2"],
    ], top=1.35, first_col=6.0, row_h=0.50)
    body(s, ["Across nights two to fifty: 623 real tests, 200 wrong."], top=4.35, height=0.8)


def conclusion(prs):
    s = blank(prs, "What this adds to the paper")
    body(s, ["The rotation is no longer a single anecdote. Genome offsets recur across projects and years, and two of them would account for two missed "
             "and two false alarm cells of my cohort. Label swaps occur too, and those do no harm.",
             "The practical check for a surveillance programme stays the same: compare each genome's serovar and genes with its own record and "
             "with its neighbours'. Laboratory confirmation is still missing."], top=1.45, height=4.0)


ORDER = [title, gg_slide, gh1_slide, gh2_slide, gh3_slide, gi_slide, gj_slide, gk_slide, tally, conclusion]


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
