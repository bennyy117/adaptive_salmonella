"""Deck 101, English: the forty second night, the rotation confirmed and bounded (30/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/101_rotation_confirmed.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The rotation is real,", "and it is a single incident"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Two checks that do not use serovar confirm last night's thirteen rotated runs: the raw reads carry the rotated genomes, and the "
        "susceptibility results follow the rotation, including those of a record whose results I had never looked at.",
        "But the other mismatched records do not match their neighbouring runs more than chance, so the rotation is one incident in one "
        "set of samples, not the general cause of mismatched records.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["30 December 2026, forty second night"])


def gb_slide(prs):
    s = blank(prs, "The reads carry the rotated genomes")
    table(s, [
        ["Run", "Labelled as", "Genome under it", "Reads matching the Typhimurium reference"],
        ["SRR3664707", "Heidelberg", "arizonae", "0.199"],
        ["SRR3664702", "Infantis", "arizonae", "0.198"],
        ["SRR3664706", "Enteritidis", "Heidelberg", "0.744"],
        ["SRR3664703", "arizonae", "Heidelberg", "0.743"],
    ], top=1.45, first_col=2.4, row_h=0.50)
    body(s, ["I counted the reads themselves, 800,000 per run at most. Reads of the two runs whose genome is arizonae share a fifth of their k "
             "mers with the reference; reads of the two runs whose genome is Heidelberg share three quarters. GB1 and GB2 held, so the public "
             "assemblies reflect the deposited reads, not an assembly mistake."], top=4.3, height=2.4)


def gc_slide(prs):
    s = blank(prs, "Susceptibility follows the rotation")
    table(s, [
        ["Drug", "MIC of strain N39849", "Explained by the genome one run earlier"],
        ["Ampicillin", "above 32", "blaCMY 2"],
        ["Amoxicillin clavulanate", "above 32", "blaCMY 2"],
        ["Ceftriaxone", "16", "blaCMY 2"],
        ["Cefoxitin", "above 32", "blaCMY 2"],
        ["Sulfisoxazole", "above 256", "sul2"],
        ["Tetracycline", "above 32", "tet(A)"],
        ["Chloramphenicol", "4, susceptible", "no gene, as expected"],
    ], top=1.35, first_col=3.6, row_h=0.44)
    body(s, ["The strain whose record carries that genome tested susceptible to every drug tested. Across every drug where two neighbouring records "
             "differ, the genome agrees with the next record 9 times and with its own 0 times (GC1, GC2)."], top=5.15, height=1.6)


def ga_slide(prs):
    s = blank(prs, "Other mismatched records ignore their neighbours")
    table(s, [
        ["Records", "Eligible", "Genome matches a neighbouring run", "Expected by chance"],
        ["Mismatched, outside the rotated set", "22", "6", "4.42"],
        ["Controls, not mismatched", "88", "22", "17.71"],
    ], top=1.45, first_col=4.6, row_h=0.50)
    body(s, ["GA1 and GA2 failed: six of 22 mismatched records match the serovar of an adjacent run, against 4.42 expected from the serovars "
             "around them, p 0.24. The chance model is well calibrated on the controls, ratio 1.24 (GA4 held). Counting two neighbours per "
             "side, mismatched records and controls show the same excess, because neighbouring runs often share a source."],
         top=3.3, height=3.0)


def khai_slide(prs):
    s = blank(prs, "Two things I must declare")
    body(s, ["My first scoring of GC read an empty phenotype field as susceptible. BV BRC gives only MICs for these four records, so I fixed the "
             "code to read MICs with the CLSI breakpoints that NARMS uses, and kept the faulty output on file. The MICs are resistant under "
             "any common breakpoint set, so the verdict does not depend on that choice.",
             "While timing the slow ENA server I printed the neighbour of one record before scoring. It reads 18:z4,z23, the arizonae "
             "serovar, but my preregistered rule only accepts the words IIIa or arizonae, so GA3 is scored as failed."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Eight predictions, three wrong")
    table(s, [
        ["Round", "Predictions", "Held", "Failed"],
        ["GA, neighbour matches elsewhere", "4", "1", "3"],
        ["GB, raw reads of the rotated set", "2", "2", "0"],
        ["GC, susceptibility follows the rotation", "2", "2", "0"],
    ], top=1.35, first_col=6.0, row_h=0.50)
    body(s, ["Across nights two to forty two: 606 real tests, 194 wrong."], top=3.8, height=0.8)


def conclusion(prs):
    s = blank(prs, "What this adds to the paper")
    body(s, ["The rotation now stands on three independent lines, serovar, raw reads and susceptibility, and part of it was predicted before "
             "the data were seen. The paper must also state its limit: the rotation explains three genomes with wrong calls in one batch, and "
             "most other mismatched records do not follow the neighbour pattern.",
             "Whether the libraries or the metadata moved, and why, only the laboratory can say."], top=1.45, height=4.0)


ORDER = [title, gb_slide, gc_slide, ga_slide, khai_slide, tally, conclusion]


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
