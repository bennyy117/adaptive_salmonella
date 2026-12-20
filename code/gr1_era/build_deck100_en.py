"""Deck 100, English: the forty first night, thirteen sequencing runs rotated by one (29/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/100_rotated_runs.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Thirteen sequencing runs", "are rotated by one position"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Last night the mismatched records looked as if genomes and records had slipped by one place. Tonight I used that model to predict "
        "the genomes of two records I had never opened, and both came out as predicted. The run list of the project then showed thirteen "
        "consecutive runs from one 2012 FDA batch whose genomes each match the serovar recorded for the next run, the last matching the "
        "first. Whether the libraries or the records moved, public data cannot tell.",
        "The two genomes I had called not Salmonella turned out to be Salmonella of subspecies arizonae.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["29 December 2026, forty first night"])


def fw_slide(prs):
    s = blank(prs, "The shift predicted two genomes I never opened")
    table(s, [
        ["Prediction", "Confidence", "Result"],
        ["FW1, the genome of 590.12894 is Enteritidis", "50", "held"],
        ["FW2, the genome of 590.12898 is Enteritidis", "50", "held"],
        ["FW3, record 590.12894 is recorded as Saintpaul", "40", "failed, Typhimurium"],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["Each held prediction had about a five percent chance of coming true by luck, the share of Enteritidis among the records around "
             "it. FW3 failed as written, but for a reason that supports the shift: the genome under 590.12893 is a Typhimurium genome, which my "
             "rule over eight serovars could only call Saintpaul, and 590.12894 is indeed recorded as Typhimurium."], top=3.7, height=2.8)


def rot_slide(prs):
    s = blank(prs, "Each genome matches the next record")
    rows = [["Run", "Strain", "Recorded as", "Genome", "Next run recorded as"],
            ["SRR3664702", "N39589", "Infantis", "arizonae, ST869", "arizonae"],
            ["SRR3664703", "N39847", "arizonae", "Heidelberg, ST15", "Heidelberg"],
            ["SRR3664704", "N39848", "Heidelberg", "Typhimurium, ST19", "Typhimurium"],
            ["SRR3664705", "N39849", "Typhimurium", "Enteritidis, ST11", "Enteritidis"],
            ["SRR3664706", "N39850", "Enteritidis", "Heidelberg, ST15", "Heidelberg"],
            ["SRR3664707", "N39851", "Heidelberg", "arizonae, ST869", "arizonae"],
            ["SRR3664708", "N39852", "arizonae", "arizonae, ST869", "arizonae"],
            ["SRR3664709", "N39853", "arizonae", "Enteritidis, ST11", "Enteritidis"],
            ["SRR3664710", "N39854", "Enteritidis", "Saintpaul, ST27", "Saintpaul"],
            ["SRR3664711", "N39855", "Saintpaul", "Enteritidis, ST1973", "Enteritidis"],
            ["SRR3664712", "N39856", "Enteritidis", "Kentucky, ST152", "Kentucky"],
            ["SRR3664713", "N39857", "Kentucky", "Heidelberg, ST15", "Heidelberg"],
            ["SRR3664714", "N39858", "Heidelberg", "Infantis, ST32", "Infantis, first run"]]
    table(s, rows, top=1.25, first_col=2.0, row_h=0.36)


def fy_slide(prs):
    s = blank(prs, "Genomes and records are offset by one")
    body(s, ["Thirteen of thirteen genomes match the next run's recorded serovar, counting the last against the first, and only one matches "
             "its own, by the coincidence of two arizonae strains in a row. The first run is a pork chop strain outside the numbering of the "
             "rest, and the run after the group skips one strain number, so these thirteen were handled as one set. Runs just outside the set "
             "match their own records, 8 of 8.",
             "The databases moved nothing: each of the eight runs checked sits under its own BioSample, and those BioSamples record the same "
             "serovar as BV BRC (FY1, FY2). Resistance genes follow the genome, so the Saintpaul genome with blaTEM 1 and tet(A) sits under an Enteritidis "
             "strain whose test said susceptible. Either each library holds the next strain's DNA or the metadata sheet slipped one row; public "
             "data cannot tell which, and nothing here is confirmed in a laboratory."], top=1.45, height=5.2)


def fx_slide(prs):
    s = blank(prs, "MLST agrees with the k mer calls")
    table(s, [
        ["External records", "Resolved by MLST", "Mismatched by MLST"],
        ["Mismatched, preregistered rule", "10", "10"],
        ["Mismatched, post hoc majority rule", "14", "14"],
        ["Not mismatched", "2377", "4"],
    ], top=1.45, first_col=5.6, row_h=0.50)
    body(s, ["FX1 to FX3 held. FX4 failed: MLST mismatches were not more common among genomes with wrong calls, 1 of 68 against 13 of 2,319, "
             "because most mismatched records with wrong calls carry sequence types of serovars outside the eight, ST19 Typhimurium and ST869 "
             "arizonae, which a rule built from the cohort itself cannot resolve."], top=3.7, height=2.8)


def fz_slide(prs):
    s = blank(prs, "Two foreign genomes are Salmonella arizonae")
    body(s, ["Two records carry a genome holding only 18 percent of the Typhimurium reference k mers. I guessed Escherichia coli, perhaps "
             "the quality control strain of the susceptibility test, and both guesses failed: they hold 1.5 percent of E. coli k mers and 80 "
             "percent of the k mers of a Salmonella arizonae reference. Both are ST869, like two more genomes in the rotated set.",
             "This corrects the thirty fourth and thirty ninth nights, which called them not Salmonella: my threshold measured distance from "
             "subspecies enterica, not from the species. Four more records of Enteritidis or Heidelberg strains, three susceptible and one resistant "
             "to three drugs, carry Typhimurium like genomes with resistance genes, 15 false alarm cells in all."], top=1.45, height=5.2)


def tally(prs):
    s = blank(prs, "Fourteen predictions, five wrong")
    table(s, [
        ["Round", "Predictions", "Held", "Failed", "Not a test"],
        ["FW, the shift on unopened records", "5", "2", "1", "2"],
        ["FX, MLST against the k mer calls", "4", "3", "1", "0"],
        ["FY, the metadata chain", "3", "2", "1", "0"],
        ["FZ, what the foreign genomes are", "2", "0", "2", "0"],
    ], top=1.35, first_col=5.4, row_h=0.50)
    body(s, ["Across nights two to forty one: 598 real tests, 191 wrong."], top=4.3, height=0.8)


def conclusion(prs):
    s = blank(prs, "What this adds to the paper")
    body(s, ["For the first time, a concrete mechanism behind a sequenced culture that is not the tested one is pinned down to single runs, "
             "and tested by predictions on records I had not opened. In that batch it explains three genomes with wrong calls, nine wrong "
             "cells, and the same kind of record explains a further 15 false alarm cells elsewhere.",
             "The practical check is simple: compare the serovar or sequence type inferred from each genome with the recorded serovar before "
             "pairing genomes with susceptibility results."], top=1.45, height=4.0)


ORDER = [title, fw_slide, rot_slide, fy_slide, fx_slide, fz_slide, tally, conclusion]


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
