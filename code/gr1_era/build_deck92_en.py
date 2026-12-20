"""Deck 92, English: the thirty second night, rounds EY to FB (19/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/92_narrowing.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The last lever exists,", "and it does not transfer"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Narrowing the catalogue was the only thing left to try. On the external cohort one deletion, ceftriaxone with "
        "blaHERA, removes 23 of the 71 false alarms and costs nothing: not one resistant genome needed that family to be "
        "called. Total wrong cells fall from 100 to 77, and no further deletion helps.",
        "Then the transfer test. The internal cohort wants a different deletion, ampicillin with blaHERA, worth one cell. The "
        "two sets share nothing, and carrying the internal one across makes the external cohort worse by 17 cells. The same "
        "gene family does different work in the two populations.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["19 December 2026, thirty second night"])


def ey_slide(prs):
    s = blank(prs, "One deletion, and it is free")
    table(s, [
        ["Drop one pair from the catalogue, rescore 7742 cells", "Misses added", "False alarms removed", "Net"],
        ["ceftriaxone, blaHERA", "0", "23", "23"],
        ["ceftriaxone, blaSHV", "1", "1", "0"],
        ["ampicillin, blaCTX M", "21", "0", "minus 21"],
        ["tetracycline, tet", "836", "10", "minus 826"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["EY1, EY2 and EY3 held. Exactly one of the twenty pairs has a positive net, and it adds no misses at all: in 7742 "
             "cells no ceftriaxone resistant genome needed blaHERA to be called, while 23 genomes carrying it were susceptible.",
             "EY4 failed, by three cells. I had predicted no single deletion would be worth more than twenty. Greedy search "
             "then takes that one step and stops, 100 wrong cells to 77, which is the ceiling of this approach in sample."],
         top=4.3, height=2.3)


def fa_slide(prs):
    s = blank(prs, "Each cohort wants a different deletion")
    table(s, [
        ["Wrong cells", "Baseline", "Narrowed in sample", "Narrowing learned on the other cohort"],
        ["External, 7742 cells", "100", "77", "117"],
        ["Internal, 8078 cells", "49", "48", "49"],
    ], top=1.45, first_col=5.6, row_h=0.50)
    body(s, ["FA1, FA2 and FA4 all failed, and that is the result. Greedy on the internal cohort drops ampicillin with "
             "blaHERA, worth one cell. Greedy on the external cohort drops ceftriaxone with blaHERA, worth 23. The two sets "
             "share no pair.",
             "Carrying the internal deletion outward costs 17 cells, because out there blaHERA really does carry ampicillin "
             "resistance for 17 genomes. Carrying the external one inward changes nothing, because the internal baseline "
             "dropped that pair last month already. There is no narrower catalogue that is also more correct."], top=3.9, height=2.6)


def fb_slide(prs):
    s = blank(prs, "What the whole procedure ends at")
    table(s, [
        ["Catalogue used on the external cells", "Wrong before", "Retests", "Caught", "Wrong after", "Share cut"],
        ["Baseline, audited on the internal cohort", "100", "265", "21", "79", "0.2100"],
        ["Narrowing learned internally, carried across", "117", "265", "21", "96", "0.1795"],
        ["Narrowing learned here, in sample", "77", "265", "21", "56", "0.2727"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["FB1 and FB2 failed as consequences of FA. FB3 I am scoring as failed even though the checker passed it: I "
             "predicted the price per error would rise above 12.6, and it is 12.619 in all three rows, unchanged, because the "
             "flag does not read the catalogue and the number it catches stayed at 21. My threshold was the baseline itself, "
             "rounded, so the test could only measure a decimal place.",
             "The bottom row is the one to read. Audited on the population it is applied to, the procedure ends at 56 rather "
             "than 79, which is 29 percent better. That is exactly the thing you cannot do when you move to a new population."],
         top=4.2, height=2.4)


def tally(prs):
    s = blank(prs, "Sixteen predictions, eight wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["EY, dropping one pair at a time", "4", "EY4"],
        ["EZ, greedy narrowing in sample", "4", "EZ4"],
        ["FA, does the narrowing transfer", "4", "FA1, FA2, FA4"],
        ["FB, the whole procedure after narrowing", "4", "FB1, FB2, FB3"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["Stated confidence averaged 59.8 percent over 16 real tests and predicted 6.4 misses; I made 8. Across nights two "
             "to thirty two: 520 real tests, 165 wrong, stated 61.6 percent against a pass rate of 68.3 percent.",
             "I assumed a catalogue has pairs that are surplus in a general sense, so dropping them would help anywhere. Each "
             "cohort has its own surplus and they do not overlap. FB3 taught something narrower: never set a threshold at the "
             "baseline value, rounded, because then the test measures rounding rather than the claim."], top=4.3, height=2.4)


def conclusion(prs):
    s = blank(prs, "This closes the last open item")
    body(s, ["Narrowing works where you can measure it and nowhere else. One deletion is worth 23 cells on the external "
             "cohort and costs nothing there, and the same kind of deletion learned internally costs 17 cells when carried "
             "across.",
             "So the handover says: audit the catalogue on the population you will apply it to, if you have labels for that "
             "population. If you do not, use the baseline catalogue and accept the false alarms, because every repair tried "
             "over the last two nights either fails to fire or fails to transfer.",
             "That is open item 37, and it closes with a no."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Where the project stands"], bold=True, spacing=0)
    body(s, ["The deliverable is a gene catalogue plus a post hoc twin check, measured on both cohorts, with its limits now "
             "named rather than guessed."], top=5.7, height=0.6, spacing=6)


ORDER = [title, ey_slide, fa_slide, fb_slide, tally, conclusion]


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
