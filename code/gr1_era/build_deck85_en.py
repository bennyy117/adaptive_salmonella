"""Deck 85, English: the twenty fifth night, rounds DU to DX (12/12/2026).

Moi con so chep tu part_du, part_dv, part_dw, part_dx console.

  python code/gr1_era/build_deck85_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/85_what_to_hand_over.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The catalogue will not move,", "and the check has a price"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Varying all four thresholds of the catalogue audit over 81 combinations leaves the rule at 38 missed and 11 false on the "
        "internal cohort in every single one, and produces only two distinct catalogues. With last night's resampling that is two "
        "independent robustness checks, both flat.",
        "The post hoc check from last night costs about 19 retests per recovered error on the external cohort and 5 internally, "
        "if you run it on genomes that carry a gene. My idea for ranking which cells to retest first does not work.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["12 December 2026, twenty fifth night"])


def du_slide(prs):
    s = blank(prs, "Eighty one threshold settings, one answer")
    table(s, [
        ["81 combinations of the four audit thresholds", "Result"],
        ["Rule misses on the internal cohort", "38 in all 81"],
        ["Rule false alarms", "11 in all 81"],
        ["Distinct catalogues produced", "2"],
        ["The four current changes present in", "81 of 81"],
        ["The only pair that varies", "NAL qnr, 9 of 81"],
    ], top=1.45, first_col=7.4, row_h=0.47)
    body(s, ["N MIN over 5, 10 and 20; the wrongly listed threshold over 0.15, 0.25 and 0.35; the missing threshold over 0.65, "
             "0.75 and 0.85; the background threshold over 0.15, 0.25 and 0.35. All four DU predictions held. Together with round "
             "DJ, where a thousand resamples of the cohort also moved nothing, the catalogue is insensitive to both the data draw "
             "and the choices I made when I built the audit. The report may quote the rule's numbers without a threshold band, as "
             "long as it speaks only about the seven primary drugs."], top=4.7, height=2.2)


def dv_slide(prs):
    s = blank(prs, "The check still works across cohorts, but only just")
    table(s, [
        ["Cells scored in", "Looked up in", "Cells flagged", "Misses caught", "Precision"],
        ["External", "Internal", "0.3496", "0.5370", "0.0111"],
        ["Internal", "External", "0.6934", "0.8947", "0.0062"],
        ["External, gene carriers only", "Internal", "0.0081", "0.1379", "0.3438"],
        ["Internal, gene carriers only", "External", "0.0724", "0.2000", "0.0164"],
    ], top=1.45, first_col=4.2, row_h=0.47)
    body(s, ["All four DV predictions held, and the last two rows say why that is not the whole story. Within one cohort the "
             "restricted check caught 66 percent of the misses; across cohorts it catches 14. Almost all of the cross cohort "
             "matching is two genomes that both carry nothing, which is a very weak sense of being the same. The honest "
             "description is that a laboratory can run this against its own archive, not against someone else's."],
         top=4.6, height=2.2)


def dw_slide(prs):
    s = blank(prs, "What the check costs")
    table(s, [
        ["Retests per error recovered", "All genomes", "Only genomes carrying a gene"],
        ["External cohort", "50.3", "18.9"],
        ["Internal cohort", "153.3", "5.3"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["DW1, DW2 and DW4 held: the restricted version is far cheaper on both cohorts, and internally it costs 48 retests to "
             "recover 9 wrong cells.",
             "DW3 failed outright. I proposed ranking the flagged cells by how small the minority label is inside their twin "
             "group, retesting the smallest first. Retesting a quarter of the flagged cells that way recovers 5.8 percent of the "
             "errors, which is worse than retesting at random. I am dropping the ranking and handing over the flat version: run "
             "the check on gene carriers and retest the whole flagged set."], top=3.8, height=2.4)


def dx_slide(prs):
    s = blank(prs, "The operating table, after filtering")
    table(s, [
        ["External cohort, after filter", "Resistant", "Missed", "Miss rate", "Missed per thousand"],
        ["AMP", "494", "3", "0.0061", "2.1"],
        ["AUG", "53", "1", "0.0189", "2.3"],
        ["AXO", "171", "2", "0.0117", "1.4"],
        ["CHL", "89", "0", "0.0000", "0.0"],
        ["FIS", "236", "1", "0.0042", "0.7"],
        ["FOX", "152", "1", "0.0066", "0.6"],
        ["TET", "826", "2", "0.0024", "1.5"],
    ], top=1.3, first_col=4.6, row_h=0.37)
    body(s, ["Bootstrap over genomes, 2000 draws, intervals in the full table. DX1, DX2 and DX4 held and DX3 failed: the worst "
             "drug is AUG internally and AXO externally. Before filtering, eight drug by cohort cells had an interval excluding "
             "zero; after filtering the internal cohort has none, and externally the widest is AUG at 0.0000 to 0.0625. The "
             "intervals are a lower bound because genomes of one lineage are not independent."], top=4.9, height=2.2)


def tally(prs):
    s = blank(prs, "Sixteen predictions, two wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["DU, threshold sensitivity", "4", "none"],
        ["DV, the check across cohorts", "4", "none"],
        ["DW, what the check costs", "4", "DW3"],
        ["DX, the operating table", "4", "DX3"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["My stated confidences averaged 63.1 percent and predicted 5.9 misses; I made 2, so I was too cautious again after "
             "two well calibrated nights. Nights two to twenty five now stand at 413 genuine tests and 130 wrong, 61.5 percent "
             "stated against 68.5 percent passed."], top=4.2, height=1.8)


def conclusion(prs):
    s = blank(prs, "What to hand over")
    body(s, ["Use the gene catalogue. It does not move when the cohort is resampled a thousand times, and it does not move when "
             "all four audit thresholds are varied over eighty one settings.",
             "Quote its errors from the filtered table: after removing cells whose label an identical genome contradicts, no "
             "drug on the internal cohort has a miss rate whose interval excludes zero.",
             "Run the twin check on genomes that carry a resistance gene, against your own archive, and retest the whole flagged "
             "set. Budget about 19 retests per error recovered externally and 5 internally.",
             "Do not rank the flagged cells by how rare the minority label is. I tried and it is worse than random."],
         top=1.45, height=4.0)
    text(s, 0.72, 5.65, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["Which input really is the next one, and AUG MIC values on the 46 external blaCARB genomes."],
         top=6.0, height=0.5, spacing=6)


ORDER = [title, du_slide, dv_slide, dw_slide, dx_slide, tally, conclusion]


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
