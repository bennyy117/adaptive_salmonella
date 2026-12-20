"""Deck 91, English: the thirty first night, rounds EU to EX (18/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/91_false_alarms.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Nothing catches a false alarm,", "and now I know why"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Last night left one hole. The twin check recovers 58.6 percent of the cells the rule misses and 5.6 percent of its "
        "false alarms, and on eight serovars false alarms are 71 of the 100 wrong cells. Tonight I went looking for something "
        "that catches them. I did not find it, and the reason is the result.",
        "84.5 percent of false alarms sit on a genome whose serovar and allele set had never appeared before. The check is not "
        "blind because the archive agrees with the label. It is blind because there is no archive. Every tool this project has "
        "needs the archive to hold evidence about that genotype or that gene family.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["18 December 2026, thirty first night"])


def eu_slide(prs):
    s = blank(prs, "They concentrate in a few places")
    table(s, [
        ["Drug and gene family", "False alarm cells", "Share of 71"],
        ["ceftriaxone, blaHERA", "23", "0.3239"],
        ["sulfisoxazole, sul", "12", "0.1690"],
        ["tetracycline, tet", "10", "0.1409"],
        ["chloramphenicol, floR", "7", "0.0986"],
        ["cefoxitin, blaCMY", "6", "0.0845"],
    ], top=1.45, first_col=6.4, row_h=0.47)
    body(s, ["All four EU predictions held. The top three pairs are 63.4 percent of the false alarms. The rate varies 5.61 fold "
             "across serovars, and 98.6 percent of these cells carry exactly one listed family, so it is not several mechanisms "
             "piling up.",
             "The pair at the top is ceftriaxone with blaHERA, which is also the one pair last night's yearly refresh removed. "
             "Two independent routes point at the same family."], top=4.4, height=2.2)


def ev_slide(prs):
    s = blank(prs, "I had the mechanism wrong")
    table(s, [
        ["State of the archive group for that genome", "False alarms", "Misses", "All cells"],
        ["Empty, nothing like it seen before", "0.8451", "0.4138", "0.3104"],
        ["Consistent, everything agrees with the label", "0.0986", "0.0000", "0.6554"],
        ["Holds a different label, so the cell is flagged", "0.0563", "0.5862", "0.0342"],
    ], top=1.45, first_col=7.0, row_h=0.50)
    body(s, ["I predicted the check was blind because the archive agreed with the label. Three of the four EV predictions "
             "failed, and the top row is why: the archive is empty for 84.5 percent of false alarms, against 41.4 percent of "
             "misses. The rule over calls precisely on genotypes it has never seen.",
             "The mistake was procedural. I built three predictions around one mechanism I had invented and none around the "
             "rival mechanism sitting next to it in the same table."], top=4.4, height=2.3)


def ew_ex_slide(prs):
    s = blank(prs, "Both repairs fail for the same reason")
    table(s, [
        ["Attempt", "Cells flagged or re audited", "False alarms fixed or caught"],
        ["A catalogue per serovar, learned from its own past", "6212 cells re audited", "2 of 71"],
        ["A weak gene flag, families that track susceptibility", "2 cells flagged", "2 of 71"],
        ["The twin check, for comparison", "265 cells flagged", "4 of 71"],
    ], top=1.45, first_col=6.8, row_h=0.50)
    body(s, ["EW2, EW3, EX1, EX2 and EX4 all failed. A per serovar catalogue moves the total from 100 wrong cells to 98. The "
             "weak gene flag fires on two cells in 7742, because it needs ten archive genomes carrying that family in that "
             "serovar before it will call the family weak.",
             "Both need the archive to hold evidence about the thing being judged, and false alarms are concentrated where the "
             "archive holds nothing. EX3 I am not scoring: a cost computed from two flagged cells is not a measurement."],
         top=4.2, height=2.4)


def tally(prs):
    s = blank(prs, "Sixteen predictions, eight wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["EU, who the false alarms belong to", "4", "none"],
        ["EV, why the twin check is blind to them", "4", "EV2, EV3, EV4"],
        ["EW, a catalogue per serovar", "4", "EW2, EW3"],
        ["EX, a flag built for false alarms", "4", "EX1, EX2, EX4, and EX3 not a test"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["A pass rate of 0.4667, the fourth lowest of thirty nights. Stated confidence averaged 61.5 percent over 15 real "
             "tests and predicted 5.8 misses; I made 8. Across nights two to thirty one: 504 real tests, 157 wrong, stated 61.6 "
             "percent against a pass rate of 68.9 percent.",
             "All eight share one shape. I designed two tools before finishing the description of the data they had to work on. "
             "EU and EV should have been read closely before EW and EX were written down."], top=4.3, height=2.3)


def conclusion(prs):
    s = blank(prs, "What the handover has to say")
    body(s, ["Say it plainly. The procedure recovers roughly three in five of the cells the rule misses, and nothing recovers "
             "its false alarms.",
             "False alarms are the price of carrying a gene catalogue into a population it has not seen. 84.5 percent of them "
             "land on genotypes with no archive precedent, which is exactly where every tool here goes blind.",
             "The only lever left is to narrow the catalogue, and that trades false alarms for misses. Ceftriaxone with "
             "blaHERA is the one family where the trade looks worth making, on two independent counts."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["Whether narrowing the catalogue to drop blaHERA for ceftriaxone pays for itself across both cohorts."],
         top=5.7, height=0.6, spacing=6)


ORDER = [title, eu_slide, ev_slide, ew_ex_slide, tally, conclusion]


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
