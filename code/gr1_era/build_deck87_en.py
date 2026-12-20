"""Deck 87, English: the twenty seventh night, rounds EE to EH (14/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/87_year_by_year.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Run year by year, the procedure", "holds and costs almost nothing"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Every number for the twin check so far was measured looking at the whole cohort at once. Run it in time order, with an "
        "archive that only contains earlier years, and it catches 14 of 16 missed cases, exactly what looking at the whole "
        "cohort catches on the same cells, and costs less because it flags fewer cells.",
        "End to end over seven years on genomes that carry a gene: 15 wrong cells become 9, for 23 retests out of 1379 cells. "
        "And the catalogue does not need refreshing: updating it yearly from the archive gives 17 wrong cells where the fixed "
        "one gives 16.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["14 December 2026, twenty seventh night"])


def ee_slide(prs):
    s = blank(prs, "The check works with only the past")
    table(s, [
        ["Internal cohort, scored in time order", "2016", "2017", "2018", "2019", "2020 to 2022", "Pooled"],
        ["Cells", "1633", "816", "1148", "941", "2047", "6585"],
        ["Cells flagged", "0.428", "0.453", "0.450", "0.460", "0.835", "0.566"],
        ["Rule misses", "7", "1", "1", "7", "0", "16"],
        ["Caught", "6", "0", "1", "7", "0", "14"],
    ], top=1.45, first_col=4.6, row_h=0.47)
    body(s, ["EE1, EE2 and EE4 held. The restricted version, run only on genomes that carry a gene, flags 1.67 percent of cells "
             "and costs 3.8 retests per error recovered.",
             "EE3 failed and was close to unanswerable: I predicted the catch rate would rise as the archive grows, but the last "
             "three years contain no missed cases at all, so the comparison is zero out of zero against six out of seven. I "
             "should have counted the positives per year before stating that one."], top=4.3, height=2.4)


def ef_slide(prs):
    s = blank(prs, "Looking backwards did not flatter it")
    table(s, [
        ["Same cells, 2016 onward", "Cells flagged", "Misses caught", "Retests per error"],
        ["Whole cohort, looking backwards", "0.797", "0.875", "262.3"],
        ["Archive of earlier years only", "0.566", "0.875", "207.1"],
        ["Whole cohort minus the genome itself", "0.797", "0.875", "262.3"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["Three of the four EF predictions failed, and they failed in the direction that helps. I expected the retrospective "
             "figure to be at least 0.10 better than the prospective one; the three ways catch exactly the same cases, and the "
             "prospective version is the cheaper of them because it flags fewer cells. The reason is that the twin groups that "
             "matter were already in the archive from the first year. So the report does not need to discount the check's "
             "numbers when describing real use."], top=4.2, height=2.2)


def eg_slide(prs):
    s = blank(prs, "Seven years end to end")
    table(s, [
        ["Year", "Cells", "Resistant", "Wrong before", "Retests", "Wrong after"],
        ["2016", "417", "224", "6", "5", "3"],
        ["2017", "175", "98", "4", "5", "4"],
        ["2018", "246", "130", "2", "2", "0"],
        ["2019", "194", "109", "1", "3", "1"],
        ["2020", "152", "81", "1", "3", "1"],
        ["2021", "114", "52", "0", "3", "0"],
        ["2022", "81", "31", "1", "2", "0"],
        ["Pooled", "1379", "725", "15", "23", "9"],
    ], top=1.3, first_col=4.0, row_h=0.38)
    body(s, ["EG1, EG2 and EG4 held: wrong cells fall by 40 percent for 1.67 percent of cells retested, and three years finish "
             "clean. EG3 failed, the worst remaining year is 2017 rather than 2016. The after figure assumes a retest recovers "
             "the right label, which this data cannot check, so it is a lower bound."], top=4.9, height=2.0)


def eh_slide(prs):
    s = blank(prs, "The catalogue does not need refreshing")
    table(s, [
        ["Pooled over six years, internal cohort", "Missed", "False alarms", "Total wrong"],
        ["Fixed catalogue", "9", "7", "16"],
        ["Re audited each year from the archive", "9", "8", "17"],
    ], top=1.45, first_col=7.0, row_h=0.50)
    body(s, ["All four EH predictions held. Re auditing the catalogue every year on the archive of earlier genomes does not help "
             "and costs one extra false alarm, and 20 of the 24 places where the two catalogues differ are pairs carried by "
             "fewer than 20 archive genomes. Hand the catalogue over once. The internal archive holds a single serovar, which is "
             "part of why an audit on it is weak."], top=4.2, height=2.0)


def tally(prs):
    s = blank(prs, "Sixteen predictions, five wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["EE, the check in time order", "4", "EE3"],
        ["EF, does looking backwards flatter it", "4", "EF1, EF3, EF4"],
        ["EG, seven years end to end", "4", "EG3"],
        ["EH, yearly catalogue updates", "4", "none"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["Stated confidence averaged 62.8 percent and predicted 5.9 misses; I made 5. Round EF is wrong in a way worth "
             "keeping: I assumed a retrospective measurement must be optimistic, and here it was not, because the information "
             "the check uses accumulates early."], top=4.2, height=1.8)


def conclusion(prs):
    s = blank(prs, "The procedure, as it should be written down")
    body(s, ["Call resistance with the fixed gene catalogue. Do not re audit it yearly; that costs an extra false alarm and "
             "changes only rare pairs.",
             "After testing, flag any cell whose genome shares its serovar and exact allele set with an earlier genome in your "
             "archive that was called differently for that drug. Run it on genomes that carry a resistance gene.",
             "Retest the flagged cells. Over seven years that was 23 retests in 1379 cells and cut wrong cells from 15 to 9.",
             "Quote the prospective numbers; they are the same as the retrospective ones here, and cheaper."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["Whether the same holds in a cohort with more than one serovar, and AUG MIC values on the 46 external blaCARB "
             "genomes."], top=5.7, height=0.6, spacing=6)


ORDER = [title, ee_slide, ef_slide, eg_slide, eh_slide, tally, conclusion]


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
