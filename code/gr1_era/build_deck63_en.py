"""Deck 63, English: the fourth night, rounds AK and AL (08/12/2026).

Kiem hai cho yeu ma chinh em ghi ra o deck 62.

  python code/gr1_era/build_deck63_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/63_replication.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Both weak spots I named",
                                    "now have numbers"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Deck 62 rested on a criterion I invented, scored on the cohort that produced it, and on a "
        "catalog revision derived and tested on the same data. Two rounds, two tests.",
        "Both hold, and the one prediction I got badly wrong is what pinned the problem to a single "
        "sampling batch.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026"])


def cohort(prs):
    s = blank(prs, "A second cohort, and only the half we can trust")
    table(s, [
        ["External labels, by where they came from", "Cells", "Use"],
        ["Measured MIC with CLSI cut applied", "about 1,400 per drug", "this round"],
        ["Phenotype as supplied by the source", "about 500 per drug", "excluded"],
    ], top=1.55, first_col=6.4, row_h=0.52)
    body(s, ["The 29 November correction established that 75.9 percent of the supplied phenotype group "
             "is the output of an XGBoost model, not a measurement. Today I found the per cell source "
             "column that lets us drop it.",
             "What is left is 1,510 resistant cells across six drugs and eight serovars, all from "
             "measured MIC. AUG has no measured cell at all and sits out.",
             "This replicates two of the five routes from round AH. The external cohort has no "
             "accessory matrix and no raw reads, and serovar is far coarser than a lineage cluster. "
             "It is a partial replication and I will not call it more than that."],
         top=3.5, height=3.0)


def replicates(prs):
    s = blank(prs, "The phenomenon replicates")
    table(s, [
        ["", "Internal cohort", "External, measured MIC"],
        ["Resistant genomes carrying zero AMR families", "16 of 248", "9 of 805"],
        ["Share of the lookup's misses in those genomes", "89.5 percent", "51.5 percent"],
        ["Lookup miss rate, counting them", "0.0413", "0.0219"],
        ["Lookup miss rate, setting them aside", "0.0046", "0.0107"],
    ], top=1.5, first_col=6.4, row_h=0.5)
    body(s, ["Those cells sit in serovars where the drug's resistance rate has a median of 3.3 percent, "
             "against 47.5 percent for cells that do carry a gene, with p of 0.00027. That is round "
             "AH's lineage finding again, at a much coarser unit, and still clear.",
             "One thing does not replicate, and should not: externally the nine genomes are spread "
             "across 2005 to 2015 and five serovars, with no year holding more than 22 percent. "
             "Internally 18 of 20 fall in two adjacent years."], top=4.3, height=2.6)


def baserate(prs):
    s = blank(prs, "The wrong prediction is what located the problem")
    table(s, [
        ["Resistant genomes carrying zero AMR families", "Genomes", "Zero", "Rate", "Expected"],
        ["External, 8 serovars, measured MIC", "805", "9", "1.12", "the base rate"],
        ["Internal, 2017 to 2022", "128", "1", "0.78", "1.4"],
        ["Internal, 2015 and 2016", "120", "15", "12.5", "1.3"],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["I predicted the external rate would come out above the internal 6.5 percent, because "
             "eight serovars bring chromosomal mechanisms a 30 column matrix cannot see. It came out "
             "six times lower.",
             "Take 1.12 percent as the honest background rate for a genome and a phenotype not "
             "matching. The internal cohort then carries 13.2 excess genomes, p of 3 in ten to the 8th.",
             "Split by era and it is unambiguous. The 2017 to 2022 half matches a completely separate "
             "cohort of 805 genomes exactly: one observed against 1.4 expected. The 2015 and 2016 half "
             "runs at sixteen times that. The anomaly is the batch, not the cohort."],
         top=3.75, height=3.0)


def loso(prs):
    s = blank(prs, "The catalog revision is not fitted to its own cohort")
    table(s, [
        ["Wrong cells, pooled over eight serovars", "All labels", "Measured MIC only"],
        ["Original catalog", "598", "348"],
        ["Revised without the serovar being scored", "184", "110"],
        ["Revised on everything, which is what we use", "164", "90"],
    ], top=1.55, first_col=6.4, row_h=0.5)
    body(s, ["Leave one serovar out of the audit, revise, then score on that serovar. The out of fold "
             "catalog recovers 95.4 percent of the improvement the in sample one gets, and no serovar "
             "is worse off than under the original catalog.",
             "The four lines come back in 7 or 8 of the 8 folds, and no fold ever proposes a line the "
             "full audit did not. The procedure does not invent rules when you change the data.",
             "Most of what it buys is false alarms, not misses: 511 down to 97, against 87 down to 67. "
             "That is what you expect when three of four lines are deletions."], top=3.7, height=2.9)


def antline(prs):
    s = blank(prs, "One line is thin on sample size, not on direction")
    table(s, [
        ["Genomes carrying ant alone, with a GEN label", "Genomes", "Resistant"],
        ["Saintpaul", "19", "17"],
        ["Heidelberg", "5", "4"],
        ["Any other serovar", "0", "0"],
    ], top=1.55, first_col=6.4, row_h=0.52)
    body(s, ["Adding ant to the GEN column is the one line that goes missing, and it goes missing in "
             "exactly one fold: the one that drops Saintpaul.",
             "Both serovars that carry the gene agree on what it does. Drop Saintpaul and Heidelberg's "
             "five genomes fall under the audit's own minimum of ten, so the line cannot be re derived. "
             "Scoring Saintpaul without it takes its misses from 15 to 37.",
             "So the line is sound and thinly evidenced at once, and whoever owns the catalog should be "
             "told both halves of that."], top=3.75, height=2.8)


def qnr(prs):
    s = blank(prs, "A fifth line to hand over, and a drug to warn about")
    table(s, [
        ["Removing qnr from the CIP column", "Keep it", "Remove it"],
        ["External, 694 labelled cells, 1 resistant", "0 missed, 4 false alarms", "0 missed, 0 false"],
        ["Internal, 1,167 labelled cells, 6 resistant", "0 missed, 29 false alarms", "2 missed, 1 false"],
    ], top=1.55, first_col=6.0, row_h=0.52)
    body(s, ["The independent audit of the internal cohort proposes this line, and the external audit "
             "could not: only 4 external genomes carry qnr on its own. Trading 33 false alarms across "
             "two cohorts for 2 misses is worth doing, unlike blaCARB on AUG, which I recommended "
             "against.",
             "The larger point is the drug. On CIP the lookup misses nothing in either cohort and "
             "raises 4 and 29 false alarms. Ciprofloxacin resistance is mutational, in gyrA and parC, "
             "not carried on an acquired gene, so a catalog of acquired genes there is almost pure "
             "false alarm.",
             "All seven primary drugs are acquired gene drugs. CIP and NAL are not, and the rule should "
             "not be shipped for them as it stands."], top=3.75, height=3.0)


def wrong(prs):
    s = blank(prs, "Two of eleven predictions were wrong")
    table(s, [
        ["Prediction", "What happened"],
        ["AK6, the external rate is above the internal 6.5", "1.12 percent, six times lower"],
        ["AL3, the internal audit reproduces 2 of the 4 lines", "it reproduces 1"],
    ], top=1.55, first_col=6.6, row_h=0.52)
    body(s, ["AK6 is the most useful thing I got wrong all week. Being wrong gave us a background rate "
             "measured on somebody else's genomes, and that is what turns 16 anomalous genomes into a "
             "quantified excess of 13.",
             "AL3 is a power failure, not a contradiction. Of the four lines, the internal cohort has 92 "
             "genomes carrying aph alone, and 6, 3 and 1 for the other three, against the audit's "
             "minimum of ten. The only line it can test, it confirms, with a resistance rate of 0.000.",
             "Across four nights: eighteen wrong out of sixty."], top=3.75, height=2.9)


def conclusion(prs):
    s = blank(prs, "Where this leaves us")
    text(s, 0.72, 1.35, 11.9, 0.5, ["Settled"], bold=True, spacing=0)
    body(s, ["The lookup's error is concentrated in cells where the genome and the phenotype disagree, "
             "and that now holds in a second cohort on measured MIC labels. Set those aside and it "
             "misses 4 of 870 internally and 16 of 1,493 externally.",
             "The catalog revision survives leaving each serovar out, at 95.4 percent. It is the single "
             "largest improvement in the project and it is not an artefact of where it came from.",
             "The 2015 and 2016 batch runs at sixteen times a background rate measured on other "
             "people's genomes. That is now a number, not a suspicion."],
         top=1.8, height=2.8, spacing=8)
    text(s, 0.72, 4.75, 11.9, 0.5, ["What to do next"], bold=True, spacing=0)
    body(s, ["Hand over five catalog lines, not four, with two caveats attached: ant on GEN is thin, "
             "and blaCARB on AUG should be refused.",
             "Ask the lab about seventeen named genomes, and about the 128 Anatum genomes from 2016. "
             "One claim still wants a third cohort: the warning rule from round AJ."],
         top=5.2, height=1.8, spacing=8)



def dinh_chinh(prs):
    """Them dem thu nam (08/12/2026): dinh chinh sau kiem toan doc lap, xem KIEM_TOAN_VI.md."""
    s = blank(prs, "Corrections from the fifth night's audit")
    body(s, ['Every number on the slides that follow reproduces. The readings below do not; deck 64 has the detail.'], top=1.2, height=0.5)
    table(s, [['Slide', 'Correction'], ['3', 'The supplied phenotype group is laboratory recorded, not XGBoost output; 75.9 percent belongs to an older label table, and AUG has measured MICs too'], ['4', 'Pooled over both label halves, 47.2 percent of the misses sit in genomes with zero families, about half rather than at least half'], ['5', 'Withdrawn: 13.2 excess genomes, sixteen times the base rate, the later half matching exactly. The external rate moves with serovar; sixteen is the ratio of our two eras'], ['6', 'False alarms 511 to 97 and misses 87 to 67 belong to the in sample catalog; leaving each serovar out gives 95 and 89'], ['7', 'Heidelberg is 3 isolates once duplicates are merged, and internally 0 of 3 carriers of ant are resistant, so the line is thin in direction too'], ['8', 'Withdrawn: the qnr line. Ciprofloxacin labels count intermediate isolates as susceptible, and nalidixic acid reaches F1 0.90 externally'], ['9 and 10', 'AL1, AL2, AL4, AL5 were already printed by round K. Hand over three lines and one conditional line, not five']], top=1.75, first_col=1.5, row_h=0.48)


ORDER = [title, dinh_chinh, cohort, replicates, baserate, loso, antline, qnr, wrong, conclusion]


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
