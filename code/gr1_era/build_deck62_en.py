"""Deck 62, English: the third night, rounds AH, AI, AJ (08/12/2026).

Dong hai dieu treo cuoi cua results/DEM_20261208_VI.md, va tinh lai con so dau de cua luat.

  python code/gr1_era/build_deck62_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/62_phenotype.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The lookup was never wrong",
                                    "on the cells we can check"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Three rounds. Both remaining open items close. The bigger one closes by finding that 89 percent "
        "of the lookup's measured error sits in 17 genomes where five independent routes say susceptible "
        "and the phenotype says resistant at full strength.",
        "Its miss rate is 0.0046, not 0.0413.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026"])


def question(prs):
    s = blank(prs, "What the lookup still misses, and where it sits")
    table(s, [
        ["Cells the lookup misses, internal cohort, 7 drugs", "Old era", "New era", "Total"],
        ["Genomes where no route finds a gene", "27", "7", "34"],
        ["Every other genome", "2", "2", "4"],
    ], top=1.55, first_col=6.4, row_h=0.52)
    body(s, ["Round AF found the model recovers 0 of these cells even when handed five times the "
             "lookup's budget. I left the reason open and wrote down the question as biology or "
             "phenotyping error.",
             "It is neither of the four explanations I had in mind. Three of my ten predictions this "
             "round were wrong, and the first two were wrong in the direction that mattered."],
         top=3.5, height=2.4)


def notborderline(prs):
    s = blank(prs, "They are not borderline measurements")
    table(s, [
        ["Internal MIC panel", "Resistance cut", "Highest ever tested", "Resistant cells at the top"],
        ["AMP, AUG, CHL, FOX", "32", "32", "100 percent"],
        ["FIS", "512", "256", "100 percent"],
        ["TET", "16", "32", "98 percent"],
        ["AXO", "4", "64", "4 percent"],
    ], top=1.5, first_col=4.9, row_h=0.47)
    body(s, ["I predicted these cells would sit one dilution above the cut, which is what measurement "
             "noise looks like. 33 of the 34 sit at the highest concentration the panel ever tested, and "
             "the one exception is two dilutions above its cut.",
             "The panel is censored at the resistance cut for five of seven drugs, which nobody in this "
             "project had written down. So how far above the cut is unanswerable for those five. What is "
             "answerable is that these cells are resistant at full strength, exactly like the cells that "
             "do carry a gene."], top=3.9, height=2.8)


def fiveroutes(prs):
    s = blank(prs, "Five routes, and all five say susceptible")
    table(s, [
        ["Evidence on the 20 genomes", "What it says"],
        ["Reannotated family matrix", "16 of 20 carry zero AMR families"],
        ["Same, among the other resistant genomes", "0 of 228 carry zero, p of 8 in ten to the 22nd"],
        ["NARMS determinant column", "empty in 17 of 20"],
        ["Raw reads, 600,000 per genome, depth 30x", "15 of 16 have no read on any expected family"],
        ["4,073 accessory columns, Bonferroni", "no column enriched, and the test could win"],
        ["Lineage, resistance rate of the cluster", "2.6 percent, against 81.8 for gene carrying cells"],
    ], top=1.45, first_col=6.0, row_h=0.46)
    body(s, ["Carrying no AMR gene is ordinary here: 78.5 percent of the cohort does. Among genomes that "
             "are resistant to something it is not ordinary at all, and the 16 are the only ones.",
             "The accessory test is a real negative, not a weak one. Had a column been present in every "
             "one of these cells and absent from every susceptible genome, its p would have been 6 in "
             "ten to the 28th, against a bar of 1.2 in ten to the fifth."], top=4.65, height=2.3)


def consequence(prs):
    s = blank(prs, "The lookup's headline number was inflated tenfold")
    table(s, [
        ["Missed cells, internal cohort, both eras", "Gene lookup", "L1 at a matched budget"],
        ["As the project has been reporting it", "38 of 921, 0.0413", "99 of 921, 0.1075"],
        ["With those 34 cells set aside", "4 of 870, 0.0046", "61 of 870, 0.0701"],
    ], top=1.55, first_col=6.0, row_h=0.52)
    body(s, ["34 of the 38 cells the lookup misses, 89.5 percent of them, belong to those genomes. "
             "27 of 29 in the old era, 7 of 9 in the new one.",
             "Setting them aside widens the gap rather than closing it, from 38 against 99 to 4 against "
             "61, because the model misses nearly all 34 as well and then misses many more besides.",
             "The honest caveat: the criterion for setting them aside is one I built myself, so this "
             "number needs a third cohort before anyone leans on it."], top=3.75, height=2.8)


def fourcells(prs):
    s = blank(prs, "Four cells left, and one catalog line to refuse")
    table(s, [
        ["The four remaining cells", "Value"],
        ["Drug", "all four are amoxicillin with clavulanate"],
        ["MIC", "all four at 32, the top of the panel"],
        ["Gene they share", "all four carry blaCARB"],
        ["blaCARB carriers called intermediate on AUG", "64 of 73"],
        ["Adding blaCARB to the AUG column", "gains 4 cells, costs 5 false alarms"],
    ], top=1.5, first_col=6.8, row_h=0.47)
    body(s, ["blaCARB is already in the AMP column, where all 73 carriers are resistant. The reason it is "
             "not in the AUG column turns out to be that almost every carrier is intermediate on AUG and "
             "so drops out of the labels entirely.",
             "My recommendation is to refuse this line. The right reading is that blaCARB pushes AUG to "
             "the intermediate band, and a binary catalog cannot say that."], top=4.1, height=2.4)


def apcurve(prs):
    s = blank(prs, "The AP penalty lives where nobody operates")
    table(s, [
        ["Best precision at a given recall, old era, L2", "Cut to size", "Across the era", "Gap"],
        ["Recall 0.50", "0.9822", "0.9818", "0.0004"],
        ["Recall 0.80", "0.9253", "0.8836", "0.0417"],
        ["Recall 0.90", "0.7424", "0.6399", "0.1025"],
        ["Recall 0.95", "0.5251", "0.4498", "0.0753"],
    ], top=1.5, first_col=6.2, row_h=0.47)
    body(s, ["The last open item was that an oracle threshold removes the penalty in the miss rate while "
             "0.024 of AP survives. AP summarises the whole curve; a threshold is one point on it.",
             "At recall 0.50 the cross era model is as precise as the one trained on the same amount of "
             "data, to four decimal places. At recall 0.95 the gap is 188 times larger. At a budget "
             "matched to the lookup, with L1, the cross era branch misses 1.5 cells fewer.",
             "I was wrong that most of the AP drop was a prevalence artefact. AUC falls 0.0132 of the "
             "0.0239, so over half of it is the ranking genuinely getting worse, in the tail."],
         top=3.9, height=2.9)


def warning(prs):
    s = blank(prs, "You can see the collapse coming without any labels")
    table(s, [
        ["Signal read from the training set only", "Spearman with the model's miss rate"],
        ["Resistant cases in the training set", "0.7645 negative, 0.9085 to 0.4891"],
        ["Resistance rate in the training set", "0.7648 negative"],
        ["Share of training genomes from its commonest year", "0.3504 positive, interval crosses zero"],
    ], top=1.5, first_col=6.8, row_h=0.5)
    body(s, ["Nobody deploying a model has labels where they are deploying it. They do have their own "
             "training set, and that set already shows the 2016 Anatum batch: one resistant case in 130 "
             "genomes.",
             "A rule of fall back to the lookup below ten resistant cases cuts missed cells from 288 to "
             "131. Always using the lookup misses 28. So the signal reads clearly and still does not "
             "make the model usable.",
             "It fires on 2 of 24 external cells, both Anatum, and never on the internal cohort, where "
             "the smallest training set has 21. At ten cases this is a description of Anatum, not a law."],
         top=3.75, height=2.9)


def wrong(prs):
    s = blank(prs, "Seven of twenty one predictions were wrong")
    table(s, [
        ["Prediction", "What happened"],
        ["AH1, AH2, gene less cells sit near the cut", "0 of 9 on TET; they sit at the ceiling"],
        ["AH4, the worst genomes carry a third of the cells", "25.9 percent"],
        ["AI1, L1's AP interval contains zero", "0.0002 to 0.0049 by the statistic I fixed"],
        ["AI2, AUC falls less than half as much as AP", "55 percent of it"],
        ["AI4, two drugs carry 60 percent of the AP gap", "42.3 percent"],
        ["AJ4, single year share adds nothing", "coefficient 0.18, interval clear of zero"],
    ], top=1.45, first_col=6.6, row_h=0.46)
    body(s, ["The first two are the ones worth keeping. They rejected the explanation I leaned on, which "
             "was borderline measurement, and that is what forced the five route reading.",
             "On AI1 I report both intervals: the preregistered bootstrap excludes zero at the 10 to 90 "
             "percentiles, while its own 95 percent interval and the spread across seeds both contain it. "
             "I score it as a miss and say so.",
             "Across three nights: sixteen wrong out of forty nine."], top=4.6, height=2.5)


def conclusion(prs):
    s = blank(prs, "Where this leaves us")
    text(s, 0.72, 1.35, 11.9, 0.5, ["Settled"], bold=True, spacing=0)
    body(s, ["All seven open items from the first night are closed.",
             "On every cell where genome and phenotype agree, the lookup misses 4 of 870. The model at a "
             "matched budget misses 61. The product is a table you read, not a model you train.",
             "The era penalty is the threshold plus training set size in the miss rate, and in AP it is "
             "confined to recall 0.9 and above. Two narrow changes stand: L1 for the accessory matrix "
             "only, and a threshold from a few dozen deployment labels."],
         top=1.8, height=2.6, spacing=8)
    text(s, 0.72, 4.55, 11.9, 0.5, ["What we need from other people"], bold=True, spacing=0)
    body(s, ["Seventeen named genomes, sixteen from the 2015 and 2016 batch: were they sequenced from the "
             "colony that was tested, or from a subculture? A lost plasmid and a swapped sample look "
             "identical in our data.",
             "The 128 Anatum genomes from 2016, and a third cohort for the two claims that were found and "
             "scored on the same cells."], top=5.0, height=2.0, spacing=8)



def dinh_chinh(prs):
    """Them dem thu nam (08/12/2026): dinh chinh sau kiem toan doc lap, xem KIEM_TOAN_VI.md."""
    s = blank(prs, "Corrections from the fifth night's audit")
    body(s, ['Every number on the slides that follow reproduces. The readings below do not; deck 64 has the detail.'], top=1.2, height=0.5)
    table(s, [['Slide', 'Correction'], ['1', '16 genomes carry no gene; the seventeenth carries three families. The routes share one sequencing run, so they are not independent'], ['4', 'In five drugs every resistant cell sits at the ceiling, so only 10 of the 34 cells can show they are far from the breakpoint'], ['5', 'The p of 8 in ten to the 22nd is fixed by how the groups were chosen; by lineage cluster the p is 0.12; three read sets show single read traces'], ['6', 'That step set aside 51 resistant cells, not 34. With the suspect genomes also removed from training, the model misses 47, not 61'], ['8', 'The gap is 0.026 at recall 0.7 and 0.042 at 0.8, where the rule and matched models operate; about 37 percent lies above 0.9'], ['9', 'The 24 cells come from a filter that reads test labels; without it the rule fires on 16 of 45, and the signal is specific to L2'], ['10 and 11', 'Eight predictions were not new tests. A few dozen labels was never tested: round AC used about 220 genomes per drug']], top=1.75, first_col=1.5, row_h=0.48)


ORDER = [title, dinh_chinh, question, notborderline, fiveroutes, consequence, fourcells, apcurve, warning,
         wrong, conclusion]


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
