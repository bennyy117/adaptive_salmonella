"""Deck 64, English: the fifth night, an outside audit and rounds AM to AQ (08/12/2026).

Kiem toan doc lap bon dem truoc, va nam dot moi. Moi con so chep tu
results/gr1_audit_20261208/KIEM_TOAN_VI.md va cac SUMMARY_VI.md.

  python code/gr1_era/build_deck64_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/64_audit.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["An outside audit found no arithmetic errors",
                                    "and several conclusions I must withdraw"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Twelve auditors were asked to rederive every headline of the last four nights from the raw files, "
        "in new code. Eight finished. Every number they reached matched mine; what failed was what I "
        "concluded from those numbers.",
        "Five new rounds ran alongside, each written twice by agents that could not see each other's code.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, fifth night"])


def audit(prs):
    s = blank(prs, "The numbers reproduced, the readings did not")
    table(s, [
        ["Audit family", "Outcome"],
        ["Catalog rounds J to O, V and AB", "numbers exact, three readings softened"],
        ["Threshold and size rounds AC and AD", "numbers exact, three conclusions withdrawn"],
        ["Sulfisoxazole and budget rounds AE and AF", "numbers exact, two readings softened"],
        ["External era round AG", "numbers exact, the conclusion withdrawn"],
        ["Phenotype rounds AH and AK", "numbers exact, the base rate argument withdrawn"],
        ["Recall and warning rounds AI and AJ", "numbers exact, one headline withdrawn"],
        ["Leave one serovar out, round AL", "numbers exact, the fifth catalog line withdrawn"],
        ["Rounds P to U, W to AA, and the numbers on the decks", "not audited, the quota ran out"],
    ], top=1.45, first_col=6.4, row_h=0.42)
    body(s, ["The cross checks meant to referee each disagreement also ran out, so I recomputed every major "
             "finding myself before changing a file. The two that did get two referees each stood."],
         top=5.55, height=1.4)


def baserate(prs):
    s = blank(prs, "The external base rate does not transfer between cohorts")
    table(s, [
        ["Resistant genomes with zero gene families", "Per resistant genome", "Per zero family genome"],
        ["External, eight serovars, MIC labels", "9 of 805, 1.12 percent", "9 of 400, 2.25 percent"],
        ["Internal, 2015 and 2016", "15 of 120, 12.5 percent", "15 of 344, 4.36 percent"],
        ["Internal, 2017 to 2022", "1 of 128, 0.78 percent", "1 of 572, 0.17 percent"],
    ], top=1.5, first_col=5.0, row_h=0.5)
    body(s, ["Last night I compared the first column across cohorts and called the 2015 and 2016 batch sixteen "
             "times a background rate. Sixteen was the ratio of our two eras, and that background runs from "
             "0 of 112 to 4 of 17 across serovars.",
             "It is low because in many external serovars almost no genome carries zero families: 1.45 percent "
             "of Heidelberg, where fosA is nearly fixed, against 78.5 percent internally. Per zero family "
             "genome our cohort shows no excess, p of 0.52.",
             "What survives every denominator is the contrast inside our own cohort, sixteen to twenty five "
             "times between the eras. The external cohort cannot say which era is the odd one."],
         top=3.75, height=3.2)


def cip(prs):
    s = blank(prs, "Ciprofloxacin labels hide intermediate isolates")
    table(s, [
        ["Measured ciprofloxacin MIC, external cohort", "Susceptible", "Intermediate", "Resistant"],
        ["Carries gyrA and no other listed family", "1", "15", "1"],
        ["Carries qnr and no other listed family", "0", "7", "1"],
        ["Carries no listed family", "1,650", "2", "0"],
    ], top=1.5, first_col=6.4, row_h=0.5)
    body(s, ["Internally the resistance token is written only when the conclusion is R, so every intermediate "
             "isolate gets label 0. Externally all 694 ciprofloxacin labels are recorded letters, and 86 of "
             "the 87 resistant genomes were lost when the labels were joined to the gene matrix.",
             "So the false alarms behind my fifth catalog line, removing qnr from CIP, are intermediate "
             "isolates, and I withdraw it. Removing gyrA holds only if the target is resistant against "
             "everything else.",
             "And nalidixic acid does not belong in that warning: externally the rule reaches F1 0.90 there."],
         top=3.75, height=3.2)


def ag(prs):
    s = blank(prs, "The external era penalty was a change of submitter")
    table(s, [
        ["Anatum genomes", "Collected in 2016", "Collected up to 2015"],
        ["One testing signature, agar dilution under CLSI 2018", "128 of 128", "0 of 215"],
        ["Region recorded as Oceania", "128 of 128", "0 of 50 recorded"],
        ["Sequence type", "ST64", "ST64"],
        ["Carry none of the 30 gene families", "128 of 128", "64 of 215"],
        ["Resistant to tetracycline", "0 of 128", "146 of 215"],
    ], top=1.45, first_col=6.4, row_h=0.46)
    body(s, ["Round AQ, all seven predictions passed. The late half of Anatum that drove the 0.2109 penalty is "
             "one Oceania submission tested by another method, so that split measured the submitter, not the era.",
             "Removing the 265 Oceania genomes and splitting again exactly as before gives 0.0850, and 0.1222 "
             "in the hard direction, about the internal 0.116. I withdraw nearly twice the internal, and our "
             "cohort is the mild case."], top=4.5, height=2.5)


def readings(prs):
    s = blank(prs, "Four more sentences I have to take back")
    table(s, [
        ["What I wrote", "What the audit found"],
        ["The AP gap sits entirely at recall 0.9 and above",
         "my own table shows 0.026 at recall 0.7 and 0.042 at 0.8; about 37 percent lies above 0.9"],
        ["A few dozen deployment labels are enough to set the cut",
         "round AC used half the test era, about 220 genomes per drug; with 20 to 50 it is worse than 0.5"],
        ["The G3 gene set loses less AP than logistic regression",
         "two different designs compared; in one design G3 loses at least as much"],
        ["Two thirds of the last quarter is training set size",
         "true at the 10 preregistered seeds; at 100 seeds about half"],
    ], top=1.45, first_col=5.2, row_h=0.62)
    body(s, ["What survives: L1 for the wide accessory matrix, and the rule ahead of every learned model at a "
             "matched budget. What changes: with L1, keep the 0.5 cut rather than one chosen on a few labels."],
         top=5.2, height=1.7)


def blind(prs):
    s = blank(prs, "Twelve of my predictions were not new tests")
    table(s, [
        ["Round", "Predictions whose outcome was already on disk"],
        ["AH", "AH3, AH7, AH8 and AH9"],
        ["AL", "AL1, AL2, AL4 and AL5, already printed by round K"],
        ["AJ", "AJ1, AJ2, AJ3 and AJ6, arithmetic on a file written that morning"],
    ], top=1.5, first_col=2.2, row_h=0.5)
    body(s, ["Nothing suggests I looked, and I got other predictions of the same kind wrong, but these were "
             "not tests on new data, and all twelve passed.",
             "Without them four nights hold 48 genuine tests and 18 failures, 37.5 percent rather than 30. "
             "Tonight's five rounds made 36 predictions and 10 of them failed."], top=3.75, height=2.6)


def am(prs):
    s = blank(prs, "The labels I discarded say almost the same thing")
    table(s, [
        ["Six drugs, revised catalog", "Lab recorded", "Classified from MIC", "Pooled"],
        ["Resistant cells", "580", "1,510", "2,090"],
        ["Misses in genomes with zero families", "8 of 20", "17 of 33", "25 of 53"],
        ["Miss rate", "0.0345", "0.0219", "0.0254"],
        ["Setting those cells aside", "0.0210", "0.0107", "0.0136"],
    ], top=1.5, first_col=5.0, row_h=0.5)
    body(s, ["Round AM, two of seven wrong. The 75.9 percent I quoted belongs to an older label table: both "
             "halves here are laboratory data, on disjoint sets of genomes.",
             "Pooled, 47.2 percent of the misses sit in genomes with no gene at all, about half rather than at "
             "least half. And 131 isolates appear twice in the external cohort, so it holds 2,387 isolates, "
             "not 2,518."], top=4.3, height=2.6)


def an(prs):
    s = blank(prs, "Nalidixic acid could not separate the two explanations")
    table(s, [
        ["Internal nalidixic acid resistance", "Genomes"],
        ["Resistant", "28"],
        ["Carry gyrA or parC", "8"],
        ["Carry only qnr or oqx, mostly qnrB19", "13"],
        ["Carry no listed family", "7, and 6 of them from 2015 and 2016"],
        ["Resistant among the 16 genomes with zero families", "0"],
    ], top=1.45, first_col=7.0, row_h=0.44)
    body(s, ["I chose this drug because a point mutation cannot leave with a plasmid. Only 8 of 28 resistant "
             "genomes carry one, so the premise fails here, and at zero of 16 the likelihood ratio sits "
             "between 0.21 and 0.34: not separable, as I had written in advance.",
             "The prediction I lost is the useful part. Six of the seven unexplained genomes come from 2015 "
             "and 2016, outside the anomalous sixteen, and a phenotype of nalidixic acid alone is explained by "
             "a gene in 6 of 7 later genomes and in 0 of 4 early ones."], top=4.3, height=2.7)


def ao(prs):
    s = blank(prs, "The runs are sender batches in specimen order")
    table(s, [
        ["Round AO", "Observed"],
        ["Adjacent specimen numbers sharing a region", "763 of 769, against 13.6 percent at random"],
        ["Runs of anomalous genomes", "4 runs, in regions 2, 4, 5 and 6"],
        ["Anomalous genomes concentrated in a region", "no, p of 0.32"],
        ["Specimen order against sequencing order in 2016", "Spearman 0.20"],
        ["Anomalous genomes adjacent by specimen, by BioSample", "9 and 0"],
    ], top=1.45, first_col=6.4, row_h=0.44)
    body(s, ["Specimen numbers run in blocks from one submitting region, and the anomaly recurs in batches "
             "from four regions, so it happened after the isolates arrived, along specimen order rather than "
             "sequencing registration.",
             "One caveat I cannot remove: if stored isolates were revived for sequencing in specimen order, a "
             "slip there would run along specimen numbers too. The question for the lab must cover both steps."],
         top=4.3, height=2.6)


def ap(prs):
    s = blank(prs, "Clean training labels help the model a lot")
    table(s, [
        ["Clean misses, L1, rule's budget", "Test 2015 and 2016", "Test 2017 to 2022", "Pooled"],
        ["Trained as before", "12", "49", "61"],
        ["The 20 suspect genomes removed from training", "11", "36", "47"],
        ["Kept, with their labels corrected", "11", "37", "48"],
        ["The lookup rule", "2", "2", "4"],
    ], top=1.5, first_col=5.0, row_h=0.5)
    body(s, ["Five of six predictions wrong, all one way. The fair comparison is 4 against 47 or 48, not 4 "
             "against 61; the rule still misses about twelve times fewer cells.",
             "Removing 18 other old genomes at random never got below 45 in 80 draws, so the effect belongs "
             "to those twenty. Part of what earlier rounds called the era penalty was label noise "
             "concentrated in 2015 and 2016."], top=4.3, height=2.6)


def conclusion(prs):
    s = blank(prs, "What I hand over now")
    text(s, 0.72, 1.35, 11.9, 0.5, ["Withdrawn"], bold=True, spacing=0)
    body(s, ["The external base rate argument, the fifth catalog line, the external era penalty read as an "
             "era effect, thresholds from a few dozen labels, and an AP gap confined to high recall.",
             "Twelve predictions come off the tally as tests, and the lookup's residual miss rate is about "
             "0.5 percent internally and 1 to 2 percent externally, not one replicated figure."],
         top=1.8, height=2.4, spacing=8)
    text(s, 0.72, 4.3, 11.9, 0.5, ["Handed over"], bold=True, spacing=0)
    body(s, ["Three catalog lines with measured MIC support: drop blaHERA from AXO, drop aph from GEN, add "
             "ant to GEN with a warning that it holds in one serovar and fails internally. Drop gyrA from CIP "
             "only for a resistant target.",
             "Sixteen named genomes for the strain archive, with region, BioSample and run, and one question "
             "that covers both the testing step and the revival for sequencing."],
         top=4.75, height=2.3, spacing=8)


ORDER = [title, audit, baserate, cip, ag, readings, blind, am, an, ao, ap, conclusion]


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
