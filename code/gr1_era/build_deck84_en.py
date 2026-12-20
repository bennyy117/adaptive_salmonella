"""Deck 84, English: the twenty fourth night, rounds DO to DT (11/12/2026).

Moi con so chep tu part_do, part_dp, part_dq, part_dr, part_ds, part_dt console.

  python code/gr1_era/build_deck84_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/84_same_genome_other_label.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["What the lookup still gets wrong", "is where the label does not repeat"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.0, 11.9, 2.3, [
        "Two genomes of the same serovar carrying exactly the same resistance alleles disagree on a label about one percent of "
        "the time, three times the technical floor. Among genomes that actually carry a gene the figure is 0.0036, the floor "
        "itself. All of the disagreement lives in the gene free group.",
        "That is exactly where the lookup fails: 81 percent of its missed cases have an identical twin with a different label. "
        "Drop those cells and the rule misses 2 of 859 resistant genomes internally instead of 38 of 921.",
        "Allele resolution changes none of it. In the group the rule misses, 42 allele columns do worse than 30 family columns "
        "and still catch 0 of 41.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["11 December 2026, twenty fourth night"])


def do_slide(prs):
    s = blank(prs, "Same genotype, different label, about one percent")
    table(s, [
        ["Pairs of identical serovar and allele set", "All genomes", "Only genomes carrying a gene"],
        ["External cohort", "0.00987", "0.00357"],
        ["Internal cohort", "0.01021", "0.00354"],
        ["Technical floor, round AZ", "0.0033", ""],
    ], top=1.45, first_col=6.4, row_h=0.47)
    body(s, ["Round AZ measured a floor of 0.0033 from 131 BioSamples that carry two keys and one assembly. That floor only sees "
             "disagreement introduced after sampling. Pairing every genome with every other of the same serovar and the same "
             "exact allele set gives about one percent, three times as much. DO1 and DO2 held.",
             "DO3 failed, and failed usefully. I expected dropping the gene free group to raise the rate; it lowers it to 0.0036, "
             "the technical floor. Among genomes that carry a resistance gene, identical genotype means identical label. Every "
             "bit of the excess sits in genomes that carry nothing."], top=4.0, height=2.6)


def dp_slide(prs):
    s = blank(prs, "The rule fails exactly there")
    table(s, [
        ["External cohort, seven drugs", "Missed with a discordant twin", "Missed without", "Odds ratio"],
        ["All genomes", "44", "10", "16.1"],
        ["Only genomes carrying a gene", "19", "10", "28.6"],
        ["Background discordance of that group", "", "", "0.0036"],
    ], top=1.45, first_col=6.0, row_h=0.47)
    body(s, ["All four DP predictions held. I have to record a limitation of my own design: for the gene free group, having a "
             "discordant twin is nearly a restatement of being missed by the rule, so the test as preregistered is close to "
             "tautological. The restricted row is the one with content, and it is still strong: 19 of 29 missed cases have an "
             "identical twin labelled differently, while the group's background discordance is 0.0036."], top=4.2, height=2.2)


def dt_slide(prs):
    s = blank(prs, "Filter those cells and the rule barely errs")
    table(s, [
        ["Seven drugs", "Cells", "Resistant", "Missed", "False alarms", "Miss rate"],
        ["Internal, before", "8078", "921", "38", "11", "0.0413"],
        ["Internal, after", "1638", "859", "2", "5", "0.0023"],
        ["External, before", "12071", "2143", "54", "48", "0.0252"],
        ["External, after", "9453", "2021", "10", "40", "0.0049"],
    ], top=1.45, first_col=4.4, row_h=0.47)
    body(s, ["All four DT predictions held. Removing cells whose label is contradicted by an identical genome keeps 93 percent of "
             "the internal resistant cases and takes the rule from 38 misses to 2. On the internal test set at the calling "
             "budget, the rule and the gene family model both go from 5 misses to zero.",
             "This is selection on the label, so the filtered figure is not a population error rate; it is the error rate among "
             "cells whose label reproduces. That is the honest way to read it, and it bounds how much biology is left to find."],
         top=4.4, height=2.4)


def ds_slide(prs):
    s = blank(prs, "A usable check, for misses only")
    table(s, [
        ["External cohort", "Cells flagged", "Misses caught", "False alarms caught", "Precision"],
        ["All genomes", "0.2169", "0.8148", "0.1667", "0.0199"],
        ["Only genomes carrying a gene", "0.0644", "0.6552", "0.1667", "0.0529"],
    ], top=1.45, first_col=6.0, row_h=0.47)
    body(s, ["The flag fires when a genome shares its serovar and exact allele set with another genome labelled differently for "
             "the same drug. It needs that cell's own label, so it is a check to run after testing, not a prediction. DS1, DS2 "
             "and DS4 held; DS3 failed, it catches only a sixth of the false alarms, so it is a flag for misses and should be "
             "described that way. Internally the unrestricted flag fires on 80 percent of cells, so the version worth handing "
             "over is the restricted one: 2.85 percent of cells flagged, 3 of 5 misses caught."], top=3.9, height=2.6)


def dq_slide(prs):
    s = blank(prs, "Allele resolution does not break the ceiling")
    table(s, [
        ["Group the family rule calls susceptible", "Resistant", "30 family columns", "42 allele columns"],
        ["AMP", "11", "0.440", "0.419"],
        ["FIS", "11", "0.614", "0.500"],
        ["TET", "19", "0.428", "0.450"],
        ["Pooled ROC area", "41", "0.481", "0.455"],
        ["Caught at budget", "41", "0", "0"],
    ], top=1.45, first_col=6.0, row_h=0.45)
    body(s, ["Round O had already pushed the catalogue to the allele level back on 8 December and found exactly one mixed family, "
             "aac for gentamicin, so I did not ask that again. What was open is whether alleles help where the family rule fails. "
             "They do not: DQ1 and DQ4 held, DQ2 and DQ3 failed, and the allele matrix is slightly worse than the family matrix "
             "while still catching nothing. Open item 26 narrows: the next input is not the allele."], top=4.7, height=2.2)


def dr_slide(prs):
    s = blank(prs, "The allele node GCN is no better and less stable")
    table(s, [
        ["Mean of five drugs, internal test set", "Seed 42", "Seed 7", "Seed 2026", "Three seed band"],
        ["Gene family nodes, round CX", "0.9609", "0.9611", "0.9614", "0.0005"],
        ["Allele nodes, round DR", "0.9368", "0.9616", "0.9609", "0.0248"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["Same architecture, same splits, 30 family nodes swapped for 42 allele nodes. Two of the three seeds land exactly "
             "where the family model does; seed 42 collapses on AXO, 0.8750 against 1.0000, and drags the mean down. DR3 held and "
             "DR1, DR2 and DR4 failed. The honest reading is that the finer vocabulary adds nothing and makes the model fifty "
             "times less stable across seeds."], top=3.8, height=2.0)


def tally(prs):
    s = blank(prs, "Twenty four predictions, eight wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["DO, identical genotype, different label", "4", "DO3, DO4"],
        ["DP, where the rule fails", "4", "none"],
        ["DQ, alleles where the rule fails", "4", "DQ2, DQ3"],
        ["DR, allele node GCN", "4", "DR1, DR2, DR4"],
        ["DS, a post hoc flag", "4", "DS3"],
        ["DT, filtering the unreliable cells", "4", "none"],
    ], top=1.45, first_col=6.4, row_h=0.47)
    body(s, ["My stated confidences averaged 65.8 percent and predicted 8.2 misses; I made 8. That is the closest they have come "
             "in twenty four nights. Nights two to twenty four now stand at 397 genuine tests and 128 wrong, 61.5 percent stated "
             "against 67.8 percent passed."], top=4.9, height=1.8)


def conclusion(prs):
    s = blank(prs, "What this adds")
    body(s, ["The lookup's residual error is not biology the catalogue is missing. Four fifths of its missed cases sit on cells "
             "where an identical genome carries the opposite label, and removing those cells takes it from 38 internal misses to 2.",
             "That closes the loop with last night: there is nothing to learn where the rule fails because the label itself does "
             "not reproduce there.",
             "Allele resolution, the obvious next input, adds nothing at all, in a regression or in the GCN.",
             "What the project can hand over is a check rather than a model: flag any cell whose genome has an identical twin "
             "with a different result, retest those, and expect to recover about four fifths of the rule's apparent misses."],
         top=1.45, height=4.0)
    text(s, 0.72, 5.65, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["Which input really is the next one, since alleles are not, and AUG MIC values on the 46 external blaCARB genomes."],
         top=6.0, height=0.5, spacing=6)


ORDER = [title, do_slide, dp_slide, dt_slide, ds_slide, dq_slide, dr_slide, tally, conclusion]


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
