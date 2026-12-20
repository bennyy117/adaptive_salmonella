"""Deck 55, English: the residual that the gene lookup cannot explain (06/12/2026).

Same look as deck 53 and 54: black on white, two sizes, no dashes, no bullets.
Numbers come from results/gr1_residual_20261206/.

  python code/gr1_residual/build_deck55_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/55_residual.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["What the gene lookup cannot explain",
                                    "And it is not biology"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "A lookup table beats every model we have, so the only thing left worth modelling is the "
        "few percent it misses. This deck is about those cases, and about what sits under the breakpoint.",
        "Predictions written down before each run. Nothing downloaded, nothing retrained.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["6 December 2026"])


def overview(prs):
    s = blank(prs, "Three questions, and what the answers turned out to be")
    table(s, [
        ["Question", "What I expected", "What the data says"],
        ["Are the resistant genomes with no gene strains that lost a plasmid", "Probably not", "No. They look like ordinary susceptible strains"],
        ["Is there anything to learn below the breakpoint", "No, just batch noise", "Yes, lineage, but it buys almost nothing"],
        ["Can the external cohort get more measured labels", "Not asked before", "Yes, three to four times more"],
    ], top=1.6, first_col=4.6, row_h=0.62)
    body(s, ["Each answer forced a correction to something written earlier, including to the deck I built "
             "this afternoon. Those are on the last two slides.",
             "Code in code/gr1_residual, numbers in results/gr1_residual_20261206."], top=4.6, height=1.4)


def lineage(prs):
    s = blank(prs, "These genomes sit in susceptible lineages")
    body(s, ["11 genomes are resistant to two or more drug classes with no gene for any of them. If they had "
             "lost a mobile element, their lineage should look like that of resistant carriers."], top=1.5, height=1.0)
    table(s, [
        ["Share of genomes in each lineage cluster", "Resistant carriers", "Susceptible, no gene", "The 11 unexplained"],
        ["Cluster 90", "0.04", "0.41", "0.55"],
        ["Cluster 98", "0.02", "0.28", "0.27"],
        ["Clusters 105 and 75, where resistance lives", "0.65", "0.01", "0.09"],
    ], top=2.7, first_col=5.2, row_h=0.45)
    body(s, ["Estimated share that looks like a carrier lineage: 0.07, interval 0.00 to 0.28. Controls drawn from "
             "carriers give 1.00 and from susceptible strains give 0.00, so the test works.",
             "Among their 10 nearest neighbours there are on average 0.18 resistant genomes. Susceptible strains "
             "average 0.20, real carriers 7.83."], top=4.7, height=2.0)


def batch(prs):
    s = blank(prs, "They are one batch, sequenced years late")
    table(s, [
        ["Year collected", "Genomes", "Sequenced late", "Resistant with no gene", "Carries gene but susceptible"],
        ["2015", "217", "214", "12", "0"],
        ["2016", "237", "201", "6", "1"],
        ["2017 to 2022", "713", "1", "2", "9"],
    ], top=1.5, first_col=3.4, row_h=0.45)
    body(s, ["18 of 416 sequenced late genomes against 2 of 751 sequenced the same year, an odds ratio of 16.9. "
             "The opposite error does not follow the batch at all.",
             "They also come in runs of consecutive specimen numbers: 9 of 20 sit within two numbers of another "
             "such genome, against 1.1 expected by chance.",
             "Five of the eight adjacent pairs are different strains, so this is not one strain sequenced twice. "
             "Losing a plasmid happens per strain, not per specimen number."], top=3.6, height=2.6)


def consequence(prs):
    s = blank(prs, "The three percent floor belongs to that batch")
    table(s, [
        ["Lookup on all 1,167 genomes", "Resistant cells", "Missed", "Miss rate"],
        ["Collected 2015 and 2016", "413", "29", "0.070"],
        ["Collected 2017 to 2022", "508", "11", "0.022"],
    ], top=1.6, first_col=4.6, row_h=0.5)
    body(s, ["9 of those 11 later misses belong to just two genomes, and one of them is the mixed population the "
             "raw reads already found on 29 November.",
             "What fits: the cells that were tested and the cells that were sequenced were not the same population, "
             "in one direction, in batches, during the years when the two steps were years apart.",
             "What I cannot separate: a mixed culture, contamination at testing, and results assigned to the wrong "
             "specimen all look identical here. Settling it means going back to the stored isolates."],
         top=3.3, height=2.8)


def streptomycin(prs):
    s = blank(prs, "Streptomycin stopped being tested in 2020")
    table(s, [
        ["Internal cohort, lookup against NARMS", "Genomes", "Caught", "Missed", "False alarms", "False alarm rate"],
        ["All eight years, as reported on 29 November", "1,167", "124", "29", "38", "0.0375"],
        ["Only 2015 to 2019, the years with results", "872", "124", "29", "7", "0.0097"],
    ], top=1.6, first_col=4.6, row_h=0.5)
    body(s, ["No genome from 2020, 2021 or 2022 carries a streptomycin result, yet 31 of them carry the gene. "
             "They were counted as false alarms.",
             "So \"the rule fails in both directions internally\" is wrong: internally it only misses. And the "
             "carriage rates change, 0.77 and 0.80 become 0.98 and 0.98.",
             "The 17 genomes resistant to streptomycin alone spread evenly across years and lineages, which is "
             "what wild type strains reading near the breakpoint look like. Deck 54 said otherwise; that was too strong."],
         top=3.6, height=2.6)


def below(prs):
    s = blank(prs, "Below the breakpoint there is lineage")
    body(s, ["919 genomes carry no resistance gene at all. Within them, does the exact MIC follow the testing "
             "batch or the genome? Cross validated AUC, lineage permuted within year."], top=1.5, height=1.0)
    table(s, [
        ["Susceptible cells only", "Year alone", "Lineage alone", "Both", "Lineage adds"],
        ["CHL, 8 against 4 or less", "0.564", "0.664", "0.705", "0.141"],
        ["FOX, 4 or more against 2 or less", "0.607", "0.658", "0.718", "0.111"],
        ["AMP, 2 against 1", "0.564", "0.661", "0.685", "0.122"],
        ["FIS, 32 or more against 16", "0.752", "0.558", "0.775", "0.023"],
    ], top=2.7, first_col=4.4, row_h=0.45)
    body(s, ["Cluster 98 reads CHL at 8 in 82 percent of its genomes, cluster 90 in 42 percent, and it is higher "
             "in all eight years. Cluster 84 reads FOX high in 90 percent. FIS is the opposite, almost pure batch.",
             "But it is worth almost nothing: predicting the exact dilution from gene combination gives 0.814, "
             "adding year 0.826, adding lineage 0.830, and essential agreement does not move at all."],
         top=4.9, height=1.9)


def labels(prs):
    s = blank(prs, "19,210 measured MICs nobody had used")
    body(s, ["On 29 November we kept only lab records carrying the words resistant or susceptible. The rest are "
             "broth dilution MICs with the phenotype field left blank, including every Saintpaul genome."],
         top=1.5, height=1.0)
    table(s, [
        ["Genomes with a measured label", "29 November", "Adding the MICs", "Times more"],
        ["AMP", "826", "2,275", "2.8"],
        ["CHL", "823", "2,253", "2.7"],
        ["AXO", "505", "1,954", "3.9"],
        ["FIS", "423", "1,761", "4.2"],
        ["Saintpaul, any drug", "0", "350", ""],
    ], top=2.5, first_col=4.4, row_h=0.42)
    body(s, ["Classes come from CLSI breakpoints checked against the 2,613 records that carry both a MIC and a "
             "phenotype; where a cell has both, the two agree 100 percent. AUG and CIP failed that check and keep "
             "their old labels.",
             "Machine only cells fall from 75.9 percent to 33.2 percent. On the 1,510 newly labelled resistant "
             "cells the lookup misses 2.2 percent and raises false alarms in 0.75 percent, no worse than before."],
         top=5.25, height=1.9)


def curve(prs):
    s = blank(prs, "The 18 November curve, measurable again")
    table(s, [
        ["Training genomes", "175", "350", "700", "1,215", "1,626"],
        ["Average precision", "0.951", "0.950", "0.951", "0.952", "0.954"],
        ["Miss rate", "0.211", "0.118", "0.065", "0.062", "0.060"],
    ], top=1.6, first_col=3.6, row_h=0.45)
    body(s, ["Same code as 18 November, unchanged, on the unified annotation and 34 eligible cells.",
             "Ranking is flat from 175 genomes on, so the saturation claim is measurable again. Missing resistant "
             "cases is not flat: it needs about 700 genomes, then stops improving.",
             "So \"175 genomes is enough\" holds for ranking and fails for the clinical number, which is the one "
             "that matters. And the untrained lookup misses 0.030 against 0.060 for the model at every size."],
         top=3.3, height=2.8)


def corrections(prs):
    s = blank(prs, "Corrections to what I wrote earlier today")
    table(s, [
        ["Where", "What it said", "What it should say"],
        ["Deck 54, slide 10", "1,451 external genomes, three level accuracy 0.933", "1,615 genomes, 0.929. Genome keys were read as floating point numbers"],
        ["Deck 54, slide 7", "The missed streptomycin cases are not wild type at 32", "Not shown. 17 of 29 look exactly like wild type near the breakpoint"],
        ["Deck 54, slide 12", "A lookup beats every model we have built", "True, and already shown on 17 and 21 November. What is new is the five drug sweep"],
        ["29 November, section 3", "Streptomycin: 38 false alarms", "7, once the years without testing are dropped"],
        ["29 November, section 1", "Saintpaul has no lab labels", "It has 4,614 broth dilution MICs with no phenotype written"],
    ], top=1.5, first_col=2.6, row_h=0.70)
    body(s, ["The correction lines are already in the old files, and the long version is in "
             "results/gr1_residual_20261206."], top=5.9, height=0.8)


def next_steps(prs):
    s = blank(prs, "Where this leaves us")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Settled"], bold=True, spacing=0)
    body(s, ["The unexplained resistant genomes are a sample handling problem in the 2015 and 2016 batch, not "
             "unknown biology, and the three percent floor is that batch.",
             "Under the breakpoint the MIC does follow the lineage, but it buys 1.6 points of exact dilution "
             "and nothing in essential agreement.",
             "The external cohort has three to four times more measured labels than we thought, Saintpaul included."],
         top=1.9, height=2.2, spacing=10)
    text(s, 0.72, 4.2, 11.9, 0.5, ["Next"], bold=True, spacing=0)
    body(s, ["Ask whoever holds the cohort whether the 2015 and 2016 isolates were regrown before sequencing, and "
             "whether consecutive specimen numbers share a plate. That one question closes this.",
             "Redo every internal streptomycin number on 2015 to 2019 only.",
             "Rerun the cross serovar work on the expanded labels, where Saintpaul finally has measured results."],
         top=4.7, height=2.0, spacing=10)


ORDER = [title, overview, lineage, batch, consequence, streptomycin, below, labels, curve, corrections, next_steps]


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
