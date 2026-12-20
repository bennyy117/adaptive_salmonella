"""Deck 79, English: the twentieth night, rounds CF, CL, CN, CO, CJ, CK and the GCN correction (08/12/2026).

Moi con so chep tu part_cf_cl_console.txt, part_cn_console.txt, part_co_console.txt, part_cj_console.txt, part_ck_console.txt,
results/gr1_gcn/readout_20261114/collapse_measurements.json va test_evaluation.csv.

  python code/gr1_era/build_deck79_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/79_repair.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The GR1 GCN was broken, and", "what it lacked was the genes"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "A November experiment had already found the published model's output collapsed. Tonight, given the resistance gene "
        "families as nodes, it matched the gene lookup, and so did a plain regression on the same families.",
        "Also tonight: four of my rounds had answers on disk, and the lookup's deployment lead over the family model is noise.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, twentieth night"])


def collapse(prs):
    s = blank(prs, "The published GCN had a collapsed output")
    table(s, [
        ["Published GR1 GCN, November measurements", "Dead head units of 64", "Highest probability, whole cohort"],
        ["AMP", "41", "0.5234"],
        ["AUG", "36", "0.5010"],
        ["AXO", "39", "0.0732"],
        ["CHL", "38", "0.4344"],
        ["FOX", "39", "0.1522"],
    ], top=1.45, first_col=5.0, row_h=0.46)
    body(s, ["For three drugs no genome, not even a training genome, could be called resistant. A November experiment in this "
             "project found this, and adding one normalisation step after pooling lifted the test ROC area from 0.758 to 0.897. I "
             "never read that folder in five nights of writing about the GCN, so everything I said about it describes this broken "
             "model. BW1 to BW4 had answers on disk and no longer count as tests."], top=4.45, height=2.4)


def rediscover(prs):
    s = blank(prs, "Four of my rounds had answers already on disk")
    table(s, [
        ["Round", "Already on disk", "Since", "What changes"],
        ["CC", "blaCARB rule for AUG, 64 of 68 intermediates", "6 Dec", "post hoc part not new"],
        ["CI", "external intermediates carry blaTEM, Saintpaul", "6 Dec", "post hoc part not new"],
        ["CE", "streptomycin false alarms are a breakpoint issue", "29 Nov", "CE2 not a test"],
        ["CR", "an allele lookup beats the regression GCN on MIC", "6 Dec", "CR1, CR2 not tests"],
    ], top=1.45, first_col=1.4, row_h=0.5)
    body(s, ["A sweep of every folder my summaries never cite found these, and none overturns a standing claim. One more thing "
             "for you: the presentation script, slide 9, says about 50 samples fix the threshold. That held for FIS only, under "
             "the old sul annotation; on AXO it hurt, so the sentence should be narrowed."], top=4.6, height=2.1)


def cn_table(prs):
    s = blank(prs, "Repaired, the GR1 GCN ranks correctly inside a lineage")
    table(s, [
        ["ROC area within lineage clusters, test set", "Published", "Normalised readout"],
        ["AMP", "0.461", "0.763"],
        ["AUG", "0.249", "0.500"],
        ["AXO", "0.376", "0.556"],
        ["CHL", "0.419", "0.727"],
        ["FOX", "0.408", "0.612"],
        ["Five drugs pooled", "0.397", "0.661"],
        ["Score variance explained by lineage", "0.604", "0.925"],
    ], top=1.45, first_col=6.4, row_h=0.42)
    body(s, ["CN1 held: the backwards ranking belonged to the collapsed model. CN2 failed the other way: lineage explains more of "
             "the repaired model's scores, not less. Its scores still mostly track lineage, but the small part left inside a lineage "
             "now points the right way."], top=5.0, height=1.7)


def cfcl(prs):
    s = blank(prs, "Gene families, not node identity, close the gap")
    table(s, [
        ["Test set, 234 genomes per drug", "ROC area", "Within lineage", "Missed at rule's budget, of 103"],
        ["Published GR1 GCN", "0.758", "0.397", "59"],
        ["Normalised readout, November", "0.897", "0.661", "36"],
        ["CF, node identity", "0.866", "0.535", "36"],
        ["CL, identity and gene families", "0.969", "0.918", "5"],
        ["Gene lookup", "", "", "5"],
    ], top=1.45, first_col=4.8, row_h=0.46)
    body(s, ["CF1, CF2 and CF4 held and CF3 failed: identity lifts the published run by 0.108 but trails the November "
             "normalisation by 0.031, and its AXO model still calls nobody resistant. All three CL predictions held: with the "
             "families as nodes the GCN misses exactly as many resistant genomes as the lookup."], top=4.45, height=2.2)


def co_table(prs):
    s = blank(prs, "A plain regression on the same families does as well")
    table(s, [
        ["ROC area, test set", "CL", "L1, 30 families", "L1, families and proteins"],
        ["AMP", "0.987", "0.974", "0.975"],
        ["AUG", "0.968", "0.980", "0.977"],
        ["AXO", "1.000", "1.000", "1.000"],
        ["CHL", "0.947", "0.911", "0.917"],
        ["FOX", "0.944", "0.961", "0.941"],
        ["Mean", "0.969", "0.965", "0.962"],
    ], top=1.45, first_col=4.4, row_h=0.42)
    body(s, ["All three CO predictions held. What the GCN gained came from the information, not the graph: once it sees the "
             "resistance families, a linear model on the same 30 columns ranks about as well, and adding which proteins are "
             "present adds nothing. November's work had already shown the STRING edges carry no measurable signal."],
         top=4.6, height=2.0)


def cr_table(prs):
    s = blank(prs, "The lookup predicts MIC better than the GCN")
    table(s, [
        ["Test set, mg/L", "RMSE, GCN", "RMSE, lookup", "R squared, GCN", "R squared, lookup"],
        ["AMP", "9.44", "2.87", "0.34", "0.94"],
        ["AUG", "6.31", "4.09", "0.40", "0.75"],
        ["AXO", "3.96", "2.26", "0.23", "0.75"],
        ["CHL", "6.09", "3.23", "0.39", "0.83"],
        ["FOX", "5.68", "1.82", "0.28", "0.93"],
    ], top=1.45, first_col=3.6, row_h=0.44)
    body(s, ["The lookup predicts two numbers per drug: the training MIC of genomes it calls resistant, and of those it does not. "
             "It wins on all five drugs for both error measures, but the project had shown this on 6 December, so CR1 and CR2 do not count as tests. CR3 failed: the regression GCN's "
             "predictions are not squeezed the way the classifier's were, it is simply weak. The lookup also profits from the "
             "censored ceiling, since most resistant MICs sit at the top of the panel."], top=4.3, height=2.4)


def cw_slide(prs):
    s = blank(prs, "Where CL and the lookup disagree, it is AUG")
    table(s, [
        ["Test cells where CL and the lookup differ", "Cells", "CL right"],
        ["GCN labels, intermediate counted as resistant", "15", "13"],
        ["Project labels, intermediate dropped", "3", "1"],
    ], top=1.45, first_col=6.8, row_h=0.5)
    body(s, ["Of 1,170 test cells the two differ on 15, and 14 of those are AUG. Under the GCN's labels CL is right on 13, all AUG "
             "intermediates carrying blaCARB, the line the catalog leaves out on purpose, so CW1 held. Under project labels only "
             "three disagreements remain and the lookup is right on two, short of my 70 percent, so CW2 failed on three cells. CQ1 "
             "drops out as a test: the saved predictions already showed its answer."], top=3.35, height=2.7)


def cs_slide(prs):
    s = blank(prs, "The repaired GCN misses resistance off its lineage")
    table(s, [
        ["Resistant test genomes, at the rule's budget", "Genomes", "Median lineage resistance rate"],
        ["Missed by the normalised readout", "35", "0.040"],
        ["Caught by the normalised readout", "68", "0.598"],
    ], top=1.45, first_col=6.4, row_h=0.5)
    body(s, ["At the rule's calling budget the lookup misses 5 of 103 resistant genomes and the normalised GCN misses 36. Its "
             "misses sit in lineages that were almost all susceptible in training, 19 of them below 0.05, and the gap is far "
             "beyond chance, so CS1 held. A genome that picked up a resistance gene in a susceptible lineage is exactly what a "
             "lineage reader cannot see and a gene lookup cannot miss."], top=3.35, height=2.6)


def cu_table(prs):
    s = blank(prs, "The lookup's lead over the family model is noise")
    table(s, [
        ["Deployed 2017 to 2022, 713 genomes", "Missed", "False alarms", "Extra errors, 95 percent interval"],
        ["Gene lookup", "9", "7", ""],
        ["L1 on the 30 gene families", "16", "6", "6, from minus 1 to 15"],
        ["L1 on the accessory matrix", "64", "30", "78, from 52 to 107"],
    ], top=1.45, first_col=4.6, row_h=0.5)
    body(s, ["I refitted the year by year deployment, saved every prediction and bootstrapped over genomes. Both predictions "
             "held, though CU2 was settled by the known totals and does not count as a test: the family model's deficit sits inside "
             "the noise, the accessory model's does not. So in deployment the "
             "lookup ties the best learned model and clearly beats the accessory one; it still needs no training and does "
             "not drift."], top=3.75, height=2.4)


def cj_slide(prs):
    s = blank(prs, "Partial gene calls rarely mislead the rule")
    table(s, [
        ["Rule calls with a label, both cohorts", "Calls", "False alarms"],
        ["At least one complete call", "3,410", "125"],
        ["Only genes broken at a contig end", "32", "2"],
        ["Only genes cut inside a contig", "4", "3"],
    ], top=1.45, first_col=6.4, row_h=0.5)
    body(s, ["I predicted at most three false alarms among the 36 partial only calls and there were five, so CJ1 failed. Split by "
             "the kind of cut, which I did only after seeing the result, genes broken by the assembly behave like complete ones, "
             "while three of four genes truncated inside a contig, two sul2 and one tet(B), were false alarms. Four cells are a "
             "lead, not a finding. The branch I had preregistered, dropping every partial only call, would remove 5 false alarms but "
             "add 31 misses, so I do not propose it."], top=3.75, height=2.8)


def ck_years(prs):
    s = blank(prs, "Year by year, the alarm mostly rings at the right model")
    table(s, [
        ["Deployment year", "Genomes", "Ratio, failing model", "Ratio, healthy model"],
        ["2017", "118", "1.62", "1.39"],
        ["2018", "165", "1.63", "0.99"],
        ["2019", "135", "1.33", "0.30"],
        ["2020", "144", "1.32", "0.28"],
        ["2021", "102", "1.86", "2.81"],
        ["2022", "49", "2.87", "0.84"],
    ], top=1.45, first_col=4.4, row_h=0.42)
    body(s, ["At a ratio of 1.5 the alarm rings for the failing model in four of six years and for the healthy one once, in 2021, "
             "on seven disagreements. Both predictions held."], top=4.75, height=1.5)


def ck_size(prs):
    s = blank(prs, "A reliable alarm needs many hundreds of genomes")
    table(s, [
        ["Fresh batch of genomes", "Ratio rule, failing", "Ratio rule, healthy", "Fisher test, failing", "Fisher test, healthy"],
        ["100", "0.557", "0.287", "0.456", "0.068"],
        ["400", "0.660", "0.165", "0.735", "0.041"],
        ["800", "0.736", "0.097", "0.902", "0.030"],
        ["1,500", "0.804", "0.038", "0.986", "0.004"],
    ], top=1.45, first_col=3.4, row_h=0.46)
    body(s, ["CK3 failed on both halves at a hundred genomes. My first draft said four hundred genomes suffice; an independent "
             "review showed I had drawn without replacement from the same 713 genomes, which inflates the hit rate. Drawing fresh "
             "batches instead, which I did afterwards, the preregistered ratio rule needs about 1,500 genomes to catch the failing "
             "model 0.8 of the time, and a one sided Fisher test on the counts about 800, roughly seven years of this cohort."],
         top=4.05, height=2.6)


def tally(prs):
    s = blank(prs, "Twenty nine predictions, six wrong, four not tests")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["CF, CL, CN, CO, GCN repairs", "13", "CF3, CN2", ""],
        ["CQ, CS, CW, against the lookup", "6", "CW2", "CQ1"],
        ["CR, CU, regression and deployment", "5", "CR3", "CR1, CR2, CU2"],
        ["CJ, CK, partial genes and the alarm", "5", "CJ1, CK3", ""],
        ["Rescored from earlier nights", "", "AE6", "BW1 to BW4, CE2"],
    ], top=1.45, first_col=4.8, row_h=0.46)
    body(s, ["Nights two to twenty now stand at 340 scored predictions, of which 286 are genuine tests and 90 were wrong. My stated "
             "confidence averaged 60.9 percent against 68.5 percent passed, so I still set it too low."], top=4.55, height=1.7)


def conclusion(prs):
    s = blank(prs, "What changes in the record")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Corrected tonight"], bold=True, spacing=0)
    body(s, ["My GCN claims of nights fifteen to nineteen describe a collapsed run; four rounds rediscovered results on disk; the "
             "alarm needs many hundreds of genomes."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["New tonight"], bold=True, spacing=0)
    body(s, ["With gene families as nodes the GCN matches the lookup, and so does a linear model on those families; in "
             "deployment the lookup only ties the family model."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["For the report"], bold=True, spacing=0)
    body(s, ["Call the published run collapsed, report the repaired and family versions, and compare each with the lookup at "
             "its own budget."], top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Running now"], bold=True, spacing=0)
    body(s, ["Longer training of the published model, second seeds, gene ablation, and the regression branch."],
         top=6.55, height=0.5, spacing=8)


ORDER = [title, collapse, rediscover, cn_table, cfcl, co_table, cw_slide, cs_slide, cr_table, cu_table, cj_slide, ck_years, ck_size, tally, conclusion]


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
