"""Deck 82, English: the twenty second night, rounds CX to DH (09/12/2026).

Moi con so chep tu part_cx, part_cy, part_cz, part_da, part_da2, part_db, part_dc, part_dd, part_de,
part_de_pha_loang, part_dg, part_dh console.

  python code/gr1_era/build_deck82_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/82_same_genomes.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The gene family model calls", "the same genomes as the lookup"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 3.9, 11.9, 2.4, [
        "At the lookup's own calling budget the model picks the same 98 genomes on all five drugs at seed 42 and misses the same "
        "five, so it is a reconstruction of the lookup rather than a second route to the answer.",
        "Removing all 810 protein nodes costs 0.008. Redrawing the split moves the same number by 0.0486. And on a second cohort "
        "the ranking transfers while the decision boundary does not: the model fails on the mechanism genes it barely saw in "
        "training, 22 genomes carrying blaHERA and 21 carrying blaCTX M, families present in one and two training genomes.",
        "Train it instead on a cohort that carries those families and AMP comes back to 12 misses against the lookup's 11, so "
        "what failed was the training data and not the architecture.",
    ])
    text(s, 0.72, 6.6, 11.9, 0.4, ["9 December 2026, twenty second night"])


def cy_slide(prs):
    s = blank(prs, "Genome for genome, the model is the lookup")
    table(s, [
        ["At the lookup's budget, five drugs pooled", "Overlap with the lookup's calls", "Model misses", "Union misses"],
        ["Published GR1 GCN", "44 of 98", "59", "5"],
        ["Node identity, no gene families", "66 of 98", "36", "4"],
        ["Identity plus gene families", "98 of 98", "5", "5"],
        ["Gene family nodes only", "98 of 98", "5", "5"],
        ["The lookup itself", "98 of 98", "5", ""],
    ], top=1.45, first_col=6.0, row_h=0.47)
    body(s, ["The lookup misses 5 of 103 resistant test genomes. The two models that are given the gene families miss the same "
             "five, and no genome is called by one side alone, so CY2 and CY4 failed: I had predicted the two miss sets would "
             "differ. This is a real separation and not a tie breaking artefact: in all ten model by drug cells the lowest score "
             "among catalogue carriers sits above the highest score among the rest, the narrowest gap being 0.0428. Across eight "
             "model by seed runs the overlap stays between 96 and 98 of 98, so the honest claim is a reconstruction to within a "
             "genome or two. The only "
             "complementarity in four models is the identity model, which catches one AUG genome the lookup misses, at a cost of "
             "32 extra calls."], top=4.7, height=2.1)


def cx_table(prs):
    s = blank(prs, "Deleting every protein node costs eight thousandths")
    table(s, [
        ["Test ROC area", "No gene families", "With protein nodes", "Gene families only"],
        ["AMP", "0.886", "0.987", "0.976"],
        ["AUG", "0.851", "0.968", "0.980"],
        ["AXO", "0.919", "1.000", "1.000"],
        ["CHL", "0.890", "0.947", "0.878"],
        ["FOX", "0.786", "0.944", "0.970"],
        ["Mean", "0.866", "0.969", "0.961"],
        ["Within a k150 lineage", "0.535", "0.918", "0.896"],
    ], top=1.45, first_col=3.6, row_h=0.40)
    body(s, ["Reading the code showed the gene family nodes carry a self loop only, so they never touch the protein graph. "
             "Deleting all 810 protein nodes and every STRING edge leaves 0.961, and at the lookup's budget still misses 5 of 103. "
             "CX4 failed: I expected the deletion to help, because mean pooling dilutes the only informative signal. The three "
             "seed band of this model is 0.0005, against 0.007 for the full one. Throughout this deck ROC areas use the paper's labels, "
             "which fold intermediate into resistant on AUG, CHL and FOX, while every budget and miss count uses the project's labels, "
             "as on earlier nights."], top=4.9, height=2.1)


def df_table(prs):
    s = blank(prs, "The protein nodes gain changes sign with the split")
    table(s, [
        ["Mean of five drugs", "With protein nodes", "Gene families only", "Gain"],
        ["Published split", "0.9691", "0.9609", "plus 0.0083"],
        ["Split 2026093", "0.9579", "0.9336", "plus 0.0243"],
        ["Split 2026094", "0.9756", "0.9822", "minus 0.0066"],
    ], top=1.45, first_col=5.2, row_h=0.47)
    body(s, ["Running the full model again on two of round DC's fresh splits settles the question the 0.008 of round CX left "
             "open. All four predictions held, DF4 among them: on the second split the model without any protein node is the "
             "better of the two. So the 810 protein nodes and every STRING edge sit inside the noise of which genomes land in "
             "the test set, and the report has to say that rather than crediting them with a gain. The two splits were chosen "
             "by CX's own result, worst and best, so this is a bound check and not a confidence interval."], top=4.2, height=2.4)


def cz_table(prs):
    s = blank(prs, "About four hundred labelled genomes buy the tie")
    table(s, [
        ["Training genomes", "50", "100", "200", "400", "816"],
        ["Mean of five drugs, three seeds", "0.692", "0.946", "0.933", "0.957", "0.961"],
        ["AMP", "0.928", "0.976", "0.954", "0.976", "0.975"],
        ["AUG", "0.518", "0.973", "0.979", "0.980", "0.981"],
        ["AXO", "0.608", "0.936", "0.895", "0.979", "1.000"],
        ["CHL", "0.736", "0.896", "0.888", "0.883", "0.880"],
        ["FOX", "0.669", "0.948", "0.947", "0.969", "0.970"],
    ], top=1.45, first_col=4.0, row_h=0.40)
    body(s, ["Only the training split was cut; validation and test stayed whole. The lookup needs no labels at all. CZ4 and CZ5 "
             "failed: the curve is not monotone, 100 genomes beating 200, and the smallest size within 0.01 of the full run is 400, "
             "not the 200 I predicted. Measured instead by misses at the lookup's budget, three seed means run 30.0, 11.0, 13.0, "
             "7.7 and 5.7 against the lookup's 5, so four hundred genomes buy the ROC area while the miss count never quite "
             "catches up."], top=4.9, height=2.0)


def dc_table(prs):
    s = blank(prs, "The split band dwarfs the seed band")
    table(s, [
        ["Test ROC area", "Published split", "2026090", "2026091", "2026092", "2026093", "2026094"],
        ["AMP", "0.976", "0.951", "0.974", "0.972", "0.965", "0.963"],
        ["AUG", "0.980", "0.998", "0.949", "0.999", "0.962", "0.999"],
        ["AXO", "1.000", "1.000", "0.999", "1.000", "0.869", "1.000"],
        ["CHL", "0.878", "0.920", "0.960", "0.880", "0.909", "0.981"],
        ["FOX", "0.970", "0.969", "0.833", "0.938", "0.963", "0.969"],
        ["Mean", "0.961", "0.967", "0.943", "0.958", "0.934", "0.982"],
    ], top=1.45, first_col=2.6, row_h=0.40)
    body(s, ["Five fresh splits, same sizes, stratified by label, model seed held at 42. The band across them is 0.0486 against "
             "0.0005 across three seeds, the worst drug cell moves 0.1372, and the published split is not the best of the six. "
             "Every GCN number in the report needs a split band, not a seed band."], top=4.9, height=1.7)


def da_table(prs):
    s = blank(prs, "On a second cohort the ranking transfers, the cut does not")
    table(s, [
        ["2518 genomes, eight serovars", "Labelled", "Resistant", "ROC area", "Internal", "Lookup misses", "Model misses"],
        ["AMP", "2121", "526", "0.956", "0.976", "11", "60.0"],
        ["AUG", "428", "53", "1.000", "0.980", "1", "1.0"],
        ["AXO", "1807", "177", "0.984", "1.000", "8", "19.0"],
        ["CHL", "2099", "99", "0.986", "0.878", "2", "6.0"],
        ["FOX", "1797", "159", "0.992", "0.970", "2", "2.0"],
        ["Pooled", "", "1014", "0.983", "0.961", "24", "88.0"],
    ], top=1.45, first_col=3.2, row_h=0.40)
    body(s, ["DA4 failed: the external ROC area is higher than the internal one, not lower. But at the lookup's budget the lookup "
             "misses 24 and the model 88, and the gap is almost all AMP. Across serovars the model's ROC area spans 0.413. My first "
             "pass took the catalogue from the external labels themselves, which flatters the rule; with a catalogue revised on the "
             "internal cohort the model misses 85.0 and the rule's false alarms rise from 26 to 49, so the reading is unchanged."],
         top=4.9, height=2.0)


def cy_ngoai(prs):
    s = blank(prs, "Where the identity breaks on the second cohort")
    table(s, [
        ["At the lookup's budget, 1016 calls", "Overlap", "Calls spent on genomes carrying nothing", "Model misses"],
        ["Mean readout, internal test set", "98 of 98", "0", "5"],
        ["Mean readout, external cohort", "947 of 1016", "69", "88"],
        ["Sum readout, external cohort", "902 of 1016", "114", "135"],
    ], top=1.45, first_col=6.0, row_h=0.47)
    body(s, ["The failure has a shape. The model does not misrank genomes inside the carrier group; it spends 69 of its calls on "
             "genomes that carry no catalogue family at all, and exactly 69 carriers are pushed out of the budget. 51 of those 69 "
             "are AMP. Summing instead of averaging doubles the waste to 114."], top=4.2, height=1.9)


def de_slide(prs):
    s = blank(prs, "A correlation that looks damning and is not")
    table(s, [
        ["Resistant external genomes", "Families per genome", "Spearman, families against score", "Within serovar"],
        ["AMP", "4.08", "minus 0.673", "7 of 7 negative"],
        ["AUG", "4.74", "minus 0.954", "1 of 1 negative"],
        ["AXO", "4.44", "minus 0.748", "4 of 4 negative"],
        ["CHL", "6.59", "minus 0.748", "2 of 2 negative"],
        ["FOX", "4.34", "minus 0.595", "4 of 4 negative"],
    ], top=1.45, first_col=4.6, row_h=0.44)
    body(s, ["Carrying more resistance genes lowers the score, every p value rounds to zero, and all 18 serovar by drug cells with "
             "at least 15 resistant genomes are negative, median minus 0.785. I first read this as the mean readout dividing by "
             "the node count, and that reading is wrong. Holding one mechanism family fixed and adding up to 29 families from "
             "outside the drug's catalogue barely moves the score: AMP goes from 1.0000 to 0.9977 at 24 families, AXO to 0.9968 at "
             "27. The correlation lives inside the saturated band from 0.95 to 1.00, where it changes no decision. DE1 and DE4 "
             "failed, and the follow up I wrote in the same night had to be corrected too."], top=4.4, height=2.5)


def de_hiem(prs):
    s = blank(prs, "It fails on the mechanism genes it barely saw")
    table(s, [
        ["AMP, 515 resistant external genomes carrying a catalogue family", "Genomes", "Training genomes with that family"],
        ["Scored below 0.5: blaHERA", "22", "1"],
        ["Scored below 0.5: blaCTX M", "21", "2"],
        ["Scored below 0.5: blaTEM", "6", "33"],
        ["Scored at or above 0.5: blaTEM", "328", "33"],
        ["Scored at or above 0.5: blaCMY", "164", "45"],
    ], top=1.45, first_col=7.0, row_h=0.47)
    body(s, ["This is the mechanism behind the lost decision boundary. 43 of those 44 low scoring genomes carry blaHERA or "
             "blaCTX M, and of the 47 resistant genomes that carry either, 43 score below 0.5. CHL repeats it on a smaller scale: "
             "the four low scorers carry cmlA and cat, seen in 3 and 5 training genomes, while the 90 high scorers carry floR, "
             "seen in 77. A lookup has no notion of a rare gene, which is why it catches all of them. The account is strong but "
             "not universal: on AXO all eight resistant genomes carrying a rare catalogue family are called correctly, and that "
             "drug's 19 misses come instead from non carriers taking budget slots. My preregistered DE4 said exactly this and I "
             "measured it over every family the genome carried, where tet and sul drown the signal."], top=4.7, height=2.5)


def di_slide(prs):
    s = blank(prs, "Give it a cohort that carries them and AMP is repaired")
    table(s, [
        ["Leave one serovar out on the external cohort", "Resistant", "Lookup misses", "Model misses", "Trained internally"],
        ["AMP, eight held out serovars", "526", "11", "12.0", "60.0"],
        ["CHL, eight held out serovars", "99", "2", "26.0", "6.0"],
        ["Pooled", "625", "13", "38.0", "66.0"],
    ], top=1.45, first_col=6.4, row_h=0.47)
    body(s, ["Training on seven serovars of the external cohort, which does carry blaHERA and blaCTX M, drops AMP from 60 misses "
             "to 12 against the lookup's 11, and the rare family carriers scoring below 0.5 fall from 43 to 14. That is a direct "
             "confirmation of the rarity account, and DI1, DI2 and DI3 held. The identity of round CY comes back with it: on AMP the "
             "model misses exactly what the lookup misses in seven of the eight serovars, only Enteritidis differing, 3 against 2.",
             "CHL moves the other way, 6 misses to 26, with 19 of them Infantis, and DI4 failed on that. All 33 resistant Infantis "
             "genomes carry floR, so the lookup catches every one. But in the seven training serovars floR travels with blaCMY "
             "0.867 of the time, while in Infantis it is 0.378 and aac and aadA take its place. The model learns the cassette, "
             "not the gene. The CHL arm is thin though, 99 resistant genomes in the whole cohort and a poor F1 in every serovar, "
             "so read that as one small table."], top=4.2, height=2.8)


def dg_table(prs):
    s = blank(prs, "My own fix made it worse")
    table(s, [
        ["Gene family nodes only", "Mean readout", "Sum readout"],
        ["Internal test, mean of five", "0.961", "0.960"],
        ["External ROC area, mean of five", "0.983", "0.953"],
        ["External AMP ROC area", "0.956", "0.839"],
        ["External misses at the lookup's budget", "88.0", "134.7"],
        ["Drugs with a positive families against score correlation", "0", "2"],
    ], top=1.45, first_col=6.6, row_h=0.47)
    body(s, ["Summing instead of averaging removes the dilution signature on AMP, where the correlation goes from minus 0.673 to "
             "minus 0.051, and yet AMP's external ROC area falls by more than a tenth and the pooled misses rise from 88 to 135. "
             "DG1, DG2 and DG4 failed. The reason is the slide before last: dilution was never the disease, so a cure aimed at it "
             "could only do harm. The report should carry the defect and not this repair."], top=4.8, height=1.9)


def dh_slide(prs):
    s = blank(prs, "Unseen gene combinations explain part of the rest")
    table(s, [
        ["External resistant genomes", "Resistant", "Missed", "Miss rate"],
        ["Combination seen in training", "334", "19", "0.057"],
        ["Combination never seen", "680", "69", "0.102"],
    ], top=1.45, first_col=6.4, row_h=0.47)
    body(s, ["The 816 training genomes contain between 56 and 64 distinct gene family combinations, because 78.5 percent of them "
             "carry nothing. 78.4 percent of the missed external genomes carry a combination that never appears in training, and "
             "that group's miss rate is 1.78 times the seen group's. DH3 failed, I had predicted at least three times, and DH4 "
             "failed by four combinations. So novelty of the combination is part of the story and not all of it; the remaining "
             "mechanism is still unfound. A lookup reads one gene at a time and has no notion of an unseen combination."],
         top=3.5, height=2.6)


def dd_table(prs):
    s = blank(prs, "Probed one family at a time it names the right gene")
    table(s, [
        ["Synthetic genome carrying one family", "Top family", "Its probability", "Median outside the catalogue"],
        ["AMP", "blaCMY, then blaCARB and blaTEM", "1.000", "0.000"],
        ["AUG", "blaCMY, then blaCARB", "1.000", "0.002"],
        ["AXO", "blaCMY, then aac", "1.000", "0.000"],
        ["CHL", "floR, then cat", "1.000", "0.016"],
        ["FOX", "blaCMY, then aac", "1.000", "0.000"],
    ], top=1.45, first_col=4.4, row_h=0.44)
    body(s, ["DD3 and DD4 held on all five drugs. DD1 and DD2 failed: the learned embeddings of families that treat the same drug "
             "are not closer to each other, permutation p 0.619. I have to record that this measure was close to unaskable, "
             "because three of the five drugs have exactly one eligible catalogue family and therefore no pairs at all, so the "
             "whole test ran on four pairs. My preregistration did not foresee that. The second ranked family is informative too: "
             "aac is an aminoglycoside family, so its 1.000 on AXO and FOX is a learned travelling companion, not a mechanism."],
         top=4.4, height=2.4)


def db_slide(prs):
    s = blank(prs, "The blaCARB question needs MIC values")
    table(s, [
        ["Internal AUG, the NARMS conclusion column", "Susceptible", "Intermediate", "Resistant"],
        ["Carries blaCARB", "5", "64", "4"],
        ["Does not", "1023", "4", "67"],
    ], top=1.45, first_col=6.6, row_h=0.47)
    body(s, ["Open item 20 asked for an out of sample check of the blaCARB line into AUG. Of the 428 external genomes with an AUG "
             "label, none carries blaCARB, so DB1 failed and DB2 and DB3 became not a test under the emptiness rule I wrote in "
             "advance. blaCARB is present in 46 external genomes, 43 of them Newport, and not one of those 46 was tested for AUG.",
             "The table says why this is structural. blaCARB lives almost entirely in the intermediate band, 64 of 68 genomes. The "
             "paper's labels fold intermediate into resistant, which is what made blaCARB look like an AUG resistance gene. The "
             "external labels drop intermediate, so they delete exactly the niche. The item needs AUG MIC values on those 46 "
             "genomes, not more S and R labels.",
             "One clean number from the same 428 genomes: carrying any beta lactamase family, 53 of 89 are resistant; carrying "
             "none, 0 of 339."], top=3.4, height=3.3)


def tally(prs):
    s = blank(prs, "Fifty four predictions, seventeen wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["CX, delete the protein nodes", "6", "CX4"],
        ["CY, the same genomes", "5", "CY2, CY4"],
        ["DF, the protein nodes on other splits", "4", "none"],
        ["CZ, how many labels", "5", "CZ4, CZ5"],
        ["DC, the split band", "4", "none"],
        ["DA, a second cohort", "5", "DA4"],
        ["DE, why the cut fails", "4", "DE1, DE4"],
        ["DI, train where the genes are", "4", "DI4"],
        ["DG, sum instead of mean", "5", "DG1, DG2, DG4"],
        ["DH, unseen combinations", "4", "DH3, DH4"],
        ["DD, what the embeddings learn", "4", "DD1, DD2"],
        ["DB, blaCARB into AUG", "4", "DB1, and two not a test"],
    ], top=1.15, first_col=6.4, row_h=0.36)
    body(s, ["52 genuine tests, 17 wrong, the most I have been wrong in one night and the closest my stated confidences have "
             "come: they predicted 20.8 misses against 17, a stated 59.9 percent against a pass rate of 0.673. Three things I "
             "had to correct inside the night, listed on the next slide."], top=5.95, height=1.2, spacing=8)


def conclusion(prs):
    s = blank(prs, "What the report has to say now")
    body(s, ["The gene family GCN is not a second route to the answer. At the lookup's budget it calls the same genomes and "
             "misses the same five, so it must be described as a reconstruction of the catalogue, not as a model that agrees with it.",
             "The protein graph contributes 0.008 on the published split, plus 0.0243 on one fresh split and minus 0.0066 on "
             "another, so it changes sign and cannot be claimed at all.",
             "On a second cohort the model keeps its ranking and loses its decision boundary, and the reason is rarity: it misses "
             "the mechanism genes it met once or twice in training, blaHERA and blaCTX M, while calling blaTEM and blaCMY "
             "correctly. A lookup has no notion of a rare gene.",
             "Trained instead on seven serovars of that second cohort, which carries the rare families, AMP comes back to 12 "
             "misses against the lookup's 11, so the fault is the training cohort rather than the architecture. CHL does not "
             "follow, because the model learns the cassette a gene travels in and Infantis carries floR in a different one.",
             "The model needs about four hundred labelled genomes to match the ROC area of the full run, and even at 816 its "
             "miss count at the lookup's budget does not catch up."], top=1.4, height=3.9)
    text(s, 0.72, 5.3, 11.9, 0.4, ["Corrected inside the night"], bold=True, spacing=0)
    body(s, ["Round DA fitted its catalogue on the labels it was scored against, the mean pooling story was refuted by my own "
             "synthetic genomes, and the identical call set holds at seed 42 but is one genome apart at the other two."],
         top=5.65, height=0.6, spacing=6)
    text(s, 0.72, 6.25, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["Why CHL does not follow AMP, and AUG MIC values on the 46 external blaCARB genomes."], top=6.6, height=0.35, spacing=6)


ORDER = [title, cy_slide, cx_table, df_table, cz_table, dc_table, da_table, cy_ngoai, de_slide, de_hiem, di_slide,
         dg_table, dh_slide, dd_table, db_slide, tally, conclusion]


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
