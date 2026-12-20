"""Deck 81, English: what twenty nights established (08/12/2026), one deck over every round.

Moi con so chep tu console cua tung dot (xem NGUON["81"] trong soat_so_deck.py) va tu results/SO_CAI_KET_LUAN_VI.md.

  python code/gr1_era/build_deck81_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/81_twenty_nights.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["What twenty two nights", "of checking established"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "A gene lookup ties or beats every learned model under the project's labels, the paper's labels flip one drug, and the "
        "published GR1 GCN was a broken run that, once repaired, mostly reads lineage until it is given the genes.",
        "Every claim here survived a preregistered test, an independent recomputation, or both; the ones that did not are listed too.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["9 December 2026"])


def read_first(prs):
    s = blank(prs, "Three things to read before any number")
    body(s, ["Which labels. The project's labels count resistant against the rest and drop intermediate. The paper's labels "
             "fold intermediate into resistant for AUG, CHL and FOX. The central claim changes with this choice on one drug.",
             "Which range. The public NARMS MICs are cut at the top of the panel for five of the seven internal drugs, so any "
             "question about how far a genome sits from the breakpoint cannot be asked on the internal cohort.",
             "Which source. On the external cohort, labels written as lab text carry about twice the rule's errors of labels "
             "built from an MIC: a false alarm rate of 0.0563 against 0.0292."], top=1.5, height=5.2)


def lookup(prs):
    s = blank(prs, "In deployment the lookup ties the family model")
    table(s, [
        ["Deployed year by year, 2017 to 2022, 508 resistant", "Missed", "False alarms"],
        ["Gene lookup", "9", "7"],
        ["L1 on the 30 gene families", "16", "6"],
        ["L1 on accessory plus families", "23", "9"],
        ["L1 on the accessory matrix", "64", "30"],
        ["L2 on the accessory matrix", "84", "51"],
    ], top=1.45, first_col=7.4, row_h=0.47)
    body(s, ["Each model was retrained every year on all earlier years and tested on the next, project labels. Bootstrapping "
             "over genomes, the family model's six extra errors sit inside the noise, from minus 1 to 15, while the accessory "
             "model's 78 extra errors do not. On the external cohort the lookup also wins in both eras and with each serovar left out."],
         top=4.6, height=1.9)


def paper_labels(prs):
    s = blank(prs, "Under the paper's labels, one drug flips in both cohorts")
    table(s, [
        ["Total errors, intermediate counted as resistant", "Gene lookup", "Family model"],
        ["Internal, five drugs", "106", "49"],
        ["External, nine drugs", "302", "251"],
        ["AUG misses, internal, of 139", "73", "5"],
        ["AUG misses, external, of 270", "108", "53"],
    ], top=1.45, first_col=6.6, row_h=0.5)
    body(s, ["The intermediate AUG genomes carry a beta lactamase that clavulanate can partly hold back: blaCARB in 64 of 68 "
             "internal cases, blaTEM in 93 of the 108 external misses, mostly Saintpaul. Adding blaCARB to the AUG line puts the "
             "lookup back on top internally, 43 errors; the project had found that on 6 December, I rediscovered it, and no unused cohort is left to test it."],
         top=4.25, height=2.3)


def catalog(prs):
    s = blank(prs, "The gene catalog can be derived by machine")
    body(s, ["Reading the Subclass column of the NCBI reference catalog at allele level reproduces all five lines I had fixed by "
             "hand, and it works on seven drugs never used to fix it. Version two adds spectinomycin with no misses and no false "
             "alarms, and tightens the macrolide line.",
             "Streptomycin looked like the catalog's weakest drug, but 50 of its 56 false alarms come from lab text labels, and 18 "
             "of the 24 with a recorded MIC sit at 32, right at the threshold. That is a labelling question, not a catalog one.",
             "Nine alleles have no usable Subclass, among them oqxA, oqxB and two catB variants, so a machine catalog still needs "
             "a short hand written list beside it."], top=1.5, height=5.2)


def models_fail(prs):
    s = blank(prs, "Learned models fail across time in two different ways")
    table(s, [
        ["Ranking penalty at equal cuts", "Value"],
        ["L2 on accessory, tested on the old era", "0.0295"],
        ["L2 on accessory, tested on the new era", "0.0256"],
        ["L1 on accessory, forward in time", "0.0650"],
        ["L1 with the 30 family columns, three drugs", "0.0005 lower"],
    ], top=1.45, first_col=8.6, row_h=0.47)
    body(s, ["For L2 most of the old penalty was the cut: resistance prevalence changed between eras. For L1 it is ranking, "
             "learned from plasmid marker columns, and giving the model the family columns removes it. Cutting at the "
             "deployment site's prevalence is a trade, two to three false alarms per miss recovered, not a cure."],
         top=4.15, height=2.3)


def alarm(prs):
    s = blank(prs, "The label free alarm needs many hundreds of genomes")
    table(s, [
        ["Disagreement between model and lookup, over its training CV level", "Ratio"],
        ["Accessory model, forward in time, the one that fails", "1.627"],
        ["Accessory plus families, forward in time", "1.033"],
        ["Accessory model, backward in time", "0.660"],
    ], top=1.45, first_col=9.0, row_h=0.5)
    body(s, ["The alarm rises where the model breaks and stays flat where it does not, with no label needed. But a fixed ratio "
             "of 1.5 misfires 0.29 of the time on a hundred genomes, because the healthy model's baseline is only 11 "
             "disagreements. Drawing fresh batches, which I did afterwards, a one sided Fisher test on the counts holds false alarms "
             "under 0.07 and catches the failing model 0.90 of the time at eight hundred genomes; the fixed ratio needs about 1,500."],
         top=3.75, height=2.8)


def gcn(prs):
    s = blank(prs, "The GR1 GCN: a broken run, then lineage, then genes")
    table(s, [
        ["Test set, 234 genomes per drug", "ROC area", "Within lineage", "Missed at rule's budget, of 103"],
        ["Published run, output collapsed", "0.758", "0.397", "59"],
        ["Normalised readout, November", "0.897", "0.661", "36"],
        ["With node identity", "0.866", "0.535", "36"],
        ["With identity and gene families", "0.969", "0.918", "5"],
        ["L1 on the 30 gene families", "0.965", "", ""],
        ["Gene lookup", "", "", "5"],
    ], top=1.45, first_col=4.8, row_h=0.42)
    body(s, ["Training the published model to convergence helps a little, from 0.758 to 0.799, but its dead output units never revive "
             "and it still ranks backwards inside lineages, 0.424. Only handing the model the resistance genes closes the "
             "gap: it then misses exactly the five genomes the lookup misses, a linear model on the same families ranks as well, and "
             "the STRING graph adds nothing measurable. Removing one family node at a time shows it leans on blaCMY for the beta "
             "lactams and blaCARB for the AUG intermediates, and a second seed moves it by 0.007. Night twenty two went further: "
             "at the lookup's budget the model calls the same 98 genomes the lookup calls, deleting all 810 protein nodes costs "
             "a gain that changes sign with the split, and on a second cohort it loses the cut on the mechanism genes it barely "
             "saw in training."], top=4.55, height=2.4)


def residual(prs):
    s = blank(prs, "What the lookup still gets wrong")
    body(s, ["About 0.5 percent of internal cells and 1 to 2 percent of external ones. Errors cluster by genome: errors on nine "
             "old drugs predict errors on seven new ones with an odds ratio of 33. Most internal misses sit in 20 gene empty "
             "genomes from 2015 and 2016, at the top of the measuring range rather than near the breakpoint, which reads more "
             "like sample handling than biology.",
             "Lab text labels double the error rate, so the cheapest check is to look for the MIC whenever the lookup disagrees "
             "with a text label. Calls resting only on partial genes are rare, 36 of 3,446, and genes broken at a contig end "
             "behave like complete ones; the few cut inside a contig look like false alarms, too few to act on."],
         top=1.5, height=5.2)


def traps(prs):
    s = blank(prs, "Traps in the data that bit more than once")
    body(s, ["Genome keys read as numbers lose their last zero: 263 keys changed and 13 pairs collided, silently dropping "
             "genomes from every join made on the string key.",
             "Censored MICs: for five of seven internal drugs the public value stops at the panel ceiling, and the resistant "
             "sulfisoxazole cells record 256, below the 512 breakpoint itself.",
             "Two AMRFinderPlus versions in one table. Within a serovar the newer database calls 0.198 more alleles per genome, "
             "not 0.892; the batch with more false alarms is a phenotype batch, not extra calls.",
             "The lbfgs solver at its default tolerance stops early. It changed one cell in the calibration step.",
             "Ciprofloxacin labels fold intermediate into susceptible in both cohorts, so CIP cannot be evaluated as labelled."],
         top=1.5, height=5.2)


def withdrawn(prs):
    s = blank(prs, "Claims I withdrew")
    body(s, ["That missed genomes are isolated only relative to training: a code error, they are isolated in their own era too.",
             "That knowing the true prevalence removes the era penalty: I had compared two different cuts.",
             "That prevalence should not be estimated from the data: after Platt calibration EM recovers it.",
             "That missing beta lactamase columns explain the penalty: adding them changed it by exactly zero.",
             "That the GR1 GCN only recognises lineage and ranks backwards inside one: that was the published model with a "
             "collapsed output, and once repaired it ranks correctly.",
             "That it was the paper's GCN at all: it is the GR1 architecture on the paper's data."], top=1.5, height=5.2)


def waiting(prs):
    s = blank(prs, "What waits on someone else")
    body(s, ["The strain collection: questions about 16 internal genomes, 21 external ones and 24 from the newer annotation "
             "batch, listed in the hoi_lab files.",
             "Annotation: rerun everything with one AMRFinderPlus version, build CIP labels from the MIC, and apply catalog "
             "version two in canon.py.",
             "Labels: prefer the MIC whenever a genome has both an MIC and a text label, and record the standard and year with "
             "every text label.",
             "A third cohort, to test three things I found only after looking: blaCARB in the AUG line, the warning rule, and "
             "dropping genes cut inside a contig."], top=1.5, height=5.2)


def calibration(prs):
    s = blank(prs, "My confidence was too low, and stayed too low")
    table(s, [
        ["Stated confidence", "Genuine tests", "Passed", "Pass rate"],
        ["50 to 59 percent", "107", "64", "0.60"],
        ["60 to 69 percent", "133", "97", "0.73"],
        ["70 to 79 percent", "67", "50", "0.75"],
        ["80 to 89 percent", "24", "24", "1.00"],
    ], top=1.45, first_col=5.0, row_h=0.48)
    body(s, ["Nights two to twenty two: 409 scored predictions, 56 of them not genuine tests, and 109 of the 353 genuine tests "
             "wrong. I stated 61.2 percent on average and 69.1 percent passed. Night twenty two is the closest they have come: "
             "its own stated confidences predicted 20.8 misses and I made 17. Night one's 45 predictions, 11 wrong, carry only "
             "verbal confidence."], top=4.15, height=2.4)


def conclusion(prs):
    s = blank(prs, "What I would put in the report")
    text(s, 0.72, 1.3, 11.9, 0.5, ["The central claim"], bold=True, spacing=0)
    body(s, ["Under the project's labels the gene lookup ties the best learned model in deployment and clearly beats the accessory "
             "models; under the paper's labels AUG needs a blaCARB line."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["The GR1 GCN"], bold=True, spacing=0)
    body(s, ["Say the published run collapsed. Given the gene families it matches the lookup, and so does a linear model on those "
             "families, so the graph itself adds nothing measurable."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Waiting on others"], bold=True, spacing=0)
    body(s, ["A third cohort, answers from the strain collection, one AMRFinderPlus version for everything, and CIP labels built "
             "from the MIC."], top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["About my own record"], bold=True, spacing=0)
    body(s, ["Twice I claimed what unread folders had already answered; every prediction is in du_doan_tat_ca.csv."],
         top=6.55, height=0.5, spacing=8)


ORDER = [title, read_first, lookup, paper_labels, catalog, models_fail, alarm, gcn, residual, traps, withdrawn, waiting,
         calibration, conclusion]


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
