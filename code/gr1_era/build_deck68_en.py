"""Deck 68, English: the ninth night, rounds BB, BC, BD (08/12/2026).

Moi con so chep tu part_bb_console.txt, part_bc_console.txt, part_bd_console.txt va khoi "dem thu chin"
cua verify.py. Ten allele va ma bo gen viet dau cach thay gach noi, nhu deck 65 toi 67.

  python code/gr1_era/build_deck68_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/68_predict.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["A genome that fools the lookup once",
                                    "will fool it again on other drugs"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Last night's claim was that the lookup's errors belong to a few samples. Tonight I held out half "
        "the drugs and the claim predicted the other half, with an odds ratio of thirty three.",
        "I also found a deployable fix for the era penalty, and I failed to replicate the strongest finding "
        "of the sixth night in the second cohort.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, ninth night"])


def bc_table(prs):
    s = blank(prs, "Held out: nine drugs predict seven")
    table(s, [
        ["Genomes carrying at least one allele", "Misses in the seven new drugs", "No misses there"],
        ["Missed on the nine old drugs", "4", "10"],
        ["Did not", "7", "577"],
    ], top=1.5, first_col=5.2, row_h=0.5)
    body(s, ["0.2857 against 0.0120: a genome that the lookup already missed on the old drugs misses on the "
             "new ones about twenty times as often. Odds ratio 33, Fisher p 0.00006, and the same figure in "
             "reverse.",
             "The two halves were labelled from different sources on different nights, and the genomes with no "
             "allele at all are excluded, because for them the link is automatic. Adjusting for how many cells "
             "each genome has and how many alleles it carries leaves the effect in place at p 0.00003, and "
             "dropping streptomycin from the new half leaves p 0.00066."], top=3.3, height=3.2)


def bc_fp(prs):
    s = blank(prs, "The same holds for false alarms")
    table(s, [
        ["Genomes carrying at least one allele", "False alarms in the new drugs", "None there"],
        ["False alarm on the old drugs", "25", "37"],
        ["Did not", "54", "1,227"],
    ], top=1.5, first_col=5.2, row_h=0.5)
    body(s, ["Odds ratio 15.4, p below 0.00001, on 1,343 genomes. So both directions of error travel with the "
             "genome, not with the drug.",
             "Four genomes carrying alleles miss on both halves: an Infantis that misses ampicillin, "
             "ceftriaxone, ceftiofur and the sulfa combination at once; two Anatum; one Kentucky. These are "
             "the samples worth a telephone call, and now there is a test that says so rather than a story."],
         top=3.3, height=3.0)


def bb_table(prs):
    s = blank(prs, "A fix for the era penalty that is usable")
    table(s, [
        ["Seven drugs pooled, tested on the old era", "Random split", "Cross era", "Penalty"],
        ["L2 at C of 1, threshold 0.5", "0.1477", "0.2663", "0.1186"],
        ["L2, oracle threshold", "0.1138", "0.1501", "0.0363"],
        ["L2, cut to match the training era rate", "0.2688", "0.2857", "0.0169"],
        ["L2, cut to match the true rate", "0.1065", "0.1453", "0.0388"],
        ["L1 with C chosen honestly, threshold 0.5", "0.1090", "0.1308", "0.0218"],
        ["L1, oracle threshold", "0.1017", "0.1017", "0.0000"],
        ["The gene lookup", "0.0702", "0.0702", "0"],
    ], top=1.45, first_col=5.6, row_h=0.47)
    body(s, ["Cutting so that the predicted positive rate matches the resistance rate where the model is "
             "deployed needs the prevalence, not the labels, and it takes the cross era miss rate from 0.2663 "
             "to 0.1453. That is a real fix.",
             "Cutting to the training era's rate instead shrinks the penalty to 0.0169 while making both "
             "branches worse. A table with only a penalty column would praise the wrong one."],
         top=5.4, height=1.8)


def bb_wrong(prs):
    s = blank(prs, "My question about the penalty was the wrong one")
    body(s, ["I asked what share of each model's era penalty is threshold placement, expecting the share to be "
             "smaller for L1 and so to show that round Y had described a property of L2. The share for L1 is "
             "100 percent: its penalty, already small at 0.0218, vanishes entirely when the threshold moves. "
             "The prediction fails, and it fails because a share of a quantity near zero says nothing.",
             "What separates the two is the absolute remainder. After the threshold is fixed, L2 still carries "
             "0.0363 of penalty and L1 carries none. So round Y was not wrong, it was incomplete: thresholds "
             "explain all of L1's penalty and most of L2's, and the part of L2 that is left over is the part "
             "that switching the penalty removes.",
             "Round Y published 75 percent for L2. I recompute 69.4, below the 70 I had committed to, because "
             "I averaged over three seeds and chose the oracle by F1 where round Y did not record its "
             "criterion. Read it as about seven tenths, which is the lesson of AY7 again."],
         top=1.45, height=5.4)


def bd_fail(prs):
    s = blank(prs, "The donor finding does not replicate")
    table(s, [
        ["Twenty eight gene free resistant genomes, outside cohort", "Matches", "Null mean", "97.5 pct", "p"],
        ["Neighbour within 2 BioSample numbers", "3", "1.13", "3", "0.0925"],
        ["Neighbour within 2 BV BRC keys", "2", "0.54", "2", "0.0971"],
        ["Sixth night, inside cohort, within 2 specimens", "4 of 16", "0.26", "1", "0.0002"],
    ], top=1.5, first_col=5.8, row_h=0.5)
    body(s, ["The preregistered test fails. Three genomes do have a neighbour whose gene content equals their "
             "phenotype exactly, but chance alone produces about one, and three does not clear the bar.",
             "The reason is specificity. Fifteen of the twenty eight are resistant to a single drug, and the "
             "matching genotype is common: 44 genomes in the cohort carry exactly the streptomycin pattern and "
             "248 carry exactly the tetracycline one. The sixth night matched patterns over seven drugs, where "
             "coincidence is rare."], top=3.6, height=2.9)


def bd_post(prs):
    s = blank(prs, "After the fact, the shape is still there")
    table(s, [
        ["Restricted to phenotypes of three drugs or more", "Value"],
        ["Genomes", "6"],
        ["With a matching neighbour within 2", "2"],
        ["Expected by chance", "0.24"],
        ["p", "0.0120"],
    ], top=1.5, first_col=6.4, row_h=0.5)
    body(s, ["The clearest pair: 590.12900, a Saintpaul resistant to ampicillin, gentamicin, streptomycin and "
             "tetracycline while carrying no resistance gene, sits one BioSample number from 590.12899, an "
             "Enteritidis carrying exactly those four genes. Different serovar, different sequence type, so "
             "not one strain that lost a plasmid.",
             "This restriction was chosen after I saw the result, so it is not a test and I do not count it. "
             "It says the preregistered test may have failed for want of specificity rather than for want of "
             "the phenomenon, and the way to find out is to preregister it on a third cohort."],
         top=4.4, height=2.5)


def tally(prs):
    s = blank(prs, "Nine nights of predictions")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["BB, threshold or penalty type", "7", "BB1, BB4", "BB4"],
        ["BC, one half of the drugs predicts the other", "6", "none", "BC5"],
        ["BD, donor samples in the second cohort", "6", "BD2, BD6", "none"],
        ["Nine nights, every round", "167", "43", "28"],
        ["Counting genuine tests only", "139", "41", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["BB4 is both wrong and not a test: it was a reproduction of round Y's own figure, and it came "
             "back 69.4 where round Y said 75.",
             "The night's cleanest result is the one I was least sure of beforehand, and the night's failure "
             "is the replication I most wanted to succeed.",
             "Also corrected tonight: deck 67's last slide said four fifths of the misses sit outside the gene "
             "free genomes. It is 52 of 102, which is half."], top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "What changes in the hand over")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Changed tonight"], bold=True, spacing=0)
    body(s, ["Cut the threshold to the deployment prevalence, which takes the cross era miss rate from 0.2663 "
             "to 0.1453. Write that the era penalty is thresholds for both penalties, with a remainder only "
             "for L2. Say about seven tenths, not 75 percent."], top=1.75, height=1.4, spacing=8)
    text(s, 0.72, 3.3, 11.9, 0.5, ["Stronger tonight"], bold=True, spacing=0)
    body(s, ["The list of suspect genomes is a screen, not a description: errors on one half of the drugs "
             "predict errors on the other half with an odds ratio of 33."], top=3.75, height=1.1, spacing=8)
    text(s, 0.72, 4.9, 11.9, 0.5, ["Narrowed tonight"], bold=True, spacing=0)
    body(s, ["The adjacent donor finding holds in the internal cohort only. Rounds W to AA are still "
             "unaudited, spectinomycin still has no rule, and no model in any configuration has yet beaten "
             "the gene lookup at either era."], top=5.35, height=1.7, spacing=8)


ORDER = [title, bc_table, bc_fp, bb_table, bb_wrong, bd_fail, bd_post, tally, conclusion]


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
