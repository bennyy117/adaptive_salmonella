"""Deck 58, English: splitting by era instead of at random (08/12/2026).

  python code/gr1_era/build_deck58_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/58_era.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Our random splits are optimistic,",
                                    "in one place and for one model"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "Collection era is readable from gene content at an AUC of 0.959, so every random split has "
        "been telling the model which batch a genome came from. I finally measured what that is worth.",
        "Eight predictions written down first, and four of them were wrong.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026"])


def setup(prs):
    s = blank(prs, "Four ways to pick a training set")
    body(s, ["1,167 Typhimurium genomes, 454 collected in 2015 or 2016 and 713 from 2017 on. I score all "
             "four on the same held out era, so the test set never changes."], top=1.5, height=0.9)
    table(s, [
        ["Branch", "What it trains on"],
        ["Random", "five fold CV over all 1,167, so training sees the same era"],
        ["Random, size matched", "the same, cut down to the other era's size"],
        ["Cross era", "only the other era"],
        ["Gene lookup", "nothing at all"],
    ], top=2.6, first_col=3.4, row_h=0.5)
    body(s, ["Random is how every internal number in this project was produced.",
             "The size matched branch is there because the old era has only 454 genomes, so some of the "
             "damage would just be less data, and I wanted that separated out.",
             "The lookup trains on nothing, so it measures how hard the test set actually is."],
         top=5.1, height=2.0)


def main(prs):
    s = blank(prs, "One cell of four breaks, and it breaks hard")
    table(s, [
        ["Missed, pooled over 7 drugs, 10 fold draws", "Tested on 2015 and 2016", "Tested on 2017 to 2022"],
        ["Accessory, 4,073 columns, random", "0.1489", "0.1596"],
        ["Accessory, cross era", "0.2639", "0.1654"],
        ["Gene families, 30 columns, random", "0.0809", "0.0392"],
        ["Gene families, cross era", "0.0944", "0.0630"],
        ["Gene lookup, no training at all", "0.0702", "0.0177"],
    ], top=1.6, first_col=5.6, row_h=0.47)
    body(s, ["Same genomes, same labels, same test set. Of the four learned cells only one moves much: the "
             "4,073 column model asked to predict backwards into the old era, which goes from missing 0.149 "
             "of resistant cases to missing 0.264.",
             "The size matched branch lands at 0.1792 and 0.2008, so less data explains part of it but not "
             "the shape. The lookup is in the table because it does not train, and it is the best row."],
         top=4.6, height=2.2)


def stability(prs):
    s = blank(prs, "How much of that is just the fold draw")
    body(s, ["The cross era branch has no randomness, it trains on a whole era. So every wobble comes from "
             "how the random folds fall. I ran that branch ten times."], top=1.45, height=0.9)
    table(s, [
        ["Extra cases missed against the random branch", "Pooled", "Across 10 draws"],
        ["Accessory, into the old era", "0.1150", "0.0969 to 0.1259"],
        ["Accessory, into the new era", "0.0057", "crosses zero"],
        ["Gene families, into the old era", "0.0136", "0.0121 to 0.0145"],
        ["Gene families, into the new era", "0.0238", "0.0217 to 0.0276"],
    ], top=2.5, first_col=6.0, row_h=0.5)
    body(s, ["Correcting myself: I first reported this gap as 0.1732, which was the unweighted mean of seven "
             "per drug rates from a single draw, sitting next to a table of pooled cell counts. Two different "
             "statistics, mixed. Weighted by resistant cases it is 0.115, unweighted it is 0.161.",
             "Going forwards into the new era the gap crosses zero, so there is no penalty at all in that "
             "direction, for either model."], top=5.15, height=2.0)


def lookup(prs):
    s = blank(prs, "The lookup trains on nothing and still wins")
    table(s, [
        ["F1, pooled over 7 drugs", "2015 and 2016", "2017 to 2022"],
        ["Gene lookup, revised catalog", "0.9588", "0.9842"],
        ["Gene families, cross era", "0.9433", "0.9597"],
        ["Accessory, cross era", "0.8261", "0.8322"],
    ], top=1.6, first_col=5.6, row_h=0.5)
    body(s, ["Correcting myself: I first put those two counts side by side and read them as showing the old "
             "era is no harder. It is harder. 29 of 413 is 0.0702 against 9 of 508 at 0.0177, so the lookup "
             "misses four times as often there.",
             "What holds is the narrower claim, one test set at a time. On the old era the lookup misses "
             "0.0702, the model 0.1489 trained at random and 0.2639 trained across the era. The lookup "
             "does not train, so that last step belongs to the model."], top=4.0, height=2.4)


def not_twenty(prs):
    s = blank(prs, "It is not the twenty odd genomes")
    body(s, ["18 of the 20 genomes that are resistant with no gene to explain it sit in the 2015 and 2016 "
             "batch, so the obvious guess is that they are the whole story. They are not."],
         top=1.5, height=0.9)
    table(s, [
        ["Gap into the old era, per drug mean, one draw", "Value"],
        ["All 1,167 genomes", "0.1732"],
        ["With those 20 genomes dropped", "0.1411"],
        ["Where it would have to fall to change the answer", "under 0.0870"],
    ], top=2.6, first_col=7.4, row_h=0.5)
    body(s, ["Dropping every genome whose label we already doubted leaves the gap far above half, so they "
             "are not what the model is reading.",
             "Honest caveat: a single fold draw moves this gap by about 0.05, so the difference between "
             "0.1732 and 0.1411 is not something I can resolve. Only the verdict survives, not the 18 percent."],
         top=4.9, height=1.9)


def labels(prs):
    s = blank(prs, "For the lookup it is entirely those twenty")
    body(s, ["If the old era is harder, what makes it harder? I dropped the 20 genomes that are resistant "
             "with no gene to explain them, 18 of which sit in the old batch, and scored the lookup again."],
         top=1.45, height=0.9)
    table(s, [
        ["Missed by the gene lookup", "2015 and 2016", "2017 to 2022", "Ratio"],
        ["All 1,167 genomes", "0.0702, 29 of 413", "0.0177, 9 of 508", "4.0"],
        ["With those 20 dropped", "0.0054, 2 of 371", "0.0040, 2 of 499", "1.4"],
    ], top=2.5, first_col=5.0, row_h=0.5)
    body(s, ["For a rule that reads mechanism, those twenty genomes are the entire difference between the "
             "eras. Take them out and the two eras are the same, two missed cells each.",
             "For the accessory model they are 18.5 percent of its gap. So the part of this that is a label "
             "problem is known, named and small, and the rest is the model's."], top=4.4, height=2.0)


def who(prs):
    s = blank(prs, "It drops cases with the gene in plain sight")
    body(s, ["I took the 109 cells the accessory model missed on the old era and asked the gene lookup what "
             "it thought of them. This part I ran after seeing the earlier tables, not before."],
         top=1.5, height=1.0)
    table(s, [
        ["Of 413 resistant cells in the old era", "Cells"],
        ["Missed by the accessory model, trained across the era", "109"],
        ["Of those, called resistant by the gene lookup", "80"],
        ["Carrying no gene family at all, nobody catches these", "26"],
        ["Same model, same test set, random split", "61"],
    ], top=2.8, first_col=7.4, row_h=0.48)
    body(s, ["Three quarters of what it drops is a genome with the mechanism written on it, and its score on "
             "those has a median of 0.047, so it is not hesitating, it is confidently wrong.",
             "It did not learn that carrying the gene means resistance. It learned something era shaped, and "
             "when the era changes that goes, and takes the obvious cases with it."], top=5.2, height=1.9)


def lineage(prs):
    s = blank(prs, "I thought it was memorising lineages. It is not")
    body(s, ["Accessory content is close to a lineage fingerprint, so the natural guess is that the model "
             "just looks up whether a genome's relatives were resistant. I wrote that down and tested it."],
         top=1.45, height=1.0)
    table(s, [
        ["Missed, pooled over 7 drugs, random split", "Old era", "New era"],
        ["Accessory, 4,073 columns", "0.1477", "0.1634"],
        ["Lineage identity only, 150 clusters", "0.4431", "0.4961"],
        ["Lineage identity only, 300 clusters", "0.5036", "0.5197"],
    ], top=2.6, first_col=6.0, row_h=0.5)
    body(s, ["A model that knows only which lineage a genome belongs to misses more than half the resistant "
             "cases even on a random split, so the big model is clearly using information inside the lineage, "
             "and that is what fails to cross the boundary.",
             "I also predicted the resistant lineages would turn over between eras. Only 12.8 percent of old "
             "era resistant genomes sit in a cluster with no resistant genome in the new era."],
         top=4.6, height=2.2)


def wrong(prs):
    s = blank(prs, "Four things I got wrong")
    table(s, [
        ["Written down first", "What happened"],
        ["Four of seven drugs shift in resistance rate between eras", "three did"],
        ["A lineage only model matches the big one on random splits", "0.53 against 0.17"],
        ["A lineage only model breaks at least as badly across eras", "it improved"],
        ["A quarter of old era resistant lineages vanish by the new era", "0.128, and 0.296 at 300 clusters"],
    ], top=1.6, first_col=6.6, row_h=0.52)
    body(s, ["The base rate story covers ampicillin, sulfisoxazole and tetracycline, which travel together on "
             "the classic plasmid, and nothing else. The lineage story is simply dead.",
             "So I can show that the penalty is real, where it sits and how big it is, and I still cannot say "
             "what the model is reading off the old batch. Two explanations ruled out, none standing."],
         top=4.6, height=2.2)


def conclusion(prs):
    s = blank(prs, "Where this leaves us")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Settled"], bold=True, spacing=0)
    body(s, ["Internal numbers on accessory features with a random split are optimistic when the test era is "
             "2015 and 2016: missing 0.149 of resistant cases becomes 0.264, stable across ten fold draws.",
             "Going the other way there is no penalty at all, and on 30 gene family columns the penalty is "
             "under 0.024 in both directions. The gene lookup does not move and beats every learned branch "
             "on both eras.",
             "That splitting by time hurts is not news, notebook 04 showed it on another cohort. What is new "
             "is that the damage sits in one corner, scales with the feature space, and cannot touch the lookup, "
             "which has no training to lose."], top=1.9, height=2.6, spacing=10)
    text(s, 0.72, 4.6, 11.9, 0.5, ["Next"], bold=True, spacing=0)
    body(s, ["Rerun the GCN and the G3 gene set under the era split, since both were only ever scored on "
             "random folds and both live in the space that broke.",
             "Keep hunting for what the accessory model reads off the old batch, now that base rate and "
             "lineage are both ruled out.",
             "And still the cheapest question of all: ask whoever holds the cohort about the 2015 and 2016 "
             "batch."], top=5.1, height=2.0, spacing=10)


ORDER = [title, setup, main, stability, lookup, not_twenty, labels, who, lineage, wrong, conclusion]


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
