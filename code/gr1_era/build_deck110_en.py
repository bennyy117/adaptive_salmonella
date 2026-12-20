"""Deck 110, English: night sixty four, the sixteen genomes that carry the internal finding are mostly one lineage (22/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/110_mostly_one_lineage.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The sixteen genomes", "are mostly one lineage"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Sixteen genomes carry the whole internal argument of this paper. I asked a question I had never asked about them: are they related "
        "to each other? Eleven of the sixteen sit in one lineage cluster.",
        "That is a firmer pattern than the batch story I had been telling, and it opens an alternative I had not tested. It also means two "
        "things I had been counting as separate evidence are one.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["22 January 2027, sixty fourth night"])


def why(prs):
    s = blank(prs, "Why I went looking")
    body(s, ["The internal case rests on sixteen genomes that carry a resistant label and not one resistance gene. Almost all of them come "
             "from one batch of isolates sequenced years after they were collected, and that batch is the story the paper tells.",
             "An audit of the whole draft pointed out that one mishap at one laboratory would produce every one of those observations at once. "
             "Two nights ago I showed that the effect survives inside submitting regions, which rules out a single laboratory. But there is "
             "another way sixteen genomes can resemble each other, and I had never checked it: they might simply be relatives."], top=1.45, height=5.0)


def disclosure(prs):
    s = blank(prs, "What I had already seen, declared first")
    body(s, ["This is not a blind result and I did not pretend otherwise. A round on the eighth night had already printed the lineage cluster "
             "label of every one of these genomes, and I read that table before writing any of tonight's code. Looking at it, the clustering "
             "is obvious by eye.",
             "So I made no prediction. What nobody had computed, and what decides whether the clustering means anything, is the denominator: "
             "how large that cluster is in the cohort. Eleven of sixteen in one cluster is unremarkable if the cluster holds most of the "
             "cohort, and striking if it does not."], top=1.45, height=5.0)


def result(prs):
    s = blank(prs, "Against the right background, it is striking")
    table(s, [
        ["Background the sixteen are compared against", "That cluster's share", "Chance of 11 or more"],
        ["All 1167 genomes of the cohort", "35.2 percent", "0.007"],
        ["The 454 genomes of 2015 and 2016", "40.5 percent", "0.019"],
        ["The 120 of 2015 and 2016 carrying a resistant label", "19.2 percent", "0.001"],
    ], top=1.3, first_col=6.2, row_h=0.46)
    body(s, ["Two hundred thousand permutations each. The last row is the honest comparison, against genomes matched on era and on the label "
             "that selected the sixteen in the first place; the cluster is much smaller there, and the result is correspondingly stronger.",
             "At a finer clustering, nine of the sixteen share one cluster, with probability 0.005."], top=3.9, height=2.6)


def sharper(prs):
    s = blank(prs, "And lineage beats era")
    table(s, [
        ["Resistant label, no resistance gene", "2015 and 2016", "2017 to 2022"],
        ["Inside the cluster", "10 of 23", "1 of 10"],
        ["Outside the cluster", "5 of 97", "0 of 118"],
    ], top=1.35, first_col=5.6, row_h=0.50)
    body(s, ["Within the early era, the lineage contrast is 10 of 23 against 5 of 97, one sided p 0.000017. Within the lineage, the era "
             "contrast is 10 of 23 against 1 of 10, p 0.066, which does not reach significance, although only ten later genomes of that "
             "cluster carry a resistant label and the comparison is weak.",
             "So the firm structure here is the lineage, not the era. The paper now says that, where before it led with the batch."], top=3.6, height=3.2)


def alternative(prs):
    s = blank(prs, "The reading this opens, and what argues against it")
    body(s, ["A clade carrying a resistance mechanism my catalogue does not contain would produce exactly this picture: related genomes, "
             "resistant labels, no known genes. I cannot exclude it, and the paper now says so in the limitations.",
             "Two things argue against it. The cluster is the cohort's large susceptible lineage: 33 of its 411 genomes carry a resistant "
             "label, against 28.4 percent of the genomes outside it, and only 24 carry any resistance gene at all, against 30.0 percent. A "
             "clade hiding a mechanism should be rich in resistant labels, not four times poorer. And the raw reads of these sixteen contain "
             "no gene of the drug's class at any depth.",
             "What fits better is that this lineage is simply the pool a misattached genome is most likely to be drawn from, because it is the "
             "commonest gene free lineage in the cohort."], top=1.45, height=5.2)


def cost(prs):
    s = blank(prs, "What it costs the paper")
    body(s, ["The paper had been presenting two lines of internal evidence: that these genomes sit among susceptible neighbours, and now that "
             "they share a lineage. Both come from the same accessory genome data. They are one observation seen twice, and the paper no "
             "longer counts them separately.",
             "I report this because it weakens my own case. The batch narrative needed qualifying, an alternative I had not tested is now on "
             "the record, and one of my evidence lines turned out to be a duplicate of another. The independent recomputation now stands at "
             "1294 checks with no mismatch, and every number in the submission draft traces to a machine written file."], top=1.45, height=5.2)


ORDER = [title, why, disclosure, result, sharper, alternative, cost]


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
