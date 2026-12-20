"""Deck 83, English: the twenty third night, rounds DJ to DN (10/12/2026).

Moi con so chep tu part_dj, part_dj_muoi_thuoc, part_dk, part_dk_dan_ap, part_dk_to_hop, part_dl, part_dm, part_dn console.

  python code/gr1_era/build_deck83_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/83_the_ceiling.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["I attacked the lookup and it held,", "and yesterday's explanation was wrong"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.0, 11.9, 2.3, [
        "Resampling the cohort a thousand times and rebuilding the catalogue each time leaves the rule's internal error counts "
        "unchanged in every single draw, 38 missed and 11 false, and the only unstable entries belong to three drugs outside the "
        "seven I score.",
        "Where the rule fails there is nothing to learn: a model trained on one cohort's rule negative genomes and tested on the "
        "other's catches 0 of 41 at budget, with a pooled ROC area of 0.481. The lookup is the ceiling.",
        "And the cassette reading I wrote last night is refuted. floR alone scores 1.0000; it takes tet and aac together to push "
        "it to 0.0001.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["10 December 2026, twenty third night"])


def dj_slide(prs):
    s = blank(prs, "Resampling does not move the catalogue")
    table(s, [
        ["1000 bootstrap draws of the external cohort", "Draws out of 1000", "Seen on the full cohort"],
        ["AXO blaHERA removed", "1000", "yes"],
        ["CIP gyrA removed", "1000", "yes"],
        ["GEN aph removed", "1000", "yes"],
        ["GEN ant added", "957", "yes"],
        ["NAL qnr removed", "132", "no"],
        ["CIP qnr removed", "6", "no"],
    ], top=1.45, first_col=6.4, row_h=0.42)
    body(s, ["Scoring each of the thousand catalogues on the internal cohort, the rule misses 38 and raises 11 false alarms in "
             "every single draw: a band of exactly zero. DJ1, DJ3 and DJ4 held; DJ2 failed, I expected at least three other pairs "
             "to flip and only one did. Across all ten drugs the bands are 12 and 19, and every bit of that sits in CIP, NAL and "
             "GEN, three drugs that already carry their own open items. Twenty two nights of comparing the rule against models "
             "rest on seven drugs where the catalogue does not move at all."], top=4.6, height=2.3)


def dm_slide(prs):
    s = blank(prs, "Where the rule fails there is nothing to learn")
    table(s, [
        ["Rule negative genomes only", "Resistant, internal", "Resistant, external", "ROC area", "Caught at budget"],
        ["AMP", "12", "11", "0.440", "0"],
        ["FIS", "7", "11", "0.614", "0"],
        ["TET", "9", "19", "0.428", "0"],
        ["Pooled", "28", "41", "0.481", "0 of 41"],
    ], top=1.45, first_col=5.0, row_h=0.47)
    body(s, ["The only place a model can add anything is the group the rule calls susceptible and that is resistant anyway. "
             "Training an L1 on that group in one cohort and testing it on the same group in the other gives a pooled ROC area "
             "below chance and catches nothing at all. DM1 and DM3 held, DM2 and DM4 failed. This is the answer to the question "
             "the whole project has been circling: on these 30 gene families the lookup is not merely competitive, it is the "
             "ceiling."], top=4.5, height=2.3)


def dk_slide(prs):
    s = blank(prs, "Not a cassette: two families cancel one gene")
    table(s, [
        ["CHL model trained without Infantis, synthetic genome", "Probability"],
        ["floR alone", "1.0000"],
        ["floR with blaCMY", "1.0000"],
        ["floR with aac and aadA", "1.0000"],
        ["floR with tet and aac", "0.0001"],
        ["floR aph sul aac aadA, tet removed", "0.9991"],
        ["floR aph sul tet aadA, aac removed", "0.9996"],
        ["floR aph sul tet aac aadA, the Infantis profile", "0.0131"],
    ], top=1.4, first_col=8.0, row_h=0.40)
    body(s, ["Last night I wrote that the model learns the cassette a gene travels in, because floR travels with blaCMY in the "
             "training serovars. That reading is wrong and all four DK predictions failed with it. The model knows floR perfectly "
             "well on its own and does not need blaCMY. It takes tet and aac together to cancel it, and of the other 29 families "
             "only blaCARB, which Infantis does not carry, can do anything similar alone."], top=4.8, height=2.1)


def dk_why(prs):
    s = blank(prs, "A rule from 150 genomes, three counterexamples")
    table(s, [
        ["CHL labelled genomes", "Seven training serovars", "Resistant", "Infantis", "Resistant"],
        ["Carries tet and aac, no floR", "147", "5", "", ""],
        ["Carries tet and aac", "150", "6", "", ""],
        ["Carries floR without both", "57", "56", "5", "4"],
        ["Carries floR and tet and aac", "3", "1", "32", "29"],
    ], top=1.45, first_col=5.4, row_h=0.47)
    body(s, ["In the seven serovars it trained on, tet with aac means susceptible 96 percent of the time, and only three genomes "
             "carried all of floR, tet and aac to teach it otherwise. In Infantis that rare cell is the normal one: 32 genomes, "
             "29 of them resistant. So this is a rarity story after all, but rarity of a combination rather than of a gene, and it "
             "bites hard because a competing pattern learned from 150 genomes overrides the right one."], top=4.6, height=2.2)


def dl_table(prs):
    s = blank(prs, "Dropout repairs one drug, breaks the other")
    table(s, [
        ["Missed at the lookup's budget, eight held out serovars", "No dropout", "Dropout 0.3"],
        ["AMP", "12.0", "19.0"],
        ["CHL", "26.0", "12.0"],
        ["Pooled", "38.0", "31.0"],
        ["CHL on Infantis, ROC area", "0.579", "0.973"],
        ["The lookup, pooled", "13", "13"],
    ], top=1.45, first_col=7.0, row_h=0.47)
    body(s, ["Dropping each carried family with probability 0.3 during training, using no knowledge of the catalogue, destroys "
             "the spurious tet with aac pattern: CHL on Infantis goes from 0.579 to 0.973 and CHL overall from 26 misses to 12. "
             "But the same dropout removes the mechanism gene too, and AMP, where the signal is one gene, goes from 12 to 19. "
             "DL1, DL2 and DL4 held and DL3 failed. It is a trade, not a cure, and the pooled 31 is still far from the rule's 13."],
         top=4.7, height=2.2)


def dn_table(prs):
    s = blank(prs, "That curve measures run to run noise, not size")
    table(s, [
        ["AMP, training genomes", "100", "250", "500", "1000", "all"],
        ["Missed at the lookup's budget, pooled", "37.9", "34.0", "49.0", "20.0", "12.0"],
        ["Kentucky alone", "0", "0", "21", "0", "0"],
    ], top=1.45, first_col=5.6, row_h=0.47)
    body(s, ["Three of the four DN predictions failed, and the reason is visible in the second row: the whole excess at 500 comes "
             "from one serovar whose training draw happened to collapse. My preregistration asked for one seed per size, where "
             "round CZ had used three, so this curve cannot separate size from luck. I am recording that as my own design error "
             "rather than reading a number off it. DN4 held: no size beat the rule's 11."], top=4.2, height=2.2)


def tally(prs):
    s = blank(prs, "Twenty predictions, eleven wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["DJ, is the catalogue stable", "4", "DJ2"],
        ["DK, cassette or gene", "4", "all four"],
        ["DL, dropout as a cure", "4", "DL3"],
        ["DM, anything where the rule fails", "4", "DM2, DM4"],
        ["DN, how many genomes of your own", "4", "DN1, DN2, DN3"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["My stated confidences averaged 60.5 percent and predicted 7.9 misses; I made 11, so for the first time I was over "
             "confident rather than under. The whole of round DK was wrong because I had believed my own explanation from the "
             "night before instead of testing it, which is exactly what the preregistration is meant to prevent and did not."],
         top=4.6, height=1.9)


def conclusion(prs):
    s = blank(prs, "What this settles")
    body(s, ["The gene lookup is the ceiling of this approach, not merely a strong baseline. It does not move when the cohort is "
             "resampled, and the group where it fails carries no signal a model can find in the 30 families.",
             "The model's failures are failures of rare training cells. On AMP a rare gene, on CHL a rare combination, and in "
             "both cases giving it a cohort that contains the cell repairs it.",
             "Both repairs I have tried are trades. Sum pooling made things worse, and random dropout repairs the combination "
             "problem while making the single gene problem worse.",
             "I was wrong last night about the cassette, and I found it only because I probed the model instead of reading a "
             "co occurrence table. The report should carry the probe, not the table."], top=1.45, height=4.0)
    text(s, 0.72, 5.65, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["Whether one training cohort can cover both failure modes at once, and AUG MIC values on the 46 external blaCARB "
             "genomes."], top=6.0, height=0.5, spacing=6)


ORDER = [title, dj_slide, dm_slide, dk_slide, dk_why, dl_table, dn_table, tally, conclusion]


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
