"""Deck 88, English: the twenty eighth night, rounds EI to EL (15/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/88_mic_ladder.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Twins that disagree are three steps apart,", "not one"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Fourteen nights said the rule's remaining error is label non reproducibility. Tonight I opened the MIC values "
        "themselves. If twins disagreed because their MICs straddle a breakpoint by one dilution, the whole procedure could be "
        "replaced by a cheaper flag. They do not. The median gap is three steps on the observed grid, and only 3.6 percent of "
        "discordant pairs are adjacent.",
        "The project label turns out to be a fixed threshold on the MIC, off by exactly two cells in 8078. So every twin "
        "disagreement is a real MIC disagreement, by several doublings. And where the grid still has resolution, the cells the "
        "rule misses sit at the top of the scale, not at the breakpoint.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["15 December 2026, twenty eighth night"])


def ei_slide(prs):
    s = blank(prs, "Three steps apart, in both cohorts")
    table(s, [
        ["Discordant twin pairs", "Pairs", "Median grid steps", "Share adjacent"],
        ["Internal, 1167 genomes, one serovar", "29906", "3", "0.0014"],
        ["External, 8 serovars, lab MIC records", "2970", "3", "0.0040"],
        ["Internal, chloramphenicol alone", "1820", "2", "0.0000"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["EI1, EI2 and EI4 held, and EL1 and EL3 replicated them on eight serovars. In the susceptible member of a "
             "discordant pair, the MIC sits at the very bottom of the drug's grid 74.6 percent of the time. On the real "
             "measuring ladder, not one drug has a median below two, and adjacent pairs are 0.14 percent.",
             "EI3 failed, and the next slide says why: my own grid definition dropped a step. EL2 failed too, in the useful "
             "direction, since I expected the external cohort to be noisier and it is nine times cleaner."], top=4.1, height=2.4)


def label_slide(prs):
    s = blank(prs, "The label is a threshold on the MIC")
    table(s, [
        ["All seven drugs, 1167 genomes, 8078 cells", "Result"],
        ["MIC values carrying both labels", "1 of 32"],
        ["That value", "sulfisoxazole at 256"],
        ["Genomes there called resistant", "207"],
        ["Genomes there called not resistant", "2"],
        ["Drugs whose threshold moved across eight years", "none of the five with a fixed grid"],
    ], top=1.45, first_col=7.4, row_h=0.47)
    body(s, ["This was not in the preregistration. Round EI turned up 14 discordant pairs at a distance of zero, which should "
             "be impossible if the label is a function of the MIC. Chasing it down, exactly two cells in the whole cohort break "
             "the rule, and they cannot be explained by the year.",
             "So the twin disagreements are not labelling disagreements over the same measurement. They are different "
             "measurements, several doublings apart, on isolates whose genomes are identical."], top=4.6, height=2.3)


def correction(prs):
    s = blank(prs, "I misread my own definition")
    table(s, [
        ["Internal cohort, same 29906 discordant pairs", "Grid of labelled cells", "Full MIC ladder"],
        ["Drugs missing a step, because intermediates are dropped", "4 of 7", "none"],
        ["Chloramphenicol, median steps apart", "1", "2"],
        ["Chloramphenicol, share of pairs adjacent", "0.5522", "0.0000"],
        ["Pooled share of pairs adjacent", "0.0362", "0.0014"],
        ["Drugs with a median below two", "1", "0"],
    ], top=1.35, first_col=6.6, row_h=0.47)
    body(s, ["The preregistration built each drug's grid from cells that carry a project label, and the project drops "
             "intermediate cells. Four drugs therefore lose a whole step: chloramphenicol loses 16, which is exactly the step "
             "between the two values its discordant pairs sit on. The exception I was about to report was an artifact of my own "
             "definition.",
             "Rerun on the full ladder, there is no exception at all. Every drug has discordant twins at least two steps apart, "
             "and adjacency falls to 0.14 percent. The scoring of EI3 stands, because the reading rule was fixed in advance, "
             "but the reason it failed is mine, not chloramphenicol's."], top=4.6, height=2.4)

def ej_slide(prs):
    s = blank(prs, "The cheap flag costs nineteen times more")
    table(s, [
        ["Internal cohort, 8078 cells, 49 wrong", "Cells flagged", "Wrong cells caught", "Retests per error"],
        ["MIC near the breakpoint", "3404", "33", "103.2"],
        ["Twin check, restricted", "48", "9", "5.3"],
        ["MIC flag drawn down to 48 cells", "48", "0.47 on average", "102.3"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["EJ1 failed as written: I joined two conditions with an and, and the MIC flag catches more wrong cells while "
             "spending seventy times the budget. The follow up asks the question properly. Drawing 48 of the MIC flagged cells "
             "at random, 5000 times, catches 0.47 wrong cells on average and never once reaches 9. To catch 9 it needs about "
             "928 retests.",
             "The reason is censoring. NARMS reports tetracycline on three values only, so near the breakpoint covers 83.6 "
             "percent of cells, and for ceftriaxone 94.1 percent. On a collapsed ladder, borderline means almost nothing."],
         top=4.2, height=2.4)


def ek_slide(prs):
    s = blank(prs, "The missed cells are strongly resistant")
    table(s, [
        ["Only the two drugs whose grid has more than one resistant value", "Result"],
        ["Rule missed cells in ceftriaxone and tetracycline", "10"],
        ["Sitting at the breakpoint value", "0"],
        ["Sitting at the top of the scale", "9"],
        ["Rule caught cells at the top of the scale", "0.7227"],
    ], top=1.45, first_col=8.0, row_h=0.50)
    body(s, ["EK1 and EK3 both failed for one structural reason I should have checked first: the grid is collapsed so hard that "
             "missed and caught cells have the same median rank in all seven drugs. There was no resolution for the comparison "
             "to run on.",
             "EK2 I am not scoring as a pass. Its raw figure, 73.7 percent of missed cells at the breakpoint, is near vacuous, "
             "because five of the seven drugs have exactly one MIC value carrying the resistant label. Where the question has "
             "content it fails: none of the 10 are at the breakpoint and 9 are at the ceiling."], top=4.5, height=2.4)


def tally(prs):
    s = blank(prs, "Sixteen predictions, five wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["EI, how far apart discordant twins are", "4", "EI3"],
        ["EJ, a breakpoint flag against the twin check", "4", "EJ1"],
        ["EK, where the misses sit on the ladder", "4", "EK1, EK3, and EK2 not a test"],
        ["EL, the external cohort and the serovar rule", "4", "EL2"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["Stated confidence averaged 63.3 percent over 15 real tests and predicted 5.5 misses; I made 5. Across nights two "
             "to twenty eight: 460 real tests, 142 wrong, stated 61.7 percent against a pass rate of 69.1 percent.",
             "EK1 and EK3 are the fourth time I have stated a comparison without first counting the units it runs on. This time "
             "the units were not cases but steps on a measuring scale."], top=4.3, height=2.2)


def conclusion(prs):
    s = blank(prs, "What this settles")
    body(s, ["The disagreement between identical genomes is not a reading error at the breakpoint. It is a measurement at least "
             "two steps apart on every drug, in both cohorts, and adjacent in 0.14 percent of pairs.",
             "Together with night twenty six, where the missed genome is 10 kb shorter than its twins, one reading survives: "
             "the isolate that was tested is not the one that was sequenced, or the assembly is missing the segment that "
             "carries the gene.",
             "The handover does not change. A breakpoint flag is cheaper in data and nineteen times more expensive in retests, "
             "and the serovar condition in the twin definition earns its place, though only by 14 percent."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["The two sulfisoxazole cells that break the threshold, which are worth one email to whoever holds the records, and "
             "assembly statistics for the external cohort."], top=5.7, height=0.6, spacing=6)


ORDER = [title, ei_slide, correction, label_slide, ej_slide, ek_slide, tally, conclusion]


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
