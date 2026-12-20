"""Deck 54, English. Layout helpers come from build_newgap_deck.py.

Copy rule: few sentences, each one flowing through commas rather than stopping short.
Two or three lines a slide, and the table carries the numbers.
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

HERE = Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("vi", HERE / "build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = vi.ROOT / "slides/54_findings.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Where the audit left off",
                                    "Nine answers, no new data"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "Deck 53 left two questions open, which reading of the AUG label is right, and whether the streptomycin "
        "disagreement is real or just two breakpoints.",
        "Both are answered here, with nothing downloaded and nothing retrained.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["6 December 2026"])


def overview(prs):
    s = blank(prs, "What was open, and what I did")
    table(s, [
        ["Left open by deck 53", "Why", "What I did"],
        ["AUG label has two definitions", "One branch merges level I, one drops it", "Called S, I and R from the genes"],
        ["Streptomycin: two breakpoints", "No streptomycin MIC of our own", "Used the outside cohort MICs"],
        ["Are our odd cases ordinary strains at 32", "No way to test it", "Checked what gene free strains measure"],
        ["Thesis external labels", "File is gone", "Still open"],
        ["Streptomycin MIC for our genomes", "CDC moved the site", "Still open"],
    ], top=1.6, first_col=4.2, row_h=0.55)
    body(s, ["Answering those two raised seven more questions, which matter more than the originals and make up the "
             "rest of this deck.",
             "Code is in code/gr1_reads, numbers in results/gr1_newgap_20261206."], top=5.1, height=1.4)


def aug_table(prs):
    s = blank(prs, "One gene decides whether AUG is I or R")
    body(s, ["No training, just a lookup, where blaCMY means R, blaCARB alone means I, and anything else means S, "
             "applied to all 1,167 genomes."], top=1.5, height=0.8)
    table(s, [
        ["NARMS said", "Called S", "Called I", "Called R", "Total"],
        ["S", "1,023", "5", "0", "1,028"],
        ["I", "4", "64", "0", "68"],
        ["R", "1", "4", "66", "71"],
    ], top=2.6, first_col=3.0, row_h=0.45)
    body(s, ["That is 0.988 on three levels rather than the easy two, with 64 of the 68 intermediate strains falling "
             "out of blaCARB alone, so that level was never noise.",
             "Of the 14 misses, 13 sit one dilution from a boundary."], top=4.7, height=1.9)


def aug_defs(prs):
    s = blank(prs, "The two branches were never measuring the same thing")
    table(s, [
        ["Same rule, three readings of the label", "Genomes", "Positives", "Accuracy", "Resistant missed"],
        ["Merge I into R, graph branch", "1,167", "139", "0.9914", "0.0360"],
        ["Drop I, sequence branch", "1,099", "71", "0.9955", "0.0704"],
        ["Keep all three levels", "1,167", "", "0.9880", ""],
    ], top=1.6, first_col=4.2, row_h=0.5)
    body(s, ["One rule on one dataset doubles its miss rate purely from how the label is read, so AUG numbers across "
             "the two branches have never compared anything.",
             "From here AUG should be reported in three levels, with 0.988 as the number to beat."], top=4.0, height=2.2)


def str_mic(prs):
    s = blank(prs, "What streptomycin MIC a strain actually has")
    body(s, ["Outside cohort, lab broth dilution, 381 genomes, with censored values left out."], top=1.5, height=0.6)
    table(s, [
        ["MIC in mg/L", "4", "8", "16", "32", "64"],
        ["No streptomycin gene", "4", "18", "4", "0", "1"],
        ["Gene present", "0", "0", "0", "7", "107"],
    ], top=2.4, first_col=3.0, row_h=0.45)
    body(s, ["Gene free strains land between 4 and 16 and none reaches 32, while every strain pinned at 32 carries a "
             "gene, 7 of 7, and 6 of those carry only aadA1.",
             "Those 7 are the whole argument, since the outside records call 32 susceptible and NARMS calls it resistant."],
         top=4.3, height=2.2)


def str_rule(prs):
    s = blank(prs, "One breakpoint, and a third of the errors vanish")
    table(s, [
        ["Breakpoint", "Resistant", "Caught", "Missed", "False alarms", "Miss rate", "False alarm rate"],
        ["As recorded outside, R above 32", "116", "111", "5", "20", "0.0431", "0.0755"],
        ["NARMS, R from 32 up", "123", "118", "5", "13", "0.0407", "0.0504"],
    ], top=1.6, first_col=3.4, row_h=0.55)
    body(s, ["7 of the 20 false alarms were never the fault of the rule but of the ruler, 11 more sit under a censored "
             "MIC the panel cannot settle, and the last 2 have no MIC at all.",
             "aadA1 puts a strain right on the line, and that is most of the disagreement."], top=3.6, height=2.4)


def str_internal(prs):
    s = blank(prs, "So what about our 29 unexplained resistant strains")
    body(s, [
        "Deck 53 guessed they were ordinary strains at MIC 32, called resistant because the NARMS line is lower, "
        "which was comfortable and would have closed the question.",
        "The outside cohort says no, since gene free strains top out at 16 and the strains sitting at 32 carry aadA1.",
        "With 14 of 14 streptomycin only cases having no gene in the raw reads, the duller answers are likelier, "
        "either the colony tested was not the colony sequenced, or the test itself was wrong.",
        "This does borrow evidence across cohorts, and 124 censored values could hide gene free strains at 32, "
        "so it is not settled until we have our own MICs.",
    ], top=1.7, spacing=18)


def level_I(prs):
    s = blank(prs, "AUG is the exception, not the pattern")
    table(s, [
        ["Drug and genes looked for", "I cases", "I with gene", "R with gene", "Missed if I merged", "Of those, I"],
        ["AUG, blaCMY or blaCARB", "68", "64", "70 of 71", "5", "4"],
        ["CHL, floR, cmlA, catA", "11", "0", "112 of 115", "14", "11"],
        ["FOX, blaCMY", "8", "5", "61 of 63", "5", "3"],
        ["TET, any tet gene", "4", "0", "185 of 195", "14", "4"],
    ], top=1.6, first_col=3.4, row_h=0.5)
    body(s, ["I expected the other drugs to behave like AUG, but no intermediate CHL or TET strain carries the gene at all.",
             "So 11 of the 14 CHL misses are intermediate strains with nothing in them, which no genome model was ever "
             "going to find, meaning much of our reported CHL miss rate is a labelling choice rather than a model error."],
         top=4.5, height=2.2)


def lr(prs):
    s = blank(prs, "The whole pangenome does not help")
    body(s, ["Three class logistic regression on all 18,125 columns, nothing tuned, on the same AUG split and the "
             "same 234 test genomes."], top=1.5, height=0.7)
    table(s, [
        ["Same 234 test genomes", "Three level accuracy", "Right where the other is wrong"],
        ["Gene lookup, nothing learned", "0.9872", "6"],
        ["Logistic regression", "0.9615", "0"],
    ], top=2.5, first_col=4.4, row_h=0.5)
    body(s, ["The lookup wins 6 cases and the model wins none, with a McNemar p of 0.031.",
             "AUG lives in two genes, so the other 18,000 columns are not information but somewhere to get lost."],
         top=4.5, height=1.8)


def external(prs):
    s = blank(prs, "The rule travels, but only half of it")
    body(s, ["1,451 outside genomes with a lab AUG MIC, cut by CLSI into S up to 8, I at 16, and R from 32."],
         top=1.5, height=0.6)
    table(s, [
        ["Lab measured", "Called S", "Called I", "Called R", "Total"],
        ["S", "1,233", "0", "2", "1,235"],
        ["I", "81", "1", "0", "82"],
        ["R", "14", "0", "120", "134"],
    ], top=2.3, first_col=3.0, row_h=0.45)
    body(s, ["0.933 overall, where the resistant half carries over clean at 120 of 122, but the intermediate half "
             "collapses because blaCARB barely exists out there, 1 genome in 1,451.",
             "blaTEM1 straddles the line instead, with 99 Saintpaul genomes at 8 and 57 at 16, so 0.988 is a "
             "Typhimurium number rather than a universal one."], top=4.4, height=2.2)


def rescore(prs):
    s = blank(prs, "Our models, scored again without the I cases")
    body(s, ["Saved predictions at the same threshold, nothing rerun, and the averages come out as published."],
         top=1.5, height=0.6)
    table(s, [
        ["Average over five drugs", "F1 with I", "Missed with I", "F1 without I", "Missed without I"],
        ["GCN as first built", "0.0942", "0.9407", "0.0692", "0.9550"],
        ["GCN after readout fix", "0.6767", "0.3381", "0.6382", "0.3590"],
        ["Gene set G3", "0.8543", "0.1637", "0.8566", "0.1449"],
        ["Logistic regression", "0.8475", "0.2036", "0.8476", "0.1884"],
    ], top=2.4, first_col=4.2, row_h=0.45)
    body(s, ["Drop 3 intermediate CHL strains and G3 misses 0.136 instead of 0.240, same weights and a better number.",
             "AUG runs the other way, with the fixed GCN going from 0.393 to 0.667, so what it was good at was the "
             "easy intermediate cases."], top=4.9, height=1.8)


def rule_vs_models(prs):
    s = blank(prs, "A lookup table beats every model we have built")
    table(s, [
        ["Drug, same 234 test", "F1 lookup", "F1 best model", "Lookup right", "Model right"],
        ["AMP", "0.9744", "0.8718", "8", "0"],
        ["AUG", "0.9643", "0.8727", "5", "0"],
        ["AXO", "1.0000", "0.8387", "5", "0"],
        ["CHL", "0.8889", "0.8085", "4", "0"],
        ["FOX", "0.9630", "0.8800", "2", "0"],
        ["Average, and totals", "0.9581", "0.8543", "24", "0"],
    ], top=1.5, first_col=3.4, row_h=0.45)
    body(s, ["All the lookup does is read the determinant column NARMS already ships, while our best model, after "
             "months, reaches 0.854.",
             "24 cases go to the lookup and none come back, with a pooled p below 0.000001 and a win on every drug.",
             "That is not a reason to stop modelling, but it is a reason to stop reporting a model without this beside it."],
         top=4.9, height=2.0)


def rule_full(prs):
    s = blank(prs, "The same lookup, all 1,167 genomes, seven drugs")
    table(s, [
        ["Drug", "Missed", "False alarms", "F1", "95 percent interval", "Miss rate"],
        ["AMP", "12 of 199", "0", "0.969", "0.950 to 0.985", "0.060"],
        ["AUG", "5 of 139", "5", "0.964", "0.939 to 0.984", "0.036"],
        ["AXO", "2 of 71", "0", "0.986", "0.963 to 1.000", "0.028"],
        ["CHL", "14 of 126", "0", "0.941", "0.906 to 0.970", "0.111"],
        ["FOX", "5 of 71", "0", "0.964", "0.928 to 0.993", "0.070"],
        ["TET", "14 of 199", "1", "0.961", "0.940 to 0.980", "0.070"],
        ["FIS", "8 of 207", "3", "0.973", "0.955 to 0.988", "0.039"],
    ], top=1.5, first_col=1.2, row_h=0.42)
    body(s, ["Nothing is fitted, so there is no split to respect and every genome can be scored at once, with 2,000 "
             "bootstrap draws.",
             "Even the bottom of the interval clears 0.90 on all seven, against 0.854 for our best model, and across "
             "seven drugs there are 9 false alarms, with CHL the worst and 11 of its 14 misses intermediate strains."],
         top=5.15, height=1.8, spacing=8)


def mic(prs):
    s = blank(prs, "Same story for MIC, only starker")
    body(s, ["The lookup takes the most common MIC per gene combination from train, and EA counts predictions landing "
             "within one dilution."], top=1.5, height=0.7)
    table(s, [
        ["Average over five drugs", "EA", "EA on hard cases", "Exactly right"],
        ["Always guess the most common MIC", "0.884", "0.428", "0.726"],
        ["GCN regression as first built", "0.780", "0.711", "0.229"],
        ["Gene lookup, no network", "0.980", "0.927", "0.814"],
    ], top=2.5, first_col=4.6, row_h=0.45)
    body(s, ["The GCN finishes below the do nothing baseline on four of five drugs, with only CHL saving it, while "
             "the lookup clears the FDA bar on all five and is exactly right four times in five.",
             "For these drugs the gene sets the MIC, and the network adds nothing on top."], top=4.7, height=2.0)


def conclusion(prs):
    s = blank(prs, "Where this leaves us")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Settled"], bold=True, spacing=0)
    body(s, ["A gene lookup beats every model in the project, 0.958 against 0.854 on classification and 0.980 against "
             "0.780 on MIC.",
             "AUG level I is blaCARB, while for CHL and TET the intermediate strains carry no gene at all.",
             "7 of the 20 streptomycin false alarms were a breakpoint mismatch, and our odd resistant strains are not "
             "ordinary strains sitting at 32."], top=1.9, height=2.2, spacing=10)
    text(s, 0.72, 4.1, 11.9, 0.5, ["Next"], bold=True, spacing=0)
    body(s, ["Rewrite the numbers so the lookup sits beside every model, AUG is reported in three levels, and CHL "
             "carries its gene free count.",
             "Then model what the lookup cannot explain, resistant genomes with no gene and level I outside our cohort.",
             "Still chasing our own streptomycin MICs, and the thesis label file if it turns up."],
         top=4.6, height=2.0, spacing=10)


ORDER = [title, overview, aug_table, aug_defs, str_mic, str_rule, str_internal,
         level_I, lr, external, rescore, rule_vs_models, rule_full, mic, conclusion]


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
