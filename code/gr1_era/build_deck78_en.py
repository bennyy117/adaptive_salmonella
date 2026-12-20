"""Deck 78, English: the nineteenth night, rounds CG, CH, CI (08/12/2026).

Moi con so chep tu part_cg_console.txt, part_ch_console.txt, part_ci_console.txt va khoi
"dem thu muoi chin" cua verify.py.

  python code/gr1_era/build_deck78_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
import sys as _sys  # noqa: E402
_sys.path.insert(0, str(ROOT / "code/gr1_era"))
import dinh_chinh_20_en as _DC20  # noqa: E402
import dinh_chinh_20b_en as _DC20B  # noqa: E402
OUT = ROOT / "slides/78_sources.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Counting intermediate flips", "one drug in both cohorts"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "On the external cohort too, counting intermediate as resistant lets the model beat the lookup on amoxicillin "
        "clavulanate, this time through blaTEM in Saintpaul.",
        "Also tonight: text labels carry about twice the rule's errors, and inside a lineage the rule separates best.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, nineteenth night"])


def ci_table(prs):
    s = blank(prs, "Outside Typhimurium, intermediate flips AUG too")
    table(s, [
        ["External cohort, nine drugs", "Rule, total errors", "Family model, total errors"],
        ["Project labels, intermediate dropped", "157", "150"],
        ["Intermediate counted as resistant", "302", "251"],
        ["Of which AUG misses, of 270 positives", "108", "53"],
    ], top=1.5, first_col=5.6, row_h=0.55)
    body(s, ["Counting intermediate also brings in 1,410 AUG MIC records the project's labels never used, and on them the rule "
             "misses 108 positives. So the dependence on the label definition is not peculiar to Typhimurium.",
             "Two of my three predictions were empty by construction: on cells that carry both labels the two labellings are "
             "identical, since only intermediate cells differ. I count them as predictions but not as tests."],
         top=4.0, height=2.8)


def ci_genes(prs):
    s = blank(prs, "Here the intermediates carry blaTEM, mostly in Saintpaul")
    table(s, [
        ["Missed AUG positives, external", "Missed positives carrying it", "Negatives carrying it"],
        ["blaTEM", "93", "199"],
        ["blaHERA", "17", "6"],
        ["blaCARB", "1", "1"],
    ], top=1.5, first_col=5.6, row_h=0.52)
    body(s, ["93 of the 108 sit at MIC 16, the intermediate value; 83 are Saintpaul and 19 Heidelberg. Inside the internal "
             "Typhimurium cohort the same role was played by blaCARB. Clavulanate inhibits both enzymes, so both give "
             "intermediate rather than resistant.",
             "But blaTEM is no clean marker here: 199 negative genomes carry it too. And the blaCARB line cannot be tested out "
             "of sample at all, since only two external carriers have an AUG MIC."], top=3.8, height=2.8)


def cg_table(prs):
    s = blank(prs, "Text labels carry about twice the rule's errors")
    table(s, [
        ["Nine drugs, external", "Rule calls", "False alarm rate", "Resistant", "Miss rate"],
        ["Label from the lab's text", "746", "0.0563", "730", "0.0356"],
        ["Label from the MIC", "1,746", "0.0292", "1,733", "0.0219"],
    ], top=1.5, first_col=4.0, row_h=0.55)
    body(s, ["Streptomycin's pattern holds in direction, not size: 1.93 times the false alarms and 1.63 times the misses. My "
             "prediction of at least double missed by a hair.",
             "Gentamicin is the sharpest case, 22 false alarms in 77 text labelled calls against 17 in 221 on MIC labels, then "
             "chloramphenicol; nalidixic acid runs the other way. A cheap check follows: where the rule disagrees with a text "
             "label, look for the MIC before trusting the label."], top=3.6, height=2.9)


def ch_table(prs):
    s = blank(prs, "Inside a lineage the rule separates best, narrowly")
    table(s, [
        ["ROC area within lineage clusters, seven drugs, 52,645 pairs", "Value"],
        ["Gene lookup", "0.895"],
        ["L1 on the accessory matrix", "0.865"],
        ["L1 on the 30 families", "0.834"],
        ["For reference, the GR1 GCN on its test set", "0.397"],
    ], top=1.5, first_col=8.6, row_h=0.5)
    body(s, ["The rule wins inside lineages on six of seven drugs, but it stays short of the 0.93 I predicted. A lookup scores 0 "
             "or 1, so every resistant genome it misses inside a large lineage becomes a run of ties."], top=4.3, height=1.8)


def tally(prs):
    s = blank(prs, "Nine predictions, four wrong, two empty")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["CG, label source", "3", "CG1", "none"],
        ["CH, separation within lineage", "3", "CH1, CH3", "none"],
        ["CI, intermediate outside", "3", "CI1", "CI2, CI3 empty"],
        ["Nineteen nights, every round", "311", "88", "45"],
        ["Counting genuine tests only", "266", "84", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Two GR1 GCN experiments are still training as I write: one gives every node an identity, the other also adds the "
             "resistance gene families as nodes. They belong to the next deck."], top=4.6, height=1.8)


def conclusion(prs):
    s = blank(prs, "What changes in the record")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Narrowed tonight"], bold=True, spacing=0)
    body(s, ["The central claim depends on the label definition in both cohorts, always through amoxicillin clavulanate."],
         top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["New tonight"], bold=True, spacing=0)
    body(s, ["Text labels double the rule's errors, a cheap target for label checks. Inside lineages the rule separates best."],
         top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["For the report"], bold=True, spacing=0)
    body(s, ["Report the lookup against the models under both labellings, and say which genes drive the difference."],
         top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Running now"], bold=True, spacing=0)
    body(s, ["The GR1 GCN with node identity, and with resistance gene families added as nodes."], top=6.55, height=0.5, spacing=8)


def dinh_chinh_20(prs):
    """Them dem thu hai muoi (08/12/2026): GCN da cong bo co dau ra sup."""
    _DC20.slide(prs, blank, body, "78")


def dinh_chinh_20b(prs):
    """Them dem thu hai muoi: phan lam sau cua CC, CI va CE2 la tai phat hien."""
    _DC20B.slide(prs, blank, body, "78")


ORDER = [title, dinh_chinh_20, dinh_chinh_20b, ci_table, ci_genes, cg_table, ch_table, tally, conclusion]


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
