"""Deck 77, English: the eighteenth night, rounds CC, CD, CE (08/12/2026).

Moi con so chep tu part_cc_console.txt, part_cd_console.txt, part_ce_console.txt va khoi
"dem thu muoi tam" cua verify.py.

  python code/gr1_era/build_deck77_en.py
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
OUT = ROOT / "slides/77_labels.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Under the paper's own labels,", "the rule loses one drug"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Count intermediate as resistant, as the paper's label files do, and learned models beat the lookup on amoxicillin "
        "clavulanate. The reason is one gene family the catalog leaves out on purpose.",
        "Also tonight: the GR1 GCN's reversal inside lineages replicates, and the streptomycin false alarms turn out to be a "
        "labelling breakpoint.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, eighteenth night"])


def cc_table(prs):
    s = blank(prs, "With intermediate counted, the models win on one drug")
    table(s, [
        ["Five drugs, 1,167 genomes", "Positives", "Rule: missed, false alarms", "L1 accessory at 0.5", "L1 families at 0.5"],
        ["Project labels, resistant only", "519", "22, 2", "53, 11", "30, 1"],
        ["Paper labels, intermediate counted", "606", "104, 2", "69, 25", "43, 6"],
        ["Of which amoxicillin clavulanate", "139", "73, 0", "7, 11", "5, 5"],
    ], top=1.5, first_col=4.0, row_h=0.55)
    body(s, ["On the other four drugs the rule still wins under either labelling. On amoxicillin clavulanate it misses 73 of "
             "139 positives while both models miss five to seven, so in total errors the models come out ahead, 94 and 49 "
             "against 106.",
             "Two of my predictions failed on a yardstick I chose badly: the rule calls only 66 genomes for 139 positives, so "
             "at its budget every method misses at least 73."], top=4.0, height=2.8)


def cc_carb(prs):
    s = blank(prs, "The intermediates carry blaCARB, left out on purpose")
    table(s, [
        ["Amoxicillin clavulanate, NARMS call", "Intermediate, 68", "Resistant, 71", "Susceptible carriers"],
        ["blaCARB", "64", "4", "5"],
        ["blaCMY", "0", "66", "0"],
        ["blaTEM", "2", "1", "45"],
    ], top=1.5, first_col=4.6, row_h=0.52)
    body(s, ["CARB is inhibited by clavulanate, so it yields intermediate, not resistant, and the catalog rightly leaves it out "
             "of the resistant call. Under labels that count intermediate, the models simply learned blaCARB. My first guess, "
             "blaTEM, was wrong: two of 68.",
             "Add blaCARB to the AUG line and the rule's total errors under the paper's labels fall to 43, below 49 and 94. That "
             "was found after looking, so the external cohort tests it next."], top=3.8, height=2.8)


def cd_table(prs):
    s = blank(prs, "Across eras the reversal holds, and lineage still wins")
    table(s, [
        ["ROC area across eras, mean of both directions", "GR1 GCN", "Lineage lookup"],
        ["Ampicillin", "0.807", "0.886"],
        ["Amoxicillin clavulanate", "0.802", "0.917"],
        ["Ceftriaxone", "0.656", "0.886"],
        ["Chloramphenicol", "0.660", "0.889"],
        ["Cefoxitin", "0.663", "0.845"],
    ], top=1.5, first_col=7.0, row_h=0.48)
    body(s, ["Inside lineages the cross era GCN ranks backwards again, 0.454 over 17,950 pairs. And I predicted lineages would "
             "not carry across eras; they do, since only 6 to 20 percent of test genomes sit in clusters absent from the other "
             "era, and the lookup beats the GCN on every drug."], top=4.6, height=2.0)


def ce_table(prs):
    s = blank(prs, "The streptomycin false alarms are a labelling breakpoint")
    table(s, [
        ["Genomes the rule calls resistant", "Count", "Labelled susceptible", "Share"],
        ["Label from the lab's text", "203", "50", "0.246"],
        ["Label from the MIC", "428", "6", "0.014"],
    ], top=1.5, first_col=5.0, row_h=0.55)
    body(s, ["Of the 24 false alarms with a recorded MIC, 21 sit at 16 or 32 mg/L, eighteen of them at 32, a value the project's "
             "own MIC rule calls resistant. The labs that wrote susceptible used a higher breakpoint.",
             "So the aadA line for streptomycin stands. Text labels need their standard and year, and where both exist the MIC "
             "should win. The thirteen streptomycin false alarms of the 4.2.7 batch belong here."], top=3.6, height=2.8)


def tally(prs):
    s = blank(prs, "Nine predictions, four wrong")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["CC, the paper's labels", "4", "CC2, CC3, CC4", "none"],
        ["CD, the GCN across eras", "2", "CD2", "none"],
        ["CE, streptomycin false alarms", "3", "none", "none"],
        ["Eighteen nights, every round", "302", "84", "43"],
        ["Counting genuine tests only", "259", "80", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Calibration matched tonight, 3.75 misses expected and 4 observed. Two post hoc guesses also failed and were "
             "corrected within the night: the intermediates carry blaCARB, not blaTEM."], top=4.6, height=1.8)


def conclusion(prs):
    s = blank(prs, "What changes in the record")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Narrowed tonight"], bold=True, spacing=0)
    body(s, ["The central claim holds under the project's labels. Under the paper's labels it fails on amoxicillin clavulanate, "
             "because of blaCARB."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["New tonight"], bold=True, spacing=0)
    body(s, ["Streptomycin text labels disagree with MIC labels at 32 mg/L. The GR1 GCN's reversal inside lineages holds "
             "across eras."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["For the report"], bold=True, spacing=0)
    body(s, ["State the label definition next to every claim that the lookup beats the models."], top=4.95, height=1.1,
         spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Next"], bold=True, spacing=0)
    body(s, ["Test the blaCARB line out of sample on the external cohort."], top=6.55, height=0.5, spacing=8)


def dinh_chinh_20(prs):
    """Them dem thu hai muoi (08/12/2026): GCN da cong bo co dau ra sup."""
    _DC20.slide(prs, blank, body, "77")


def dinh_chinh_20b(prs):
    """Them dem thu hai muoi: phan lam sau cua CC, CI va CE2 la tai phat hien."""
    _DC20B.slide(prs, blank, body, "77")


ORDER = [title, dinh_chinh_20, dinh_chinh_20b, cc_table, cc_carb, cd_table, ce_table, tally, conclusion]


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
