"""Deck 76, English: the seventeenth night, the GR1 correction and rounds BZ, CA, CB (08/12/2026).

Moi con so chep tu part_bz_console.txt, part_ca_console.txt, part_cb_console.txt va khoi
"dem thu muoi bay" cua verify.py.

  python code/gr1_era/build_deck76_en.py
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
OUT = ROOT / "slides/76_inside.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Inside a lineage,", "the GR1 GCN ranks backwards"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "The night opens with a correction: the GCN is the GR1 architecture carried over to the paper's data, not the "
        "paper's model. Then three rounds on signal within a lineage, yearly deployment of the best model, and the "
        "alarm under a change of serovar.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, seventeenth night"])


def correction(prs):
    s = blank(prs, "First, the GCN is GR1's, not the paper's")
    body(s, ["Decks 74 and 75 called it the paper's GCN. The project's own notes say otherwise: it is the GR1 "
             "architecture, which on Klebsiella used AMR and virulence filtered proteins, applied to the paper's "
             "Salmonella data. The paper supplied the data, not the model.",
             "That splits last night's finding in two. No acquired resistance gene in the graphs comes from the "
             "adaptation, since this data allowed no AMR filter and the reference proteome has no plasmid genes. Nodes "
             "without identity are the GR1 design. Both decks now carry a correction slide; every number stands."],
         top=1.5, height=5.0)


def bz_table(prs):
    s = blank(prs, "Within a lineage, its ordering points the wrong way")
    table(s, [
        ["ROC area within the same lineage cluster", "Coarse clusters, 1,872 pairs", "Fine clusters, 830 pairs"],
        ["GR1 GCN", "0.397", "0.309"],
        ["Five graph numbers", "0.376", "0.302"],
        ["Same nodes, named", "0.649", "0.571"],
        ["Accessory matrix", "0.900", "0.818"],
    ], top=1.5, first_col=5.6, row_h=0.52)
    body(s, ["Not a coin flip but worse: inside a lineage the GCN ranks resistant genomes below susceptible ones, while "
             "lineage explains 60 percent of the variance in its scores.",
             "My guess that resistant isolates have fewer nodes was wrong: every graph number on its own sits near 0.5 "
             "within clusters. The reversal is in the combination the model learned."], top=4.3, height=2.4)


def ca_table(prs):
    s = blank(prs, "Retrained yearly, the family model trails by seven")
    table(s, [
        ["Test year", "Resistant", "Rule: missed, false alarms", "30 families alone", "Accessory plus families"],
        ["2017", "98", "1, 3", "4, 3", "5, 3"],
        ["2018", "130", "1, 1", "4, 1", "7, 3"],
        ["2019", "116", "7, 1", "8, 1", "8, 1"],
        ["2020 to 2022", "164", "0, 2", "0, 1", "3, 2"],
        ["Six years", "508", "9, 7", "16, 6", "23, 9"],
    ], top=1.5, first_col=2.4, row_h=0.5)
    body(s, ["Given only the rule's own inputs, the sparse model misses 16 against the rule's 9 and raises one false "
             "alarm fewer. Adding the accessory matrix makes it worse, 23, which is last night's markers again.",
             "So the best model the project has comes close to the lookup and does not pass it, and the lookup needs no "
             "training."], top=4.7, height=2.2)


def cb_table(prs):
    s = blank(prs, "The alarm rings where a new serovar breaks the model")
    table(s, [
        ["Held out serovar", "Disagreement, baseline", "Deployed", "Ratio", "Serovar penalty"],
        ["Infantis", "0.0013", "0.0203", "16.3", "0.0273"],
        ["Heidelberg", "0.0040", "0.0127", "3.2", "0.0119"],
        ["Anatum", "0.0023", "0.0043", "1.9", "none"],
        ["Five others", "0.0027 to 0.0033", "0 to 0.0024", "0 to 0.8", "none"],
    ], top=1.5, first_col=3.2, row_h=0.5)
    body(s, ["Pooled, the alarm rings at 1.94, and loudest exactly on the two serovars where the model fails. But the "
             "rank correlation I committed to is 0.37, below the 0.5 line: six serovars have no penalty to rank, and "
             "Anatum rings without one. CB2 fails, and I keep the statistic as chosen."], top=4.2, height=2.2)


def tally(prs):
    s = blank(prs, "Eleven predictions, three wrong")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["BZ, signal within a lineage", "4", "none", "none"],
        ["CA, yearly deployment with families", "4", "CA2, CA4", "none"],
        ["CB, the alarm under serovar change", "3", "CB2", "none"],
        ["Seventeen nights, every round", "293", "80", "43"],
        ["Counting genuine tests only", "250", "76", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Calibration is closer this time: about 4.65 misses expected from my stated confidences, 3 observed. CA4 "
             "failed on ties at zero, which I should have seen coming."], top=4.6, height=1.6)


def conclusion(prs):
    s = blank(prs, "What changes in the record")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Corrected tonight"], bold=True, spacing=0)
    body(s, ["The GCN is the GR1 architecture on the paper's data, not the paper's model; decks 74 and 75 carry "
             "correction slides."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["New tonight"], bold=True, spacing=0)
    body(s, ["Inside a lineage the GR1 GCN ranks backwards. Retrained yearly, a sparse model on the rule's own inputs "
             "misses 16 against 9. The alarm points at the serovars where the model fails."], top=3.35, height=1.1,
         spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["For the report"], bold=True, spacing=0)
    body(s, ["Keep the two GCN findings apart: the missing resistance genes come from the adaptation, the missing node "
             "identity from GR1's design."], top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Still open"], bold=True, spacing=0)
    body(s, ["The flagged genomes for the strain archive, and one annotation version."], top=6.55, height=0.5, spacing=8)


def dinh_chinh_20(prs):
    """Them dem thu hai muoi (08/12/2026): GCN da cong bo co dau ra sup."""
    _DC20.slide(prs, blank, body, "76")


ORDER = [title, correction, dinh_chinh_20, bz_table, ca_table, cb_table, tally, conclusion]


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
