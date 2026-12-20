"""Deck 75, English: the sixteenth night, rounds BW, BX, BY (08/12/2026).

Moi con so chep tu part_bw_console.txt, part_bx_console.txt, part_by_console.txt va khoi
"dem thu muoi sau" cua verify.py.

  python code/gr1_era/build_deck75_en.py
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
OUT = ROOT / "slides/75_lineage.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The paper's GCN learns less",
                                    "than a lineage lookup"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Its graphs contain no acquired resistance gene, its nodes carry no identity, and five summary numbers "
        "per graph nearly match it. Simply knowing each genome's lineage beats it on every drug.",
        "Also tonight: the annotation version gap turns out to be a batch, and a model checked against the rule "
        "raises its own alarm when it decays.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, sixteenth night"])


def bw_fact(prs):
    s = blank(prs, "Not one acquired resistance gene is in the GCN's graphs")
    table(s, [
        ["Accessory columns behind the graphs", "Count"],
        ["All columns", "18,125"],
        ["Mapped to a reference protein, so they become nodes", "812, as 810 proteins"],
        ["Named like resistance genes", "35"],
        ["Of those, nodes: aphA, aadA, aac(6'), each in 1,154 or more of 1,167 genomes", "3"],
        ["Acquired genes among the nodes: tet(A), sul1, sul2, floR, aadA1, blaTEM and the rest", "none"],
    ], top=1.5, first_col=9.4, row_h=0.5)
    body(s, ["The graph keeps only proteins found in the reference Typhimurium proteome, so plasmid resistance "
             "genes never enter it, nor do last night's markers. And each node carries three numbers, its degree, "
             "mean STRING score and protein length, with nothing that says which protein it is.",
             "This is a lookup on files that were on disk all along, not a prediction."], top=4.7, height=2.2)


def bw_table(prs):
    s = blank(prs, "Five numbers per graph almost match it, lineage beats it")
    table(s, [
        ["ROC area, 234 test genomes", "GCN", "Five graph numbers", "Lineage only", "Same nodes, named", "Accessory"],
        ["Ampicillin", "0.789", "0.763", "0.909", "0.923", "0.981"],
        ["Amoxicillin clavulanate", "0.835", "0.792", "0.910", "0.880", "0.979"],
        ["Ceftriaxone", "0.669", "0.749", "0.891", "0.926", "1.000"],
        ["Chloramphenicol", "0.848", "0.837", "0.891", "0.881", "0.905"],
        ["Cefoxitin", "0.649", "0.566", "0.758", "0.819", "0.965"],
        ["Mean", "0.758", "0.741", "0.872", "0.886", "0.966"],
    ], top=1.45, first_col=3.6, row_h=0.48)
    body(s, ["Same split and labels as the published model. Its ordering is about what five summary numbers of "
             "its graphs give, and below what knowing each genome's lineage cluster gives on every drug. Told which "
             "protein each node is, a plain sparse model on the same nodes reaches 0.886."], top=5.0, height=1.6)


def bw_meaning(prs):
    s = blank(prs, "Two design choices threw the signal away")
    body(s, ["The input drops every gene that is not in the reference proteome, which is where resistance lives in "
             "these genomes. The node features drop identity, so the network cannot tell one protein from another "
             "except by its degree and length. What is left to learn is which lineage a genome resembles.",
             "Round Q was right that the zero F1 was a threshold artefact, and round BV that a better cut does not "
             "save it. Tonight says why: there was never a resistance mechanism in front of it.",
             "For the final report this matters more than any threshold. The GCN should be described as a lineage "
             "detector on graphs without resistance genes, not as a model of resistance mechanisms."],
         top=1.5, height=5.0)


def bx_table(prs):
    s = blank(prs, "The annotation gap is a batch, not extra genes")
    table(s, [
        ["External cohort", "AMRFinderPlus 4.2.5", "4.2.7"],
        ["Genomes", "2,246", "272"],
        ["Share with a wrong cell", "0.0641", "0.1066"],
        ["Odds ratio, crude and within serovar", "", "1.742 and 1.715"],
        ["False alarms among wrong cells", "0.598", "0.857"],
        ["Extra alleles per genome, crude and within serovar", "", "0.887 and 0.198"],
    ], top=1.5, first_col=6.0, row_h=0.5)
    body(s, ["Held within serovar, the newer version finds only 0.2 more alleles per genome, and just three "
             "alleles exist under it alone, one genome each. Yet the excess survives stratification and it is "
             "false alarms: 36 on 24 genomes, 13 of them streptomycin, most from aadA1.",
             "So the version label marks a batch whose phenotypes disagree with its genes. Round BJ's reading, "
             "that the new database finds more genes, is corrected, and deck 70 carries a correction slide."],
         top=4.7, height=2.3)


def by_table(prs):
    s = blank(prs, "Disagreeing with the rule is a label free alarm")
    table(s, [
        ["L1, disagreement between model and rule", "Training era, cross validated", "Deployed era", "Ratio"],
        ["Accessory, forward in time", "0.0144", "0.0234", "1.63"],
        ["Accessory, backward in time", "0.0145", "0.0096", "0.66"],
        ["Plus 30 families, forward in time", "0.0035", "0.0036", "1.03"],
    ], top=1.5, first_col=5.0, row_h=0.55)
    body(s, ["A deployment never has this year's phenotypes, but it can always run the lookup on the same genomes. "
             "The disagreement rose by 63 percent exactly where the model decayed and stayed flat or fell where it "
             "did not.",
             "Across drugs its rise tracks each drug's forward penalty, Spearman 0.81 on seven points. If a learned "
             "model ever runs next to the rule, this is the number to watch."], top=4.0, height=2.6)


def tally(prs):
    s = blank(prs, "Twelve predictions, two wrong")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["BW, where the GCN's ordering comes from", "4", "none", "none"],
        ["BX, the annotation version gap", "4", "BX3, BX4", "none"],
        ["BY, a label free alarm", "4", "none", "none"],
        ["Sixteen nights, every round", "282", "77", "43"],
        ["Counting genuine tests only", "239", "73", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["The two wrong ones are honest misses: I half expected the gap to be extra genes, and it is a batch. "
             "The calibration warning stands: everything I rated between 55 and 85 percent passed, seven of seven. "
             "Over two nights, 25 predictions and 2 wrong against about 9 expected."], top=4.6, height=2.2)


def conclusion(prs):
    s = blank(prs, "What changes in the record")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Corrected tonight"], bold=True, spacing=0)
    body(s, ["Round BJ's reading that the newer annotation finds more genes: within serovar it finds 0.2 more, and "
             "the gap is a batch. Deck 70 now carries a correction slide."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["New tonight"], bold=True, spacing=0)
    body(s, ["The paper's GCN sees no acquired resistance gene and ranks below a lineage lookup. A model checked "
             "against the rule raises its own alarm when it decays."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["For the report"], bold=True, spacing=0)
    body(s, ["Describe the GCN as a lineage detector on graphs without resistance genes, not as a model of "
             "resistance mechanisms."], top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Still open"], bold=True, spacing=0)
    body(s, ["The 24 genomes of the 4.2.7 batch with false alarms, alongside the strain archive questions."],
         top=6.55, height=0.5, spacing=8)


def dinh_chinh_17(prs):
    """Them dem thu muoi bay (08/12/2026): GCN la cua GR1, khong phai cua bai bao."""
    s = blank(prs, "Correction, added on the seventeenth night")
    body(s, ["Slides 1 and 9 call the model the paper's GCN. It is the GR1 GCN, the GR1 project's architecture carried "
             "over to the paper's Salmonella data, and that changes how slides 3 and 5 should be read.",
             "No acquired resistance gene is in the graphs because on this data the GR1 step that filtered AMR and "
             "virulence proteins for Klebsiella could not be repeated, and the reference proteome behind the graphs "
             "has no plasmid genes. That is a consequence of the adaptation, not of the GR1 design. Nodes without "
             "identity are the GR1 design.",
             "Every number stands. The Klebsiella version was not tested here, so the report should say plainly which "
             "of the two findings belongs to which."], top=1.5, height=5.2)


def dinh_chinh_20(prs):
    """Them dem thu hai muoi (08/12/2026): GCN da cong bo co dau ra sup."""
    _DC20.slide(prs, blank, body, "75")


ORDER = [title, dinh_chinh_17, bw_fact, bw_table, bw_meaning, bx_table, by_table, tally, conclusion, dinh_chinh_20]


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
