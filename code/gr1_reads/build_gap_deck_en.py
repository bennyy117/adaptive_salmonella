"""Deck 53, English version: gaps found when auditing the pipeline from data to model, and what was done.

Same look as the Vietnamese deck (build_gap_deck.py): black on white, no bullets, no dashes in prose.

  .venv-string/bin/python code/gr1_reads/build_gap_deck_en.py
"""
from pathlib import Path
import importlib.util
from pptx import Presentation
from pptx.util import Inches
from pptx.dml.color import RGBColor

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("deck50", ROOT / "code/gr1_geneset/build_detail_deck.py")
bd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bd)
blank, text, head, table, box, arrow = bd.blank, bd.text, bd.head, bd.table, bd.box, bd.arrow
MUTED = bd.MUTED


def head(s, title, sub=None):
    """Chi giu tieu de; dong phu duoi tieu de da bo theo yeu cau ngay 29/11."""
    bd.head(s, title)
OUT = ROOT / "slides/53_gaps_found_and_work_done_english.pptx"


def body(s, lines, top=1.75, size=17, height=5.0, spacing=12):
    return text(s, 0.72, top, 11.9, height, lines, size=size, spacing=spacing)


def s_title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4,
         ["Auditing the pipeline from data to model", "Gaps found and what was done about them"],
         size=38, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Decks 50 and 52 listed every data, code and model step. "
        "This time each step was walked again on the real data to find where it breaks.",
        "Every measurement has a preregistration file written before it ran. Wrong predictions are kept on record.",
    ], size=17, colour=MUTED, spacing=10)
    text(s, 0.72, 6.60, 11.9, 0.4, ["29 November 2026"], size=14, colour=MUTED)


def s_map(prs):
    s = blank(prs)
    head(s, "Where the gaps sit along the pipeline",
         "The seven steps listed earlier. The lines under each box are the result of this audit.")
    steps = [
        ("1  NARMS table", ["4 drugs with labels", "never used"]),
        ("2  Labels", ["two definitions", "side by side"]),
        ("3  Genomes", ["36 resistant genomes", "with no gene"]),
        ("4  Features", ["no naming drift", "across years"]),
        ("5  Splits", ["no new gap", "found"]),
        ("6  Model", ["no new gap", "found"]),
        ("7  Evaluation", ["MIC agreement", "lacks a floor"]),
    ]
    left, width, gap = 0.72, 1.56, 0.163
    for i, (title, sub) in enumerate(steps):
        x = left + i * (width + gap)
        box(s, x, 2.05, width, 1.45, [title] + sub, size=12)
        if i:
            arrow(s, x - gap - 0.01, 2.77, x - 0.01, 2.77)
    box(s, 0.72, 3.95, 11.9, 0.95, [
        "External cohort, 2,675 genomes from 8 serovars, taken from BV BRC",
        "The most serious gap: 75.9 percent of label cells are machine predictions, not measurements",
    ], size=14)
    body(s, [
        "The new gaps cluster in the early steps, where data and labels are produced. "
        "Splits and models were attacked many times between 15 and 21 November, and nothing new turned up here.",
        "So the current limit of the project is label and data quality, not network architecture.",
    ], top=5.20, size=15.5, height=1.6, spacing=8)


def s_summary(prs):
    s = blank(prs)
    head(s, "Six gaps and what was done with each", "Ordered by impact on the conclusions of the project.")
    table(s, [
        ["Step", "Gap found", "What was done"],
        ["External labels", "75.9 percent of label cells are predictions of a BV BRC model",
         "Downloaded again, separated measured labels, measured the main results again"],
        ["Genomes, annotation", "36 resistant genomes carry no resistance gene",
         "Mapped raw reads to see whether assembly dropped the genes"],
        ["Internal labels", "Two code branches treat the intermediate class I differently",
         "Measured the difference, explained it by allele"],
        ["NARMS table", "Labels for STR, NAL, COT, GEN exist but were never used",
         "Tested rule and model on STR in both cohorts"],
        ["MIC evaluation", "Agreement of 0.969 reported without a floor",
         "Computed the floor and the agreement on hard cases"],
        ["18 November conclusions", "Cohort scaling curve measured on machine labels",
         "Ran it again on measured labels, flagged 9 old files"],
    ], top=1.85, first_col=2.6, size=13.5, row_height=0.62)


def s_gap1(prs):
    s = blank(prs)
    head(s, "Gap 1: most external labels are machine predictions",
         "The download step from September took the phenotype column without filtering the evidence column.")
    body(s, [
        "The download step from September took the phenotype column without filtering the evidence column. "
        "BV BRC stores two kinds of record for the same genome: Laboratory Method is a measurement, "
        "Computational Method is a phenotype predicted by an XGBoost model run by BV BRC itself.",
        "20,286 of 26,732 label cells, 75.9 percent, hold only a machine prediction. Serovar Saintpaul has no measured label at all.",
        "In the 668 cells where machine and laboratory disagree, the label used by the project follows the machine in 583.",
        "The machine matches the measurement at 0.94 or above for 8 drugs, but only 0.677 for CHL and 0.638 for GEN.",
        "So what earlier summaries called mixed method labels, or AST artifacts in CHL, GEN and Anatum NAL, "
        "is in fact the error of the BV BRC model.",
        "Only 423 to 826 genomes per drug have a measured label, out of 2,675.",
    ], size=16, spacing=11)


def s_gap1_effect(prs):
    s = blank(prs)
    head(s, "Gap 1: which results stand and which erode",
         "Trained on Typhimurium, tested on the external cohort, mean of 7 drugs.")
    table(s, [
        ["Test labels (train Typhimurium, test external, mean of 7 drugs)", "Accuracy", "AUC", "Resistant cases missed"],
        ["As used, mixed with machine labels", "0.9537", "0.9382", "0.2522"],
        ["Measured labels only", "0.9581", "0.9709", "0.2155"],
        ["Broth dilution labels only", "0.9653", "0.9704", "0.2110"],
    ], top=1.85, first_col=4.4, size=14, row_height=0.42)
    body(s, [
        "Stands: the headline cross serovar transfer result, and every result on broth labels, "
        "because only measured records carry a method name.",
        "Erodes: the AP advantage of the learned model over the catalog lookup rule, leaving out CHL and FIS, "
        "falls from 0.0554 on the labels as used to 0.0043 on measured labels.",
        "Most of the earlier advantage of the learned model was learning to imitate the BV BRC model.",
        "On measured labels, leaving out FIS, the rule misses 2.2 percent of resistant cases and the learned model misses 11.7 percent.",
    ], top=3.95, size=15.5, height=3.0, spacing=10)


def s_rerun(prs):
    s = blank(prs)
    head(s, "Work done: the 18 November curve again, on measured labels",
         "Original code untouched, only the labels changed. 24 cells with enough cases remain, down from 39.")
    table(s, [
        ["Conclusion of 18 November", "On measured labels", "Verdict"],
        ["More genomes add almost nothing", "Too few genomes with measured labels to test", "No longer supported"],
        ["175 genomes reach 96.9 percent of full AP", "175 to 557 genomes: AP up 0.0251, misses 0.30 down to 0.17",
         "Not replicated"],
        ["Serovar diversity adds 0.0628 AP", "Adds 0.0280 at a matched budget of 60 genomes", "Same direction, smaller"],
        ["Learned model beats rule by 0.1600 AP", "0.0906 left, almost all from FIS", "Other six drugs undecided"],
        ["No AP lost outside the serovar", "Still true", "Replicated"],
    ], top=1.85, first_col=3.9, size=13.5, row_height=0.62)
    body(s, [
        "Original code untouched, only the labels changed. 24 cells with enough cases remain, down from 39. "
        "Two sentences must no longer be said: collecting more genomes is useless, and 175 genomes are enough.",
        "The 0.0280 figure is an added measurement, made after the verbatim run was seen to mix quantity with diversity.",
    ], top=5.75, size=15, height=1.2, spacing=8)


def s_gap2(prs):
    s = blank(prs)
    head(s, "Gap 2: 36 resistant genomes with no resistance gene",
         "27 of the 36 are from 2015 and 2016. The question: did assembly drop the genes.")
    body(s, [
        "27 of the 36 are from 2015 and 2016, so the question was whether assembly dropped the genes. "
        "Work done: downloaded raw reads from ENA, took the first 600,000 reads of each genome, about 30 fold depth, "
        "and mapped them to the AMRFinderPlus catalog plus 5 chromosome segments as a depth reference.",
    ], size=16, height=1.2)
    table(s, [
        ["Preregistered check", "Result"],
        ["Positive controls: genes listed by NARMS recovered in the reads", "54 of 54"],
        ["Negative controls: susceptible genomes showing an acquired gene", "0 of 12"],
        ["Multidrug cases with a gene that explains the phenotype", "1 of 16"],
        ["Cases resistant to STR only that carry an STR gene", "0 of 14"],
    ], top=3.05, first_col=8.6, size=14, row_height=0.42)
    body(s, [
        "The assembly dropout hypothesis is rejected. The sequenced DNA does not carry the genes, "
        "so the roughly 3 percent miss rate of the internal cohort cannot be lowered by bioinformatics.",
        "The single case with genes, an isolate from 2019, carries an integron at 0.06 to 0.39 times chromosome depth, so only part of the population has it.",
        "Three explanations remain and cannot be separated here: the tested isolate differs from the sequenced one, AST error, or a mechanism outside the catalog.",
    ], top=5.30, size=14.5, height=1.7, spacing=7)


def s_gap3(prs):
    s = blank(prs)
    head(s, "Gap 3: two code branches use two label definitions",
         "No project document states this. AUG, CHL and FOX numbers from the two branches cannot be compared.")
    table(s, [
        ["Branch", "Intermediate class I", "AUG positives", "CHL", "FOX"],
        ["Graph, gene set, lineage", "Merged into R, as in the label files of the original paper", "139", "126", "71"],
        ["Sequence, reannotation, cohort scaling", "Dropped", "71", "115", "63"],
    ], top=1.95, first_col=4.2, size=13.5, row_height=0.46)
    body(s, [
        "The intermediate class of AUG is not noise, it is an allele effect:",
    ], top=3.55, size=16, height=0.5)
    table(s, [
        ["Allele carried", "AUG MIC", "Category"],
        ["blaCMY-2", "32 in 66 of 66 genomes", "Resistant"],
        ["blaCARB-2", "16 in 64 of 72 genomes", "Intermediate"],
        ["blaTEM-1B", "8 in 38 of 43 genomes", "Susceptible"],
    ], top=4.10, first_col=3.0, size=13.5, row_height=0.42)
    body(s, [
        "This explains why the missed AUG cases of the lineage branch pile up in genomes carrying blaCARB-2. "
        "No project document stated this, so every AUG, CHL or FOX number must now name its branch and label definition.",
    ], top=6.00, size=15, height=1.0)


def s_gap4(prs):
    s = blank(prs)
    head(s, "Gap 4: four drugs with unused labels, and STR is the hard one",
         "The Resistance Pattern column of the NARMS table records resistant cases: STR 153, NAL 28, COT 23, GEN 13.")
    table(s, [
        ["Streptomycin", "Caught", "Missed", "False alarms"],
        ["Internal, official NARMS prediction", "124", "29", "38"],
        ["Internal, logistic regression on 71 alleles, lineage split", "92", "61", "29"],
        ["External, rule, measured broth labels, 381 genomes", "111", "5", "20"],
    ], top=1.95, first_col=6.6, size=14, row_height=0.42)
    body(s, [
        "The Resistance Pattern column of the NARMS table records resistant cases: STR 153, NAL 28, COT 23, GEN 13. "
        "Internal: the rule fails in both directions and the learned model does not rescue it.",
        "External: the disagreement is false alarms caused by aadA1. Genomes carrying only aadA are resistant in 52 percent of cases, "
        "while the pair aph(3'')-Ib plus aph(6)-Id is resistant in 95 percent.",
        "My prediction that the external cohort would also show many misses was wrong: the miss rate is only 0.043.",
        "The two cohorts use two breakpoints, 32 and 64. The idea that internal misses sit next to the breakpoint is unproven, "
        "because the internal table has no STR MIC.",
    ], top=4.00, size=15.5, height=3.0, spacing=10)


def s_gap5(prs):
    s = blank(prs)
    head(s, "Gap 5: MIC agreement lacks a floor, and two checks that found nothing",
         "Essential agreement is the share of MIC predictions within one dilution step of the measurement.")
    body(s, [
        "Essential agreement is the share of MIC predictions within one dilution step of the measurement. "
        "Reported result: mean essential agreement 0.969, above the 90 percent threshold of the FDA.",
        "The floor that was never reported: always guessing the most common MIC already gives 0.82 to 0.94, mean 0.865. "
        "AXO at 0.939 and FOX at 0.918 pass the 90 percent threshold with no model at all.",
        "The model is still clearly above the floor. But on cases whose MIC differs from the most common value, "
        "agreement runs from only 0.69 for FOX up to 0.95.",
        "To do when writing up: report agreement together with the floor and with the hard cases.",
        "Two checks that found no error: the 71 allele panel does not change its naming across years, "
        "and labels are pharmacologically consistent, with no genome resistant to AXO or FOX yet susceptible to AMP.",
    ], size=16, spacing=12)


def s_honest(prs):
    s = blank(prs)
    head(s, "Wrong predictions and mistakes in this audit",
         "Kept on record, as the project convention requires.")
    table(s, [
        ["What I predicted or did", "What happened"],
        ["Machine matches measurement below 0.90 for NAL", "0.996"],
        ["The STR rule misses many cases in the external cohort", "Miss rate 0.043, the main error is false alarms"],
        ["Wrong STR calls sit next to the breakpoint", "Untestable, the old panel has only two levels"],
        ["The curve still saturates with genome count", "AP rises 0.0251, above the 0.02 threshold I set"],
        ["Read judging script compared allele names with family names", "Reported 39 of 54, fixed to 54 of 54"],
        ["Proposed an abstention layer", "Withdrawn: wrong cases carry no signal in the genome"],
    ], top=1.85, first_col=6.4, size=14, row_height=0.50)
    body(s, [
        "Correct predictions: labels mixed with machine predictions, assembly dropout rejected, STR only cases carry no gene.",
    ], top=5.80, size=15, height=0.9)


def s_next(prs):
    s = blank(prs)
    head(s, "Done and still open")
    text(s, 0.72, 1.55, 11.9, 0.4, ["Done"], size=18, bold=True)
    body(s, [
        "Three preregistered measurements: external labels, raw reads, streptomycin.",
        "New table of measured labels: results/gr1_evidence_20261129/external_labels_lab.csv.",
        "The 18 November curve was run again and a correction line was added at the top of 9 old summary files. Both older number checks still pass.",
    ], top=2.05, size=15.5, height=1.9, spacing=8)
    text(s, 0.72, 4.05, 11.9, 0.4, ["Still open"], size=18, bold=True)
    body(s, [
        "Get the streptomycin MIC of the 1,167 internal genomes. CDC moved NARMS Now to another platform and no download path was found yet.",
        "Check the external label table of the thesis, file AMR.tbl.v4, for machine labels. The file is no longer on this machine.",
        "Update the older slides and the thesis according to the corrections above. Nothing has been committed.",
    ], top=4.55, size=15.5, height=2.2, spacing=8)


ORDER = [s_title, s_map, s_summary, s_gap1, s_gap1_effect, s_rerun, s_gap2, s_gap3, s_gap4,
         s_gap5, s_honest, s_next]


def build():
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    bd.PAGE["n"] = 0
    for maker in ORDER:
        maker(prs)
    black = RGBColor(0, 0, 0)
    for slide in prs.slides:
        for shape in slide.shapes:
            frames = []
            if shape.has_text_frame:
                frames.append(shape.text_frame)
            if getattr(shape, "has_table", False) and shape.has_table:
                frames += [c.text_frame for r in shape.table.rows for c in r.cells]
            for frame in frames:
                for para in frame.paragraphs:
                    for run in para.runs:
                        run.font.color.rgb = black
    prs.save(OUT)
    print(f"wrote {OUT} with {len(prs.slides._sldIdLst)} slides")


if __name__ == "__main__":
    build()
