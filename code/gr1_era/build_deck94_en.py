"""Deck 94, English: the thirty fourth night, read level screen and replication (22/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/94_missing_from_reads.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The missing gene is missing", "from the sequenced DNA as well"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "I streamed the raw reads of every genome the rule misses and searched them for every known gene of the drug's class. "
        "In 34 of 38 internal cells and 21 of 21 external cells, from five other serovars, the gene is simply not in the DNA that was "
        "sequenced, at normal coverage and without even a trace. The other four are a catalogue gap, not a dropout.",
        "So no missed cell comes from the assembly or the gene caller losing a gene. NARMS sequences one culture at a state "
        "laboratory and tests another at CDC, and CDC keeps a column for isolates that lost resistance on retest. The residual is "
        "a property of the samples, not of the bioinformatics.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["22 December 2026, thirty fourth night"])


def fg_slide(prs):
    s = blank(prs, "Not in the assembly, not in the reads")
    table(s, [
        ["Internal cohort, 38 missed cells in 21 genomes", "Cells"],
        ["No gene of the drug class anywhere in the reads", "34"],
        ["Gene present, and it is blaCARB 2 for amoxicillin clavulanate", "4"],
        ["Trace of a gene at 1 to 20 percent of single copy depth", "0"],
        ["Genomes with no resistance allele that carry any such gene in the reads", "0 of 16"],
        ["Coverage of missed genomes relative to controls", "1.02"],
    ], top=1.35, first_col=8.6, row_h=0.47)
    body(s, ["FG1, FG2 and FG4 held. FG3 failed in a useful way: I expected any gene found to be one the catalogue already "
             "lists, which would mean the assembly had dropped it. All four are blaCARB 2, which the catalogue does not list for "
             "amoxicillin clavulanate, so those four misses are a catalogue gap.",
             "All ten positive controls show the rule's gene at 0.83 to 2.61 times single copy depth, and every gene the "
             "assemblies called is present in the reads. The instrument works."], top=4.55, height=2.4)


def fl_slide(prs):
    s = blank(prs, "The same in five other serovars")
    table(s, [
        ["External cohort, preregistered before the internal result was seen", "Result"],
        ["Missed cells with a gene of the drug class in the reads", "0 of 21"],
        ["Genomes with no resistance allele carrying any such gene", "0 of 11"],
        ["Positive controls showing the rule's gene", "9 of 9"],
        ["Negative controls carrying a gene of the drug class", "0 of 13"],
    ], top=1.45, first_col=8.6, row_h=0.50)
    body(s, ["All four FL predictions held. The missed genomes come from Anatum, Enteritidis, Infantis, Newport and Saintpaul. "
             "A Heidelberg one was excluded by the preregistered rule because its linked read run has not a single read "
             "matching mdsA or mdsB, which nearly every Salmonella enterica carries; the public record has most likely linked the "
             "wrong run. I note it as an example of record mismatch and do not use it as evidence."], top=4.3, height=2.2)


def nhieu_lop_slide(prs):
    s = blank(prs, "Many classes missed at once")
    table(s, [
        ["Missed genomes with no gene in the reads", "Internal", "External"],
        ["Genomes", "17", "11"],
        ["Missed in two or more drug classes", "9", "5"],
        ["Missed in three or more classes", "3", "2"],
        ["Largest single case", "7 drugs, 4 classes", "5 drugs, 3 classes"],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["This count is descriptive, not preregistered. A genome that carries no resistance gene yet tests resistant to "
             "ampicillin, chloramphenicol, sulfisoxazole and tetracycline at once is the shape of a whole multidrug element "
             "present in the tested culture and absent from the sequenced one, or of two different isolates. An unknown "
             "chromosomal mechanism would have to cover four unrelated classes at the same time."], top=4.3, height=2.2)


def narms_slide(prs):
    s = blank(prs, "Two cultures in two laboratories")
    body(s, ["The NARMS methods document says that participating state public health laboratories sequence and serotype each "
             "isolate before shipping it to CDC for susceptibility testing, and that CDC then matches the two records. A NARMS "
             "technical workshop confirms that most human isolates are sequenced at the state laboratory and physically shipped.",
             "The isolate level NARMS Now download has a column named Is Lost Resistance On Retest, which a CDC presenter "
             "described as marking isolates that seem to have lost their resistance plasmid and that might account for "
             "discrepancies between genotype and phenotype. The project's copy of the data lacks that column. A public copy on "
             "Dryad needs a login, so I stopped there and left a script that joins it automatically.",
             "So the idea itself is not new. What is new is measuring its trace, and now confirming it in the reads."],
         top=1.45, height=5.2)


def fk_slide(prs):
    s = blank(prs, "The length signal only holds for gene free genomes")
    table(s, [
        ["Missed genomes versus their genotype twins", "n", "Median length difference", "Shorter", "One sided p"],
        ["External, all", "26", "minus 350 bp", "14", "0.258"],
        ["External, no resistance allele", "13", "minus 56096 bp", "11", "0.005"],
        ["External, some allele", "13", "plus 24544 bp", "3", "0.997"],
        ["Internal, no resistance allele", "16", "minus 11516 bp", "13", "0.019"],
    ], top=1.45, first_col=5.0, row_h=0.47)
    body(s, ["FK1 held only by the letter and FK2, FK3 and FK4 failed: pooled, the external cohort does not reproduce night "
             "twenty six. Split by whether the genome carries any resistance allele, the gene free ones are shorter in both "
             "cohorts. I thought of that split after seeing the pooled result, so it is a hypothesis for a third cohort, not a "
             "finding."], top=4.4, height=2.2)


def nhieu_do_slide(prs):
    s = blank(prs, "Measurement noise cannot produce these gaps")
    table(s, [
        ["Discordant identical genotype pairs, internal", "Two or more doublings apart"],
        ["Observed, 29906 pairs with labelled cells", "0.9993"],
        ["Noise model, off by one with probability 0.025 each way", "0.0256"],
        ["Noise model, off by one with probability 0.15 each way", "0.1765"],
        ["Observed, pairs involving an intermediate cell, tetracycline", "0.0099"],
    ], top=1.45, first_col=8.4, row_h=0.50)
    body(s, ["A model calculation, not a prediction. If twins shared their true MIC and differed only by plus or minus one "
             "doubling of measurement error, at most about one in six discordant pairs could be two doublings apart even under "
             "poor reproducibility. Almost all of them are. Where real one step noise exists, around the intermediate band, it "
             "looks exactly like the model."], top=4.3, height=2.2)


def tally(prs):
    s = blank(prs, "Twenty predictions, seven wrong")
    table(s, [
        ["Round", "Predictions", "Wrong"],
        ["FG, the read screen on missed cells", "4", "FG3"],
        ["FH, the instrument on controls", "4", "FH2"],
        ["FJ, assembly against reads on 50 genomes", "4", "FJ3, FJ4"],
        ["FK, the length signal on eight serovars", "4", "FK2, FK3, FK4"],
        ["FL, the read screen on the external cohort", "4", "none"],
    ], top=1.35, first_col=6.4, row_h=0.47)
    body(s, ["Stated confidence averaged 62.6 percent and predicted 7.5 misses; I made 7. Across nights two to thirty four: 552 "
             "real tests, 175 wrong. FH2 and FJ3 are definition errors: a negative control for a miss in a gene carrying genome "
             "carries the same gene, and the database splits floR into two names. During debugging I printed the result of one "
             "negative control before scoring; the scorer was already written and was not changed."], top=4.4, height=2.5)


def conclusion(prs):
    s = blank(prs, "What the paper can now claim")
    body(s, ["Missed resistance in genomes without resistance genes is not a bioinformatic failure. In both cohorts the gene of "
             "the drug class is absent from the sequenced DNA itself, and no missed cell anywhere was an assembly or annotation "
             "dropout.",
             "Together with discordant twins being two or more doublings apart, many classes missed at once, and the NARMS "
             "workflow of two cultures in two laboratories, the residual is best read as divergence between the tested and the "
             "sequenced culture.",
             "The assembly length signal is weaker than I said: it holds only for gene free genomes and needs a third cohort."],
         top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Still open"], bold=True, spacing=0)
    body(s, ["Joining the CDC lost on retest column, which needs a manual download, and a third cohort for the gene free split."],
         top=5.7, height=0.6, spacing=6)


ORDER = [title, fg_slide, fl_slide, nhieu_lop_slide, narms_slide, fk_slide, nhieu_do_slide, tally, conclusion]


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
