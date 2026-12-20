"""Deck 70, English: the eleventh night, rounds BH, BI, BJ (08/12/2026).

Moi con so chep tu part_bh_console.txt, part_bi_console.txt, part_bj_console.txt va khoi
"dem thu muoi mot" cua verify.py.

  python code/gr1_era/build_deck70_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/70_panel.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["The catalog is finished, and three",
                                    "other things are not"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "I opened the 52 missed cells that sit in genomes carrying genes, the only place a missing catalog "
        "line could hide. Exactly one of them is worth a rule change.",
        "Bad assembly is now ruled out as an explanation, the annotation versions are not, and the public "
        "NARMS table turns out to be censored in a way that forbids the question I asked last night.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, eleventh night"])


def bi_table(prs):
    s = blank(prs, "What the 52 remaining misses are")
    table(s, [
        ["Missed cells in genomes that carry at least one allele", "Cells"],
        ["Genome carries alleles only for other drug classes", "44"],
        ["Genome carries an allele of the right class that the rule does not count", "8"],
        ["Genome carries one of the nine alleles NCBI could not assign", "0"],
    ], top=1.5, first_col=7.6, row_h=0.52)
    body(s, ["These 52 are the only place in the project where a missing catalog line could still be hiding, "
             "since the other 50 misses sit in genomes that carry nothing at all.",
             "They are spread over twelve drugs with streptomycin the largest at 29 percent, they live in 37 "
             "genomes, and 16 of them fall in genomes already named in the list sent to the laboratory."],
         top=3.7, height=2.6)


def bi_eight(prs):
    s = blank(prs, "Seven of the eight are the rule being right")
    table(s, [
        ["Genome", "Drug", "Allele of the same class", "Is the rule wrong"],
        ["590.14845 and two more", "ceftriaxone", "blaTEM 1", "no, narrow spectrum"],
        ["192955.369", "ceftriaxone, cefoxitin", "blaTEM 1", "no, same reason"],
        ["590.14940", "gentamicin", "aph(3') Ia", "no, kanamycin enzyme"],
        ["192955.369", "kanamycin", "aac(3) Id, aadA7", "no, neither acts there"],
        ["590.16884", "kanamycin", "aac(6') Ib4", "possibly yes"],
    ], top=1.45, first_col=3.6, row_h=0.52)
    body(s, ["The one candidate is the allele whose own record disagrees with itself: of the three "
             "AMRFinderPlus tables on disk, two file aac(6') Ib under GENTAMICIN and one under AMIKACIN "
             "KANAMYCIN TOBRAMYCIN, and round AV took the majority.",
             "So out of 23,540 labelled cells, the number a new catalog line could still repair is one, and "
             "it turns on a disagreement inside NCBI's own table. The catalog work is done."],
         top=5.2, height=1.95)


def bj_assembly(prs):
    s = blank(prs, "Bad assembly is not the explanation")
    table(s, [
        ["Among the 984 genomes carrying no allele", "With a resistant label", "Without"],
        ["mdsA or mdsB called partial", "0 of 28", "10 of 956"],
        ["mdsA or mdsB missing altogether", "1 of 28", "2 of 956"],
    ], top=1.5, first_col=6.2, row_h=0.52)
    body(s, ["Every Salmonella carries the mdsA and mdsB efflux pumps, so how they are called measures the "
             "assembly without reference to resistance. The resistant gene free genomes are not worse "
             "assemblies: none of the 28 has a partial call for either pump, and p is 1.00 and 0.083.",
             "Among genomes that do carry alleles, having a partial call does not raise the miss rate either: "
             "0.0192 against 0.0254, odds ratio 0.75, p 0.68. I predicted the opposite and I was wrong in the "
             "direction that makes the case cleaner."], top=3.8, height=2.8)


def bj_version(prs):
    s = blank(prs, "Two annotation versions in one table")
    table(s, [
        ["AMRFinderPlus version", "Genomes", "With a wrong cell", "Rate"],
        ["4.2.5", "2,246", "144", "0.0641"],
        ["4.2.7", "272", "29", "0.1066"],
    ], top=1.5, first_col=5.6, row_h=0.52)
    body(s, ["Fisher p is 0.015, and the newer reference database calls 0.892 more alleles per genome, 2.968 "
             "against 2.076, with p below 0.00001. More genes found means more false alarms, which is what "
             "the table shows.",
             "The version travels with the submission batch, so this may be a batch effect rather than a "
             "software effect. Either way the project is reporting figures from a table that mixes two "
             "annotation runs, and that should be made uniform before anything is published."],
         top=3.8, height=2.8)


def bh_censored(prs):
    s = blank(prs, "The public NARMS MICs are censored")
    table(s, [
        ["Drug", "MIC values ever reported", "Values among resistant cells", "Breakpoint"],
        ["ampicillin", "1, 2, 4, 32", "32 only", "32"],
        ["amoxicillin with clavulanate", "1 to 32", "32 only", "32"],
        ["chloramphenicol", "2 to 32", "32 only", "32"],
        ["sulfisoxazole", "16 to 256", "256 only", "512"],
        ["cefoxitin", "1 to 32", "32 only", "32"],
        ["ceftriaxone", "0.25 to 64", "4, 8, 16, 32, 64", "4"],
        ["tetracycline", "4 to 32", "16, 32", "16"],
    ], top=1.45, first_col=4.6, row_h=0.47)
    body(s, ["Deck 69 promised to preregister the per drug version of last night's measure. I did, and five "
             "of the seven internal drugs turn out to have exactly one resistant dilution, because the public "
             "table reports the panel ceiling with no greater than sign. The question cannot be asked there.",
             "Sulfisoxazole is worth its own line: resistant cells read 256 while the breakpoint is 512, so "
             "that column cannot be compared to the breakpoint at all."], top=5.5, height=1.8)


def bh_result(prs):
    s = blank(prs, "Where it can be asked, the answer is large")
    table(s, [
        ["Resistant cells with a measured MIC", "At the drug's lowest resistant dilution", "Higher", "Ratio"],
        ["Streptomycin, the one new drug that resolves two levels", "15 of 33, or 0.4545", "10 of 414, or 0.0242", "18.8"],
        ["Internal and new drugs pooled", "", "", "1.84"],
        ["External cohort, three drugs that resolve (for reference)", "2 of 19, or 0.1053", "19 of 863, or 0.0220", "4.78"],
    ], top=1.5, first_col=5.6, row_h=0.56)
    body(s, ["Nearly half the streptomycin resistant isolates at the lowest reported dilution are missed by "
             "the lookup, against two percent of those higher up. The preregistered prediction passes there "
             "and on the pooled figure, and fails internally for the reason on the last slide.",
             "The reference figure differs from the 2.50 that round BF reported after the fact because the two "
             "definitions treat the greater than sign differently. Tonight's is the preregistered one."],
         top=4.4, height=2.5)


def tally(prs):
    s = blank(prs, "Eleven nights of predictions")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["BH, distance to the breakpoint, preregistered", "6", "BH1, BH4, BH5, BH6", "none"],
        ["BI, what the 52 misses are", "6", "BI6", "none"],
        ["BJ, assembly and annotation version", "6", "BJ1, BJ4", "none"],
        ["Eleven nights, every round", "204", "58", "30"],
        ["Counting genuine tests only", "174", "56", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Seven wrong out of eighteen. Four of them are BH, and all four fail for one reason: a public "
             "table that reports a ceiling instead of a value. That is worth more than the prediction was.",
             "BJ1 and BJ4 are the useful failures: fragmentation does nothing, and the annotation version does "
             "something I had assumed it would not."], top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "What changes in the hand over")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Closed tonight"], bold=True, spacing=0)
    body(s, ["The catalog. One optional line remains, aac(6') Ib for kanamycin, and it rests on a "
             "disagreement inside NCBI's own tables. Bad assembly is ruled out for the gene free genomes."],
         top=1.75, height=1.3, spacing=8)
    text(s, 0.72, 3.2, 11.9, 0.5, ["New tonight"], bold=True, spacing=0)
    body(s, ["Re annotate everything with one AMRFinderPlus version before publishing: the table currently "
             "mixes 4.2.5 and 4.2.7, and the newer database calls almost one more allele per genome."],
         top=3.65, height=1.2, spacing=8)
    text(s, 0.72, 4.9, 11.9, 0.5, ["Say it with every miss rate"], bold=True, spacing=0)
    body(s, ["The public NARMS MIC column is censored at the panel ceiling for five of seven drugs, so no "
             "distance to the breakpoint can be computed there, and sulfisoxazole's resistant cells read "
             "below their own breakpoint."], top=5.35, height=1.7, spacing=8)


def dinh_chinh_16(prs):
    """Them dem thu muoi sau (08/12/2026): chenh allele giua hai phien ban la thanh phan serovar, xem deck 75."""
    s = blank(prs, "Correction, added on the sixteenth night")
    body(s, ["Slides 6 and 10 read the two annotation versions as the newer database finding more genes, 0.892 more "
             "alleles per genome. Held within serovar the difference is 0.198. The 272 genomes annotated with 4.2.7 "
             "are mostly Kentucky and Heidelberg, two serovars that carry many alleles, and only three alleles exist "
             "under the newer version alone, one genome each.",
             "The gap in wrong cells does survive stratification, odds ratio 1.715, and it is false alarms, 36 of 42 "
             "wrong cells. So the version marks a batch whose phenotypes disagree with its genes, mostly streptomycin "
             "with aadA1. Re annotating is still good hygiene; it is unlikely to remove the gap. The other slides "
             "stand, and deck 75 has the detail."], top=1.5, height=5.0)


ORDER = [title, dinh_chinh_16, bi_table, bi_eight, bj_assembly, bj_version, bh_censored, bh_result, tally, conclusion]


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
