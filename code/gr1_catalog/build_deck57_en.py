"""Deck 57, English: four wrong lines in the gene catalog (08/12/2026).

  python code/gr1_catalog/build_deck57_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/57_catalog.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Four lines of the catalog were wrong,",
                                    "and they were most of the model's lead"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "Last night one mis filed gene explained the model's only win. So I checked all thirty gene "
        "families against all ten drugs, and found three more.",
        "Twelve predictions written down before any of it ran, and two guesses inside them were wrong.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026"])


def method(prs):
    s = blank(prs, "I checked every family against every drug")
    body(s, ["For a family and a drug, I took the genomes that carry that family and carry nothing else the "
             "catalog blames for that drug, so whatever those genomes do is that family acting alone."],
         top=1.5, height=0.9)
    table(s, [
        ["Carried alone, against measured labels", "Genomes", "Resistant", "Rate", "Wilson 95%"],
        ["blaHERA, for ceftriaxone", "23", "0", "0.000", "0.000 to 0.143"],
        ["gyrA, for ciprofloxacin", "93", "0", "0.000", "0.000 to 0.040"],
        ["aph, for gentamicin", "317", "16", "0.051", "0.031 to 0.080"],
        ["ant, missing from gentamicin", "24", "21", "0.875", "0.690 to 0.957"],
    ], top=2.6, first_col=4.4, row_h=0.48)
    body(s, ["Genomes carrying nothing the catalog blames are resistant 0.1 to 1.9 percent of the time, so the "
             "first three are indistinguishable from carrying nothing, and the fourth is nothing like it.",
             "Thresholds fixed in writing first, at 0.25 and 0.75, and never moved."], top=5.1, height=1.6)


def aph(prs):
    s = blank(prs, "A streptomycin operon read as gentamicin")
    body(s, ["The catalog folds genes into families by their first three letters, so strA and strB, which "
             "phosphorylate streptomycin, land in the same family as the gentamicin enzymes."],
         top=1.45, height=0.9)
    table(s, [
        ["What the genome carries", "Genomes", "Resistant", "Old rule says"],
        ["aph(3'')Ib and aph(6)Id, that is strA and strB", "229", "0", "resistant"],
        ["those two plus aph(3')IIa and aph(6)Ic", "34", "0", "resistant"],
        ["aph(3'')Ib on its own", "11", "0", "resistant"],
        ["aadA2 and ant(2'')Ia", "24", "21", "susceptible"],
        ["aac(3)VIa and aadA1", "80", "77", "resistant"],
    ], top=2.5, first_col=5.4, row_h=0.46)
    body(s, ["So a very common streptomycin operon was being called gentamicin resistance in 274 genomes, while "
             "the real gentamicin operon was being called susceptible.",
             "Of the 575 times the old rule called gentamicin resistance, 337 were wrong."], top=5.45, height=1.5)


def two_more(prs):
    s = blank(prs, "The other two fail for different reasons")
    table(s, [
        ["Carried alone, measured MIC", "Genomes", "Median MIC", "Background", "Resistant from"],
        ["gyrA, ciprofloxacin", "17", "0.125", "0.0075", "1"],
        ["blaHERA, ceftriaxone", "23", "0.125", "0.125", "4"],
    ], top=1.5, first_col=4.4, row_h=0.5)
    body(s, ["gyrA does raise the ciprofloxacin MIC, by about sixteen fold and with p below 0.000001 after Holm, but "
             "the highest of those seventeen genomes sits exactly at the breakpoint, so one QRDR mutation lowers "
             "susceptibility without reaching resistance, which is what the textbooks say.",
             "blaHERA does nothing at all: 22 of its 23 genomes sit at 0.125, the same value as a genome carrying "
             "no beta lactamase, and p after Holm is 0.054.",
             "I had predicted blaHERA would still show a shift below the breakpoint. It does not."],
         top=3.1, height=2.8)


def loso(prs):
    s = blank(prs, "I tested the fix on serovars I had not used")
    body(s, ["The fix comes out of the data, so scoring it on that same data proves nothing. Instead I held one "
             "serovar out, derived the catalog from the other seven, and scored it on the one held out."],
         top=1.45, height=0.9)
    table(s, [
        ["Pooled over 8 held out serovars and 10 drugs", "Missed", "False alarms", "F1"],
        ["Original catalog", "87 cells, 0.0353", "511 cells, 0.0360", "0.8883"],
        ["Revised catalog, out of sample", "89 cells, 0.0361", "95 cells, 0.0067", "0.9627"],
    ], top=2.5, first_col=5.6, row_h=0.5)
    body(s, ["All eight rounds found blaHERA and gyrA and aph on their own, and seven of eight found ant, so this "
             "is not one serovar driving it.",
             "Two more resistant cases missed, four hundred and sixteen fewer false alarms."], top=4.4, height=1.6)


def internal(prs):
    s = blank(prs, "And on a cohort it had never seen")
    body(s, ["The revised catalog was derived from eight external serovars. The internal cohort is Typhimurium, "
             "which is none of them, and not one of its genomes went into the revision."], top=1.45, height=0.9)
    table(s, [
        ["Internal cohort, 1,167 genomes", "Missed", "False alarms", "Gentamicin F1"],
        ["Original catalog", "46 cells", "162 cells", "0.200"],
        ["Revised catalog", "46 cells", "66 cells", "0.774"],
    ], top=2.5, first_col=5.6, row_h=0.5)
    body(s, ["Ninety six false alarms gone, not one resistant case newly missed.",
             "Worth saying where the bug lives: the allele rule written off the NARMS table never had it, it came "
             "in with the unified family layer of 20 November, and every external comparison since has carried it."],
         top=4.4, height=1.8)


def gap(prs):
    s = blank(prs, "This was 84 percent of the model's lead")
    table(s, [
        ["Average precision, 41 cells, 9 drugs", "Model ahead by", "Interval"],
        ["Model against the original catalog", "0.0597", "0.0169 to 0.1197"],
        ["Model against the revised catalog", "0.0097", "crosses zero"],
        ["Revised catalog against the original", "0.0500", "0.0120 to 0.1016"],
    ], top=1.6, first_col=6.0, row_h=0.5)
    body(s, ["0.0500 of 0.0597 is 84 percent, and what is left cannot be told apart from nothing.",
             "The model really did beat the original catalog, with an interval clear of zero. It was beating our "
             "bookkeeping.",
             "One correction to last night: those average precision numbers used twenty random tie breaks, whose "
             "sampling error reaches 0.02 on a small cell. Everything here uses two hundred."],
         top=3.8, height=2.8)


def allele(prs):
    s = blank(prs, "At allele resolution gentamicin goes too")
    body(s, ["Writing the gentamicin rule from the enzymes rather than the families, that is aac(3) and aac(6')II "
             "and ant(2''), and giving the model the 75 allele columns instead of 30 families:"],
         top=1.45, height=0.9)
    table(s, [
        ["Average precision", "Model ahead by", "Interval"],
        ["Gentamicin, against the revised families", "0.0645", "0.0140 to 0.1181"],
        ["Gentamicin, against the allele rule", "0.0406", "crosses zero"],
        ["All 41 cells, against the best rule", "lookup ahead 0.0039", "crosses zero"],
    ], top=2.5, first_col=6.0, row_h=0.5)
    body(s, ["Four of the six gentamicin cells are positive, but one serovar, Infantis, supplies 0.205 of it.",
             "The allele rule itself barely beats the four line family fix, 0.9270 against 0.9165 on F1, and on the "
             "internal cohort the two agree cell for cell. The win was the four lines, not the finer vocabulary."],
         top=4.7, height=1.9)


def nothing_left(prs):
    s = blank(prs, "No single family is left to add")
    body(s, ["With the catalog fixed, I let the rule take one more family for each drug, choosing it on seven "
             "serovars and scoring it on the eighth."], top=1.45, height=0.9)
    table(s, [
        ["Best single family added", "Chosen on seven", "Gain, held out"],
        ["blaFOX for ampicillin, parC for ceftriaxone and cefoxitin", "looks better", "0.0000"],
        ["Any family, any of the nine drugs with enough cells", "looks better", "0.0000"],
        ["Same scan, choosing and scoring on all the data", "gentamicin", "0.0156"],
    ], top=2.5, first_col=6.6, row_h=0.5)
    body(s, ["Every family it picks is a rare one, and every gain evaporates on a serovar it did not choose on.",
             "This is the cleanest example in the project of what picking features on your test set looks like, "
             "and the answer is 0.0156 of nothing."], top=4.6, height=1.7)


def fis(prs):
    s = blank(prs, "The last gap, and half of it is the scale")
    body(s, ["Sulfisoxazole survives both the catalog fix and the allele vocabulary: the model is ahead by 0.0191, "
             "interval 0.0027 to 0.0378, positive in four of six cells. So I went looking for what it knows."],
         top=1.45, height=1.0)
    table(s, [
        ["Sulfisoxazole, 1,709 labels, rule is carries sul", "Count"],
        ["Resistant with no sul gene, missed by the rule", "11"],
        ["Carries sul and is not resistant, false alarms", "12"],
        ["Of those 11, how many any added family rescues", "0"],
        ["Model's AUC among the genomes that carry sul", "0.559"],
        ["Gap closed by ranking the lookup on family count", "51 percent"],
    ], top=2.5, first_col=6.6, row_h=0.46)
    body(s, ["The eleven carry less than a background genome does, the twelve still sit in the top fifteen percent "
             "of the model's scores, and no family added to sul saves a single case.",
             "So it found no mechanism and suppressed no false alarm. Ranking the lookup by how many other "
             "families a genome carries, which is knowledge free, closes half the gap, so half of it is the "
             "scale and not the model. The other half, 0.018, I still cannot account for."],
         top=5.35, height=1.9)


def conclusion(prs):
    s = blank(prs, "Where this leaves us")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Settled"], bold=True, spacing=0)
    body(s, ["Four lines of the catalog were wrong. Fixing them cuts false alarms from 511 cells to 95 out of "
             "sample, costs two missed cases, and holds up on a cohort and a serovar it was never fitted to.",
             "Those four lines were 84 percent of what the learned model had over the gene lookup, and after them "
             "the two cannot be told apart anywhere except sulfisoxazole.",
             "Twelve of twelve predictions held, which I do not read as a good sign: three of them were near "
             "certain before I started."], top=1.9, height=2.4, spacing=10)
    text(s, 0.72, 4.4, 11.9, 0.5, ["Next"], bold=True, spacing=0)
    body(s, ["Hand four lines to whoever owns canon.py, and split the aph and aac families there, since folding "
             "genes by their first three letters is where this came from.",
             "Find out what the model knows about sulfisoxazole, or stop using it as an argument.",
             "Still unanswered from earlier rounds: split on era instead of at random, and ask whoever holds the "
             "cohort about the 2015 and 2016 batch."], top=4.9, height=2.1, spacing=10)



def dinh_chinh(prs):
    """Them dem thu nam (08/12/2026): dinh chinh sau kiem toan doc lap, xem KIEM_TOAN_VI.md."""
    s = blank(prs, "Corrections from the fifth night's audit")
    body(s, ['Every number on the slides that follow reproduces. The readings below do not; deck 64 has the detail.'], top=1.2, height=0.5)
    table(s, [['Slide', 'Correction'], ['3', 'Only 15 of the 51 listed pairs could be tested, so three wrongly listed pairs is a lower bound; the external cohort holds 131 isolates twice'], ['5', 'The highest gyrA genome sits at MIC 1, resistant under CLSI; measured MICs put gyrA alone at intermediate in 15 of 17, so the line holds only for a resistant target'], ['5', 'About sixteen fold used a halved censored median; the data support at least eightfold'], ['7', 'Internally the three ant carriers are all susceptible, so the added line goes the wrong way there'], ['11', "51 percent is of the family model's lead, 0.0365, leaving 0.0177; across tie rules 42 to 64 percent, and one serovar holds 75 percent"]], top=1.75, first_col=1.5, row_h=0.5)


ORDER = [title, dinh_chinh, method, aph, two_more, loso, internal, gap, allele, nothing_left, fis, conclusion]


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
