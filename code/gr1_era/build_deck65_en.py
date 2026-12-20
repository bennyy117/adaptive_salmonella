"""Deck 65, English: the sixth night, rounds AR, AS, AT, a deck number check and three papers (08/12/2026).

Moi con so chep tu part_ar, part_as, part_at, soat_so_deck va Y_VAN_VI.md. Ma so mau viet "2015AM 3013"
(dau cach thay gach noi, vi luat trinh bay cam gach noi); ma dung nam trong hoi_lab_bo_gen.csv.

  python code/gr1_era/build_deck65_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/65_donor.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Four anomalous phenotypes belong",
                                    "to the specimen next door"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Three preregistered rounds, a machine check of every number on the last eight decks, and three "
        "papers read against the findings.",
        "The anomalous genomes now have named candidate donors, ciprofloxacin has a rule that works where "
        "it can be scored, and the gentamicin line holds in three serovars.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, sixth night"])


def ar_test(prs):
    s = blank(prs, "An anomalous phenotype matches the next specimen")
    table(s, [
        ["Specimens within this many numbers", "Matches", "Expected by chance", "p", "Same region only, p"],
        ["1", "3", "0.19", "0.0008", "0.0024"],
        ["2, the preregistered window", "4", "0.26", "0.0002", "0.0004"],
        ["5", "5", "0.41", "0.0001", "0.0005"],
    ], top=1.5, first_col=4.8, row_h=0.5)
    body(s, ["For each of the sixteen resistant genomes that carry no gene family, I looked for a specimen a "
             "few numbers away whose genotype on the seven drugs equals its phenotype exactly, and compared "
             "with the same genomes dropped at random among gene free genomes of their year.",
             "Two of the four were anecdotes I had declared before running, and those alone already give p of "
             "0.025, so that test does not count as new. The part that counts is the other fourteen: two "
             "matches against 0.25 expected, p of 0.021."], top=3.75, height=3.0)


def ar_pairs(prs):
    s = blank(prs, "The four pairs, one with identical MICs")
    table(s, [
        ["Anomalous genome", "Phenotype", "Neighbour", "Clusters", "Genes apart", "MIC steps apart"],
        ["2015AM 3013", "AMP CHL FIS TET", "2015AM 3012", "98 and 75", "833", "0 on seven drugs"],
        ["2019AM 3554", "all seven drugs", "2019AM 3555", "90 and 105", "729", "1"],
        ["2016AM 2416", "AMP", "2016AM 2415", "90 and 90", "316", "1"],
        ["2016AM 2417", "AMP", "2016AM 2415", "90 and 90", "328", "3"],
    ], top=1.5, first_col=2.6, row_h=0.5)
    body(s, ["Every neighbour is a concordant genome that carries the genes for exactly the phenotype the "
             "anomalous genome reports, and none of them is the same strain: the closest pair is 316 genes "
             "apart, where a strain is 10 at most.",
             "Specimen 3013 reports the seven MICs of specimen 3012 to the dilution, while its own genome sits "
             "in a different lineage. The exact identifiers are in hoi_lab_bo_gen.csv."], top=4.2, height=2.6)


def ar_meaning(prs):
    s = blank(prs, "Plasmid loss cannot explain these four")
    table(s, [
        ["Explanation", "It predicts", "What the four pairs show"],
        ["Mix up with the next specimen, at testing or at sequencing", "a match with an unrelated neighbour",
         "yes, 316 to 833 genes apart"],
        ["Plasmid loss in the strain itself", "a match only with a near identical neighbour", "no pair within 10 genes"],
        ["Results shifted by one row", "the donor receives a susceptible result", "no false alarm among the 5 donors"],
    ], top=1.45, first_col=4.6, row_h=0.62)
    body(s, ["A lineage 98 genome cannot lose a plasmid and end up with the ACSSuT profile and the exact MICs of "
             "the lineage 75 specimen beside it. What the test cannot separate is the testing bench from the "
             "sequencing bench, although specimen 3554 was sequenced promptly, so revival from storage does "
             "not apply to it.",
             "Twelve of the sixteen have no matching neighbour within two numbers, so for most of them the "
             "donor, if there is one, is not an adjacent specimen in this cohort."], top=4.2, height=2.7)


def papers(prs):
    s = blank(prs, "A NARMS study retested every discordant isolate")
    table(s, [
        ["Source, read tonight", "What it reports"],
        ["McDermott and colleagues 2016, 640 NARMS isolates",
         "about 10 percent of isolates discordant at first testing; all retested; afterwards 20 of 1,727 "
         "resistant results unexplained"],
        ["Neuert and colleagues 2018, 3,491 English isolates",
         "one isolate predicted fully susceptible by genotype yet resistant"],
        ["CDC NARMS panel table",
         "AMP, CHL, FOX and AUG tested up to the resistance breakpoint, sulfisoxazole only to 256 against 512"],
    ], top=1.45, first_col=4.8, row_h=0.62)
    body(s, ["A mismatch between genome and phenotype at first testing is ordinary in this workflow, and the "
             "remedy is to test again. Whether the 2015 and 2016 batch was ever retested is exactly the "
             "question for the lab.",
             "The panel table also confirms round AH: a resistant cell there can only ever read the top "
             "concentration."], top=4.35, height=2.5)


def as_table(prs):
    s = blank(prs, "Counting quinolone determinants predicts the MIC class")
    table(s, [
        ["Determinants: QRDR mutations plus plasmid genes", "Susceptible", "Intermediate", "Resistant"],
        ["None", "1,495", "3", "0"],
        ["Exactly one", "1", "14", "1"],
        ["Two or more", "0", "0", "0"],
    ], top=1.5, first_col=6.4, row_h=0.5)
    body(s, ["On 1,514 external genomes with a measured ciprofloxacin MIC and full QRDR data, the count rule "
             "agrees with the MIC class in 1,509. One determinant means intermediate, as McDermott found in "
             "17 of 18 isolates, and every genome with one QRDR mutation is nalidixic acid resistant, 9 of 9.",
             "Sensitivity for non susceptibility came out 15 of 18, under my bar of 0.90, after repairing a key "
             "join I found broken tonight. All three misses are nalidixic acid resistant with wild type QRDR, "
             "and round AU found no gyrB or parE change in them: a mechanism outside every table we have."],
         top=3.75, height=3.0)


def as_missing(prs):
    s = blank(prs, "The resistant genomes are the ones we lost")
    table(s, [
        ["External genomes recorded resistant to ciprofloxacin", "Genomes"],
        ["Total, mostly Kentucky ST198 and Infantis ST32", "87"],
        ["With a broth dilution MIC; their lab results are disk zones", "0"],
        ["With the unified gene annotation", "1"],
        ["With gyrA position 87 in the QRDR table", "0"],
        ["Carrying gyrA S83F and parC S80I, post hoc", "70"],
    ], top=1.45, first_col=8.0, row_h=0.46)
    body(s, ["So resistance itself cannot be scored. The partial residues suggest the count rule would call "
             "most of them resistant, but that is post hoc and on incomplete data.",
             "The hand over changes from not evaluable to: use the count rule for non susceptibility on MIC "
             "labels, never the binary list, never the recorded letters, and reannotate the Kentucky and "
             "Infantis genomes before claiming anything about resistance."], top=4.5, height=2.4)


def at_ant(prs):
    s = blank(prs, "Iterating the audit rescues the ant line")
    table(s, [
        ["Carry ant and no other GEN family, after the first pass", "Isolates", "Resistant"],
        ["Saintpaul", "24", "22"],
        ["Heidelberg", "8", "7"],
        ["Infantis", "2", "2"],
    ], top=1.5, first_col=7.0, row_h=0.48)
    body(s, ["Round J built the solo set for ant while aph was still listed for gentamicin. A second pass, after "
             "aph is dropped, finds the line in three serovars and keeps it when Saintpaul is left out; leave "
             "one serovar out then recovers the whole improvement, 184 wrong cells down to 164.",
             "Two caveats stay: internally 0 of 3 carriers are resistant, and ant puts the MIC at the "
             "breakpoint while NARMS now lists 8 and the project used 16. Adding blaFOX to AMP and AUG saves 3 "
             "misses at no cost, on 2 genomes only."], top=3.65, height=3.1)


def deck_check(prs):
    s = blank(prs, "A machine check of 1,454 numbers on eight decks")
    table(s, [
        ["Every number on decks 57 to 64, both languages", "Count"],
        ["Numbers checked against their own rounds' outputs", "1,454"],
        ["Not found there, all traced by hand", "132"],
        ["Discrepancies", "2"],
        ["Share of simulated typos the check catches", "54 percent"],
    ], top=1.5, first_col=7.4, row_h=0.48)
    body(s, ["The two discrepancies are small: deck 58 writes under 0.0870 where half of 0.1732 is 0.0866, and "
             "deck 61 counts 4,006 dropped columns against 4,066 while saying 4,073.",
             "My first version matched against every number in every output and found nothing wrong, which "
             "turned out to mean it could catch nothing. This is my own check of my own decks, not the audit "
             "that ran out of quota."], top=4.1, height=2.8)


def tally(prs):
    s = blank(prs, "Eighteen predictions, four wrong, eight not new")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not new tests"],
        ["AR, the neighbour test", "6", "0", "3"],
        ["AS, ciprofloxacin", "6", "2", "4"],
        ["AT, the catalog", "4", "1", "1"],
        ["AU, the quinolone misses", "2", "1", "0"],
    ], top=1.5, first_col=5.0, row_h=0.5)
    body(s, ["AR1 passed, but the two anecdotes I declared already implied it. AS1, AS2, AS4 and AS5 were largely "
             "predictable from last night's table by gene family. AT4 was nearly guaranteed by the one blaFOX "
             "cell I knew about.",
             "Over six nights: 114 predictions and 32 wrong; counting only genuine tests, 94 and 31 wrong, "
             "about a third."], top=4.1, height=2.6)


def conclusion(prs):
    s = blank(prs, "What changes in the hand over")
    text(s, 0.72, 1.35, 11.9, 0.5, ["Ask the lab"], bold=True, spacing=0)
    body(s, ["Sixteen named genomes, now with candidate donors: whether 3013 and 3012, 3554 and 3555, and 2415, "
             "2416 and 2417 were tested or sequenced side by side, and whether the 2015 and 2016 batch was ever "
             "retested."], top=1.8, height=1.3, spacing=8)
    text(s, 0.72, 3.2, 11.9, 0.5, ["Hand over"], bold=True, spacing=0)
    body(s, ["Drop blaHERA from AXO and aph from GEN, add ant to GEN, add blaFOX to AMP and AUG, and replace "
             "the ciprofloxacin list with a count rule. Agree the gentamicin breakpoint first."],
         top=3.65, height=1.2, spacing=8)
    text(s, 0.72, 4.95, 11.9, 0.5, ["Still open"], bold=True, spacing=0)
    body(s, ["Ciprofloxacin resistance needs the Kentucky and Infantis genomes reannotated. Twelve of the "
             "sixteen anomalous genomes have no adjacent donor, and three ciprofloxacin cases point to a mechanism "
             "outside every table we have."], top=5.4, height=1.5, spacing=8)


ORDER = [title, ar_test, ar_pairs, ar_meaning, papers, as_table, as_missing, at_ant, deck_check, tally,
         conclusion]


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
