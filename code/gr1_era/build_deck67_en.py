"""Deck 67, English: the eighth night, rounds AY, AZ, BA (08/12/2026).

Moi con so chep tu part_ay_console.txt, part_az_console.txt, part_ba_console.txt va khoi "dem thu tam"
cua verify.py. Ten allele va ma bo gen viet dau cach thay gach noi, nhu deck 65 va 66.

  python code/gr1_era/build_deck67_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/67_floor.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["What the lookup still gets wrong",
                                    "is a few dozen samples, not the catalog"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Across sixteen drugs the misses and the false alarms both pile into the same handful of genomes, "
        "far beyond what their gene content explains.",
        "I also measured the label noise floor from 131 samples recorded twice, and audited the one line "
        "this project was about to hand over as a code change.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, eighth night"])


def ba_test(prs):
    s = blank(prs, "Wrong cells pile into a few genomes")
    table(s, [
        ["Sixteen drugs, 23,540 labelled cells", "Observed", "Null, conditioned on genotype", "p"],
        ["Genomes with 3 or more misses", "9", "0.03 on average", "0.0001"],
        ["Pairs of misses inside one genome", "176", "4.4", "0.0001"],
        ["Genomes with 3 or more false alarms", "12", "1.86 on average", "0.0001"],
        ["Pairs of false alarms inside one genome", "238", "43.2", "0.0001"],
    ], top=1.5, first_col=5.4, row_h=0.5)
    body(s, ["102 misses and 179 false alarms in all. The null keeps each drug's count fixed and redistributes "
             "it among the genomes where that kind of error is even possible, so a genome carrying no gene is "
             "not credited with an impossible success.",
             "I predicted the false alarms would not concentrate, and that the errors there would belong to the "
             "rules rather than to the samples. That prediction is wrong, and wrong in the direction that makes "
             "the finding stronger."], top=4.3, height=2.6)


def ba_two(prs):
    s = blank(prs, "Two populations, not one error rate")
    table(s, [
        ["Genomes", "Count", "Resistant cells", "Misses", "Rate"],
        ["Carrying no resistance allele at all", "984", "50", "50", "1.0000"],
        ["Carrying at least one allele", "1,534", "3,284", "52", "0.0158"],
    ], top=1.5, first_col=5.4, row_h=0.5)
    body(s, ["The first row is true by construction, since a genome with no gene is called susceptible "
             "everywhere, but the size of it is not: half of every miss the lookup makes across sixteen drugs "
             "sits in genomes that carry nothing at all.",
             "So the residual miss rate the project quotes is not a floor spread evenly over cells. It is two "
             "populations stacked on top of each other, and only the second one is about the catalog."],
         top=3.3, height=3.0)


def ba_list(prs):
    s = blank(prs, "The genomes to ask the laboratory about")
    table(s, [
        ["Genome", "Serovar", "Labelled", "Misses", "Alleles carried"],
        ["58712.82", "Anatum", "13", "8", "dfrA51"],
        ["590.14838", "Enteritidis", "10", "6", "none"],
        ["58712.80", "Anatum", "13", "5", "none"],
        ["590.12643", "Heidelberg", "11", "4", "none"],
        ["590.12893", "Heidelberg", "12", "0, with 6 false alarms", "blaCMY 2, sul2, tet(A)"],
        ["58712.78", "Anatum", "13", "0, with 6 false alarms", "ten alleles"],
    ], top=1.45, first_col=2.4, row_h=0.5)
    body(s, ["Twenty one genomes in all, nine resistant on many drugs while carrying nothing, twelve armed with "
             "a full cassette while recorded susceptible. The two shapes are mirror images of one sample and "
             "one genome that do not belong together.",
             "The file hoi lab ngoai cohort.csv carries the list with the drugs, the alleles and a question for "
             "each kind. None of the nine appears among the duplicated samples of the next slide."],
         top=5.25, height=1.85)


def az_floor(prs):
    s = blank(prs, "The label noise floor is 0.0033")
    table(s, [
        ["131 samples recorded under two genome keys", "Value"],
        ["Cells where both keys carry a label, nineteen drugs", "1,505"],
        ["Cells where the two labels disagree", "5"],
        ["Disagreement rate", "0.0033"],
        ["Wrong cells of the machine lookup on those same keys", "31 of 3,438, or 0.0090"],
    ], top=1.5, first_col=6.8, row_h=0.5)
    body(s, ["Four of the five are streptomycin, and in each one key carries a letter a laboratory wrote while "
             "the other carries a measured MIC, two sources reaching opposite verdicts on one sample.",
             "I gave myself a one in three chance that the noise floor would swallow the lookup's error. It does "
             "not: the lookup is wrong about three times as often as the data contradicts itself, so what is "
             "left to explain is real."], top=4.4, height=2.4)


def az_broken(prs):
    s = blank(prs, "Three of my six tests had no content")
    body(s, ["I meant those 131 pairs to be technical replicates, two independent assemblies of one sample, and "
             "I preregistered three predictions about how well the gene calls would agree. Then the run showed "
             "that all 131 pairs share one assembly accession: the two keys are the same assembly filed twice "
             "under different taxon identifiers. Identical gene calls were guaranteed before I started.",
             "The column that says so sits in the same table I read while writing the preregistration, and I "
             "did not look at it. This is the lesson of the fifth night in a new costume: check whether the "
             "answer is already on disk, including when the answer is that the test cannot inform you.",
             "What survives is the label comparison on the previous slide, because the two keys do carry two "
             "different sets of laboratory records. And one practical finding: 428 label cells exist on only "
             "one key of a pair, all 131 for amoxicillin with clavulanate and 130 for ciprofloxacin, so "
             "dropping duplicates by keeping the first key would throw away 258 labels. Merge the two records "
             "instead."], top=1.45, height=5.4)


def ay_honest(prs):
    s = blank(prs, "The one line we were about to hand over")
    table(s, [
        ["Seven drugs pooled, tested on the old era", "Cross era miss rate", "Nonzero columns"],
        ["L2 at C of 1, what the code does now", "0.2663", "4,066"],
        ["L2 with C chosen honestly", "0.3099", "4,066"],
        ["L1 with C chosen honestly", "0.1308", "78"],
        ["L1 with C chosen on the test era", "0.1090", ""],
        ["L1 at C of 1, the number round U published", "0.1259", "60"],
        ["The gene lookup, which trains on nothing", "0.0702", ""],
    ], top=1.45, first_col=5.6, row_h=0.48)
    body(s, ["Round U picked C by scoring five grid points on the very era it then used to report the "
             "improvement, and gave L2 only its default. Here C is chosen by cross validation inside the "
             "training era alone, over seven values, for both penalties.",
             "The recommendation survives comfortably. The published number does not: the honest figure is "
             "0.1308, and the selection was worth 0.0218 of apparent improvement."], top=4.9, height=2.2)


def ay_grid(prs):
    s = blank(prs, "The grid stopped one notch short")
    table(s, [
        ["L1, tested on the old era", "C 0.1", "C 0.3", "C 1", "C 3", "C 10"],
        ["Cross era miss rate", "0.3099", "0.1550", "0.1259", "0.1162", "0.1162"],
        ["Gap against the random split", "0.0988", "0.0339", "0.0170", "0.0058", "0.0092"],
        ["Nonzero columns", "14", "24", "60", "88", "142"],
    ], top=1.5, first_col=4.6, row_h=0.5)
    body(s, ["Round U swept C from 0.01 to 1 and took the last point, which is the edge of its own grid. The "
             "good region lies past that edge, and at C of 3 the era penalty is 0.0058, which is not a reduced "
             "penalty but very nearly none.",
             "Round U warned that the true optimum might sit between 1 and 0.1. It sits between 1 and 10. And "
             "L2 with an honestly chosen C is worse than L2 at its default, so the advantage of L1 is real "
             "rather than a mistuned default."], top=3.8, height=2.8)


def ay_seed(prs):
    s = blank(prs, "One cell, five seeds, a range of 0.034")
    table(s, [
        ["L2 at C of 1, random split, old era", "Seed 20261208", "1", "2", "3", "4"],
        ["Missed cells out of 413", "53", "59", "67", "63", "63"],
        ["Miss rate", "0.1283", "0.1429", "0.1622", "0.1525", "0.1525"],
    ], top=1.5, first_col=4.8, row_h=0.5)
    body(s, ["Round P published 0.1356 for this cell and round U published 0.1477. Both sit inside the range "
             "above: they never disagreed, they were two seeds.",
             "Every era gap this project reports is a deterministic cross era number minus a random split "
             "number that wobbles by about 0.017, so the fourth decimal place is not carried by the data. The "
             "ordering is untouched: L2 near 0.12, L1 near 0.01, and the lookup with no gap at all.",
             "The cross era numbers themselves moved by one cell when I changed the solver, which is the same "
             "lesson in a quieter form."], top=3.7, height=3.0)


def tally(prs):
    s = blank(prs, "Eight nights of predictions")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not a test"],
        ["AY, honest model selection", "7", "AY4, AY6, AY7", "none"],
        ["AZ, the duplicated samples", "6", "AZ5", "AZ1, AZ3, AZ4, AZ6"],
        ["BA, where the wrong cells sit", "6", "BA3, BA4", "none"],
        ["Eight nights, every round", "148", "39", "26"],
        ["Counting genuine tests only", "122", "38", ""],
    ], top=1.5, first_col=5.4, row_h=0.5)
    body(s, ["Six wrong out of nineteen tonight, and the two that taught me most are AY7, where a number I "
             "thought was stable moved by 0.034 across seeds, and BA3, where I expected the false alarms to "
             "behave differently from the misses and they did not.",
             "AZ is worse than a wrong prediction: four of its six predictions turned out to have no content, "
             "because the two keys of each pair are one assembly. I count them out rather than count them "
             "right."], top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "What changes in the hand over")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Changed tonight"], bold=True, spacing=0)
    body(s, ["Switch to L1 and choose C by cross validation inside the training era, over a grid that reaches "
             "10. Publish 0.1308, not 0.1259. Report random split figures with a seed range or to two decimals. "
             "Merge duplicate samples rather than dropping one key."], top=1.75, height=1.4, spacing=8)
    text(s, 0.72, 3.3, 11.9, 0.5, ["New, and concrete"], bold=True, spacing=0)
    body(s, ["Twenty one external genomes to ask the laboratory about, nine resistant with no genes and twelve "
             "armed but recorded susceptible, in hoi lab ngoai cohort.csv."], top=3.75, height=1.1, spacing=8)
    text(s, 0.72, 4.9, 11.9, 0.5, ["Still open"], bold=True, spacing=0)
    body(s, ["Rounds W to AA remain unaudited. Spectinomycin still has no gene rule. The 52 misses that sit "
             "outside the gene free genomes, which is half of all of them, have no explanation yet, and "
             "neither do the three ciprofloxacin cases."], top=5.35, height=1.7, spacing=8)


ORDER = [title, ba_test, ba_two, ba_list, az_floor, az_broken, ay_honest, ay_grid, ay_seed, tally, conclusion]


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
