"""Deck 66, English: the seventh night, rounds AV, AW, AX (08/12/2026).

Moi con so chep tu part_av_console.txt, part_aw_console.txt, part_ax_console.txt va khoi "dem thu bay"
cua verify.py. Ten allele viet dau cach thay gach noi ("blaCMY 2", "aph(3'') Ib"), nhu ma so mau o deck
65, vi luat trinh bay cam gach noi.

  python code/gr1_era/build_deck66_en.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/66_subclass.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["A field NCBI already publishes held",
                                    "all five of our catalog fixes"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "I built the catalog mechanically from the Subclass column of AMRFinderPlus, looking at no label at "
        "all, and scored it against the hand patched one.",
        "Then I wrote rules for nine drugs no night had ever scored, predicted the miss rate before reading "
        "those labels, and measured what the current gentamicin breakpoint would change.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["8 December 2026, seventh night"])


def av_scores(prs):
    s = blank(prs, "The machine catalog matches the hand fixes")
    table(s, [
        ["Wrong cells, nine drugs pooled", "Original", "Patched", "Patched plus blaFOX", "Machine"],
        ["External cohort, 2,463 resistant cells", "501", "160", "158", "157"],
        ["Internal cohort, 962 resistant cells", "173", "83", "82", "82"],
    ], top=1.5, first_col=5.2, row_h=0.5)
    body(s, ["A wrong cell is a miss or a false alarm. The machine catalog reads Class and Subclass for each "
             "allele out of the AMRFinderPlus tables already on disk, applies a table of rules I wrote from "
             "those words, and never consults a phenotype.",
             "It lands within one cell of the catalog that six nights of label driven auditing produced, and it "
             "cuts the original catalog by 69 percent outside and by more than half inside. Both preregistered "
             "thresholds passed, and so the worry that the catalog was derived and scored on one cohort is "
             "gone."], top=3.3, height=3.2)


def av_build(prs):
    s = blank(prs, "How the allele table was built")
    table(s, [
        ["Of the 114 alleles the two cohorts carry", "Count", "Example"],
        ["Class and Subclass read straight from the tables", "79", "blaCMY 2 is CEPHALOSPORIN"],
        ["Point mutations, assigned by a rule I wrote", "11", "gyrA D87Y is QUINOLONE"],
        ["Genes assigned from the family stem", "15", "aac(6') Ib4 takes GENTAMICIN"],
        ["No assignment possible", "9", "oqxA, oqxB, catB3, ramR"],
    ], top=1.45, first_col=5.6, row_h=0.52)
    body(s, ["One allele was written two ways across the three files: aac(6') Ib is GENTAMICIN twice and "
             "AMIKACIN KANAMYCIN TOBRAMYCIN once, and the preregistered rule takes the more frequent value.",
             "The nine without an assignment are a real loss, not a rounding: oqxA and oqxB carry nalidixic "
             "acid in the patched catalog and catB carries chloramphenicol, and the machine catalog drops both."],
         top=4.3, height=2.6)


def av_diff(prs):
    s = blank(prs, "Where the two catalogs disagree")
    table(s, [
        ["Allele", "Genomes", "The disagreement"],
        ["grdA", "13", "counted for GEN, canon lacks the family"],
        ["blaPSE", "3", "counted for AMP"],
        ["oqxA and oqxB", "2", "NAL in patched, unassigned by machine"],
        ["catB3 and catB11", "3", "CHL in patched, unassigned by machine"],
        ["gyrB E466D and S464F", "2", "counted for NAL"],
        ["blaOXA 1", "1", "counted for AXO by stem, and wrongly"],
    ], top=1.45, first_col=2.9, row_h=0.46)
    body(s, ["Across both cohorts and nine drugs only ten labelled cells change hands, and the machine catalog "
             "is right in three of them and wrong in seven.",
             "So the two catalogs are barely distinguishable by number. What separates them is that one is "
             "written by hand and the other is read from a curated field, which is why I now hand over the "
             "second one."], top=5.1, height=1.9)


def av_cip(prs):
    s = blank(prs, "Ciprofloxacin is the one exception")
    table(s, [
        ["Wrong cells, ciprofloxacin", "Original", "Patched", "Machine"],
        ["External cohort", "97", "4", "98"],
        ["Internal cohort", "35", "29", "34"],
    ], top=1.5, first_col=5.0, row_h=0.5)
    body(s, ["The machine catalog counts every quinolone resistance mutation for ciprofloxacin, exactly as the "
             "original catalog did, so it inherits the whole of the fault round AS uncovered: both cohorts fold "
             "intermediate isolates into susceptible.",
             "94 of its 98 wrong cells outside are genomes carrying one gyrA substitution whose measured MIC is "
             "genuinely above the wild type. The answer for this drug is the count rule of round AS, not a "
             "binary list of any kind."], top=3.3, height=3.0)


def aw_table(prs):
    s = blank(prs, "The rule holds on seven untouched drugs")
    table(s, [
        ["Drug", "Cells", "Resistant", "Misses", "Alarms", "Miss rate", "Alarm rate"],
        ["ceftiofur", "1,803", "168", "2", "4", "0.0119", "0.0024"],
        ["cefotaxime", "299", "19", "0", "1", "0.0000", "0.0036"],
        ["trimethoprim with sulfa", "1,809", "36", "1", "10", "0.0278", "0.0056"],
        ["trimethoprim", "299", "10", "0", "5", "0.0000", "0.0173"],
        ["azithromycin", "1,342", "3", "0", "7", "none", "0.0052"],
        ["kanamycin", "584", "27", "2", "3", "0.0741", "0.0054"],
        ["meropenem", "267", "0", "0", "0", "none", "0.0000"],
        ["spectinomycin", "264", "16", "16", "0", "1.0000", "0.0000"],
    ], top=1.38, first_col=3.4, row_h=0.44)
    body(s, ["Labels come from the letters a laboratory recorded, and from the measured MIC classified by the "
             "NARMS breakpoints where no letter exists. Rules were written from Subclass and preregistered "
             "before any of these labels was read.",
             "Pooled over the eight new drugs: 21 misses in 279 resistant cells, 0.0753, and 30 false alarms "
             "in 6,388 susceptible cells, 0.0047. Both inside what I predicted."], top=5.7, height=1.6)


def aw_hole(prs):
    s = blank(prs, "One drug has no rule at all")
    body(s, ["Sixteen of the 21 misses are spectinomycin, and they are not near misses. No allele among the 114 "
             "carries the word SPECTINOMYCIN in its Subclass: NCBI files the aadA genes under streptomycin. So "
             "the honest statement is that the gene lookup has no spectinomycin rule, not that it has a weak "
             "one. Fifteen of the sixteen are Infantis and all carry aadA1.",
             "Drop that drug and the seven remaining ones give 5 misses in 263 resistant cells, 0.0190, with "
             "false alarms unchanged at 0.0049. Both figures are after the fact and I did not preregister "
             "them.",
             "And one figure runs the other way. Remove the 131 duplicate BioSamples first, so that each strain "
             "counts once, and the pooled miss rate becomes 20 in 249, which is 0.0803: just over the 0.08 I "
             "committed to. The prediction passed on the cohort as it was handed to me and fails by a hair on "
             "strains, so both numbers belong in the record."], top=1.5, height=5.3)


def aw_alleles(prs):
    s = blank(prs, "False alarms point at the NCBI table")
    table(s, [
        ["Drug", "False alarms", "Allele responsible", "What it tells us"],
        ["trimethoprim with sulfamethoxazole", "10", "dfrA51 in 6, dfrA14 in 2",
         "dfrA51 was assigned by family stem, not by NCBI"],
        ["trimethoprim", "5", "dfrA14 in all 5", "all five are Infantis, one lineage"],
        ["azithromycin", "7", "estX in 3, ere(A) in 2", "estX is filed under TYLOSIN, a different macrolide"],
        ["kanamycin", "3", "aph(3') Ia in all 3", "all three are Infantis"],
        ["streptomycin, not new", "56", "aadA1 alone in 41", "known from the 29 November night"],
    ], top=1.45, first_col=3.9, row_h=0.56)
    body(s, ["The rule I wrote takes anything whose Class says MACROLIDE, which pulls in a tylosin esterase; "
             "that is a rule to tighten, and it is visible without looking at a single phenotype.",
             "Of the two ceftiofur misses, one Infantis carries the right beta lactamase alongside eight other "
             "alleles, and the other carries no resistance allele at all, like the anomalous genomes of rounds "
             "AM and AR."], top=5.25, height=1.95)


def aw_internal(prs):
    s = blank(prs, "Ceftiofur, nine of nine, inside the lab")
    table(s, [
        ["Internal cohort, ceftiofur", "Value"],
        ["Years whose resistance pattern ever writes the Tio token", "1, namely 2015"],
        ["Genomes in that year", "217"],
        ["Genomes carrying the token", "9"],
        ["Caught by the rule", "9"],
        ["False alarms", "0"],
    ], top=1.5, first_col=6.4, row_h=0.5)
    body(s, ["All nine carry blaCMY 2, the class C beta lactamase that NCBI files as a cephalosporinase, and no "
             "other genome of 2015 carries one. This is a small test and it is clean.",
             "Outside 2015 the token never appears, so I scored nothing there: a drug that was not on the panel "
             "looks identical to a drug nobody was resistant to."], top=4.8, height=2.3)


def ax_change(prs):
    s = blank(prs, "The gentamicin breakpoint moves 40 cells")
    table(s, [
        ["Cells whose source is a measured MIC", "Resistant, new", "Susceptible, new", "Dropped, new"],
        ["Resistant under the old breakpoint", "208", "0", "0"],
        ["Susceptible under the old breakpoint", "0", "1,165", "6"],
        ["Dropped as intermediate under the old one", "34", "0", "0"],
    ], top=1.5, first_col=5.4, row_h=0.5)
    body(s, ["The NARMS page now reads resistant from 8, where this project's label table was built on 16. "
             "Reclassifying the 1,413 cells with the old breakpoint reproduces the existing labels cell for "
             "cell, so the table is indeed the old breakpoint and nothing else.",
             "I predicted at most 30 cells would turn resistant. The answer is 34, so that prediction is wrong: "
             "I had remembered that 20 of 21 resistant solo cells sat at exactly 16 and inferred that few "
             "isolates rest at 8. The column goes from 2,056 labelled cells with 266 resistant to 2,084 with "
             "300."], top=3.75, height=2.9)


def ax_mic(prs):
    s = blank(prs, "Gentamicin MICs settle the open question")
    table(s, [
        ["Family carried", "0.25 or less", "0.5", "1", "2", "4", "8", "16", "above 16"],
        ["ant", "1", "0", "0", "1", "0", "18", "27", "4"],
        ["aac without ant", "0", "4", "0", "5", "6", "16", "36", "136"],
        ["aph only", "64", "136", "19", "1", "0", "0", "1", "0"],
        ["none of the three", "335", "538", "57", "4", "0", "0", "1", "3"],
    ], top=1.42, first_col=3.6, row_h=0.46)
    table(s, [
        ["Solo set", "Old breakpoint", "New breakpoint"],
        ["ant, one pass", "24 genomes, 21 resistant", "37 genomes, 34 resistant"],
        ["ant, two passes", "39 genomes, 36 resistant", "57 genomes, 54 resistant"],
        ["aph, one pass", "317 genomes, 16 resistant", "322 genomes, 21 resistant"],
    ], top=3.95, first_col=3.6, row_h=0.45)
    body(s, ["Both lines survive the change and get stronger, the misses in the gentamicin column do not move a "
             "single cell at 8 either way, and the false alarms fall from 39 to 33.",
             "aph on its own sits four to six doubling dilutions below either breakpoint. That is the mechanism "
             "argument, now in measured MICs."], top=5.95, height=1.2)


def tally(prs):
    s = blank(prs, "Seven nights of predictions")
    table(s, [
        ["Round", "Predictions", "Wrong", "Not new"],
        ["AV, the machine catalog", "4", "0", "AV1"],
        ["AW, nine fresh drugs", "7", "0", "AW6"],
        ["AX, the gentamicin breakpoint", "4", "AX3", "none"],
        ["Seven nights, every round", "129", "33", "22"],
        ["Counting genuine tests only", "107", "32", ""],
    ], top=1.5, first_col=5.4, row_h=0.5)
    body(s, ["AV1 I had declared in advance was not a new test: I knew NCBI's conventions well enough to "
             "predict which families the Subclass field would separate. AW6 restated a result from 29 November.",
             "AX3 is a clean miss on a count I could have looked up in the data I already had, and it is the "
             "second time this week that a number near a breakpoint surprised me.",
             "About a third of genuine predictions have been wrong across seven nights, which is roughly the "
             "rate at which these questions are worth asking."], top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "What changes in the hand over")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Hand over, changed tonight"], bold=True, spacing=0)
    body(s, ["Take the catalog from NCBI's Subclass field at allele level, and keep the five hand fixes only as "
             "a cross check. Add a rule for the nine alleles the field cannot assign, and keep the count rule "
             "for ciprofloxacin."], top=1.75, height=1.3, spacing=8)
    text(s, 0.72, 3.15, 11.9, 0.5, ["No longer blocking"], bold=True, spacing=0)
    body(s, ["The gentamicin breakpoint. Both catalog lines hold under either one, so the column can be fixed "
             "now and the breakpoint agreed before any gentamicin figure is published."], top=3.6, height=1.1,
         spacing=8)
    text(s, 0.72, 4.8, 11.9, 0.5, ["Still open"], bold=True, spacing=0)
    body(s, ["Spectinomycin has no gene rule. The macrolide rule needs tightening around tylosin esterases. "
             "Duplicate BioSamples must come out before any split, and they already move one pooled figure "
             "across its threshold. The sixteen anomalous genomes and the three ciprofloxacin cases are "
             "unchanged."], top=5.25, height=1.8, spacing=8)


ORDER = [title, av_scores, av_build, av_diff, av_cip, aw_table, aw_hole, aw_alleles, aw_internal,
         ax_change, ax_mic, tally, conclusion]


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
