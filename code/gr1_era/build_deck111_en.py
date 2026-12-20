"""Deck 111, English: night sixty, the protein level repeat of the read screen, where two preregistered predictions failed for a reason worth knowing (17/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/111_the_wrong_null.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["I calibrated against", "the wrong kind of nothing"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "The central claim of this paper is that in most missed cells the resistance gene is simply not in the sequenced DNA. The obvious "
        "objection is that my gene finder only recognises genes that look like the reference. So I built a protein level version and ran it "
        "over the same ninety two read runs.",
        "Two of the four preregistered predictions failed. The reason is not biology. It is that I set the threshold against random sequence, "
        "and real Salmonella is not random sequence.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["17 January 2027, sixtieth night"])


def design(prs):
    s = blank(prs, "What the protein screen is for")
    body(s, ["The screen the paper rests on matches thirty one base stretches of DNA. A gene that has drifted even moderately stops matching, "
             "so absence of a match is weaker evidence than it looks.",
             "The protein version translates every read in all six frames and counts seven amino acid words instead. Amino acid sequence "
             "drifts far more slowly than DNA, so this sees relatives the DNA screen cannot. At thirty percent amino acid divergence, "
             "simulated reads gave the protein screen forty seven to a hundred and three supporting reads where the DNA screen gave zero to "
             "sixteen. That is exactly the range the paper needed to cover."], top=1.45, height=5.0)


def result(prs):
    s = blank(prs, "Four predictions, two failed")
    table(s, [
        ["Prediction", "Expected", "Found", ""],
        ["Runs reaching the single copy anchor", "85 percent or more", "91 of 92", "held"],
        ["Missed cells with no protein signal", "85 percent or more", "24 of 73", "failed"],
        ["Cells where protein sees what DNA missed", "7 at most", "49", "failed"],
        ["Resistant controls showing a class signal", "85 percent or more", "19 of 19", "held"],
    ], top=1.3, first_col=5.6, row_h=0.46)
    body(s, ["Read as written, the two failures say that a good share of the missed cells do carry a distant relative of a known resistance "
             "gene, and that the paper should come down a peg.",
             "That reading is wrong, and the thing that proves it wrong was built into the design."], top=4.2, height=2.6)


def controls(prs):
    s = blank(prs, "Not one negative control came back clean")
    table(s, [
        ["Family", "Gene free susceptible twins showing it"],
        ["blaCSR", "31 of 32"],
        ["tetA", "31 of 32"],
        ["tmexD", "29 of 32"],
        ["floR", "13 of 32"],
    ], top=1.35, first_col=6.4, row_h=0.46)
    body(s, ["Thirty two of the ninety two genomes are negative controls: susceptible twins carrying no resistance gene at all. Of those, the "
             "number with no resistance family signal is zero.",
             "All forty nine cells behind the failure come from those four families. blaCSR and tmexD are intrinsic chromosomal families that "
             "every Salmonella carries, and tetA cross matches them at seven amino acid words. The screen was reporting the organism, not the "
             "resistance."], top=4.0, height=2.8)


def cause(prs):
    s = blank(prs, "Where the mistake actually happened")
    body(s, ["I did calibrate before locking the threshold, and I wrote the calibration into the preregistration. I ran six hundred thousand "
             "random reads through the screen and found that a threshold of four matches gave five supporting reads across all families. That "
             "looked like a clean floor, so I locked it.",
             "Random sequence is the wrong null. It contains no intrinsic homologue of anything, because it contains no biology. The right "
             "null was sitting in the design all along: real genomes already known to carry no resistance gene. Had I calibrated on those, "
             "the four noisy families would have been visible before the threshold was fixed rather than after.",
             "The preregistration also had no rule for the case where the negative controls fire too. That gap is now written down."], top=1.45, height=5.2)


def corrected(prs):
    s = blank(prs, "The measure that does work")
    body(s, ["Compare each family not against a fixed number of reads but against the highest count that same family reaches across the thirty "
             "two gene free twins. On that measure, five of the seventy three missed cells rise above background, and all five by between 1.06 "
             "and 1.20 times. That is noise.",
             "So at protein level the missed cells look like gene free genomes, while the genuinely resistant controls show their acquired "
             "families clearly: in eighteen of nineteen, the screen recovered every family of the four classes that the assembly had called. "
             "The measure works. The threshold did not."], top=1.45, height=5.0)


def standing(prs):
    s = blank(prs, "What I am claiming, and what I am not")
    body(s, ["The paper's claim survives one level deeper: the absence of the drug class gene from the sequenced DNA is not an artefact of a "
             "DNA screen that cannot see distant relatives. But it survives through a number I computed after seeing the data, not through "
             "the test I registered, and the manuscript says exactly that.",
             "I report both predictions as failed. I do not apply the reading rule I had fixed in advance for the second one, and I say why: "
             "the negative controls contradict it. Deciding in advance how to read a result is worth little if I will not also say when that "
             "decision turns out to be unusable.",
             "And the limit that does not move: this screen only ever sees relatives of genes already in the reference database. Nothing "
             "tonight speaks to a mechanism nobody has described."], top=1.45, height=5.2)


ORDER = [title, design, result, controls, cause, corrected, standing]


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
