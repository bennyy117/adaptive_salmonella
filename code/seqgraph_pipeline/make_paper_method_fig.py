"""Figure (ENGLISH): detailed methodology of You et al. 2025 (from supplementary mmc1.docx).
Clean stacked-card style: no connector dots/dashes/arrows, dark (non-faded) text, wrapped to fit.
Left = pipeline; right-top = RPNN architecture; right-bottom = class imbalance (Table S1)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

FIG = "/Users/nloan/Downloads/salmonella/figures/paper_method_detail.png"
NAVY = "#141C2A"; BLUE = "#2E5E8C"; TEAL = "#1F7A6E"; AMBER = "#B5731A"
LBLUE = "#E8EFF6"; LTEAL = "#E3F1EE"; LAMBER = "#F6ECDD"; LGREY = "#EDEEF0"; EC_GREY = "#6A6A6A"
BODY = NAVY  # dark, non-faded body text

fig = plt.figure(figsize=(13.2, 5.6), dpi=200)

def card(ax, x, y, w, h, title, body, fc, ec, tsize=9.6, bsize=8.5):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.1",
                                fc=fc, ec=ec, lw=1.6))
    ax.text(x + w / 2, y + h - 0.26, title, ha="center", va="top", fontsize=tsize,
            fontweight="bold", color=NAVY)
    if body:
        ax.text(x + w / 2, y + h - 0.60, body, ha="center", va="top", fontsize=bsize,
                color=BODY, linespacing=1.35)

# ---------- left: pipeline (stacked cards, no connectors) ----------
axL = fig.add_axes([0.015, 0.03, 0.55, 0.93]); axL.axis("off"); axL.set_xlim(0, 10); axL.set_ylim(0, 10)
axL.text(5, 9.75, "Original paper pipeline (You et al. 2025)", ha="center", va="top",
         fontsize=11.5, fontweight="bold", color=NAVY)
steps = [
    (7.7, 1.2, "Step 1   Data",
     "Labels (S/R) from NARMS (CDC), WGS from NCBI\n1167 Salmonella Typhimurium, 5 antibiotics", LBLUE, BLUE),
    (6.3, 1.2, "Step 2   Genomic features",
     "Roary builds the accessory gene matrix\nMAFFT builds the core SNP matrix", LBLUE, BLUE),
    (5.15, 0.95, "Step 3   Two step feature selection",
     "Chi square (coarse), then CMIM (fine)", LTEAL, TEAL),
    (3.35, 1.6, "Step 4   Prediction models",
     "RPNN (Transformer) is the core model\nSARPLLM uses Qwen2 and LoRA\ncompared with LR, RF, SVM, XGBoost, MLP",
     LTEAL, TEAL),
    (1.95, 1.2, "Step 5   Class balancing (quantum)",
     "Quantum SWAP test computes sample similarity\nthen oversamples the resistant class", LAMBER, AMBER),
    (0.55, 1.2, "Step 6   Deployment",
     "Online prediction platform\nand a gene antibiotic knowledge graph", LGREY, EC_GREY),
]
for y, h, t, b, fc, ec in steps:
    card(axL, 0.9, y, 8.2, h, t, b, fc, ec)

# ---------- right top: RPNN architecture (stacked cards, no arrows) ----------
axR = fig.add_axes([0.605, 0.45, 0.385, 0.52]); axR.axis("off"); axR.set_xlim(0, 10); axR.set_ylim(0, 10)
axR.text(5, 9.9, "RPNN architecture (4 layers)", ha="center", va="top", fontsize=10.5,
         fontweight="bold", color=NAVY)
mods = [("Embedding", "SNPEmb, GeneEmb, AttrEmb"),
        ("Transformer encoder", "2 layers, 4 attention heads"),
        ("CMI aggregation", "aggregate by conditional mutual info"),
        ("Confidence", "linear and sigmoid, outputs P(resistant)")]
y = 7.55
for t, b in mods:
    axR.add_patch(FancyBboxPatch((0.5, y), 9.0, 1.5, boxstyle="round,pad=0.02,rounding_size=0.08",
                                 fc=LTEAL, ec=TEAL, lw=1.4))
    axR.text(5, y + 1.0, t, ha="center", va="center", fontsize=9.2, fontweight="bold", color=NAVY)
    axR.text(5, y + 0.4, b, ha="center", va="center", fontsize=7.9, color=BODY)
    y -= 1.9
axR.text(5, 0.35, "Loss   Binary Cross Entropy", ha="center", va="center",
         fontsize=8.2, style="italic", color=NAVY)

# ---------- right bottom: class imbalance (Table S1) ----------
axB = fig.add_axes([0.645, 0.075, 0.335, 0.30])
drugs = ["AMP", "CHL", "AUG", "AXO", "FOX"]; R = [199, 115, 71, 71, 63]; N = 1167
rate = [100 * r / N for r in R]
axB.barh(range(len(drugs))[::-1], rate, color=AMBER, height=0.62)
axB.set_yticks(range(len(drugs))[::-1]); axB.set_yticklabels(drugs, fontsize=8, color=NAVY)
axB.set_xlabel("% resistant (R) of 1167 samples", fontsize=8, color=NAVY)
axB.set_xlim(0, 21); axB.tick_params(axis="x", labelsize=7.5, colors=NAVY)
for i, (r, c) in enumerate(zip(rate, R)):
    axB.text(r + 0.4, (len(drugs) - 1 - i), f"{c}  ({r:.1f}%)", va="center", fontsize=7.4, color=NAVY)
for sp in ["top", "right"]:
    axB.spines[sp].set_visible(False)
axB.set_title("Class imbalance (Table S1)", fontsize=9, fontweight="bold", color=NAVY, pad=4)

plt.savefig(FIG, bbox_inches="tight", facecolor="white")
print("wrote", FIG)
