"""Hinh 5 (de xuat): 13 luot chay ma bo gen cua moi luot khop serovar ghi cua luot ke tiep. Kem bang so lieu hinh_5_data.csv.

  /c/Users/naryl/anaconda3/python.exe code/gr1_era/hinh_5.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/ban_thao_q1"
S1, INK, INK2, GRID = "#257de0", "#191919", "#666666", "#e3e3e3"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "text.color": INK})
ghi = ["Inf", "IIIa", "Hei", "Typ", "Ent", "Hei", "IIIa", "IIIa", "Ent", "Sai", "Ent", "Ken", "Hei"]
gen = ["IIIa", "Hei", "Typ", "Ent", "Hei", "IIIa", "IIIa", "Ent", "Sai", "Ent", "Ken", "Hei", "Inf"]
runs = [f"SRR36647{i:02d}" for i in range(2, 15)]
pd.DataFrame(dict(run=runs, recorded=ghi, genome=gen, next_recorded=ghi[1:] + ghi[:1],
                  genome_matches_next=[g == n for g, n in zip(gen, ghi[1:] + ghi[:1])],
                  genome_matches_own=[g == r for g, r in zip(gen, ghi)])).to_csv(OUT / "hinh_5_data.csv", index=False)
fig, ax = plt.subplots(figsize=(7.2, 2.7), dpi=300)
ax.set_xlim(-1.0, 12.8); ax.set_ylim(-1.3, 2.05); ax.axis("off")
W, H = 0.62, 0.34
for i in range(13):
    for y, lab, edge in ((1.4, ghi[i], INK2), (0.0, gen[i], INK)):
        ax.add_patch(FancyBboxPatch((i - W / 2, y - H / 2), W, H, boxstyle="round,pad=0.0,rounding_size=0.06", facecolor="white", edgecolor=edge, linewidth=0.7))
        ax.text(i, y, lab, ha="center", va="center", fontsize=7)
    ax.text(i, 1.83, str(i + 1), ha="center", va="center", fontsize=6.5, color=INK2)
for i in range(12):
    ax.add_patch(FancyArrowPatch((i + 0.08, H / 2 + 0.02), (i + 1 - 0.08, 1.4 - H / 2 - 0.02), arrowstyle="-|>", mutation_scale=6, color=S1, linewidth=0.9))
yb = -0.5
ax.plot([12, 12, -0.55, -0.55], [-H / 2 - 0.02, yb, yb, 1.4], color=S1, linewidth=0.9, solid_capstyle="round")
ax.add_patch(FancyArrowPatch((-0.55, 1.4), (-W / 2 - 0.01, 1.4), arrowstyle="-|>", mutation_scale=6, color=S1, linewidth=0.9))
ax.text(-0.9, 1.4, "Recorded\nserovar", ha="right", va="center", fontsize=7, color=INK2)
ax.text(-0.9, 0.0, "Genome", ha="right", va="center", fontsize=7)
ax.text(-0.9, 1.83, "Run", ha="right", va="center", fontsize=6.5, color=INK2)
ax.text(6, -0.85, "Each genome matches the serovar recorded for the next run, 13 of 13 counting the last against the first; it matches its own "
        "record once. No random reassignment of the 13 genomes reached 13 in 200,000 permutations.", ha="center", va="center", fontsize=6.5, color=INK2, wrap=True)
ax.text(6, -1.15, "Ent Enteritidis, Hei Heidelberg, Inf Infantis, Ken Kentucky, Sai Saintpaul, Typ Typhimurium, IIIa subspecies arizonae",
        ha="center", va="center", fontsize=6.5, color=INK2)
fig.savefig(OUT / "hinh_5.png", bbox_inches="tight", facecolor="white")
print("viet hinh_5.png")
