"""Hinh 7: mat phang quyet dinh. Loi goi chac theo truc ngang, bo sot theo truc doc.

  /c/Users/naryl/anaconda3/python.exe code/gr1_mic/hinh7_bai2.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
import pandas as pd                                      # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/ban_thao_2_mic"
S1, S2, S3 = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "text.color": INK,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.edgecolor": GRID, "axes.linewidth": 0.6, "svg.fonttype": "none"})


def main():
    T = pd.read_csv(OUT / "hinh_7_data.csv").set_index("cach")
    fig, ax = plt.subplots(figsize=(5.2, 3.6), dpi=300)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    nhan = {
        "allele catalogue rule": (S2, "o", "gene catalogue rule", (0.004, 0.0035, "right")),
        "pipeline, baseline objective": (S1, "o", "pipeline,\nbaseline objective", (0.004, 0.0045, "left")),
        "pipeline, class-weighted objective": (S1, "s", "pipeline,\nclass weighted", (0.004, 0.0022, "left")),
        "rule and pipeline, baseline objective": (S3, "o", "rule and pipeline,\nbaseline objective",
                                                  (-0.004, 0.0032, "right")),
        "rule and pipeline, class-weighted objective": (S3, "s", "rule and pipeline,\nclass weighted",
                                                        (0.006, -0.0040, "left")),
    }
    for k, (c, m, lab, (dx, dy, h)) in nhan.items():
        x, y = T.loc[k, "chac"], T.loc[k, "bo_sot"]
        ax.scatter([x], [y], s=60, c=c, marker=m, zorder=4, edgecolor="white", linewidth=0.8)
        ax.annotate(lab, xy=(x, y), xytext=(x + dx, y + dy), fontsize=6.8, ha=h, va="center",
                    color=INK, linespacing=1.3)
    ax.set_xlabel("fraction of isolates given a confident susceptible call")
    ax.set_ylabel("fraction of resistant isolates missed")
    ax.set_xlim(0.715, 0.955)
    ax.set_ylim(0.0, 0.055)
    ax.text(0.952, 0.053, "better: right and down", fontsize=7, color=INK2, ha="right", va="top")
    fig.tight_layout()
    fig.savefig(OUT / "hinh_7.png", bbox_inches="tight", dpi=300, facecolor="white")
    fig.savefig(OUT / "hinh_7.pdf", bbox_inches="tight", facecolor="white")
    print(f"da ghi {OUT / 'hinh_7.png'}")


if __name__ == "__main__":
    main()
