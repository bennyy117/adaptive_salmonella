"""Hinh 6: phep chua chi voi toi duoc ca ma dac trung co mang co che.

  /c/Users/naryl/anaconda3/python.exe code/gr1_mic/hinh6_bai2.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
import numpy as np                                       # noqa: E402
import pandas as pd                                      # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/ban_thao_2_mic"
S1, S2 = "#257de0", "#f47230"
INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "text.color": INK,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.edgecolor": GRID, "axes.linewidth": 0.6, "svg.fonttype": "none"})


def main():
    # Bay thuoc, nhan khang DUNG (dot HAO), danh muc ALLELE dung (dot HAJ).
    D = pd.read_csv(ROOT / "results/mic_bay_thuoc_20270222/hao_theo_ca.csv", dtype={"genome": str})
    K0 = D[D.khang == 1]
    r = {}
    for nh, cot in [("nen", "chac_nen"), ("co_trong_so", "chac_trong_so")]:
        for mc in [1, 0]:
            g = K0[K0.mang == mc]
            r[(nh, mc)] = (float(g[cot].mean()), len(g))

    fig, ax = plt.subplots(figsize=(5.0, 3.5), dpi=300)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)

    xs = [0, 1]
    for mc, col, lab in [(0, S2, "mechanism absent"), (1, S1, "mechanism present")]:
        ys = [r[("nen", mc)][0], r[("co_trong_so", mc)][0]]
        ax.plot(xs, ys, color=col, linewidth=2.0, marker="o", markersize=7,
                markeredgecolor="white", markeredgewidth=1.2, zorder=3)
        ax.annotate(f"{lab}\nn = {r[('nen', mc)][1]}", xy=(0, ys[0]), xytext=(-0.075, ys[0]),
                    fontsize=7.5, ha="right", va="center", color=INK, linespacing=1.4)
        ax.annotate(f"{ys[1]:.3f}", xy=(1, ys[1]), xytext=(1.045, ys[1]), fontsize=7.5,
                    ha="left", va="center", color=col)
        ax.annotate(f"{ys[0]:.3f}", xy=(0, ys[0]), xytext=(0.045, ys[0] + 0.012), fontsize=7.5,
                    ha="left", va="bottom", color=col)
        giam = (ys[0] - ys[1]) / ys[0]
        ax.annotate(f"{giam * 100:.0f} percent fewer", xy=(0.5, (ys[0] + ys[1]) / 2),
                    xytext=(0.5, (ys[0] + ys[1]) / 2 - 0.0165), fontsize=7.5, ha="center",
                    va="top", color=col, fontweight="bold")
    ax.set_xticks(xs)
    ax.set_xticklabels(["baseline objective", "class weighted objective"], fontsize=8)
    ax.set_xlim(-0.62, 1.30)
    ax.set_ylim(-0.02, 0.52)
    ax.set_ylabel("fraction of resistant isolates called\nconfidently susceptible", fontsize=8)
    ax.text(0.34, 0.26,
            "the repair reaches the isolates whose\nmechanism the features carry, and\nessentially none of the others",
            fontsize=7.5, color=INK2, ha="center", va="center", linespacing=1.55)
    fig.tight_layout()
    fig.savefig(OUT / "hinh_6.png", bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / "hinh_6.pdf", bbox_inches="tight", facecolor="white")
    pd.DataFrame([dict(nhom="mechanism present" if mc else "mechanism absent",
                       n=r[("nen", mc)][1], bo_sot_nen=r[("nen", mc)][0],
                       bo_sot_co_trong_so=r[("co_trong_so", mc)][0]) for mc in [1, 0]]).to_csv(
        OUT / "hinh_6_data.csv", index=False)
    print(f"da ghi {OUT / 'hinh_6.png'}")
    for mc in [1, 0]:
        print(f"  {'co' if mc else 'thieu'} co che: n {r[('nen', mc)][1]}, "
              f"{r[('nen', mc)][0]:.4f} -> {r[('co_trong_so', mc)][0]:.4f}")


if __name__ == "__main__":
    main()
