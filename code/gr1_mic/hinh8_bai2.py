"""Hinh 8: duong cong diem van hanh theo alpha, duong ong mot minh va phep ghep, quy tac gene mot diem.

Du lieu: results/mic_diem_van_hanh_20270222/haq_bang.csv (dot HAQ).

  /c/Users/naryl/anaconda3/python.exe code/gr1_mic/hinh8_bai2.py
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
    B = pd.read_csv(ROOT / "results/mic_diem_van_hanh_20270222/haq_bang.csv")
    ten = {"quy tac gene": "allele catalogue rule", "duong ong": "pipeline alone",
           "ghep": "rule and pipeline"}
    D = B.assign(cach=B.cach.map(ten))[["cach", "alpha", "chac", "ti_le", "n_chac", "bo_sot"]]
    D.to_csv(OUT / "hinh_8_data.csv", index=False)
    fig, ax = plt.subplots(figsize=(5.2, 3.6), dpi=300)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    for k, c, m in [("pipeline alone", S1, "o"), ("rule and pipeline", S3, "s")]:
        d = D[D.cach == k].sort_values("alpha")
        ax.plot(d.chac, d.ti_le, color=c, linewidth=1.6, zorder=3)
        ax.scatter(d.chac, d.ti_le, s=34, c=c, marker=m, zorder=4, edgecolor="white", linewidth=0.8)
        for _, r in d.iterrows():
            if k == "pipeline alone":
                if r.alpha <= 0.10:
                    dx, dy, h = 0.0, 0.0024, "center"
                elif round(r.alpha, 2) == 0.20:
                    dx, dy, h = 0.004, -0.0022, "left"
                else:
                    dx, dy, h = -0.006, 0.0, "right"
            else:
                dx = {0.30: -0.004, 0.40: 0.004}.get(round(r.alpha, 2), 0.0)
                dx, dy, h = dx, -0.0028, "center"
            ax.annotate(f"{r.alpha:.2f}", xy=(r.chac, r.ti_le), xytext=(r.chac + dx, r.ti_le + dy),
                        fontsize=6.2, ha=h, va="center", color=c)
        x0, y0 = d.chac.iloc[-1], d.ti_le.iloc[-1]
        ax.annotate(k, xy=(x0, y0), xytext=(x0 + 0.010, y0), fontsize=7, ha="left", va="center",
                    color=c, fontweight="bold")
    r = D[D.cach == "allele catalogue rule"].iloc[0]
    ax.scatter([r.chac], [r.ti_le], s=60, c=S2, marker="o", zorder=4, edgecolor="white", linewidth=0.8)
    ax.annotate("gene catalogue rule", xy=(r.chac, r.ti_le), xytext=(r.chac, r.ti_le - 0.0045),
                fontsize=7, ha="center", va="center", color=S2, fontweight="bold")
    ax.set_xlabel("fraction of isolates given a confident susceptible call")
    ax.set_ylabel("fraction of resistant isolates missed")
    lo = min(D.chac.min(), 0.70) - 0.02
    ax.set_xlim(lo, max(D.chac.max(), r.chac) + 0.06)
    ax.set_ylim(0.0, max(D.ti_le.max(), r.ti_le) * 1.18)
    ax.text(0.99, 0.98, "numbers on points: alpha\nbetter: right and down", fontsize=6.5, color=INK2,
            ha="right", va="top", transform=ax.transAxes, linespacing=1.4)
    fig.tight_layout()
    fig.savefig(OUT / "hinh_8.png", bbox_inches="tight", dpi=300, facecolor="white")
    fig.savefig(OUT / "hinh_8.pdf", bbox_inches="tight", facecolor="white")
    print(f"da ghi {OUT / 'hinh_8.png'}")


if __name__ == "__main__":
    main()
