"""Hinh 5 cua ban thao thu hai: be rong du bao gia, GIUA cac phep chua va TRONG mot phep chua.

  /c/Users/naryl/anaconda3/python.exe code/gr1_mic/hinh5_bai2.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
import numpy as np                                       # noqa: E402
import pandas as pd                                      # noqa: E402
from scipy.stats import pearsonr, spearmanr              # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/ban_thao_2_mic"
S1, S2 = "#257de0", "#f47230"
INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "text.color": INK,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.edgecolor": GRID, "axes.linewidth": 0.6, "svg.fonttype": "none"})

TEN = ["gradient boosting", "class weighted\nlikelihood", "pooled cross lineage\nplus weights",
       "relaxed\nproportional odds"]
# Nhan dung (dot HAN, results/mic_nhan_dung_mo_hinh_20270222): ca bon diem cham lai bang nhan ton trong
# kiem duyet. Nhan cu la [1.011, 1.067, 1.247, 1.922] va [0.053, 0.027, 0.237, 0.677].
TIS = np.array([1.0110125746312764, 1.0660731151722729, 1.2469356410864711, 1.9224524200346038])
GIA = np.array([0.22893359052080273, 0.027401411095069057, 0.2752524450568621, 0.948022070273701])
LOP = ["the model", "the objective", "the calibration layer", "the model"]


def khung(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)


def main():
    T = pd.read_csv(ROOT / "results/mic_quet_trong_so_20270217/quet_gop.csv").set_index("ts")
    b0, c0 = T.bo_sot.loc[0.0], T.chac.loc[0.0]
    rw, gw, tw = [], [], []
    for ts in T.index:
        if ts == 0.0:
            continue
        rw.append(float(T.ti_so_rong.loc[ts]))
        gw.append(abs((c0 - T.chac.loc[ts]) / (b0 - T.bo_sot.loc[ts])))
        tw.append(ts)
    rw, gw = np.array(rw), np.array(gw)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.6), dpi=300)
    for ax in (ax1, ax2):
        khung(ax)

    # --- bang A: GIUA bon phep chua ---
    b, a = np.polyfit(TIS, GIA, 1)
    xs = np.linspace(0.97, 2.02, 100)
    ax1.plot(xs, b * xs + a, color=INK2, linewidth=0.9, linestyle=(0, (4, 3)), zorder=1)
    ax1.scatter([1.0], [b + a], s=30, facecolor="white", edgecolor=INK2, linewidth=0.9, zorder=3)
    ax1.annotate("no widening", xy=(1.0, b + a), xytext=(1.0, -0.075), fontsize=7, color=INK2,
                 ha="center", va="center")
    ax1.scatter(TIS, GIA, s=52, c=[S2 if l == "the model" else S1 for l in LOP], zorder=4,
                edgecolor="white", linewidth=0.8)
    for (x, y, t, (tx, ty, h)) in zip(TIS, GIA, TEN,
                                      [(1.045, 0.300, "left"), (1.105, 0.010, "left"),
                                       (1.29, 0.235, "left"), (1.868, 0.948, "right")]):
        ax1.annotate(t, xy=(x, y), xytext=(tx, ty), fontsize=6.5, ha=h, va="center",
                     color=INK, linespacing=1.35)
    r1, s1 = pearsonr(TIS, GIA), spearmanr(TIS, GIA)
    ax1.text(0.985, 1.02, f"r {r1.statistic:.3f}   rho {s1.statistic:.3f}", fontsize=7,
             color=INK2, va="top")
    ax1.set_title("A   across four repairs", fontsize=8.5, loc="left", pad=8, color=INK)
    ax1.set_xlim(0.95, 2.08)
    ax1.set_ylim(-0.11, 1.06)
    ax1.set_xticks([1.0, 1.2, 1.4, 1.6, 1.8, 2.0])
    ax1.set_xlabel("width ratio")
    ax1.set_ylabel("cost per unit of missed resistance avoided")
    h = [plt.Line2D([], [], marker="o", linestyle="", markersize=5.5, color=S2,
                    label="changes the model"),
         plt.Line2D([], [], marker="o", linestyle="", markersize=5.5, color=S1,
                    label="changes the objective or calibration")]
    ax1.legend(handles=h, frameon=False, fontsize=6.5, loc="lower right", handletextpad=0.3,
               borderpad=0.1)

    # --- bang B: TRONG mot phep chua, quet he so trong so ---
    bw, aw = np.polyfit(rw, gw, 1)
    xs2 = np.linspace(0.99, 1.60, 100)
    ax2.plot(xs2, bw * xs2 + aw, color=INK2, linewidth=0.9, linestyle=(0, (4, 3)), zorder=1)
    ax2.scatter(rw, gw, s=52, c=S1, zorder=4, edgecolor="white", linewidth=0.8)
    VT2 = [(1.028, 1.44, "left", True), (1.028, 0.86, "left", True),
           (1.372, 0.33, "left", True), (1.452, 2.30, "right", False)]
    for x, y, ts, (tx, ty, h, mui) in zip(rw, gw, tw, VT2):
        lab = ("half the balanced weight" if ts == 0.5 else
               "balanced weight, the paper's choice" if ts == 1.0 else
               f"{ts:g} times balanced")
        ax2.annotate(lab, xy=(x, y), xytext=(tx, ty), fontsize=6.5, ha=h, va="center",
                     color=INK, linespacing=1.35,
                     arrowprops=dict(arrowstyle="-", color=INK2, linewidth=0.5,
                                     shrinkB=4) if mui else None)
    r2, s2 = pearsonr(rw, gw), spearmanr(rw, gw)
    ax2.text(0.998, 2.42, f"r {r2.statistic:.3f}   rho {s2.statistic:.3f}", fontsize=7,
             color=INK2, va="top")
    ax2.set_title("B   within one repair, sweeping its strength", fontsize=8.5, loc="left",
                  pad=8, color=INK)
    ax2.set_xlim(0.97, 1.64)
    ax2.set_ylim(-0.12, 2.56)
    ax2.set_xlabel("width ratio")
    fig.tight_layout(w_pad=2.4)
    fig.savefig(OUT / "hinh_5.png", bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / "hinh_5.pdf", bbox_inches="tight", facecolor="white")
    pd.DataFrame({"bang": ["A"] * 4 + ["B"] * 4,
                  "nhan": [t.replace("\n", " ") for t in TEN] + [f"he so {t:g}" for t in tw],
                  "ti_so_be_rong": list(TIS) + list(rw),
                  "gia_moi_don_vi": list(GIA) + list(gw)}).to_csv(
        OUT / "hinh_5_data.csv", index=False)
    print(f"da ghi {OUT / 'hinh_5.png'}")
    print(f"  bang A: do doc {b:.3f}, tai ti so 1 -> {b + a:.3f}")
    print(f"  bang B: do doc {bw:.3f}, rho {s2.statistic:.3f}")


if __name__ == "__main__":
    main()
