"""Hinh 7: cung mot phep phan tang, hai cau tra loi. O a: ti so chenh theo tung du an o du lieu cong khai (dot GV, khong dong nhat).
O b: ti so chenh theo tung vung gui mau o cohort noi bo (dot GX, dong nhat). O c: khoang tin cua phan dong gop (dot GY), hai cach lay lai mau.
Kem bang so lieu hinh_7_data.csv.

  C:\\Python313\\python.exe -P code/gr1_era/hinh_7.py
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/ban_thao_q1"
sys.stdout.reconfigure(encoding="utf-8")
S1, INK, INK2, GRID = "#257de0", "#191919", "#666666", "#e3e3e3"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.edgecolor": GRID, "axes.linewidth": 0.6})


def khung(ax, truc="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(GRID); ax.spines["bottom"].set_color(GRID)
    ax.grid(axis=truc, color=GRID, linewidth=0.6, linestyle="-"); ax.set_axisbelow(True)
    ax.tick_params(length=0)


def or_tang(a, b, c, d):
    """Ti so chenh tung tang, co hieu chinh Haldane Anscombe khi co o rong, de ve duoc tren truc log."""
    return ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))


def kc_tang(a, b, c, d):
    """Khoang 95 phan tram cua log(OR) theo Woolf, cung hieu chinh Haldane Anscombe."""
    se = np.sqrt(1 / (a + 0.5) + 1 / (b + 0.5) + 1 / (c + 0.5) + 1 / (d + 0.5))
    o = or_tang(a, b, c, d)
    return o * np.exp(-1.96 * se), o * np.exp(1.96 * se)


V = pd.read_csv(ROOT / "results/trong_du_an_20270118/gv_tang_dung.csv")
X = pd.read_csv(ROOT / "results/theo_vung_20270120/gx_tang_dung.csv")
K = pd.read_csv(ROOT / "results/khoang_tin_20270121/gy_khoang.csv")
V["or_ve"] = or_tang(V.a, V.b, V.c, V.d); X["or_ve"] = or_tang(X.a, X.b, X.c, X.d)
V["kc_thap"], V["kc_cao"] = kc_tang(V.a, V.b, V.c, V.d)
X["kc_thap"], X["kc_cao"] = kc_tang(X.a, X.b, X.c, X.d)
V["n"] = V.trai + V.khop; X["n"] = X.o_som + X.o_muon
V = V.sort_values("or_ve"); X = X.sort_values("or_ve")
MH_V, MH_X = 1.754, 3.408

dong = ([dict(panel="a", tang=r.tang, n=int(r.n), a=int(r.a), b=int(r.b), c=int(r.c), d=int(r.d), or_ve=round(r.or_ve, 3),
              kc_thap=round(r.kc_thap, 3), kc_cao=round(r.kc_cao, 3)) for r in V.itertuples()]
        + [dict(panel="b", tang=r.tang, n=int(r.n), a=int(r.a), b=int(r.b), c=int(r.c), d=int(r.d), or_ve=round(r.or_ve, 3),
                kc_thap=round(r.kc_thap, 3), kc_cao=round(r.kc_cao, 3)) for r in X.itertuples()]
        + [dict(panel="c", tang=f"p={r.p}", n=None, a=None, b=None, c=None, d=None, or_ve=None,
                diem=round(r.diem * 100, 2), bg_thap=round(r.bg_thap * 100, 2), bg_cao=round(r.bg_cao * 100, 2),
                du_an_thap=round(r.du_an_thap * 100, 2), du_an_cao=round(r.du_an_cao * 100, 2)) for r in K.itertuples()])
pd.DataFrame(dong).to_csv(OUT / "hinh_7_data.csv", index=False)

fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), dpi=300, gridspec_kw=dict(width_ratios=[1.15, 1.0, 1.25], wspace=0.5))


LO, HI = 0.016, 900.0


def rung(ax, D, mh, nhan, tieu_de, phu):
    khung(ax, truc="x")
    y = np.arange(len(D))
    ax.axvline(1.0, color=INK2, linewidth=0.7, linestyle=(0, (3, 2)), zorder=1)
    ax.axvline(mh, color=S1, linewidth=1.0, zorder=1)
    for i, r in zip(y, D.itertuples()):
        ax.plot([max(r.kc_thap, LO), min(r.kc_cao, HI)], [i, i], color=S1, linewidth=0.9, alpha=0.55,
                solid_capstyle="butt", zorder=2)
    sz = 6 + 26 * (D.n.to_numpy() / D.n.max())
    ax.scatter(D.or_ve, y, s=sz, color=S1, edgecolor="white", linewidth=0.5, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels([nhan(t) for t in D.tang], fontsize=6.2)
    ax.set_xscale("log"); ax.set_xlim(LO, HI)
    ax.set_xticks([0.1, 1, 10, 100]); ax.set_xticklabels(["0.1", "1", "10", "100"], fontsize=6.5)
    ax.set_xlabel("Odds ratio (log scale)", fontsize=6.8)
    ax.set_ylim(-1.5, len(D) - 0.3)
    ax.set_title(f"{tieu_de}\n{phu}", loc="left", fontsize=7.5, pad=6,
                 linespacing=1.45)
    ax.annotate(f"pooled {mh:.2f}", xy=(mh, -1.15), xytext=(3, 0), textcoords="offset points",
                color=S1, fontsize=6.2, ha="left", va="center")


rung(axes[0], V, MH_V, lambda t: "no project" if t == "(trong)" else t.replace("PRJNA", ""),
     "a  Public records, by project", "heterogeneous, Breslow-Day p = 0.002")
rung(axes[1], X, MH_X, lambda t: t.replace("Region ", "R"),
     "b  Internal cells, by region", "homogeneous, Breslow-Day p = 0.077")

ax = axes[2]; khung(ax, truc="x")
lab = ["3.11%", "2.85%", "4.31%"]
K2 = K.copy()
y = np.arange(len(K2))[::-1]
ax.axvline(0, color=INK2, linewidth=0.7, linestyle=(0, (3, 2)), zorder=1)
for i, r in zip(y, K2.itertuples()):
    ax.plot([r.du_an_thap * 100, r.du_an_cao * 100], [i + 0.17, i + 0.17], color=GRID, linewidth=3.2,
            solid_capstyle="butt", zorder=2)
    ax.plot([r.bg_thap * 100, r.bg_cao * 100], [i - 0.17, i - 0.17], color=S1, linewidth=3.2,
            solid_capstyle="butt", zorder=2)
    ax.scatter([r.diem * 100], [i], s=16, color=INK, zorder=4, marker="D")
ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=6.5)
ax.set_ylabel("Prevalence of flagged records", fontsize=6.6)
ax.set_xlabel("Attributable fraction (%)", fontsize=6.8)
ax.set_xlim(-1.9, 9.4); ax.set_ylim(-1.5, len(K2) - 0.3)
ax.set_title("c  How much of the residual\nprevalence held fixed", loc="left", fontsize=7.5, pad=6, linespacing=1.45)
ax.plot([], [], color=S1, linewidth=3.2, label="resampling records")
ax.plot([], [], color=GRID, linewidth=3.2, label="resampling projects")
ax.scatter([], [], s=16, color=INK, marker="D", label="estimate")
ax.legend(frameon=False, fontsize=6.0, loc="lower right", handlelength=1.0, borderpad=0, labelspacing=0.3)
fig.savefig(OUT / "hinh_7.png", bbox_inches="tight", facecolor="white")
print(f"viet hinh_7.png | o a: {len(V)} tang | o b: {len(X)} tang | o c: {len(K)} muc ti le")
print(V[["tang", "n", "a", "b", "c", "d", "or_ve"]].to_string(index=False))
print(X[["tang", "n", "a", "b", "c", "d", "or_ve"]].to_string(index=False))
