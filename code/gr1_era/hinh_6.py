"""Hinh 6: ban ghi trai serovar trong du lieu cong khai. Ba o: ti le ban ghi co o sai, bo gen hop kieu hinh cua ai, ti le trai theo du an.
Kem bang so lieu hinh_6_data.csv.

  /c/Users/naryl/anaconda3/python.exe code/gr1_era/hinh_6.py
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


R = pd.read_csv(ROOT / "results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})
D = R[R.du == True].copy()  # noqa: E712
D["co_o_sai"] = D.co_o_sai.astype(bool)
a_t = int(D[(D.nhom == "trai")].co_o_sai.sum()); n_t = int((D.nhom == "trai").sum())
a_c = int(D[(D.nhom == "doi_chung")].co_o_sai.sum()); n_c = int((D.nhom == "doi_chung").sum())
G = pd.read_csv(ROOT / "results/lang_gieng_csdl_20270111/go_o_phan_biet.csv", dtype={"bo_gen": str})
gt = G[G.nhom == "trai"]; gc = G[G.nhom == "doi_chung"]
E = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str)
P = E[E.ss.notna()].drop_duplicates("genome_id").copy(); P["t"] = P.trai == "True"
B = P[P.bioproject_accession.notna()].groupby("bioproject_accession").t.agg(["size", "sum"])
B = B[B["size"] >= 200].assign(ti_le=lambda d: d["sum"] / d["size"]).sort_values("ti_le")
TEN = {"PRJNA292661": "A", "PRJNA284276": "B", "PRJNA817369": "C", "PRJNA183848": "D"}
pd.DataFrame(dict(panel=["A"] * 2 + ["B"] * 4 + ["C"] * len(B),
                  nhom=["discordant", "control", "discordant fits own", "discordant fits neighbour", "control fits own",
                        "control fits neighbour"] + list(B.index),
                  gia_tri=[a_t / n_t, a_c / n_c, int(gt.hop_minh.sum()), int(gt.hop_lg.sum()), int(gc.hop_minh.sum()),
                           int(gc.hop_lg.sum())] + list(B.ti_le),
                  mau_so=[n_t, n_c, len(gt), len(gt), len(gc), len(gc)] + list(B["size"]))).to_csv(OUT / "hinh_6_data.csv", index=False)
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.5), dpi=300, gridspec_kw=dict(width_ratios=[1, 1.15, 1.5], wspace=0.42))
ax = axes[0]; khung(ax)
v = [a_t / n_t * 100, a_c / n_c * 100]
ax.bar([0, 1], v, width=0.52, color=[S1, GRID], edgecolor="none")
for i, (x, lab) in enumerate(zip(v, [f"{a_t} of {n_t}", f"{a_c} of {n_c}"])):
    ax.text(i, x + 0.7, f"{x:.1f}%", ha="center", va="bottom", fontsize=7)
    ax.text(i, 1.0, lab, ha="center", va="bottom", fontsize=6.3, color="white" if i == 0 else INK2)
ax.set_xticks([0, 1]); ax.set_xticklabels(["Serovar\ndiscordant", "Matched\ncontrol"], fontsize=6.8)
ax.set_ylabel("Records with a wrong call (%)"); ax.set_ylim(0, 27); ax.set_title("a  Rate of wrong calls", loc="left", fontsize=7.5, pad=6)
ax = axes[1]; khung(ax)
pt = [gt.hop_minh.mean() * 100, gt.hop_lg.mean() * 100]; pc = [gc.hop_minh.mean() * 100, gc.hop_lg.mean() * 100]
ax.bar([0, 1], [pt[0], pc[0]], width=0.52, color=GRID, edgecolor="none", label="Fits its own record")
ax.bar([0, 1], [pt[1], pc[1]], bottom=[pt[0], pc[0]], width=0.52, color=S1, edgecolor="white", linewidth=1.2, label="Fits a neighbour")
for i, p in enumerate((pt, pc)):
    ax.text(i, p[0] / 2, f"{p[0]:.1f}%", ha="center", va="center", fontsize=6.5, color=INK)
    ax.text(i + 0.33, p[0] + p[1] / 2, f"{p[1]:.1f}%", ha="left", va="center", fontsize=6.5, color=S1)
ax.set_xticks([0, 1]); ax.set_xticklabels([f"Discordant\n{len(gt)} cells", f"Control\n{len(gc)} cells"], fontsize=6.8)
ax.set_ylabel("Discriminating cells (%)"); ax.set_ylim(0, 128)
ax.legend(frameon=False, fontsize=6.3, loc="upper center", bbox_to_anchor=(0.5, 1.03), ncol=1, handlelength=1.1, borderpad=0,
          labelspacing=0.25)
ax.set_title("b  Whose phenotype the genome fits", loc="left", fontsize=7.5, pad=6)
ax = axes[2]; khung(ax, truc="x")
y = np.arange(len(B))
ax.barh(y, B.ti_le * 100, height=0.5, color=[S1 if t in TEN else GRID for t in B.index], edgecolor="none")
ax.set_yticks([]); ax.set_xlabel("Records discordant (%)")
for i, (t, r) in enumerate(B.iterrows()):
    if t in TEN:
        ax.text(r.ti_le * 100 + 0.12, i, f"{TEN[t]}", va="center", fontsize=6.3, color=S1)
ax.set_title(f"c  {len(B)} projects of 200 records or more", loc="left", fontsize=7.5, pad=6)
co = [TEN[t] for t in B.index if t in TEN]
ax.text(0.98, 0.04, (" and ".join([", ".join(co[:-1]), co[-1]]) if len(co) > 1 else co[0]) + ": projects named in the text",
        transform=ax.transAxes, ha="right", fontsize=6.0, color=INK2)
fig.savefig(OUT / "hinh_6.png", bbox_inches="tight", facecolor="white")
print("viet hinh_6.png;", f"du an ve: {len(B)}")
