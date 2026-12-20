"""Hinh cho ban thao Q1 (dem thu ba muoi lam). Moi hinh kem mot bang so lieu CSV cung ten.

  /c/Users/naryl/anaconda3/python.exe code/gr1_era/hinh_ban_thao.py > results/ban_thao_q1/hinh_console.txt  (can matplotlib, chi co o Anaconda)

Bang mau: ba o dau cua bang mau tham chieu (xanh, cam, ngoc), da qua bo kiem (moi cap, che do sang).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/ban_thao_q1"
sys.stdout.reconfigure(encoding="utf-8")
S1, S2, S3 = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.edgecolor": GRID, "axes.linewidth": 0.6, "svg.fonttype": "none"})


def khung(ax, truc="x"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(GRID); ax.spines["bottom"].set_color(GRID)
    ax.grid(axis=truc, color=GRID, linewidth=0.6, linestyle="-"); ax.set_axisbelow(True)
    ax.tick_params(length=0)


def thanh_ngang(ax, fig, y, v, h, mau):
    """Thanh ngang, dau du lieu bo tron 4 px (1/24 inch), dau goc vuong."""
    if v <= 0:
        return
    fig.canvas.draw()
    bb = ax.get_window_extent().transformed(fig.dpi_scale_trans.inverted())
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    ux = (x1 - x0) / bb.width; uy = abs(y1 - y0) / bb.height
    r = min(ux / 24, v / 2)
    ax.add_patch(FancyBboxPatch((0, y - h / 2), v, h, boxstyle=f"round,pad=0,rounding_size={r}", mutation_aspect=uy / ux,
                                facecolor=mau, edgecolor="none", zorder=3))
    ax.add_patch(Rectangle((0, y - h / 2), min(r * 1.2, v), h, facecolor=mau, edgecolor="none", zorder=3))


# ---------------- Hinh 1: khoang cach MIC cua cap sinh doi lech nhan
rows = [("Labelled cells, all drugs, 29,906 pairs", 0.9993, "Observed, labelled cells"),
        ("With an intermediate cell: cefoxitin", 0.9411, "Observed, pair includes an intermediate cell"),
        ("With an intermediate cell: amoxicillin clavulanate", 0.7449, "Observed, pair includes an intermediate cell"),
        ("With an intermediate cell: chloramphenicol", 0.4474, "Observed, pair includes an intermediate cell"),
        ("With an intermediate cell: tetracycline", 0.0099, "Observed, pair includes an intermediate cell"),
        ("Model, off by one doubling with p = 0.15", 0.1765, "Noise model, same true MIC"),
        ("Model, p = 0.10", 0.1111, "Noise model, same true MIC"),
        ("Model, p = 0.05", 0.0526, "Noise model, same true MIC"),
        ("Model, p = 0.025", 0.0256, "Noise model, same true MIC")]
T1 = pd.DataFrame(rows, columns=["row", "share_two_or_more_doublings", "series"])
T1.to_csv(OUT / "hinh_1_data.csv", index=False)
MAU1 = {"Observed, labelled cells": S1, "Noise model, same true MIC": S2, "Observed, pair includes an intermediate cell": S3}
fig, ax = plt.subplots(figsize=(6.6, 3.3), dpi=300)
ys = [8.6, 7.2, 6.4, 5.6, 4.8, 3.4, 2.6, 1.8, 1.0]
ax.set_xlim(0, 112); ax.set_ylim(0.4, 9.2)
khung(ax)
for (lab, v, se), y in zip(rows, ys):
    thanh_ngang(ax, fig, y, v * 100, 0.46, MAU1[se])
    ax.text(v * 100 + 1.5, y, f"{v * 100:.1f}%", va="center", ha="left", fontsize=7.5, color=INK)
ax.set_yticks(ys); ax.set_yticklabels([r[0] for r in rows], fontsize=7.5, color=INK)
ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
ax.set_xlabel("Discordant identical-genotype pairs whose MICs differ by two or more doublings", color=INK2)
hs = [plt.Rectangle((0, 0), 1, 1, color=MAU1[k]) for k in ("Observed, labelled cells", "Observed, pair includes an intermediate cell",
                                                           "Noise model, same true MIC")]
fig.legend(hs, ["Observed, labelled cells", "Observed, with an intermediate cell", "Noise model, same true MIC"],
           loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=7.5, handlelength=1.0, handleheight=0.8)
fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(OUT / "hinh_1.png", dpi=300); plt.close(fig)
print("hinh 1: xong")

# ---------------- Hinh 2: do phu tuong doi cua gene lop thuoc trong doc tho, moi o mot cham
D = ROOT / "results/doc_tho_20261222"
fg = pd.read_csv(D / "fg_moi_o.csv", dtype={"bo_gen": str}); fg["cohort"] = "Internal"
fl = pd.read_csv(D / "fl_moi_o.csv", dtype={"bo_gen": str}); fl["cohort"] = "External"
A = pd.concat([fg, fl], ignore_index=True)
NH = {"bo_sot": "Missed cells", "dung_khang": "Positive controls", "sinh_doi_khong_khang": "Negative controls"}
A["nhom_en"] = A.nhom.map(NH)
A["ho"] = A.ho_tim_thay.fillna("")
# dem 36: o bao nham, do phu cua ho cua luat (results/doc_tho_20261224/fo_moi_o.csv)
FO = pd.read_csv(ROOT / "results/doc_tho_20261224/fo_moi_o.csv", dtype={"bo_gen": str})
FO = pd.DataFrame({"cohort": FO.cohort.map({"noi": "Internal", "ngoai": "External"}), "nhom_en": "False alarms", "bo_gen": FO.bo_gen,
                   "thuoc": FO.thuoc, "trang_thai": FO.muc, "ho": FO.ho_ncbi.fillna(""), "do_phu": FO.do_phu, "doc": FO.doc})
A = pd.concat([A, FO], ignore_index=True)
# dem 37: o goi khang dung boc ngau nhien (results/doc_tho_20261225/fq_moi_o.csv), gop voi doi chung duong dem 34
FQ = pd.read_csv(ROOT / "results/doc_tho_20261225/fq_moi_o.csv", dtype={"bo_gen": str})
FQ = pd.DataFrame({"cohort": FQ.cohort.map({"noi": "Internal", "ngoai": "External"}), "nhom_en": "Positive controls", "bo_gen": FQ.bo_gen,
                   "thuoc": FQ.thuoc, "trang_thai": FQ.muc, "ho": FQ.ho_ncbi.fillna(""), "do_phu": FQ.do_phu, "doc": FQ.doc})
A = pd.concat([A, FQ], ignore_index=True)
A["nhom_en"] = A.nhom_en.replace({"Positive controls": "Correct calls"})
A[["cohort", "nhom_en", "bo_gen", "thuoc", "trang_thai", "ho", "do_phu", "doc"]].to_csv(OUT / "hinh_2_data.csv", index=False)
SAN = 0.004
fig, ax = plt.subplots(figsize=(7.2, 3.4), dpi=300)
khung(ax, "y")
ax.set_yscale("log"); ax.set_ylim(0.0025, 40)
xs = {("Missed cells", "Internal"): 0, ("Missed cells", "External"): 1, ("Correct calls", "Internal"): 2.4,
      ("Correct calls", "External"): 3.4, ("Negative controls", "Internal"): 4.8, ("Negative controls", "External"): 5.8,
      ("False alarms", "Internal"): 7.2, ("False alarms", "External"): 8.2}
rng = np.random.default_rng(2026)
for (g, c), x0 in xs.items():
    q = A[(A.nhom_en == g) & (A.cohort == c)]
    v = q.do_phu.to_numpy(dtype=float)
    yv = np.where(v > 0, v, SAN * np.exp(rng.uniform(-0.18, 0.18, len(v))))
    xv = x0 + rng.uniform(-0.28, 0.28, len(v))
    ax.scatter(xv, yv, s=24, color=S1 if c == "Internal" else S2, edgecolors="white", linewidths=0.9, zorder=3)
for yl, lab in ((0.2, "present, 0.2"), (0.01, "trace, 0.01")):
    ax.axhline(yl, color="#bdbdbd", linewidth=0.6, zorder=1)
    ax.text(8.75, yl * 1.12, lab, va="bottom", ha="left", fontsize=6.5, color=INK2)
ax.axhspan(0.0025, 0.0062, color="#f4f4f4", zorder=0)
ax.text(-0.55, SAN, "none", va="center", ha="right", fontsize=7, color=INK2)
ax.set_xlim(-0.6, 9.6)
nn = A.groupby(["nhom_en", "cohort"]).size()
ax.set_xticks([0.5, 2.9, 5.3, 7.7])
NL = chr(10)
ax.set_xticklabels([g + NL + f"{nn[(g, 'Internal')]} internal, {nn[(g, 'External')]} external"
                    for g in ("Missed cells", "Correct calls", "Negative controls", "False alarms")], fontsize=7.5, color=INK)
ax.set_yticks([0.01, 0.1, 1, 10]); ax.set_yticklabels(["0.01", "0.1", "1", "10"])
ax.set_ylabel("Depth of the drug-class gene\nrelative to single-copy genes", color=INK2)
car = A[(A.nhom_en == "Missed cells") & (A.do_phu > 0)]
ax.annotate("blaCARB-2 with amoxicillin\nclavulanate, a catalogue gap", xy=(0.14, 2.0), xytext=(0.75, 9),
            fontsize=6.5, color=INK2, arrowprops=dict(arrowstyle="-", color="#9c9c9c", linewidth=0.6))
neg = A[(A.nhom_en == "Negative controls") & (A.do_phu > 0)]
ax.annotate("twins of two of those cells,\nalso carrying blaCARB-2", xy=(4.86, 1.35), xytext=(4.0, 9),
            fontsize=6.5, color=INK2, arrowprops=dict(arrowstyle="-", color="#9c9c9c", linewidth=0.6))
ax.annotate("sub-clonal genes in three" + NL + "internal genomes", xy=(7.2, 0.2), xytext=(6.2, 0.02), fontsize=6.5, color=INK2,
            arrowprops=dict(arrowstyle="-", color="#9c9c9c", linewidth=0.6))
hs = [plt.Line2D([], [], marker="o", linestyle="", markersize=4.5, markerfacecolor=S1, markeredgecolor="white"),
      plt.Line2D([], [], marker="o", linestyle="", markersize=4.5, markerfacecolor=S2, markeredgecolor="white")]
ax.legend(hs, ["Internal cohort, Typhimurium", "External cohort, other serovars"], loc="lower center", bbox_to_anchor=(0.5, 1.0),
          ncol=2, frameon=False, fontsize=7.5)
fig.tight_layout(); fig.savefig(OUT / "hinh_2.png", dpi=300); plt.close(fig)
print("hinh 2: xong |", A.groupby(["nhom_en", "cohort"]).size().to_dict())

# ---------------- Hinh 3: lo hoi cuu, hai cohort
# noi bo: cung dinh nghia voi dot FM (results/doc_tho_20261224/part_theo_lo_console.txt), khong dung dinh nghia cu cua 06/12
rows3 = [("Internal", "Resistant cell without genes", "Retrospective", 15, 416), ("Internal", "Resistant cell without genes", "Prompt", 1, 751),
         ("Internal", "False alarm", "Retrospective", 2, 416), ("Internal", "False alarm", "Prompt", 5, 751),
         ("External", "Resistant cell without genes", "Retrospective", 11, 1530), ("External", "Resistant cell without genes", "Prompt", 1, 782),
         ("External", "False alarm", "Retrospective", 47, 1530), ("External", "False alarm", "Prompt", 3, 782)]
T3 = pd.DataFrame(rows3, columns=["cohort", "error", "sequencing", "genomes_with_error", "genomes"])
T3["share"] = T3.genomes_with_error / T3.genomes
T3.to_csv(OUT / "hinh_3_data.csv", index=False)
fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.7), dpi=300, sharey=True)
for ax, coh, tit in zip(axs, ("Internal", "External"), ("Internal cohort, NARMS Typhimurium", "External cohort, eight serovars")):
    khung(ax, "y")
    q = T3[T3.cohort == coh]
    for gi, er in enumerate(("Resistant cell without genes", "False alarm")):
        for si, (sq, mau) in enumerate((("Retrospective", S1), ("Prompt", S2))):
            r = q[(q.error == er) & (q.sequencing == sq)].iloc[0]
            x = gi * 1.0 + (si - 0.5) * 0.32
            ax.bar(x, r.share * 100, width=0.26, color=mau, zorder=3)
            ax.text(x, r.share * 100 + 0.08, f"{r.share * 100:.1f}%", ha="center", va="bottom", fontsize=7, color=INK)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Allele-free genome\nwith a resistant label", "Genome with\na false alarm"], fontsize=7.5, color=INK)
    ax.set_title(tit, fontsize=8, color=INK, loc="left")
    ax.set_xlim(-0.55, 1.55)
axs[0].set_ylabel("Share of genomes", color=INK2)
axs[0].set_yticks([0, 1, 2, 3, 4, 5]); axs[0].set_yticklabels(["0%", "1%", "2%", "3%", "4%", "5%"]); axs[0].set_ylim(0, 5.2)
hs = [plt.Rectangle((0, 0), 1, 1, color=S1), plt.Rectangle((0, 0), 1, 1, color=S2)]
fig.legend(hs, ["Sequenced two or more years after collection", "Sequenced within a year"], loc="upper center", ncol=2, frameon=False,
           fontsize=7.5, bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig(OUT / "hinh_3.png", dpi=300); plt.close(fig)
print("hinh 3: xong")
