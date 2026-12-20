"""Hinh 4 cua ban thao: giai phau phan du, moi o sai cua luat o hai cohort theo bang chung doc tho.

  /c/Users/naryl/anaconda3/python.exe code/gr1_era/hinh_4.py > results/ban_thao_q1/hinh_4_console.txt
Doc results/doc_tho_20261224/giai_phau_moi_o_sai.csv (tu part_giai_phau.py, chay sau part_fo.py va part_fp.py).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/ban_thao_q1"
sys.stdout.reconfigure(encoding="utf-8")
INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "text.color": INK, "xtick.color": INK2, "ytick.color": INK2})
R = pd.read_csv(ROOT / "results/doc_tho_20261224/giai_phau_moi_o_sai.csv", dtype=str)


def nhom(l):
    if "gene vang trong doc tho" in l:
        return "Gene absent from the reads"
    if "lo hong danh muc" in l:
        return "Gene present, not listed for this drug"
    if "danh roi" in l:
        return "Gene present, not called by the assembly"
    if "gene muc du" in l:
        return "Gene present at single-copy depth"
    if "gene muc" in l or "chi co vet" in l:
        return "Gene below single-copy depth"
    return "Reads not screened"


R["nhom_en"] = R.loai.map(nhom)
THU_TU = ["Gene absent from the reads", "Gene present, not listed for this drug", "Gene present at single-copy depth",
          "Gene below single-copy depth", "Gene present, not called by the assembly", "Reads not screened"]
MAU = {"Gene absent from the reads": "#257de0", "Gene present, not listed for this drug": "#f47230",
       "Gene present at single-copy depth": "#00b894", "Gene below single-copy depth": "#f2a600",
       "Gene present, not called by the assembly": "#ee7fac", "Reads not screened": "#cfcfcf"}
CHU = {"#257de0": "white", "#f47230": INK, "#00b894": INK, "#f2a600": INK, "#ee7fac": INK, "#cfcfcf": INK}
BAR = [("noi", "bo sot", "Internal, missed"), ("noi", "bao nham", "Internal, false alarms"),
       ("ngoai", "bo sot", "External, missed"), ("ngoai", "bao nham", "External, false alarms")]
tab = []
fig, ax = plt.subplots(figsize=(6.6, 2.6), dpi=300)
for i, (coh, ch, lab) in enumerate(BAR):
    q = R[(R.cohort == coh) & (R.chieu == ch)]
    x = 0
    for g in THU_TU:
        n = int((q.nhom_en == g).sum())
        tab.append(dict(bar=lab, category=g, cells=n))
        if n == 0:
            continue
        ax.barh(i, n - 0.6, left=x + 0.3, height=0.56, color=MAU[g], zorder=3)
        if n >= 4:
            ax.text(x + n / 2, i, str(n), ha="center", va="center", fontsize=7, color=CHU[MAU[g]], zorder=4)
        x += n
    ax.text(x + 1.2, i, f"{len(q)} cells", ha="left", va="center", fontsize=7, color=INK2)
ax.set_yticks(range(len(BAR))); ax.set_yticklabels([b[2] for b in BAR], fontsize=7.5, color=INK); ax.invert_yaxis()
for s_ in ("top", "right", "left"):
    ax.spines[s_].set_visible(False)
ax.spines["bottom"].set_color(GRID); ax.tick_params(length=0)
ax.grid(axis="x", color=GRID, linewidth=0.6); ax.set_axisbelow(True)
ax.set_xlabel("Wrong cells of the gene lookup", color=INK2)
ax.set_xlim(0, max(len(R[(R.cohort == c) & (R.chieu == h)]) for c, h, _ in BAR) * 1.12)
dung = [g for g in THU_TU if any(t["category"] == g and t["cells"] > 0 for t in tab)]
hs = [plt.Rectangle((0, 0), 1, 1, color=MAU[g]) for g in dung]
fig.legend(hs, dung, loc="upper center", ncol=3, frameon=False, fontsize=7, bbox_to_anchor=(0.55, 1.0), handlelength=1.0)
fig.tight_layout(rect=(0, 0, 1, 0.82)); fig.savefig(OUT / "hinh_4.png", dpi=300); plt.close(fig)
T = pd.DataFrame(tab); T.to_csv(OUT / "hinh_4_data.csv", index=False)
print(T[T.cells > 0].to_string(index=False))
