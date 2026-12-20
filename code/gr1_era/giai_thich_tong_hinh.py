"""Hinh cho tep PDF tong ket tu dem 1 toi nay: so du doan da cham o moi chang, dung va sai.
Nguon: results/du_doan_tat_ca.csv (so du doan cua ca du an).

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/giai_thich_tong_hinh.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
import sys  # noqa: E402
sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/giai_thich_20261212"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "Arial", "font.size": 11})
XANH, CAM, CHU, PHU, LUOI = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"

d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
d["dem"] = pd.to_numeric(d.night, errors="coerce")
CHANG = [("Trước đêm 1", None, None), ("Đêm 1 tới 25: mô hình hay bảng tra", 1, 25),
         ("Đêm 26 tới 33: phần sai trông ra sao", 26, 33), ("Đêm 34 tới 39: nhìn thẳng vào ADN gốc", 34, 39),
         ("Đêm 40 tới 45: bắt tận tay", 40, 45), ("Đêm 46 tới 57: ra cả dữ liệu công khai", 46, 57),
         ("Đêm 58 tới 63: trả lời trước phản biện", 58, 63)]
rows = []
for ten, a, b in CHANG:
    q = d[d.dem.isna()] if a is None else d[(d.dem >= a) & (d.dem <= b)]
    t = q[q.outcome.isin(["dat", "truot"])]
    rows.append(dict(ten=ten, dung=int((t.outcome == "dat").sum()), sai=int((t.outcome == "truot").sum())))
R = pd.DataFrame(rows)
R["tong"] = R.dung + R.sai
print(R.to_string(index=False))
that = d[d.outcome.isin(["dat", "truot"])]
print(f"tong phep thu that {len(that)} | sai {int((that.outcome == 'truot').sum())} | "
      f"ti le dung {(that.outcome == 'dat').mean():.3f} | do tin trung binh {that.confidence.mean():.1f} "
      f"(tren {int(that.confidence.notna().sum())} du doan co do tin)")

fig, ax = plt.subplots(figsize=(7.4, 3.9), dpi=220)
y = list(range(len(R)))[::-1]
for yi, r in zip(y, R.itertuples()):
    ax.barh(yi, r.dung, color=XANH, height=0.58, edgecolor="white", linewidth=1)
    ax.barh(yi, r.sai, left=r.dung, color=CAM, height=0.58, edgecolor="white", linewidth=1)
    pt = f"{round(100 * r.sai / r.tong)}%" if r.tong else ""
    ax.text(r.tong + 6, yi, f"{r.tong} dự đoán, sai {r.sai} ({pt})", va="center", ha="left", fontsize=9, color=CHU)
ax.set_yticks(y)
ax.set_yticklabels(R.ten, color=CHU, fontsize=9.5)
ax.set_xlim(0, 720)
ax.set_xticks([0, 100, 200, 300, 400, 500])
ax.tick_params(axis="x", colors=PHU)
ax.tick_params(axis="y", length=0)
ax.grid(axis="x", color=LUOI, lw=0.8)
ax.set_axisbelow(True)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.spines["bottom"].set_color(PHU)
from matplotlib.patches import Patch  # noqa: E402
ax.legend(handles=[Patch(color=XANH, label="dự đoán đúng"), Patch(color=CAM, label="dự đoán sai")],
          loc="lower right", frameon=False, fontsize=9.5)
fig.suptitle("Số dự đoán đã chấm ở mỗi chặng, đúng và sai", x=0.02, ha="left", fontsize=13, color=CHU, y=0.985)
fig.text(0.02, 0.012, "Chỉ tính phép thử thật; 76 dự đoán thiếu dữ liệu để chấm được để riêng. Đêm 60 chưa chấm.",
         fontsize=8.5, color=PHU)
fig.tight_layout(rect=(0, 0.04, 1, 0.94))
fig.savefig(OUT / "hinh_du_doan.png", facecolor="white")
print("viet", OUT / "hinh_du_doan.png")
