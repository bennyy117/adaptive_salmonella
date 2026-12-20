"""Hai hinh cho tep PDF giai thich de hieu (dem 60 toi 63). So lieu lay thang tu console, chep o duoi kem nguon.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/giai_thich_hinh.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/giai_thich_20261212"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "Arial", "font.size": 11, "axes.edgecolor": "#666666",
                     "axes.labelcolor": "#191919", "xtick.color": "#666666", "ytick.color": "#666666"})
XANH, CAM, CHU, PHU, LUOI = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"


def vn(x, so=1):
    """so thap phan kieu Viet: dau phay, lam tron nua len (1/80 = 1,25 thanh 1,3)."""
    from decimal import Decimal, ROUND_HALF_UP
    q = Decimal(1).scaleb(-so)
    return str(Decimal(repr(x)).quantize(q, rounding=ROUND_HALF_UP)).replace(".", ",")


# ---------- Hinh 2: dem 62, ti le o bo sot theo vung. Nguon: results/theo_vung_20270120/part_gx_console.txt
vung = [  # ten, som (bo sot, tong), muon (bo sot, tong)
    ("Vùng 3", (8, 44), (0, 39)),
    ("Vùng 6", (6, 41), (0, 24)),
    ("Vùng 4", (8, 88), (7, 89)),
    ("Vùng 10", (2, 23), (0, 24)),
    ("Vùng 2", (2, 31), (1, 32)),
    ("Vùng 5", (3, 64), (0, 84)),
    ("Vùng 8", (0, 35), (1, 80)),
]
fig, ax = plt.subplots(figsize=(7.4, 4.6), dpi=220)
y = list(range(len(vung)))[::-1]
for yi, (ten, s, m) in zip(y, vung):
    rs, rm = 100 * s[0] / s[1], 100 * m[0] / m[1]
    ax.plot([rm, rs], [yi, yi], color=LUOI, lw=2, zorder=1, solid_capstyle="round")
    ax.scatter([rs], [yi], s=70, color=XANH, zorder=3, edgecolor="white", linewidth=1.5)
    ax.scatter([rm], [yi], s=70, color=CAM, zorder=3, edgecolor="white", linewidth=1.5)
    # nhan truc tiep, chu mau chu (khong dung mau cua chuoi)
    if abs(rs - rm) < 2.2:
        lo, hi = (rm, rs) if rm <= rs else (rs, rm)
        ax.text(hi + 0.6, yi, f"{vn(rs)}% ({s[0]}/{s[1]})  so với  {vn(rm)}% ({m[0]}/{m[1]})",
                va="center", ha="left", fontsize=9, color=CHU)
    else:
        ax.text(rs + 0.6, yi, f"{vn(rs)}% ({s[0]}/{s[1]})", va="center", ha="left", fontsize=9, color=CHU)
        ax.text(rm - 0.6, yi, f"{vn(rm)}% ({m[0]}/{m[1]})", va="center", ha="right", fontsize=9, color=PHU)
ax.set_yticks(y)
ax.set_ylim(-0.6, len(vung) - 0.4)
ax.set_yticklabels([v[0] for v in vung], color=CHU)
ax.set_xlim(-4.5, 27)
ax.set_xticks([0, 5, 10, 15, 20])
ax.set_xticklabels([f"{t}%" for t in (0, 5, 10, 15, 20)])
ax.set_xlabel("Tỉ lệ ô bỏ sót trong số ô kháng thuốc", color=CHU)
ax.grid(axis="x", color=LUOI, lw=0.8)
ax.set_axisbelow(True)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.scatter([], [], s=70, color=XANH, label="2015 và 2016 (đợt giải trình tự hồi cứu)")
ax.scatter([], [], s=70, color=CAM, label="2017 tới 2022")
ax.legend(loc="lower right", frameon=False, fontsize=9.5, handletextpad=0.3)
fig.suptitle("Tỉ lệ ô bỏ sót theo vùng gửi mẫu, hai thời kỳ", x=0.02, ha="left", fontsize=13, color=CHU, y=0.985)
fig.text(0.02, 0.012, "Chỉ bảy vùng có ô bỏ sót; vùng 1, 7 và 9 không có ô nào. Mỗi vùng gồm nhiều phòng thí nghiệm.",
         fontsize=8.5, color=PHU)
fig.tight_layout(rect=(0, 0.04, 1, 0.94))
fig.savefig(OUT / "hinh_vung.png", facecolor="white")
plt.close(fig)

# ---------- Hinh 3: dem 63, khoang tin cua phan dong gop. Nguon: results/khoang_tin_20270121/part_gy_console.txt (p 0,0285)
hang = [("Tính theo từng bản ghi", 0.0058, 0.0375),
        ("Tính theo dự án\n(trung thực hơn, vì lỗi dồn vào vài dự án)", -0.0018, 0.0535)]
diem = 0.0200
fig, ax = plt.subplots(figsize=(7.4, 2.9), dpi=220)
for yi, (ten, lo, hi) in zip([1, 0], hang):
    ax.plot([100 * lo, 100 * hi], [yi, yi], color=XANH, lw=2.5, solid_capstyle="round", zorder=2)
    ax.scatter([100 * diem], [yi], s=70, color=XANH, zorder=3, edgecolor="white", linewidth=1.5)
    if lo < 0:   # nhan dau am dat ben trai dau doan, khong de de len vach so khong
        ax.text(100 * lo - 0.15, yi, f"âm {vn(abs(100 * lo), 2)}%", ha="right", va="center", fontsize=9, color=CHU)
    else:
        ax.text(100 * lo, yi + 0.2, f"{vn(100 * lo, 2)}%", ha="center", va="bottom", fontsize=9, color=CHU)
    ax.text(100 * hi, yi + 0.2, f"{vn(100 * hi, 2)}%", ha="center", va="bottom", fontsize=9, color=CHU)
    ax.text(100 * diem, yi + 0.2, "2,0%", ha="center", va="bottom", fontsize=9, color=PHU)
ax.axvline(0, color=PHU, lw=1, ls=(0, (3, 3)), zorder=1)
ax.text(0.08, -0.62, "không có\nđóng góp nào", ha="left", va="bottom", fontsize=8.5, color=PHU)
ax.set_yticks([1, 0])
ax.set_yticklabels([h[0] for h in hang], color=CHU, fontsize=9.5)
ax.set_ylim(-0.7, 1.42)
ax.set_xlim(-1.6, 6.4)
ax.set_xticks([0, 1, 2, 3, 4, 5, 6])
ax.set_xticklabels([f"{t}%" for t in range(7)])
ax.set_xlabel("Phần ca sai trong dữ liệu công khai có thể quy cho bản ghi lệch serovar", color=CHU, fontsize=9.5)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.tick_params(axis="y", length=0)
fig.suptitle("Con số 2% và khoảng tin 95% của nó", x=0.02, ha="left", fontsize=13, color=CHU, y=0.98)
fig.text(0.02, 0.015, "Chấm tròn là con số điểm 2,0%. Tỉ lệ bản ghi lệch giữ cố định ở 2,85%. Ước lượng thô, 20.000 lần lấy mẫu lại.",
         fontsize=8.5, color=PHU)
fig.tight_layout(rect=(0, 0.06, 1, 0.93))
fig.savefig(OUT / "hinh_khoang.png", facecolor="white")
plt.close(fig)
print("viet", OUT / "hinh_vung.png", "va", OUT / "hinh_khoang.png")
