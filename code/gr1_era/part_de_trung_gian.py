"""Dot DE, phan lam sau thu ba: tuong quan am di qua cai gi (dem thu hai muoi hai).

Khong co du doan chot truoc. Phep do bo gen tong hop (part_de_tong_hop.py) cho thay them ho vao mot bo gen DA MANG
ho dung dau thi diem khong tut, nen "pha loang do phep gop trung binh" KHONG giai thich duoc tuong quan am. Tep nay
kiem cach doc thay the: so ho cao di kem voi chuyen bo gen KHONG mang ho ma mo hinh cho diem cao.

  /c/Python313/python.exe code/gr1_era/part_de_trung_gian.py > results/gr1_era_20261209/part_de_trung_gian_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
Xe, Ye, sv = K.load_external()
Xi, _, _, _ = K.load_internal()
HO = list(Xi.columns)
DO = pd.read_csv(OUT / "dd_do_mot_ho.csv")
NGUONG = 0.5


def spear(a, b):
    ra = pd.Series(a).rank().to_numpy(); rb = pd.Series(b).rank().to_numpy()
    ra = ra - ra.mean(); rb = rb - rb.mean()
    d = np.sqrt((ra * ra).sum() * (rb * rb).sum())
    return float((ra * rb).sum() / d) if d else np.nan


rows = []
for d in GD:
    do = DO[DO.thuoc == d].set_index("ho")
    cao = [h for h in HO if float(do.at[h, "xac_suat"]) >= NGUONG]
    g = pd.read_csv(OUT / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()].reset_index(drop=True)
    y = g.y.to_numpy() > 0; p = g.probability.to_numpy()
    X = Xe.loc[g.key]
    k_ = (X.to_numpy() > 0).sum(axis=1)
    co_cao = (X[cao].to_numpy() > 0).any(axis=1)
    rows.append(dict(thuoc=d, ho_diem_cao=" ".join(cao), R=int(y.sum()),
                     spearman_tho=spear(k_[y], p[y]),
                     spearman_trong_nhom_co=spear(k_[y & co_cao], p[y & co_cao]) if (y & co_cao).sum() > 3 else np.nan,
                     spearman_trong_nhom_khong=spear(k_[y & ~co_cao], p[y & ~co_cao]) if (y & ~co_cao).sum() > 3 else np.nan,
                     n_co=int((y & co_cao).sum()), n_khong=int((y & ~co_cao).sum()),
                     diem_tb_co=float(p[y & co_cao].mean()) if (y & co_cao).any() else np.nan,
                     diem_tb_khong=float(p[y & ~co_cao].mean()) if (y & ~co_cao).any() else np.nan,
                     ho_tb_co=float(k_[y & co_cao].mean()) if (y & co_cao).any() else np.nan,
                     ho_tb_khong=float(k_[y & ~co_cao].mean()) if (y & ~co_cao).any() else np.nan))
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "de_trung_gian.csv", index=False)
pd.set_option("display.width", 260)
print(T.drop(columns="ho_diem_cao").round(3).to_string(index=False))
print("\nho mo hinh cho diem cao (phep do mot ho tu 0,5 tro len):")
for r in T.itertuples():
    print(f"  {r.thuoc}: {r.ho_diem_cao}")
print("\n=> doc: neu spearman trong tung nhom gan 0 ma spearman tho am manh, thi tuong quan am di qua chuyen")
print("   'bo gen nhieu ho thi it khi mang ho mo hinh cho diem cao', khong phai qua phep gop trung binh.")
