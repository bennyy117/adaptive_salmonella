"""Dot FA: thu hep hoc o cohort nay co dung duoc o cohort kia khong (dem thu ba muoi hai).

  /c/Python313/python.exe code/gr1_era/part_fa.py > results/gr1_era_20261219/part_fa_console.txt

Moi dinh nghia chep tu results/gr1_era_20261219/PREREGISTRATION_FA.md.
Phep thu hep duoc bieu dien thanh MOT TAP CAP PHAI BO, roi dem tap ay ap len danh muc nen cua
chinh cohort dang cham, de khong tron hai thu thay doi cung luc (dung luat doc da chot).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261219"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402
import hepdm as H    # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
tap_ng = H.o_ngoai(ALS, nam, Xe, Ye)
tap_no = H.o_noi(Xi, Yi)
# danh muc nen cua tung cohort: cham o cohort nao thi danh muc soat o cohort kia
nen_ng, nen_no = cat_noi, cat_ngoai
print(f"nen khi cham cohort ngoai (soat tren noi bo): {H.dem_sai(Xe, tap_ng, nen_ng)}")
print(f"nen khi cham cohort noi bo (soat tren ngoai) : {H.dem_sai(Xi, tap_no, nen_no)}")

print("\nduong tham lam hoc tren cohort NOI BO:")
hep_no, D_no = H.tham_lam(Xi, tap_no, nen_no, log=print)
D_no.to_csv(OUT / "fa_duong_noi_bo.csv", index=False)
S_no = [(r.thuoc, r.ho_gene) for _, r in D_no.iterrows()]
D_ng = pd.read_csv(OUT / "ez_duong_tham_lam.csv")
S_ng = [(r.thuoc, r.ho_gene) for _, r in D_ng.iterrows()]
print(f"\ntap cap bo hoc o noi bo: {S_no}")
print(f"tap cap bo hoc o ngoai  : {S_ng}")
chung = sorted(set(S_no) & set(S_ng))
print(f"cap ca hai ben cung bo  : {chung}")


def ap(cat, caps):
    moi = {k: list(v) for k, v in cat.items()}
    for d, f in caps:
        if f in moi.get(d, []):
            moi[d].remove(f)
    return moi


rows = []
for ten, X, tap, nen, S_hoc, S_tu in (
        ("ngoai", Xe, tap_ng, nen_ng, S_no, S_ng),
        ("noi bo", Xi, tap_no, nen_no, S_ng, S_no)):
    s0, n0 = H.dem_sai(X, tap, nen)
    s_tm, n_tm = H.dem_sai(X, tap, ap(nen, S_tu))
    s_ch, n_ch = H.dem_sai(X, tap, ap(nen, S_hoc))
    co_trong_nen = [c for c in S_hoc if c[1] in nen.get(c[0], [])]
    rows.append(dict(cham_o=ten, o=sum(len(v[0]) for v in tap.values()), nen=s0 + n0,
                     trong_mau=s_tm + n_tm, lai_trong_mau=(s0 + n0) - (s_tm + n_tm),
                     chuyen_sang=s_ch + n_ch, lai_chuyen=(s0 + n0) - (s_ch + n_ch),
                     so_cap_chuyen_con_trong_nen=len(co_trong_nen)))
T = pd.DataFrame(rows)
T.to_csv(OUT / "fa_chuyen.csv", index=False)
print("\n" + T.to_string(index=False))
r_ng = T[T.cham_o == "ngoai"].iloc[0]; r_no = T[T.cham_o == "noi bo"].iloc[0]

print("=" * 30, "cham du doan")
P = [("FA1", r_ng.lai_chuyen > 0, f"hep_noi tren cohort ngoai: lai chuyen {int(r_ng.lai_chuyen)}", 55),
     ("FA2", r_no.lai_chuyen > 0, f"hep_ngoai tren cohort noi bo: lai chuyen {int(r_no.lai_chuyen)}", 45),
     ("FA3", bool(r_ng.lai_chuyen < r_ng.lai_trong_mau and r_no.lai_chuyen < r_no.lai_trong_mau),
      f"lai chuyen so voi trong mau: ngoai {int(r_ng.lai_chuyen)}/{int(r_ng.lai_trong_mau)}, "
      f"noi bo {int(r_no.lai_chuyen)}/{int(r_no.lai_trong_mau)}", 70),
     ("FA4", len(chung) >= 1, f"{len(chung)} cap ca hai ben cung bo", 58)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
