"""Dot FC: can bao nhieu bo gen co nhan thi phep soat moi thay (dem thu ba muoi ba).

  /c/Python313/python.exe code/gr1_era/part_fc.py > results/gr1_era_20261220/part_fc_console.txt

Moi dinh nghia chep tu results/gr1_era_20261220/PREREGISTRATION_FC.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261220"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
a_full = K.audit(Xe, Ye, K.CN.FAM_DRUG)
r = a_full[(a_full.thuoc == "AXO") & (a_full.ho == "blaHERA")].iloc[0]
print(f"tren toan cohort ngoai: (AXO, blaHERA) co n_don {int(r.n_don)}, R_don {int(r.R_don)}, "
      f"p_don {r.p_don:.4f}, liet_sai {bool(r.liet_sai)}")
co_nhan = [k for k in Xe.index if pd.notna(Ye["AXO"].get(k))]
print(f"so bo gen ngoai co nhan AXO: {len(co_nhan)} tren {len(Xe)}")

CO = [100, 200, 400, 600, 800, 1000, 1200, 1500, 1800, 2100, 2400]
LAN = 50
rng = np.random.default_rng(33)
ids = Xe.index.to_numpy()
rows = []
for n in CO:
    thay = 0
    for _ in range(LAN):
        mau = rng.choice(ids, size=n, replace=False)
        cat = K.revise(K.audit(Xe.loc[mau], Ye.loc[mau], K.CN.FAM_DRUG), K.CN.FAM_DRUG)
        thay += int("blaHERA" not in cat["AXO"])
    # ky vong sieu boi dung tham so da chot trong ban chot truoc: (2518, 23, N).
    # Mau duoc boc tu CA 2.518 bo gen, khong phai chi tu nhung bo co nhan AXO.
    M, nK, nn = len(Xe), int(r.n_don), n
    ky_vong = float(hypergeom.sf(9, M, nK, nn))
    rows.append(dict(co_mau=n, ti_le_thay=thay / LAN, ky_vong_sieu_boi=ky_vong,
                     lech=abs(thay / LAN - ky_vong)))
    print(f"  N={n}: thay {thay}/{LAN} = {thay/LAN:.2f} | ky vong sieu boi {ky_vong:.2f} | "
          f"lech {abs(thay/LAN - ky_vong):.2f}")
T = pd.DataFrame(rows)
T.round(5).to_csv(OUT / "fc_duong_thay.csv", index=False)

dat50 = T[T.ti_le_thay >= 0.50]
dat90 = T[T.ti_le_thay >= 0.90]
N50 = int(dat50.co_mau.min()) if len(dat50) else None
N90 = int(dat90.co_mau.min()) if len(dat90) else None
# noi suy tai N=500 giua 400 va 600
t4 = float(T[T.co_mau == 400].ti_le_thay.iloc[0]); t6 = float(T[T.co_mau == 600].ti_le_thay.iloc[0])
t5 = (t4 + t6) / 2
print(f"\nN50 = {N50} | N90 = {N90} | ti le thay noi suy tai N=500: {t5:.3f}")
print(f"lech lon nhat so voi duong sieu boi: {T.lech.max():.3f} tai N={int(T.loc[T.lech.idxmax()].co_mau)}")

print("=" * 30, "cham du doan")
P = [("FC1", N50 is not None and N50 > 1000, f"N50 = {N50}, can tren 1.000", 70),
     ("FC2", N90 is not None and N90 > 1500, f"N90 = {N90}, can tren 1.500", 65),
     ("FC3", t5 < 0.10, f"ti le thay tai N=500 la {t5:.3f}, can duoi 0,10", 60),
     ("FC4", T.lech.max() <= 0.10, f"lech lon nhat {T.lech.max():.3f}, can khong qua 0,10", 55)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
