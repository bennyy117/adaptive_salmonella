"""Dot FE: mau cua mot phong thi nghiem that trong khac mau ngau nhien (dem thu ba muoi ba).

  /c/Python313/python.exe code/gr1_era/part_fe.py > results/gr1_era_20261220/part_fe_console.txt

Moi dinh nghia chep tu results/gr1_era_20261220/PREREGISTRATION_FE.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261220"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
NN = 800
LAN = 50
dem = pd.Series([SV.get(str(k), "") for k in Xe.index]).value_counts()
print("so bo gen moi serovar:")
print(dem.to_string())
du = [s for s in dem.index if dem[s] >= NN]
print(f"\nserovar co tu {NN} bo gen tro len: {du if du else 'khong serovar nao'}")
print("=> FE1 va FE3 khong co don vi de chay. Theo luat rong cua ban chot truoc, hai du doan ay "
      "duoc ghi la KHONG PHAI PHEP THU.")


def thay(mau):
    cat = K.revise(K.audit(Xe.loc[mau], Ye.loc[mau], K.CN.FAM_DRUG), K.CN.FAM_DRUG)
    return "blaHERA" not in cat["AXO"], cat


rng = np.random.default_rng(35)
ids = Xe.index.to_numpy()
nn = {k: nam.get(str(k), np.nan) for k in ids}
co_nam = [k for k in ids if not pd.isna(nn[k])]
thu_tu = sorted(co_nam, key=lambda k: (int(nn[k]), str(k)))

t_ngau = sum(int(thay(rng.choice(ids, size=NN, replace=False))[0]) for _ in range(LAN))
t_tg = 0
for _ in range(LAN):
    # lay cac bo gen cu nhat; trong cung mot nam thi lay ngau nhien
    mau = []
    for Y in sorted({int(nn[k]) for k in co_nam}):
        trong = [k for k in co_nam if int(nn[k]) == Y]
        rng.shuffle(trong)
        mau += trong
        if len(mau) >= NN:
            break
    t_tg += int(thay(mau[:NN])[0])
print(f"\no co mau {NN}, {LAN} lan boc:")
print(f"  mau ngau nhien    : thay {t_ngau}/{LAN} = {t_ngau/LAN:.2f}")
print(f"  mau theo thoi gian: thay {t_tg}/{LAN} = {t_tg/LAN:.2f}")
pd.DataFrame([dict(loai="ngau nhien", co_mau=NN, lan=LAN, thay=t_ngau, ti_le=t_ngau / LAN),
              dict(loai="theo thoi gian", co_mau=NN, lan=LAN, thay=t_tg, ti_le=t_tg / LAN)]
             ).to_csv(OUT / "fe_co_800.csv", index=False)

print("=" * 30, "cham du doan")
print(f"FE1 (tin 68): KHONG PHAI PHEP THU | khong serovar nao du {NN} bo gen")
print(f"FE2 (tin 55): {'DAT' if t_tg < t_ngau else 'TRUOT'} | theo thoi gian {t_tg/LAN:.2f} "
      f"so voi ngau nhien {t_ngau/LAN:.2f}")
print(f"FE3 (tin 60): KHONG PHAI PHEP THU | cung ly do FE1")
print(f"FE4 (tin 45): KHONG PHAI PHEP THU | cung ly do FE1, phan lam sau chay lai o co 200")
