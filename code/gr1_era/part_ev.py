"""Dot EV: vi sao phep hau kiem sinh doi khong bat duoc o bao nham (dem thu ba muoi mot).

  /c/Python313/python.exe code/gr1_era/part_ev.py > results/gr1_era_20261218/part_ev_console.txt

Moi dinh nghia chep tu results/gr1_era_20261218/PREREGISTRATION_EV.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261218"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, _, _, _ = N.nap()
ids_co_nam = [k for k in Xe.index if not pd.isna(nam.get(str(k), np.nan))]
nams = N.nam_co_o(ALS, nam, Xe, Ye)   # nam CO o, dung nhu ban chot truoc
rows = []
for d in K.PRIMARY:
    if d not in Ye.columns:
        continue
    y = Ye[d].dropna()
    kho = {}
    for k in y.index:
        sk = str(k)
        if pd.isna(nam.get(sk, np.nan)) or not ALS.get(sk, ""):
            continue
        kho.setdefault((SV.get(sk, ""), ALS[sk]), []).append((int(nam[sk]), float(y[k]) > 0))
    ids = [k for k in y.index if not pd.isna(nam.get(str(k), np.nan))
           and int(nam[str(k)]) > nams[0] and ALS.get(str(k), "")]
    if not ids:
        continue
    lu = K.rule_pred(Xe.loc[ids], cat_noi, d)
    for i, k in enumerate(ids):
        sk = str(k); Y = int(nam[sk]); yv = float(y[k]) > 0
        truoc = [v for n_, v in kho.get((SV.get(sk, ""), ALS[sk]), []) if n_ < Y]
        if not truoc:
            tt = "nhom rong"
        elif all(v == yv for v in truoc):
            tt = "nhom nhat quan"
        else:
            tt = "nhom co nhan khac"
        rows.append(dict(bo_gen=sk, thuoc=d, serovar=SV.get(sk, ""), nhan_khang=yv, luat_khang=bool(lu[i]),
                         trang_thai=tt, co_nhom=len(truoc)))
D = pd.DataFrame(rows)
D.to_csv(OUT / "ev_trang_thai_nhom.csv", index=False)
BN = D[(~D.nhan_khang) & D.luat_khang]
BS = D[D.nhan_khang & ~D.luat_khang]
print(f"o bao nham {len(BN)} | o bo sot {len(BS)} | tong o {len(D)}")
T = pd.DataFrame({
    "o bao nham": BN.trang_thai.value_counts(normalize=True),
    "o bo sot": BS.trang_thai.value_counts(normalize=True),
    "moi o": D.trang_thai.value_counts(normalize=True),
}).fillna(0)
print("\nphan bo trang thai nhom sinh doi trong kho:")
print(T.round(4).to_string())
dem = pd.DataFrame({
    "o bao nham": BN.trang_thai.value_counts(),
    "o bo sot": BS.trang_thai.value_counts(),
}).fillna(0).astype(int)
dem.to_csv(OUT / "ev_phan_bo.csv")
print(dem.to_string())
nq_bn = float(T.loc["nhom nhat quan", "o bao nham"]) if "nhom nhat quan" in T.index else 0.0
nq_bs = float(T.loc["nhom nhat quan", "o bo sot"]) if "nhom nhat quan" in T.index else 0.0
rong_bn = float(T.loc["nhom rong", "o bao nham"]) if "nhom rong" in T.index else 0.0
rong_bs = float(T.loc["nhom rong", "o bo sot"]) if "nhom rong" in T.index else 0.0
nq = BN[BN.trang_thai == "nhom nhat quan"]
lon = float((nq.co_nhom >= 3).mean()) if len(nq) else float("nan")
print(f"\ntrong o bao nham co nhom nhat quan ({len(nq)} o): {lon:.4f} co nhom tu ba thanh vien tro len, "
      f"trung vi co nhom {nq.co_nhom.median():.0f}")

print("=" * 30, "cham du doan")
P = [("EV1", nq_bn > nq_bs, f"nhom nhat quan: bao nham {nq_bn:.4f} so voi bo sot {nq_bs:.4f}", 75),
     ("EV2", nq_bn > 0.5, f"{nq_bn:.4f} o bao nham co nhom nhat quan, can tren 0,50", 60),
     ("EV3", rong_bn < rong_bs, f"nhom rong: bao nham {rong_bn:.4f} so voi bo sot {rong_bs:.4f}", 55),
     ("EV4", lon > 0.80, f"{lon:.4f} co nhom tu ba thanh vien, can tren 0,80", 50)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
