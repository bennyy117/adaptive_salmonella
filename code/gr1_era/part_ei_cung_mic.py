"""Phan lam sau cua dot EI: co bo gen nao cung MIC ma khac nhan khong, va vi sao.

  /c/Python313/python.exe code/gr1_era/part_ei_cung_mic.py > results/gr1_era_20261215/part_ei_cung_mic_console.txt

Phan nay KHONG nam trong ban chot truoc. Dot EI thay 14 cap sinh doi FIS cung MIC ma khac nhan,
nen phan nay di tim xem chuyen ay rong den dau va co phai do vach doi theo nam khong.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261215"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
pd.set_option("display.width", 250)
s, _, _ = C.load()
Xi, Yi, _, _ = K.load_internal()

print("=" * 30, "cung mot gia tri MIC ma hai nhan khac nhau")
rows = []
for d in K.PRIMARY:
    y = Yi[d].dropna()
    mic = s[f"{d}_mic"]
    df = pd.DataFrame({"mic": [mic.get(k, np.nan) for k in y.index],
                       "khang": (y.to_numpy() > 0), "nam": [s.year[k] for k in y.index]}, index=y.index).dropna(subset=["mic"])
    g = df.groupby("mic").khang.agg(["sum", "count"])
    g["lech"] = (g["sum"] > 0) & (g["sum"] < g["count"])
    for v, r in g[g.lech].iterrows():
        q = df[df.mic == v]
        nam_r = sorted(q[q.khang].nam.unique()); nam_s = sorted(q[~q.khang].nam.unique())
        rows.append(dict(thuoc=d, mic=v, so_bo_gen=int(r["count"]), so_khang=int(r["sum"]),
                         nam_khang="/".join(map(str, nam_r)), nam_khong="/".join(map(str, nam_s)),
                         tach_duoc_theo_nam=not (set(nam_r) & set(nam_s))))
T = pd.DataFrame(rows)
if len(T):
    T.to_csv(OUT / "ei_cung_mic_khac_nhan.csv", index=False)
    print(T.to_string(index=False))
    print(f"\nso (thuoc, gia tri MIC) co ca hai nhan: {len(T)} | tach duoc hoan toan theo nam: "
          f"{int(T.tach_duoc_theo_nam.sum())}")
else:
    print("khong co gia tri MIC nao mang ca hai nhan")

print("=" * 30, "vach nam o dau trong tung nam")
for d in K.PRIMARY:
    y = Yi[d].dropna(); mic = s[f"{d}_mic"]
    out = []
    for nam in sorted(s.year.unique()):
        ids = [k for k in y.index if s.year[k] == nam and not np.isnan(mic.get(k, np.nan))]
        kr = [float(mic[k]) for k in ids if float(y[k]) > 0]
        out.append(f"{nam}:{min(kr):g}" if kr else f"{nam}:khong")
    print(f"  {d}: " + " ".join(out))

print("=" * 30, "tong so gia tri MIC tren bay luoi")
tong = 0
for d in K.PRIMARY:
    y = Yi[d].dropna(); mic = s[f"{d}_mic"]
    luoi = sorted({float(mic[k]) for k in y.index if not np.isnan(mic.get(k, np.nan))})
    tong += len(luoi)
    print(f"  {d}: {len(luoi)} gia tri ({'/'.join(f'{v:g}' for v in luoi)})")
print(f"tong: {tong} gia tri MIC tren bay luoi, trong do 1 gia tri mang ca hai nhan")
