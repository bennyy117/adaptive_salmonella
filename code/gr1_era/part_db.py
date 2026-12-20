"""Dot DB: dong blaCARB vao AUG, kiem ngoai mau o cohort ngoai (dem thu hai muoi hai, dieu treo so 20).

  /c/Python313/python.exe code/gr1_era/part_db.py > results/gr1_era_20261209/part_db_console.txt

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_DB.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
KHAC = ["blaCMY", "blaTEM", "blaCTX-M", "blaSHV", "blaOXA", "blaFOX", "blaHERA"]
Xe, Ye, sv = K.load_external()
lab = Ye["AUG"].dropna()
X = Xe.loc[lab.index]
y = (lab.to_numpy() > 0)
carb = X["blaCARB"].to_numpy() > 0
khac = (X[KHAC].to_numpy() > 0).any(axis=1)
nhom = np.where(carb, "a mang blaCARB", np.where(khac, "b beta lactamase khac", "c khong co ho nao"))
print(f"bo gen ngoai co nhan AUG: {len(lab)}, khang {int(y.sum())} ({y.mean():.4f})")
print(f"serovar co nhan AUG: {sv.loc[lab.index].value_counts().to_dict()}")

rows = []
for g in ("a mang blaCARB", "b beta lactamase khac", "c khong co ho nao"):
    m = nhom == g
    k = int(y[m].sum()); n = int(m.sum())
    lo, hi = K.wilson(k, n)
    rows.append(dict(nhom=g, n=n, R=k, ti_le=k / n if n else np.nan, lo=lo, hi=hi))
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "db_blacarb_aug.csv", index=False)
print("\n" + T.round(4).to_string(index=False))

ca = nhom == "a mang blaCARB"
cc = nhom == "c khong co ho nao"
na, ka = int(ca.sum()), int(y[ca].sum())
nc, kc = int(cc.sum()), int(y[cc].sum())
p_f = fisher_exact([[ka, na - ka], [kc, nc - kc]], alternative="greater")[1] if na and nc else np.nan
print(f"\nFisher mot phia (a) so (c): bang [[{ka},{na-ka}],[{kc},{nc-kc}]], p = {p_f:.4g}")
mot_minh = int((carb & ~khac).sum())
print(f"mang blaCARB mot minh (khong ho beta lactamase nao khac): {mot_minh}")
if na:
    print("serovar cua nhom (a):", sv.loc[lab.index][ca].value_counts().to_dict())
    print("ho khac di kem trong nhom (a):", {c: int((X.loc[ca, c].to_numpy() > 0).sum()) for c in KHAC if (X.loc[ca, c].to_numpy() > 0).any()})
# noi bo, de doi chieu (khong phai du doan): ti le khang AUG cua bo gen mang blaCARB o cohort noi bo
Xi, Yi, _, _ = K.load_internal()
li = Yi["AUG"].dropna(); Xi2 = Xi.loc[li.index]
ci = Xi2["blaCARB"].to_numpy() > 0
print(f"\n[doi chieu noi bo] co nhan AUG {len(li)}, mang blaCARB {int(ci.sum())}, trong do khang "
      f"{int((li.to_numpy()[ci] > 0).sum())}; nen chung {float((li.to_numpy()[~ci] > 0).mean()):.4f}")

print("\n" + "=" * 30, "cham du doan")
print(f"DB1 du doan: it nhat 5 bo gen ngoai co nhan AUG mang blaCARB -> {na} -> {'dat' if na >= 5 else 'TRUOT'}")
if na < 5:
    print("DB2, DB3: khong phai phep thu (luat rong chot truoc: nhom (a) duoi 5 bo gen)")
else:
    r = ka / na
    print(f"DB2 du doan: ti le khang AUG nhom (a) it nhat 0,50 -> {r:.4f} -> {'dat' if r >= 0.50 else 'TRUOT'}")
    print(f"DB3 du doan: Fisher mot phia p duoi 0,05 -> {p_f:.4g} -> {'dat' if p_f < 0.05 else 'TRUOT'}")
print(f"DB4 du doan: mang blaCARB mot minh duoi 5 -> {mot_minh} -> {'dat' if mot_minh < 5 else 'TRUOT'}")
