"""Dot DK, phan lam sau thu hai: vi sao tet cong aac dan ap floR (dem thu hai muoi ba).

Khong co du doan chot truoc.

  /c/Python313/python.exe code/gr1_era/part_dk_to_hop.py > results/gr1_era_20261210/part_dk_to_hop_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261210"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
Xe, Ye, sv = K.load_external()
lab = Ye["CHL"].dropna()
X = Xe.loc[lab.index].to_numpy() > 0
y = lab.to_numpy() > 0
s = sv.loc[lab.index].to_numpy()
HO = list(Xe.columns)
fl = X[:, HO.index("floR")]; te = X[:, HO.index("tet")]; ac = X[:, HO.index("aac")]
tr = s != "Infantis"
rows = []
for ten, m in (("bay serovar huan luyen", tr), ("Infantis", ~tr)):
    for nhom, mm in (("tet cong aac, ke ca co floR", m & te & ac),
                     ("floR cong tet cong aac", m & fl & te & ac),
                     ("floR khong du ca tet lan aac", m & fl & ~(te & ac)),
                     ("tet cong aac khong floR", m & te & ac & ~fl)):
        rows.append(dict(nhom_bo_gen=nhom, tap=ten, n=int(mm.sum()), khang=int(y[mm].sum()),
                         ti_le=float(y[mm].mean()) if mm.sum() else np.nan))
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "dk_to_hop_floR.csv", index=False)
pd.set_option("display.width", 200)
print(T.round(3).to_string(index=False))
print("\n=> doc: mo hinh hoc duoc 'tet cong aac thi nhay CHL' tu 147 bo gen khong mang floR, va chi co ba bo gen")
print("   huan luyen mang ca floR lan tet lan aac de day lai. Infantis chinh la o hiem ay (32 bo gen, 29 khang).")
