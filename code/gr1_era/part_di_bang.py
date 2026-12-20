"""Dot DI, phan lam sau: vi sao CHL o Infantis hong, trong khi AMP thi chua duoc (dem thu hai muoi hai).

Khong co du doan chot truoc.

  /c/Python313/python.exe code/gr1_era/part_di_bang.py > results/gr1_era_20261209/part_di_bang_console.txt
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
Xe, Ye, sv = K.load_external()
lab = Ye["CHL"].dropna()
X = Xe.loc[lab.index]; y = lab.to_numpy() > 0; s = sv.loc[lab.index]
fl = X["floR"].to_numpy() > 0
inf = (s == "Infantis").to_numpy()
print(f"CHL, ca khang: Infantis {int((inf & y).sum())}, serovar khac {int((~inf & y).sum())}")
print(f"ca khang mang floR: Infantis {int((inf & y & fl).sum())} tren {int((inf & y).sum())}, "
      f"khac {int((~inf & y & fl).sum())} tren {int((~inf & y).sum())}")
a = (X[inf & fl].to_numpy() > 0).mean(axis=0); b = (X[~inf & fl].to_numpy() > 0).mean(axis=0)
D = pd.DataFrame({"Infantis": a, "bay serovar kia": b}, index=X.columns)
D["lech"] = D.Infantis - D["bay serovar kia"]
D = D[(D.Infantis > 0.2) | (D["bay serovar kia"] > 0.2)].sort_values("lech")
D.round(3).to_csv(OUT / "di_bang_floR.csv")
pd.set_option("display.width", 200)
print("\nho di kem floR, ti le trong nhom mang floR:\n" + D.round(3).to_string())
print("\n=> bay serovar huan luyen co floR gan nhu luon di cung blaCMY (0,867); o Infantis chi 0,378, con aac va aadA")
print("   thi nguoc lai. Mo hinh hoc ca bang gene chu khong hoc tung gene, nen no truot o bang la; bang tra doc tung")
print("   gene nen khong dinh chuyen ay.")
