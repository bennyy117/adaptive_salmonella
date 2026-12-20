"""Con so dem truoc ma deck 85 trich lai, va hieu chinh cua dem thu hai muoi lam.

  /c/Python313/python.exe code/gr1_era/part_doi_chieu_25.py > results/gr1_era_20261212/part_doi_chieu_25_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
db = pd.read_csv(ROOT / "results/gr1_era_20261209/db_blacarb_aug.csv")
print("doi chieu dot DB (dem thu hai muoi hai): blaCARB co o 46 bo gen cohort ngoai, khong bo nao duoc do AUG")
print(db.round(4).to_string(index=False))
ds = pd.read_csv(ROOT / "results/gr1_era_20261211/ds_co_bao.csv")
print("doi chieu dot DS (dem thu hai muoi tu), co trong cung cohort:")
print(ds.round(4).to_string(index=False))
dt = pd.read_csv(ROOT / "results/gr1_era_20261211/dt_sau_khi_loc.csv")
print("\ndoi chieu dot DT (dem thu hai muoi tu):\n" + dt.round(4).to_string(index=False))
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
n = d[d.night == 25.0]
g = n[n.outcome.isin(["dat", "truot"])].copy()
g["ok"] = (g.outcome == "dat").astype(int); g["p"] = g.confidence / 100
print(f"\ndem 25: {len(n)} du doan, {len(g)} phep thu that, {int((1 - g.ok).sum())} truot")
print(f"do tin trung binh {g.confidence.mean():.1f} phan tram, ti le dat {g.ok.mean():.4f}, "
      f"truot ky vong {(1 - g.p).sum():.1f}, Brier {((g.p - g.ok) ** 2).mean():.4f}")
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"\ndem 2 toi 25: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot, "
      f"do tin trung binh {ga.confidence.mean():.1f}, ti le dat {(ga.outcome == 'dat').mean():.4f}")
