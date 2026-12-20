"""Hieu chinh cua rieng dem thu hai muoi hai, tu results/du_doan_tat_ca.csv.

  /c/Python313/python.exe code/gr1_era/part_hieu_chinh_22.py > results/gr1_era_20261209/part_hieu_chinh_22_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
n22 = d[d.night == 22.0]
g = n22[n22.outcome.isin(["dat", "truot"])].copy()
g["ok"] = (g.outcome == "dat").astype(int); g["p"] = g.confidence / 100
print(f"dem 22: {len(n22)} du doan, {int((n22.outcome == 'khong_phai_phep_thu').sum())} khong phai phep thu, "
      f"{len(g)} phep thu that, {int((1 - g.ok).sum())} truot")
print(f"do tin trung binh {g.confidence.mean():.1f} phan tram, ti le dat {g.ok.mean():.4f}, "
      f"truot ky vong {(1 - g.p).sum():.1f}, Brier {((g.p - g.ok) ** 2).mean():.4f}")
print("\ntheo dot:\n" + g.groupby("round").agg(du_doan=("ok", "size"), dat=("ok", "sum"),
                                              tin_tb=("confidence", "mean")).to_string())
a = d[d.night >= 2]
ga = a[a.outcome.isin(["dat", "truot"])]
print(f"\ndem 2 toi 22: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot, "
      f"do tin trung binh {ga.confidence.mean():.1f}, ti le dat {(ga.outcome == 'dat').mean():.4f}")
