"""Hieu chinh cua rieng dem thu hai muoi ba, va vai con so co so deck 83 trich.

  /c/Python313/python.exe code/gr1_era/part_hieu_chinh_23.py > results/gr1_era_20261210/part_hieu_chinh_23_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.stdout.reconfigure(encoding="utf-8")
import cat as K  # noqa: E402

Xi, _, _, _ = K.load_internal()
Xe, _, sv = K.load_external()
print(f"co so: {Xi.shape[1]} ho gene, cohort noi bo {len(Xi)} bo gen, cohort ngoai {len(Xe)} bo gen, "
      f"{sv.nunique()} serovar")
print(f"danh muc goc co {sum(len(v) for v in K.CN.FAM_DRUG.values())} cap ho gene nhan thuoc")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
n = d[d.night == 23.0]
g = n[n.outcome.isin(["dat", "truot"])].copy()
g["ok"] = (g.outcome == "dat").astype(int); g["p"] = g.confidence / 100
print(f"\ndem 23: {len(n)} du doan, {len(g)} phep thu that, {int((1 - g.ok).sum())} truot")
print(f"do tin trung binh {g.confidence.mean():.1f} phan tram, ti le dat {g.ok.mean():.4f}, "
      f"truot ky vong {(1 - g.p).sum():.1f}, Brier {((g.p - g.ok) ** 2).mean():.4f}")
print("\ntheo dot:\n" + g.groupby("round").agg(du_doan=("ok", "size"), dat=("ok", "sum"),
                                              tin_tb=("confidence", "mean")).to_string())
a = d[d.night >= 2]
ga = a[a.outcome.isin(["dat", "truot"])]
print(f"\ndem 2 toi 23: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot, "
      f"do tin trung binh {ga.confidence.mean():.1f}, ti le dat {(ga.outcome == 'dat').mean():.4f}")
