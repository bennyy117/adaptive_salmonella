"""Hieu chinh dem thu hai muoi sau va con so dem truoc ma deck 86 trich."""
import sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
db = pd.read_csv(ROOT / "results/gr1_era_20261209/db_blacarb_aug.csv")
print("doi chieu dot DB: blaCARB co o 46 bo gen cohort ngoai, khong bo nao duoc do AUG")
print(db.round(4).to_string(index=False))
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
for n in (26.0, 27.0):
    q = d[d.night == n]
    g = q[q.outcome.isin(["dat", "truot"])].copy()
    g["ok"] = (g.outcome == "dat").astype(int); g["p"] = g.confidence / 100
    print(f"\ndem {int(n)}: {len(q)} du doan, {len(g)} phep thu that, {int((1 - g.ok).sum())} truot; "
          f"do tin trung binh {g.confidence.mean():.1f}, ti le dat {g.ok.mean():.4f}, "
          f"truot ky vong {(1 - g.p).sum():.1f}, Brier {((g.p - g.ok) ** 2).mean():.4f}")
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"\ndem 2 toi 27: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot, "
      f"do tin trung binh {ga.confidence.mean():.1f}, ti le dat {(ga.outcome == 'dat').mean():.4f}")
ee = pd.read_csv(ROOT / "results/gr1_era_20261214/ee_co_chuyen_tiep.csv")
k = ee[(~ee.chi_bo_gen_mang_allele) & (ee.nam >= 2020)]
print(f"\ndot EE, gop ba nam 2020 toi 2022: {int(k.o.sum())} o, {int(k.o_bat.sum())} o bi bat "
      f"({k.o_bat.sum()/k.o.sum():.4f}), {int(k.bo_sot.sum())} ca bo sot")
