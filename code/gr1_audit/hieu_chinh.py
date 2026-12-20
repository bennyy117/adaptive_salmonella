"""Hieu chinh do tin cua chinh em qua moi dem (08/12/2026, dem thu hai muoi), tu bang results/du_doan_tat_ca.csv.

  /c/Python313/python.exe code/gr1_audit/hieu_chinh.py > results/gr1_audit_20261208/hieu_chinh_console.txt

Bang du doan do mot agent lap o dem thu hai muoi (doc moi tep chot truoc va moi tep tom tat), em kiem lai phep tinh va mot mau
dong, roi cap nhat cac dot cham sau. Chi tinh phep thu that (dat hoac truot) co do tin bang so.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
print("so dong theo ket qua:", d.outcome.value_counts().to_dict(), "| tong", len(d))
for nm, q in (("dem 2 tro di", d[d.night >= 2]), ("dem 1", d[d.night == 1]), ("truoc nhat ky (E toi H)", d[d.night.isna()])):
    print(f"{nm}: da cham {int((q.outcome != 'chua_cham').sum())}, khong phai phep thu {int((q.outcome == 'khong_phai_phep_thu').sum())}, "
          f"phep thu that {int(q.outcome.isin(['dat', 'truot']).sum())}, truot {int((q.outcome == 'truot').sum())}")
g = d[d.outcome.isin(["dat", "truot"]) & d.confidence.notna()].copy()
g["ok"] = (g.outcome == "dat").astype(int); g["p"] = g.confidence / 100
g["dai"] = pd.cut(g.confidence, [0, 50, 60, 70, 80, 90, 101], right=False, labels=["duoi 50", "50 toi 59", "60 toi 69", "70 toi 79", "80 toi 89", "90 tro len"])
T = g.groupby("dai", observed=False).agg(n=("ok", "size"), dat=("ok", "sum"), tin_tb=("confidence", "mean"))
T["ti_le_dat"] = T.dat / T.n
print("\nphep thu that co do tin bang so, theo dai:\n" + T.round(3).to_string())
print(f"\ntong: {len(g)} phep thu, tin trung binh {g.confidence.mean():.1f}, ti le dat {g.ok.mean():.4f}, "
      f"truot ky vong {(1 - g.p).sum():.1f}, truot thuc {int((1 - g.ok).sum())}, Brier {((g.p - g.ok) ** 2).mean():.4f}")
g["giai_doan"] = np.where(g.night <= 16, "dem 2 toi 16", "dem 17 tro di")
S = g.groupby("giai_doan").agg(n=("ok", "size"), tin_tb=("p", "mean"), ti_le_dat=("ok", "mean"))
S["truot_ky_vong"] = g.groupby("giai_doan").apply(lambda q: (1 - q.p).sum(), include_groups=False)
S["truot_thuc"] = g.groupby("giai_doan").apply(lambda q: int((1 - q.ok).sum()), include_groups=False)
S["brier"] = g.groupby("giai_doan").apply(lambda q: ((q.p - q.ok) ** 2).mean(), include_groups=False)
print("\ntheo giai doan:\n" + S.round(4).to_string())
