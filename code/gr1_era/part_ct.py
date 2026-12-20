"""Dot CT: GCN hoi quy cua GR1, huan luyen lau hon (dem thu hai muoi mot).

  /c/Python313/python.exe code/gr1_era/part_ct.py > results/gr1_era_20261208/part_ct_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CT.md. Doc ct_long_reg/ (train_long.py --task regression), so voi
ket qua da cong bo (results/gr1_gcn/regression_*) va bo doan hai muc cua dot CR (cr_hoi_quy.csv).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
CT = OUT / "ct_long_reg"
sys.stdout.reconfigure(encoding="utf-8")
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
CR = pd.read_csv(OUT / "cr_hoi_quy.csv").set_index("thuoc")
rows = []
for d in GD:
    mp = CT / f"{d}_metrics.json"
    if not mp.exists():
        print("chua xong", d); continue
    M = json.loads(mp.read_text())
    goc = json.loads((ROOT / f"results/gr1_gcn/regression_{d}_metrics.json").read_text())
    rows.append(dict(thuoc=d, epoch_chay=M["epochs_run"], ck_200=M["200"]["best_epoch"], ck_dai=M["dai"]["best_epoch"],
                     r2_goc=goc["r2"], r2_200=M["200"]["r2"], r2_dai=M["dai"]["r2"],
                     rmse_goc=goc["rmse"], rmse_dai=M["dai"]["rmse"], rmse_bang_tra=float(CR.at[d, "rmse_luat"])))
if not rows:
    sys.exit("chua thuoc nao xong")
R = pd.DataFrame(rows).set_index("thuoc")
R.round(4).to_csv(OUT / "ct_hoi_quy_lau_hon.csv")
pd.set_option("display.width", 200)
print(R.round(4).to_string())
lech = (R.r2_200 - R.r2_goc).abs()
print("\nkiem lap lai (khong phai du doan): R binh phuong o checkpoint 200 epoch dau trong vong 0,01 cua ket qua goc ->",
      lech.round(4).to_dict(), "->", "dat" if (lech <= 0.01).all() else "KHONG")
if len(R) == 5:
    print(f"trung binh R binh phuong: goc {R.r2_goc.mean():.4f} | chay dai {R.r2_dai.mean():.4f}")
    print("\n" + "=" * 30, "cham du doan")
    n1 = int((R.ck_dai > 200).sum())
    print(f"CT1 du doan: it nhat 3 tren 5 thuoc co checkpoint sau epoch 200 -> {n1}/5 -> {'dat' if n1 >= 3 else 'TRUOT'}")
    dm = R.r2_dai.mean() - R.r2_goc.mean()
    print(f"CT2 du doan: R binh phuong trung binh tang it nhat 0,10 -> {dm:+.4f} -> {'dat' if dm >= 0.10 else 'TRUOT'}")
    n3 = int((R.rmse_bang_tra < R.rmse_dai).sum())
    print(f"CT3 du doan: bo doan hai muc van RMSE thap hon o ca nam thuoc -> {n3}/5 -> {'dat' if n3 == 5 else 'TRUOT'}")
