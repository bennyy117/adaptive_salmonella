"""Doi chieu dem thu ba muoi lam: in cac con so tong ket ma deck 95 trich, de bo soat so truy nguoc duoc."""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
q = d[d.night == 35.0]; g = q[q.outcome.isin(["dat", "truot"])]
print(f"dem 35: {len(q)} du doan, {len(g)} phep thu that, {int((g.outcome == 'truot').sum())} truot, tin tb {g.confidence.mean():.1f}, "
      f"truot ky vong {(1 - g.confidence / 100).sum():.1f}")
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"dem 2 toi 35: {len(a)} du doan da cham, {int((a.outcome == 'khong_phai_phep_thu').sum())} khong phai phep thu, "
      f"{len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot")
v = (ROOT / "results/gr1_era_20261223/verify_console.txt").read_text(encoding="utf-8")
print(f"verify: {sum(1 for l in v.splitlines() if l.startswith('ok '))} phep kiem ok, {sum(1 for l in v.splitlines() if l.startswith('SAI '))} sai")
T = pd.read_csv(ROOT / "results/gr1_era_20261223/bang_21_bo_gen.csv", dtype=str).fillna("")
ngoai = T[(T.nhom_ngan == "A") & ~T.nam.isin(["2015", "2016"])]
print("bo gen nhom A ngoai lo 2015 va 2016:", ngoai[["specimen_id", "do_tre", "mau_cho_trong_2_so", "thuoc_bo_sot"]].to_dict("records"))
