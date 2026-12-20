"""Hieu chinh dem thu hai muoi tam, cho deck 88 truy nguoc duoc."""
import sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
q = d[d.night == 28.0]
g = q[q.outcome.isin(["dat", "truot"])].copy()
g["ok"] = (g.outcome == "dat").astype(int); g["p"] = g.confidence / 100
print(f"dem 28: {len(q)} du doan, {len(g)} phep thu that, {int((1 - g.ok).sum())} truot, "
      f"{int((q.outcome == 'khong phai phep thu').sum())} khong phai phep thu")
print(f"  do tin trung binh {g.confidence.mean():.1f}, ti le dat {g.ok.mean():.4f}, "
      f"truot ky vong {(1 - g.p).sum():.1f}, Brier {((g.p - g.ok) ** 2).mean():.4f}")
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"dem 2 toi 28: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot, "
      f"do tin trung binh {ga.confidence.mean():.1f}, ti le dat {(ga.outcome == 'dat').mean():.4f}")

print()
ld = pd.read_csv(ROOT / "results/gr1_era_20261215/ei_luoi_day.csv")
n = int(ld.cap_lech.sum())
print(f"hieu chinh noi bo: {n} cap, ti le ke nhau luoi co nhan "
      f"{(ld.ke_luoi_co_nhan * ld.cap_lech).sum() / n:.4f}, luoi day "
      f"{(ld.ke_luoi_day * ld.cap_lech).sum() / n:.4f}, so thuoc trung vi duoi 2: "
      f"{int((ld.tv_luoi_co_nhan < 2).sum())} va {int((ld.tv_luoi_day < 2).sum())}")
le = pd.read_csv(ROOT / "results/gr1_era_20261215/el_luoi_day.csv")
m = int(le.cap_lech.sum())
print(f"hieu chinh ngoai : {m} cap, ti le ke nhau luoi co nhan "
      f"{(le.ke_luoi_co_nhan * le.cap_lech).sum() / m:.4f}, luoi day "
      f"{(le.ke_luoi_day * le.cap_lech).sum() / m:.4f}")
