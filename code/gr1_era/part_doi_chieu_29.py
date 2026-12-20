"""Hieu chinh dem thu hai muoi chin, cho deck 89 truy nguoc duoc."""
import sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
q = d[d.night == 29.0]
g = q[q.outcome.isin(["dat", "truot"])].copy()
g["ok"] = (g.outcome == "dat").astype(int); g["p"] = g.confidence / 100
print(f"dem 29: {len(q)} du doan, {len(g)} phep thu that, {int((1 - g.ok).sum())} truot, "
      f"{int((q.outcome == 'khong_phai_phep_thu').sum())} khong phai phep thu")
print(f"  do tin trung binh {g.confidence.mean():.1f}, ti le dat {g.ok.mean():.4f}, "
      f"truot ky vong {(1 - g.p).sum():.1f}, Brier {((g.p - g.ok) ** 2).mean():.4f}")
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"dem 2 toi 29: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot, "
      f"do tin trung binh {ga.confidence.mean():.1f}, ti le dat {(ga.outcome == 'dat').mean():.4f}")
print(f"  tong du doan da cham {len(a)}, trong do {int((a.outcome == 'khong_phai_phep_thu').sum())} khong phai phep thu")
eo = pd.read_csv(ROOT / "results/gr1_era_20261216/eo_dai_trung_gian.csv")
co = eo[eo.o_trung_gian > 0]
print(f"\nEO, bon thuoc co o trung gian: {int(co.cap.sum())} cap, {int(co.cap_lech.sum())} cap lech ba lop, "
      f"{int(co.cap_co_trung_gian.sum())} cap co trung gian")
kc = pd.read_csv(ROOT / "results/gr1_era_20261216/eo_khoang_cach.csv")
k2 = kc[kc.cap_lech_co_tg > 0]
print(f"phan lam sau EO: {int(k2.cap_lech_co_tg.sum())} cap lech co trung gian, ti le ke nhau "
      f"{(k2.ke_co_tg * k2.cap_lech_co_tg).sum() / k2.cap_lech_co_tg.sum():.4f}")
