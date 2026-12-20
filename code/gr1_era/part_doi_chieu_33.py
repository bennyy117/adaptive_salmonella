"""Hieu chinh dem thu ba muoi ba, cho deck 93 truy nguoc duoc."""
import sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
q = d[d.night == 33.0]
g = q[q.outcome.isin(["dat", "truot"])].copy()
g["ok"] = (g.outcome == "dat").astype(int); g["p"] = g.confidence / 100
print(f"dem 33: {len(q)} du doan, {len(g)} phep thu that, {int((1 - g.ok).sum())} truot, "
      f"{int((q.outcome == 'khong_phai_phep_thu').sum())} khong phai phep thu")
print(f"  do tin trung binh {g.confidence.mean():.1f}, ti le dat {g.ok.mean():.4f}, "
      f"truot ky vong {(1 - g.p).sum():.1f}, Brier {((g.p - g.ok) ** 2).mean():.4f}")
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"dem 2 toi 33: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot, "
      f"do tin trung binh {ga.confidence.mean():.1f}, ti le dat {(ga.outcome == 'dat').mean():.4f}")
print(f"  tong du doan da cham {len(a)}, khong phai phep thu {int((a.outcome == 'khong_phai_phep_thu').sum())}")
C = pd.read_csv(ROOT / "results/gr1_era_20261220/fd_muoi_phep_chia.csv")
print(f"\nmuoi phep chia: {int((C.don_trong_A >= 10).sum())} phep co tu 10 bo gen don trong kho, "
      f"{int(C.bo_blaHERA.sum())} phep bo duoc blaHERA")
print(f"  trung vi o sai: chuan {C.chuan.median():.1f}, sau khi soat {C.sau_khi_soat.median():.1f}")
F = pd.read_csv(ROOT / "results/gr1_era_20261220/ff_soat_duoc.csv")
print(f"\nFF: {int(F.soat_duoc.sum())} tren {len(F)} cap soat duoc, trung vi dem don {F.dem_don.median():.1f}, "
      f"co mau can tu {F[F.soat_duoc].co_mau_can.min():.0f} toi {F[F.soat_duoc].co_mau_can.max():.0f}, "
      f"trung vi {F[F.soat_duoc].co_mau_can.median():.0f}")
