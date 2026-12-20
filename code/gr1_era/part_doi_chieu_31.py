"""Hieu chinh dem thu ba muoi mot, cho deck 91 truy nguoc duoc."""
import sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
q = d[d.night == 31.0]
g = q[q.outcome.isin(["dat", "truot"])].copy()
g["ok"] = (g.outcome == "dat").astype(int); g["p"] = g.confidence / 100
print(f"dem 31: {len(q)} du doan, {len(g)} phep thu that, {int((1 - g.ok).sum())} truot, "
      f"{int((q.outcome == 'khong_phai_phep_thu').sum())} khong phai phep thu")
print(f"  do tin trung binh {g.confidence.mean():.1f}, ti le dat {g.ok.mean():.4f}, "
      f"truot ky vong {(1 - g.p).sum():.1f}, Brier {((g.p - g.ok) ** 2).mean():.4f}")
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"dem 2 toi 31: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot, "
      f"do tin trung binh {ga.confidence.mean():.1f}, ti le dat {(ga.outcome == 'dat').mean():.4f}")
x = d[d.night.notna()].groupby("night").apply(
    lambda s: int((s.outcome == "truot").sum()), include_groups=False)
print(f"  dem sai nhieu nhat: dem {int(x.idxmax())} voi {int(x.max())} du doan sai")
EV = pd.read_csv(ROOT / "results/gr1_era_20261218/ev_phan_bo.csv", index_col=0)
print("\nEV, so o theo trang thai nhom:")
print(EV.to_string())

g2 = d[d.outcome.isin(["dat", "truot"]) & d.night.notna()]
r = g2.groupby("night").apply(
    lambda s: pd.Series({"n": len(s), "sai": (s.outcome == "truot").sum(),
                         "ti_le_dat": (s.outcome == "dat").mean()}), include_groups=False)
print("\nbon dem co ti le dat thap nhat:")
print(r.sort_values("ti_le_dat").head(4).round(4).to_string())

EVs = pd.read_csv(ROOT / "results/gr1_era_20261218/ev_trang_thai_nhom.csv")
tt = EVs.trang_thai.value_counts(normalize=True)
print("\nEV, phan bo trang thai tren MOI o duoc cham:")
for k, v in tt.items():
    print(f"  {k}: {v:.4f}")
EU = pd.read_csv(ROOT / "results/gr1_era_20261218/eu_theo_serovar.csv")
du = EU[EU.bao_nham >= 5]
print(f"\nEU, ti le bao nham: cao nhat {du.ti_le.max():.4f}, thap nhat {du.ti_le.min():.4f}, "
      f"ti so {du.ti_le.max()/du.ti_le.min():.2f} lan")
