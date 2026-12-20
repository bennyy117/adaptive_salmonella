"""Hieu chinh dem thu ba muoi hai, cho deck 92 truy nguoc duoc."""
import sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
q = d[d.night == 32.0]
g = q[q.outcome.isin(["dat", "truot"])].copy()
g["ok"] = (g.outcome == "dat").astype(int); g["p"] = g.confidence / 100
print(f"dem 32: {len(q)} du doan, {len(g)} phep thu that, {int((1 - g.ok).sum())} truot")
print(f"  do tin trung binh {g.confidence.mean():.1f}, ti le dat {g.ok.mean():.4f}, "
      f"truot ky vong {(1 - g.p).sum():.1f}, Brier {((g.p - g.ok) ** 2).mean():.4f}")
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"dem 2 toi 32: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot, "
      f"do tin trung binh {ga.confidence.mean():.1f}, ti le dat {(ga.outcome == 'dat').mean():.4f}")
F = pd.read_csv(ROOT / "results/gr1_era_20261219/fb_ca_quy_trinh.csv")
print("\nFB, ba danh muc tren cung tap o ngoai:")
print(F.round(4).to_string(index=False))
print(f"\nmuc tot hon neu duoc soat tren chinh quan the se ap dung: "
      f"{1 - 56/79:.4f} (56 so voi 79 o sai con lai)")

print("\ndieu treo so 37 cua results/DEM_20261208_VI.md la cau hoi cua dem nay:")
print('  "Thu hep danh muc de bo (AXO, blaHERA) co dang khong"')
print("  tra loi: dang o cohort ngoai (23 o, khong ton o bo sot nao), nhung KHONG chuyen duoc,")
print("  nen khong vao duoc ban giao. Dieu treo 37 dong voi cau tra loi khong.")
