"""Con so cac dem truoc ma deck 84 trich lai, va hieu chinh cua dem thu hai muoi tu.

In lai tu chinh tep ket qua cua cac dem ay, de phep soat so cua deck 84 tra duoc nguon.

  /c/Python313/python.exe code/gr1_era/part_doi_chieu_24.py > results/gr1_era_20261211/part_doi_chieu_24_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")

print("doi chieu dem truoc:")
print("  dot AZ (dem thu tam): san lech nhan tu 131 cap BioSample = 0.0033")
dm = pd.read_csv(ROOT / "results/gr1_era_20261210/dm_nhom_luat_am.csv")
du = dm[dm.R_ngoai >= 10]
w = du.R_ngoai / du.R_ngoai.sum()
print("  dot DM (dem thu hai muoi ba), muc 30 ho gene, nhom luat am:")
print("   " + du[["thuoc", "R_ngoai", "auc_ngoai", "bat_duoc"]].round(3).to_string(index=False).replace("\n", "\n   "))
print(f"    gop: dien tich ROC {float((du.auc_ngoai * w).sum()):.4f}, bat duoc {int(du.bat_duoc.sum())} tren {int(du.R_ngoai.sum())}")
cx = pd.read_csv(ROOT / "results/gr1_era_20261209/cx_ho_gene_ket_qua.csv")
m = cx[cx.mo_hinh.str.startswith("CX hat")].groupby("mo_hinh").auc.mean()
print("  dot CX (dem thu hai muoi hai), GCN nut ho gene, trung binh nam thuoc theo hat:")
print("   ", {k: round(v, 4) for k, v in m.items()}, "| bien do", round(float(m.max() - m.min()), 4))
db = pd.read_csv(ROOT / "results/gr1_era_20261209/db_blacarb_aug.csv")
print("  dot DB (dem thu hai muoi hai): blaCARB co o 46 bo gen cohort ngoai, khong bo nao duoc do AUG")
print(f"    nhom co nhan AUG: " + str({r.nhom: int(r.n) for r in db.itertuples()}))

d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
n = d[d.night == 24.0]
g = n[n.outcome.isin(["dat", "truot"])].copy()
g["ok"] = (g.outcome == "dat").astype(int); g["p"] = g.confidence / 100
print(f"\ndem 24: {len(n)} du doan, {len(g)} phep thu that, {int((1 - g.ok).sum())} truot")
print(f"do tin trung binh {g.confidence.mean():.1f} phan tram, ti le dat {g.ok.mean():.4f}, "
      f"truot ky vong {(1 - g.p).sum():.1f}, Brier {((g.p - g.ok) ** 2).mean():.4f}")
print("\ntheo dot:\n" + g.groupby("round").agg(du_doan=("ok", "size"), dat=("ok", "sum")).to_string())
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"\ndem 2 toi 24: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot, "
      f"do tin trung binh {ga.confidence.mean():.1f}, ti le dat {(ga.outcome == 'dat').mean():.4f}")
