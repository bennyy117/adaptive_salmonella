"""Dot DC: bien do cua phep chia, nam phep chia moi so voi phep chia da cong bo (dem thu hai muoi hai).

  /c/Python313/python.exe code/gr1_era/part_dc.py > results/gr1_era_20261209/part_dc_console.txt

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_DC.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
HAT = [2026090, 2026091, 2026092, 2026093, 2026094]
NGUON = {"da cong bo": OUT / "cx_ho_gene"} | {f"chia {h}": OUT / f"dc_chia_{h}" for h in HAT}

rows = []
for nm, p in NGUON.items():
    for d in GD:
        f = p / f"{d}_test_predictions.csv"
        if not f.exists():
            print("thieu", nm, d); continue
        g = pd.read_csv(f, dtype={"genome_id": str})
        rows.append(dict(chia=nm, thuoc=d, auc=roc_auc_score(g.y.to_numpy().astype(int), g.probability.to_numpy())))
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "dc_bien_do_chia.csv", index=False)
pd.set_option("display.width", 220)
P = T.pivot_table(index="thuoc", columns="chia", values="auc")
P = P[["da cong bo"] + [f"chia {h}" for h in HAT]]
print(P.round(4).to_string())
m = P.mean()
print("\ntrung binh nam thuoc:", {k: round(v, 4) for k, v in m.items()})
bien = float(m.max() - m.min())
bien_moi = float(m[[f"chia {h}" for h in HAT]].max() - m[[f"chia {h}" for h in HAT]].min())
cao_nhat = m.idxmax()
o_lech = float((P.max(axis=1) - P.min(axis=1)).max()); o_ten = (P.max(axis=1) - P.min(axis=1)).idxmax()
print(f"bien do sau phep chia {bien:.4f}; rieng nam phep chia moi {bien_moi:.4f}; cao nhat: {cao_nhat}")
print(f"o thuoc lech nhieu nhat: {o_ten} {o_lech:.4f}")
print("bien do ba hat cua dot CX (cung phep chia da cong bo): 0,0005")

print("\n" + "=" * 30, "cham du doan")
print(f"DC1 du doan: bien do trung binh qua nam phep chia it nhat 0,01 -> {bien_moi:.4f} -> {'dat' if bien_moi >= 0.01 else 'TRUOT'}")
print(f"DC2 du doan: rong hon bien do ba hat 0,0005 -> {bien_moi:.4f} -> {'dat' if bien_moi > 0.0005 else 'TRUOT'}")
print(f"DC3 du doan: phep chia da cong bo khong phai cao nhat -> cao nhat la {cao_nhat} -> "
      f"{'dat' if cao_nhat != 'da cong bo' else 'TRUOT'}")
print(f"DC4 du doan: co o thuoc lech it nhat 0,05 -> {o_ten} {o_lech:.4f} -> {'dat' if o_lech >= 0.05 else 'TRUOT'}")
