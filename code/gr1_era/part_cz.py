"""Dot CZ: can bao nhieu bo gen co nhan de mo hinh bang duoc bang tra (dem thu hai muoi hai).

  /c/Python313/python.exe code/gr1_era/part_cz.py > results/gr1_era_20261209/part_cz_console.txt

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_CZ.md.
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
CO = [50, 100, 200, 400, 816]
HAT = [42, 7, 2026]


def thu_muc(n, h):
    if n == 816:
        return OUT / ("cx_ho_gene" if h == 42 else f"cx_ho_gene_s{h}")
    return OUT / f"cz_n{n}_s{h}"


rows = []
for n in CO:
    for h in HAT:
        p = thu_muc(n, h)
        for d in GD:
            f = p / f"{d}_test_predictions.csv"
            if not f.exists():
                print("thieu", n, h, d); continue
            g = pd.read_csv(f, dtype={"genome_id": str})
            rows.append(dict(co=n, hat=h, thuoc=d, auc=roc_auc_score(g.y.to_numpy().astype(int), g.probability.to_numpy())))
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "cz_duong_cong_co.csv", index=False)
pd.set_option("display.width", 220)
TB = T.pivot_table(index="co", columns="hat", values="auc")      # trung binh nam thuoc tung hat
TB["trung binh ba hat"] = TB.mean(axis=1)
print("trung binh nam thuoc, theo co tap huan luyen va hat:\n" + TB.round(4).to_string())
print("\ntheo thuoc, trung binh ba hat:\n" + T.pivot_table(index="co", columns="thuoc", values="auc").round(4).to_string())
m = TB["trung binh ba hat"]
du = m.loc[816]
print(f"\nban du 816: {du:.4f}")

print("\n" + "=" * 30, "cham du doan")
print(f"CZ1 du doan: o 100 bo gen it nhat 0,90 -> {m.loc[100]:.4f} -> {'dat' if m.loc[100] >= 0.90 else 'TRUOT'}")
print(f"CZ2 du doan: o 50 bo gen duoi 0,90 -> {m.loc[50]:.4f} -> {'dat' if m.loc[50] < 0.90 else 'TRUOT'}")
print(f"CZ3 du doan: o 400 trong vong 0,01 cua ban du -> lech {m.loc[400]-du:+.4f} -> "
      f"{'dat' if abs(m.loc[400]-du) <= 0.01 else 'TRUOT'}")
tang = all(m.loc[CO[i+1]] >= m.loc[CO[i]] for i in range(len(CO)-1))
print(f"CZ4 du doan: duong cong khong giam -> {[round(m.loc[c],4) for c in CO]} -> {'dat' if tang else 'TRUOT'}")
nho = [c for c in CO if abs(m.loc[c] - du) <= 0.01]
print(f"CZ5 du doan: co nho nhat trong vong 0,01 cua ban du la nhieu nhat 200 -> {min(nho)} -> "
      f"{'dat' if min(nho) <= 200 else 'TRUOT'}")
