"""Dot DF: cho hon cua nut protein co dung qua phep chia khac khong (dem thu hai muoi hai).

  /c/Python313/python.exe code/gr1_era/part_df.py > results/gr1_era_20261209/part_df_console.txt

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_DF.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
E8 = ROOT / "results/gr1_era_20261208"
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
CHIA = {"da cong bo": ("cx_ho_gene", None), "2026093": (f"dc_chia_2026093", "df_cl_chia_2026093"),
        "2026094": (f"dc_chia_2026094", "df_cl_chia_2026094")}
CL_GOC = E8 / "cl_identity_amr"


def auc(thu, d):
    f = (thu if isinstance(thu, Path) else OUT / thu) / f"{d}_test_predictions.csv"
    if not f.exists():
        return np.nan
    g = pd.read_csv(f, dtype={"genome_id": str})
    return roc_auc_score(g.y.to_numpy().astype(int), g.probability.to_numpy())


rows = []
for ten, (cx, cl) in CHIA.items():
    for d in GD:
        rows.append(dict(chia=ten, thuoc=d, CX=auc(cx, d), CL=auc(CL_GOC if cl is None else cl, d)))
T = pd.DataFrame(rows)
T["lech"] = T.CL - T.CX
T.round(4).to_csv(OUT / "df_cl_qua_phep_chia.csv", index=False)
pd.set_option("display.width", 220)
print(T.round(4).to_string(index=False))
P = T.pivot_table(index="chia", values=["CX", "CL", "lech"])
P = P.reindex(["da cong bo", "2026093", "2026094"])
print("\ntrung binh nam thuoc theo phep chia:\n" + P.round(4).to_string())
du = P.dropna()
if len(du) < 3:
    print("\nchua xong du hai phep chia moi, chua cham")
    sys.exit(0)
print("\n" + "=" * 30, "cham du doan")
cl93, cx93 = P.at["2026093", "CL"], P.at["2026093", "CX"]
print(f"DF1 du doan: tren chia 2026093 CL cao hon CX -> {cl93:.4f} so {cx93:.4f} -> {'dat' if cl93 > cx93 else 'TRUOT'}")
g0 = P.at["da cong bo", "lech"]
l93, l94 = P.at["2026093", "lech"], P.at["2026094", "lech"]
ok2 = abs(l93 - g0) <= 0.02 and abs(l94 - g0) <= 0.02
print(f"DF2 du doan: cho hon tren hai phep chia moi trong vong 0,02 cua {g0:+.4f} -> {l93:+.4f} va {l94:+.4f} -> "
      f"{'dat' if ok2 else 'TRUOT'}")
bien = float(P.CL.max() - P.CL.min())
print(f"DF3 du doan: trung binh CL bien thien it nhat 0,01 qua ba phep chia -> {bien:.4f} -> {'dat' if bien >= 0.01 else 'TRUOT'}")
n4 = int((l93 < 0) + (l94 < 0))
print(f"DF4 du doan: it nhat mot phep chia moi co CX hon CL -> {n4}/2 -> {'dat' if n4 >= 1 else 'TRUOT'}")
