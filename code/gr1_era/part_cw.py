"""Dot CW: khi CL va bang tra bat dong, ben nao dung (dem thu hai muoi).

  /c/Python313/python.exe code/gr1_era/part_cw.py > results/gr1_era_20261208/part_cw_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CW.md. Luat va nhan du an chep tu part_cq.py.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
rows = []
for d in GD:
    g = pd.read_csv(OUT / f"cl_identity_amr/{d}_test_predictions.csv").set_index("genome_id")
    luat = pd.Series(K.rule_pred(Xfam, CAT, d), index=s.index).reindex(g.index).to_numpy()
    cl = g.probability.to_numpy() >= 0.5
    for i, gid in enumerate(g.index):
        rows.append(dict(thuoc=d, bo_gen=gid, cl=int(cl[i]), luat=int(luat[i]), nhan_gcn=int(g.y.iloc[i]),
                         nhan_du_an=Y.at[gid, d]))
D = pd.DataFrame(rows)
D.to_csv(OUT / "cw_bat_dong.csv", index=False)
bd = D[D.cl != D.luat]
print(f"so o tap kiem: {len(D)}, so bat dong: {len(bd)}")
pd.set_option("display.width", 200)
out = {}
for ten, col in (("nhan cua GCN", "nhan_gcn"), ("nhan du an", "nhan_du_an")):
    q = bd[bd[col].notna()]
    cl_dung = int((q.cl == q[col]).sum()); n = len(q)
    out[ten] = (cl_dung, n)
    print(f"{ten}: {n} bat dong, CL dung {cl_dung}, bang tra dung {n - cl_dung}")
    print(q.groupby("thuoc").apply(lambda r: pd.Series(dict(bat_dong=len(r), cl_dung=int((r.cl == r[col]).sum()))), include_groups=False).to_string())

print("\n" + "=" * 30, "cham du doan")
c, n = out["nhan cua GCN"]
print(f"CW1 du doan: nhan cua GCN, CL dung it nhat mot nua -> {c}/{n} -> {'dat' if n and c / n >= 0.5 else 'TRUOT'}")
c, n = out["nhan du an"]
print(f"CW2 du doan: nhan du an, bang tra dung it nhat 70 phan tram -> {n - c}/{n} -> {'dat' if n and (n - c) / n >= 0.7 else 'TRUOT'}")
