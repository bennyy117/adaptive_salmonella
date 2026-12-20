"""Dot CY, phan lam sau: cho trung khit co dung qua hat khong (dem thu hai muoi hai).

Khong co du doan chot truoc. Dot CY do o hat 42; neu doi hat ma cho trung khit vo thi dau de cua dem phai noi hep lai.

  /c/Python313/python.exe code/gr1_era/part_cy_hat.py > results/gr1_era_20261209/part_cy_hat_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
E8 = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s_, _, _ = C.load()
Xf, Y, _, _ = K.load_internal(); Xf = Xf.reindex(s_.index); Y = Y.reindex(s_.index)
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
NGUON = {"CL hat 42": E8 / "cl_identity_amr", "CL hat 7": E8 / "cl_identity_amr_seed7",
         "CX hat 42": OUT / "cx_ho_gene", "CX hat 7": OUT / "cx_ho_gene_s7", "CX hat 2026": OUT / "cx_ho_gene_s2026",
         "DG tong hat 42": OUT / "dg_tong", "DG tong hat 7": OUT / "dg_tong_s7", "DG tong hat 2026": OUT / "dg_tong_s2026"}
rows = []
for ten, thu in NGUON.items():
    ch = kk = tach = n = 0
    for d in GD:
        f = thu / f"{d}_test_predictions.csv"
        if not f.exists():
            continue
        g = pd.read_csv(f, dtype={"genome_id": str})
        lab = Y[d].reindex(g.genome_id); keep = lab.notna().to_numpy()
        ids = g.genome_id[keep].to_numpy(); p = g.probability.to_numpy()[keep]
        lu = pd.Series(K.rule_pred(Xf, CAT, d), index=s_.index).reindex(ids).to_numpy(); k = int(lu.sum())
        o = np.lexsort((ids, -p)); mo = np.zeros(len(ids), bool); mo[o[:k]] = True
        ch += int((lu & mo).sum()); kk += k; tach += int(p[lu].min() > p[~lu].max()); n += 1
    if n:
        rows.append(dict(mo_hinh=ten, so_thuoc=n, chong=ch, ngan_sach=kk, o_tach_hoan_toan=tach))
T = pd.DataFrame(rows)
T.to_csv(OUT / "cy_theo_hat.csv", index=False)
pd.set_option("display.width", 200)
print(T.to_string(index=False))
print("\n=> doc: cho trung khit tuyet doi (98 tren 98) chi dung o hat 42; hai hat khac lech dung mot bo gen.")
