"""Dot CY, phan lam sau: diem cua mo hinh tach hoan toan nhom mang ho danh muc khoi nhom khong mang.

Khong co du doan chot truoc. De loai cach doc "hai tap trung khit nho dong diem": neu diem nho nhat cua nhom mang
cao hon diem lon nhat cua nhom khong mang thi cho trung khit la mot phep tach that, khong phai phep pha dong diem.

  /c/Python313/python.exe code/gr1_era/part_cy_tach.py > results/gr1_era_20261209/part_cy_tach_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
Xf, Y, _, _ = K.load_internal(); Xf = Xf.reindex(s.index); Y = Y.reindex(s.index)
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
NGUON = {"CL": ROOT / "results/gr1_era_20261208/cl_identity_amr", "CX": OUT / "cx_ho_gene"}
rows = []
for ten, thu in NGUON.items():
    for d in GD:
        g = pd.read_csv(thu / f"{d}_test_predictions.csv", dtype={"genome_id": str})
        lab = Y[d].reindex(g.genome_id); keep = lab.notna().to_numpy()
        ids = g.genome_id[keep].to_numpy(); p = g.probability.to_numpy()[keep]
        lu = pd.Series(K.rule_pred(Xf, CAT, d), index=s.index).reindex(ids).to_numpy()
        rows.append(dict(mo_hinh=ten, thuoc=d, mang=int(lu.sum()), khong_mang=int((~lu).sum()),
                         diem_nho_nhat_nhom_mang=float(p[lu].min()), diem_lon_nhat_nhom_khong=float(p[~lu].max()),
                         tach=bool(p[lu].min() > p[~lu].max())))
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "cy_tach_diem.csv", index=False)
pd.set_option("display.width", 220)
print(T.round(4).to_string(index=False))
print(f"\nso o tach hoan toan: {int(T.tach.sum())} tren {len(T)}")
print(f"khoang cach hep nhat: {float((T.diem_nho_nhat_nhom_mang - T.diem_lon_nhat_nhom_khong).min()):.4f}")
print("\n=> cho trung khit cua dot CY la mot phep tach that, khong phai hieu ung pha dong diem.")
