"""Dot DJ, phan lam sau: cho khong vung cua danh muc nam o dau (dem thu hai muoi ba).

Khong co du doan chot truoc. Dot DJ cham luat tren BAY thuoc chinh va thay bien do bang 0; tep nay cham tren ca
MUOI thuoc de chi ra cho khong vung nam ngoai bay thuoc ay.

  /c/Python313/python.exe code/gr1_era/part_dj_muoi_thuoc.py > results/gr1_era_20261210/part_dj_muoi_thuoc_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261210"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
REPS, HAT = 1000, 20261210
Xe, Ye, _ = K.load_external()
Xi, Yi, _, _ = K.load_internal()
print("bay thuoc chinh:", K.PRIMARY)
print("ba thuoc con lai:", [d for d in K.DRUGS if d not in K.PRIMARY])
rng = np.random.default_rng(HAT)
rows = []
for r in range(REPS):
    idx = rng.integers(0, len(Xe), len(Xe))
    cat = K.revise(K.audit(Xe.iloc[idx].reset_index(drop=True), Ye.iloc[idx].reset_index(drop=True), K.CN.FAM_DRUG),
                   K.CN.FAM_DRUG)
    t10 = K.score(Xi, Yi, cat, drugs=K.DRUGS)
    t3 = t10[t10.thuoc.isin([d for d in K.DRUGS if d not in K.PRIMARY])]
    rows.append(dict(FN10=int(t10.FN.sum()), FP10=int(t10.FP.sum()), FN3=int(t3.FN.sum()), FP3=int(t3.FP.sum())))
T = pd.DataFrame(rows)
T.to_csv(OUT / "dj_muoi_thuoc.csv", index=False)
for c, ten in (("FN10", "bo sot, muoi thuoc"), ("FP10", "bao nham, muoi thuoc"),
               ("FN3", "bo sot, rieng CIP NAL GEN"), ("FP3", "bao nham, rieng CIP NAL GEN")):
    q = np.percentile(T[c], [2.5, 50, 97.5])
    print(f"{ten}: trung vi {q[1]:.0f}, khoang 95 phan tram {q[0]:.0f} toi {q[2]:.0f}, bien do {q[2]-q[0]:.0f}")
print("\n=> doc: neu bien do o muoi thuoc lon hon 0 con bay thuoc chinh bang 0 thi cho khong vung nam tron o ba thuoc kia.")
