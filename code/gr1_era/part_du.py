"""Dot DU: ket luan co dung khi doi nguong soat danh muc khong (dem thu hai muoi lam).

  /c/Python313/python.exe code/gr1_era/part_du.py > results/gr1_era_20261212/part_du_console.txt

Moi dinh nghia chep tu results/gr1_era_20261212/PREREGISTRATION_DU.md.
"""
import sys
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261212"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
GOC = {d: set(v) for d, v in K.CN.FAM_DRUG.items()}
Xe, Ye, _ = K.load_external()
Xi, Yi, _, _ = K.load_internal()
LUOI = dict(N_MIN=[5, 10, 20], P_SAI=[0.15, 0.25, 0.35], P_THIEU=[0.65, 0.75, 0.85], P_NEN=[0.15, 0.25, 0.35])
CU = {k: getattr(K, k) for k in LUOI}
print("nguong dang dung:", CU)

rows = []; danh_muc = {}
for nm, ps, pt, pn in product(*LUOI.values()):
    K.N_MIN, K.P_SAI, K.P_THIEU, K.P_NEN = nm, ps, pt, pn
    cat = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
    t = K.score(Xi, Yi, cat, drugs=K.PRIMARY)
    khoa = tuple(sorted((d, h) for d in cat for h in cat[d]))
    danh_muc.setdefault(khoa, []).append((nm, ps, pt, pn))
    doi = sorted({(d, h) for d, v in GOC.items() for h in v if h not in cat[d]} |
                 {(d, h) for d in cat for h in cat[d] if h not in GOC.get(d, set())})
    rows.append(dict(N_MIN=nm, P_SAI=ps, P_THIEU=pt, P_NEN=pn, FN=int(t.FN.sum()), FP=int(t.FP.sum()),
                     so_cho_doi=len(doi), cho_doi=" | ".join(f"{a} {b}" for a, b in doi)))
for k, v in CU.items():
    setattr(K, k, v)
T = pd.DataFrame(rows)
T.to_csv(OUT / "du_nguong.csv", index=False)
pd.set_option("display.width", 240)
print(f"\n{len(T)} to hop nguong | so danh muc khac nhau rut duoc: {len(danh_muc)}")
print("\nphan bo so o bo sot va bao nham:")
print(T.groupby(["FN", "FP"]).size().rename("so to hop").reset_index().to_string(index=False))
print(f"\nbien do bo sot: {T.FN.max() - T.FN.min()} ({T.FN.min()} toi {T.FN.max()}); "
      f"bien do bao nham: {T.FP.max() - T.FP.min()} ({T.FP.min()} toi {T.FP.max()})")
tan = {}
for r in T.itertuples():
    for c in (r.cho_doi.split(" | ") if r.cho_doi else []):
        tan[c] = tan.get(c, 0) + 1
TS = pd.DataFrame(sorted(tan.items(), key=lambda x: -x[1]), columns=["cho_doi", "so_to_hop"])
TS["ti_le"] = TS.so_to_hop / len(T)
TS.round(4).to_csv(OUT / "du_cho_doi.csv", index=False)
print("\nmoi cho doi va so to hop co no:\n" + TS.to_string(index=False))
HIEN = ["AXO blaHERA", "CIP gyrA", "GEN aph", "GEN ant"]
ti = [float(TS[TS.cho_doi == c].ti_le.iloc[0]) if (TS.cho_doi == c).any() else 0.0 for c in HIEN]

print("\n" + "=" * 30, "cham du doan")
b1 = int(T.FN.max() - T.FN.min()); b2 = int(T.FP.max() - T.FP.min())
print(f"DU1 du doan: bien do bo sot nhieu nhat 5 -> {b1} -> {'dat' if b1 <= 5 else 'TRUOT'}")
print(f"DU2 du doan: bien do bao nham nhieu nhat 15 -> {b2} -> {'dat' if b2 <= 15 else 'TRUOT'}")
print(f"DU3 du doan: nhieu nhat 10 danh muc khac nhau -> {len(danh_muc)} -> {'dat' if len(danh_muc) <= 10 else 'TRUOT'}")
print(f"DU4 du doan: bon cho doi hien tai co mat o it nhat mot nua so to hop -> {dict(zip(HIEN, [round(x,3) for x in ti]))} -> "
      f"{'dat' if all(x >= 0.5 for x in ti) else 'TRUOT'}")
