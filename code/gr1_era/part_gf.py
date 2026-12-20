"""Dem thu bon muoi lam: cham GF1, GF2 theo PREREGISTRATION_GF.md.

  /c/Python313/python.exe -P code/gr1_era/part_gf.py > results/lang_gieng_kh_20270102/part_gf_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lang_gieng_kh_20270102"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 230)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
       "cefoxitin": "FOX", "tetracycline": "TET"}
NG = {"AMP": 16, "AUG": 16, "AXO": 2, "CHL": 16, "FIS": 512, "FOX": 16, "TET": 8}
Ys = Ye.copy(); Ys.index = [str(k) for k in Ye.index]
Xs = Xe.copy(); Xs.index = [str(k) for k in Xe.index]
R = pd.read_csv(OUT / "gf_thu_tu_luot.csv", dtype=str)
A = pd.read_csv(OUT / "gf_bvbrc_amr.csv", dtype=str)
A["thuoc"] = A.antibiotic.str.lower().map(TEN); A = A[A.thuoc.notna()]


def goi(r):
    ph = str(r.resistant_phenotype).lower()
    if ph in ("resistant", "intermediate"):
        return 1
    if ph == "susceptible":
        return 0
    try:
        v = float(r.measurement_value)
    except (TypeError, ValueError):
        return None
    if str(r.measurement_sign) in ("<=", "<"):
        return 0
    if str(r.measurement_sign) == ">":
        v *= 2
    return int(v >= NG[r.thuoc])


A["goi"] = [goi(r) for r in A.itertuples()]
khBV = {}
for (g, d), x in A.groupby(["genome_id", "thuoc"]):
    v = set(x.goi.dropna().astype(int))
    if len(v) == 1:
        khBV.setdefault(g, {})[d] = v.pop()


def kieu_hinh(g):
    if not g or pd.isna(g):
        return None
    if g in Ys.index:
        d = {t: int(Ys.at[g, t]) for t in THUOC if pd.notna(Ys.at[g, t])}
    else:
        d = khBV.get(g)
    return d if d else None


def kieu_gene(g):
    return {t: int(Xs.loc[g, [f for f in cat_noi[t] if f in Xs.columns]].gt(0).any()) for t in THUOC}


def khop(gt, ph):
    chung = [t for t in THUOC if t in ph]
    return len(chung) >= 5 and all(gt[t] == ph[t] for t in chung)


V = pd.read_csv(OUT / "gf_xet.csv", dtype=str)
pos = {r: i for i, r in enumerate(R.run_accession)}
kh_luot = [kieu_hinh(g) for g in R.bo_gen]
rows = []
for v in V.itertuples():
    i = pos[v.run_accession]; gt = kieu_gene(v.bo_gen)
    truoc = next((j for j in range(i - 1, max(i - 13, -1), -1) if kh_luot[j]), None)
    sau = next((j for j in range(i + 1, min(i + 13, len(R))) if kh_luot[j]), None)
    lg = [j for j in (truoc, sau) if j is not None]
    w = [j for j in range(max(0, i - 12), min(len(R), i + 13)) if j != i and kh_luot[j]]
    if not lg or not w:
        rows.append(dict(bo_gen=v.bo_gen, vai=v.vai, du=False)); continue
    f = sum(khop(gt, kh_luot[j]) for j in w) / len(w)
    k = any(khop(gt, kh_luot[j]) for j in lg)
    rows.append(dict(bo_gen=v.bo_gen, vai=v.vai, du=True, luot=v.run_accession, khop_lang_gieng=k, khop_chinh=khop(gt, kieu_hinh(v.bo_gen) or {}),
                     f=round(f, 3), p=1 - (1 - f) ** len(lg), kieu_gene="".join(t[0] if gt[t] else "." for t in THUOC),
                     kieu_hinh="".join((t[0] if (kieu_hinh(v.bo_gen) or {}).get(t) == 1 else ("." if t in (kieu_hinh(v.bo_gen) or {}) else "?")) for t in THUOC)))
T = pd.DataFrame(rows)
T.to_csv(OUT / "gf_ket_qua_bo_gen.csv", index=False)


def duoi(ps, kk):
    d = np.zeros(len(ps) + 1); d[0] = 1.0
    for p in ps:
        d[1:] = d[1:] * (1 - p) + d[:-1] * p; d[0] *= (1 - p)
    return float(d[kk:].sum())


kq = {}
C = T[(T.vai == "co_o_sai") & T.du]
print("NHOM CO O SAI (ngoai bo xoay):")
print(T[T.vai == "co_o_sai"].to_string(index=False))
kC, EC = int(C.khop_lang_gieng.sum()), float(C.p.sum())
print(f"du dieu kien {len(C)}, khop lang gieng {kC}, ky vong {EC:.2f}, p {duoi(C.p.values, kC) if len(C) else float('nan'):.4f}")
kq["GF1"] = "KHONG PHAI PHEP THU" if len(C) < 10 else ("DAT" if duoi(C.p.values, kC) < 0.05 else "TRUOT")
D = T[(T.vai == "doi_chung") & T.du]
kD, ED = int(D.khop_lang_gieng.sum()), float(D.p.sum())
ti = kD / ED if ED else float("nan")
print(f"\nDOI CHUNG du dieu kien {len(D)}, khop lang gieng {kD}, ky vong {ED:.2f}, ti so {ti:.2f}; khop chinh no {int(D.khop_chinh.sum())}")
kq["GF2"] = "KHONG PHAI PHEP THU" if len(D) < 50 else ("DAT" if 0.7 <= ti <= 1.3 else "TRUOT")
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gf_ket_qua.csv", header=["ket_qua"])
