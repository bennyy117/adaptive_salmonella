"""Dot GC: cham theo PREREGISTRATION_GC.md.

  /c/Python313/python.exe -P code/gr1_era/part_gc.py > results/xoay_20261230/part_gc_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/xoay_20261230"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 230)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
       "cefoxitin": "FOX", "tetracycline": "TET"}
A = pd.read_csv(OUT / "gc_bvbrc_amr.csv", dtype=str)
print("loai bang chung:", A.evidence.value_counts().to_dict())
L = A[A.evidence.str.contains("Laboratory", case=False, na=False)].copy()
L["thuoc"] = L.antibiotic.str.lower().map(TEN)
L = L[L.thuoc.notna()]
print(L.sort_values(["genome_id", "thuoc"])[["genome_id", "antibiotic", "resistant_phenotype", "measurement_sign", "measurement_value", "laboratory_typing_method"]].to_string(index=False))
# SUA LOI (khai trong SUMMARY): truong resistant_phenotype cua bon ban ghi nay de trong, ban dau ma doc o trong thanh "nhay".
# Nay doc MIC theo diem gay CLSI ma NARMS dung (muc trung gian gop vao khang nhu chinh sach cua cohort ngoai).
NGUONG_I = {"AMP": 16, "AUG": 16, "AXO": 2, "CHL": 16, "FIS": 512, "FOX": 16, "TET": 8}   # tu muc trung gian tro len la khang (gop I vao R)
def doc_mic(r):
    ph_ = str(r.resistant_phenotype).lower()
    if ph_ in ("resistant", "intermediate"):
        return 1
    if ph_ == "susceptible":
        return 0
    v = float(r.measurement_value); dau = str(r.measurement_sign)
    if dau == ">":
        v = 2 * v
    elif dau in ("<=", "<"):
        return 0   # MIC kiem duoi; moi gia tri kiem duoi o day deu thap hon nguong rat xa
    return 1 if v >= NGUONG_I[r.thuoc] else 0
ph = {}
for g, d in L.groupby("genome_id"):
    ph[g] = {r.thuoc: doc_mic(r) for r in d.itertuples()}
Ys = Ye.copy(); Ys.index = [str(k) for k in Ye.index]
for g in Ys.index:
    pass
def kh(g):
    if g in ph:
        return ph[g]
    if g in Ys.index:
        return {d: int(Ys.at[g, d]) for d in THUOC if pd.notna(Ys.at[g, d])}
    return {}
Xs = Xe.copy(); Xs.index = [str(k) for k in Xe.index]
def luat(g):
    return {d: bool(Xs.loc[g, [f for f in cat_noi[d] if f in Xs.columns]].gt(0).any()) for d in THUOC}

kq = {}
p94 = ph.get("590.12894", {})
print(f"\nGC1: kieu hinh 590.12894: {p94}")
if not ("AMP" in p94 and "TET" in p94):
    kq["GC1"] = "KHONG PHAI PHEP THU"
else:
    kq["GC1"] = "DAT" if (p94["AMP"] == 1 and p94["TET"] == 1 and (p94.get("AXO") == 1 or p94.get("FOX") == 1)) else "TRUOT"
print(f"  gene cua bo gen 590.12893: {ALS.get('590.12893', '')} -> {kq['GC1']}")
BO = ["28901.8768", "590.12892", "590.12893", "590.12894", "590.12895", "590.12896", "590.12897", "590.12898", "590.12899", "590.12900",
      "590.12901", "590.12902", "590.12903"]
rows = []
for i, g in enumerate(BO):
    if g not in Xs.index:
        continue
    nx = BO[(i + 1) % len(BO)]
    a, b, lu = kh(g), kh(nx), luat(g)
    for d in THUOC:
        if d in a and d in b and a[d] != b[d]:
            rows.append(dict(bo_gen_k=g, ban_ghi_k_cong_1=nx, thuoc=d, kieu_hinh_k=a[d], kieu_hinh_k1=b[d], luat_bo_gen_k=int(lu[d]),
                             khop_k=int(lu[d]) == a[d], khop_k1=int(lu[d]) == b[d]))
R = pd.DataFrame(rows)
print("\nGC2: o thuoc ma kieu hinh ban ghi k va k cong 1 khac nhau:")
print(R.to_string(index=False) if len(R) else "(khong co)")
if len(R) < 4:
    kq["GC2"] = "KHONG PHAI PHEP THU"
else:
    kq["GC2"] = "DAT" if R.khop_k1.sum() > R.khop_k.sum() else "TRUOT"
print(f"  khop ban ghi k cong 1: {int(R.khop_k1.sum()) if len(R) else 0}, khop ban ghi k: {int(R.khop_k.sum()) if len(R) else 0} tren {len(R)} o -> {kq['GC2']}")
print("\nkieu hinh bay thuoc cua bon ban ghi ngoai cohort:", {g: "".join(d[0] if ph.get(g, {}).get(d) == 1 else ("." if d in ph.get(g, {}) else "?") for d in THUOC) for g in ["590.12892", "590.12894", "590.12897", "590.12898"]})
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gc_ket_qua.csv", header=["ket_qua"])
