"""Dot J: soat toan bo danh muc (ho gene -> thuoc) tren nhan do cua cohort ngoai.

  python code/gr1_catalog/part_j.py > results/gr1_catalog_20261208/part_j_console.txt
"""
import numpy as np
import pandas as pd
import cat as K

K.utf8()
X, Y, serovar = K.load_external()
print(f"{len(X)} bo gen ngoai, {X.shape[1]} ho, {serovar.nunique()} serovar")
print("nhan theo thuoc:", {d: int(Y[d].notna().sum()) for d in K.DRUGS})
print("ca khang theo thuoc:", {d: int(Y[d].sum()) for d in K.DRUGS})
print("danh muc goc:", {d: len(v) for d, v in K.CN.FAM_DRUG.items()},
      "| tong cap", sum(len(v) for v in K.CN.FAM_DRUG.values()))

print("=" * 30, "J0 luat goc tren 10 thuoc")
g = K.score(X, Y, K.CN.FAM_DRUG)
print(g.round(4).to_string(index=False))
print("gop:", K.pooled(g))
g.round(4).to_csv(K.OUT / "j0_rule_original.csv", index=False)

print("=" * 30, "J quet moi cap (ho, thuoc)")
a = K.audit(X, Y, K.CN.FAM_DRUG)
a.round(4).to_csv(K.OUT / "j_audit_all_pairs.csv", index=False)
print(f"{len(a)} cap co tap don khong rong | tap don tu {K.N_MIN} bo gen: {int((a.n_don >= K.N_MIN).sum())}")
print("ti le khang cua nen theo thuoc:",
      {d: round(float(a.p_nen[a.thuoc == d].iloc[0]), 4) for d in K.DRUGS if (a.thuoc == d).any()})

print("-" * 20, "cac cap DANG trong danh muc, tap don tu 10, xep theo p_don")
inn = a[a.trong_danh_muc & (a.n_don >= K.N_MIN)].sort_values("p_don")
print(inn[["thuoc", "ho", "n_don", "R_don", "p_don", "lo", "hi", "p_nen", "liet_sai"]].round(4).to_string(index=False))

print("-" * 20, "cac cap NGOAI danh muc, tap don tu 10, p_don tu 0,5")
outp = a[(~a.trong_danh_muc) & (a.n_don >= K.N_MIN) & (a.p_don >= 0.5)].sort_values("p_don", ascending=False)
print(outp[["thuoc", "ho", "n_don", "R_don", "p_don", "lo", "hi", "p_nen", "thieu"]].round(4).to_string(index=False))

sai = a[a.liet_sai]; thieu = a[a.thieu]
print("=" * 30, "J1 va J2")
print(f"liet sai: {len(sai)} cap")
print(sai[["thuoc", "ho", "n_don", "R_don", "p_don", "lo", "hi"]].round(4).to_string(index=False))
moi = sai[~((sai.thuoc == "AXO") & (sai.ho == "blaHERA"))]
print(f"J1 du doan: ngoai (blaHERA, AXO) con tu 2 cap -> tim duoc {len(moi)} -> {'dat' if len(moi) >= 2 else 'TRUOT'}")
print(f"thieu: {len(thieu)} cap")
print(thieu[["thuoc", "ho", "n_don", "R_don", "p_don", "lo", "hi", "p_nen"]].round(4).to_string(index=False))
print(f"J2 du doan: tu 1 cap thieu -> tim duoc {len(thieu)} -> {'dat' if len(thieu) >= 1 else 'TRUOT'}")

print("=" * 30, "J3 thuoc nao bao nham nhieu nhat duoi danh muc goc")
worst = g.sort_values("bao_nham", ascending=False)
print(worst[["thuoc", "n", "R", "FP", "bao_nham", "bo_sot", "f1"]].round(4).to_string(index=False))
print(f"J3 du doan GEN dung dau -> dung dau la {worst.thuoc.iloc[0]} -> "
      f"{'dat' if worst.thuoc.iloc[0] == 'GEN' else 'TRUOT'}")

print("=" * 30, "J4 co cap liet sai nao voi tap don tu 100 trong 7 thuoc chinh")
big = sai[(sai.n_don >= 100) & sai.thuoc.isin(K.PRIMARY)]
print(f"{len(big)} cap", big[["thuoc", "ho", "n_don", "p_don"]].round(4).to_string(index=False) if len(big) else "")
print(f"J4 du doan: khong co -> {'dat' if len(big) == 0 else 'TRUOT'}")

print("=" * 30, "danh muc sua tu toan bo du lieu (chi de xem, K moi la phep do)")
new = K.revise(a, K.CN.FAM_DRUG)
print(K.fmt_cat_diff(K.CN.FAM_DRUG, new))
pd.DataFrame([dict(thuoc=d, ho_goc=" ".join(K.CN.FAM_DRUG[d]), ho_sua=" ".join(new[d]))
              for d in K.DRUGS]).to_csv(K.OUT / "j_catalog_revised_fulldata.csv", index=False)
h = K.score(X, Y, new)
print(h.round(4).to_string(index=False))
print("gop luat goc:", K.pooled(g))
print("gop luat sua (trong mau, KHONG dung lam bang chung):", K.pooled(h))
h.round(4).to_csv(K.OUT / "j_rule_revised_insample.csv", index=False)
