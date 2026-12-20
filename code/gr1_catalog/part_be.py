"""Dot BE: lap lai dot BC o cohort noi bo (dem thu muoi).

  python code/gr1_catalog/part_be.py > results/gr1_catalog_20261208/part_be_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_BE.md.
"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2, fisher_exact
from sklearn.linear_model import LogisticRegression

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()
A_ = ["AMP", "AUG", "AXO", "CHL"]
B_ = ["FIS", "FOX", "TET"]
A2 = K.PRIMARY
B2 = ["CIP", "NAL", "GEN"]
print(f"chia chinh: nua A {' '.join(A_)} | nua B {' '.join(B_)}")
print(f"chia phu: nua A {' '.join(A2)} | nua B {' '.join(B2)}")

Xi, Yi, s_int, _ = K.load_internal()
keys = Xi.index
BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"'))
             for t in str(x if isinstance(x, str) else "").strip('"').split(",") if t.strip()}
         for k, x in zip(rc.key, rc.AMR_genotypes)}
NEN = {"mdsA", "mdsB"}
n_al = pd.Series({k: len(al_by.get(k, set()) - NEN) for k in keys})
trong = n_al == 0
print(f"\ncohort noi bo {len(keys)} bo gen | trong allele {int(trong.sum())} | mang allele {int((~trong).sum())}")

pred = pd.DataFrame({d: [d in set().union(*([thuoc_of.get(a, set()) for a in al_by.get(k, set())] or [set()]))
                         for k in keys] for d in K.DRUGS}, index=keys)
L = Yi.notna(); T = Yi > 0
sot = L & T & ~pred
nham = L & ~T & pred
print("\no bo sot va bao nham theo thuoc (danh muc may, cohort noi bo):")
print(pd.DataFrame({"o_nhan": L.sum(), "khang": T.sum(), "bo_sot": sot.sum(),
                    "bao_nham": nham.sum()}).to_string())


def dem(cols, loai):
    if loai == "sot":
        return sot[cols].sum(axis=1), (L & T)[cols].sum(axis=1)
    return nham[cols].sum(axis=1), (L & ~T)[cols].sum(axis=1)


def thu(ca, cb, loai, nhom, xuoi=True):
    cA, dA = dem(ca, loai); cB, dB = dem(cb, loai)
    sel = (dA >= 1) & (dB >= 1) & (trong if nhom == "trong" else ~trong)
    x = (cA[sel] > 0) if xuoi else (cB[sel] > 0)
    y = (cB[sel] > 0) if xuoi else (cA[sel] > 0)
    m = np.array([[int((x & y).sum()), int((x & ~y).sum())],
                  [int((~x & y).sum()), int((~x & ~y).sum())]])
    orr, p = fisher_exact(m)
    return sel, cA, dA, cB, dB, m, orr, p


def in_bang(ten, m, orr, p, na, nb):
    print(f"\n{ten}")
    print(pd.DataFrame(m, index=[f"co {na}", f"khong {na}"],
                       columns=[f"co {nb}", f"khong {nb}"]).to_string())
    print(f"  ti so chenh {orr:.3f} | p Fisher {p:.5f} | n = {m.sum()} | ti le co {nb}: "
          f"{m[0, 0] / max(m[0].sum(), 1):.4f} so voi {m[1, 0] / max(m[1].sum(), 1):.4f}")


print("\n" + "=" * 30, "phep thu chinh, bo gen MANG allele, chia chinh")
sel, cA, dA, cB, dB, ms, ors_, ps = thu(A_, B_, "sot", "mang")
in_bang("bo sot nua A doan bo sot nua B", ms, ors_, ps, "bo sot A", "bo sot B")
_, _, _, _, _, mn, orn, pn = thu(A_, B_, "nham", "mang")
in_bang("bao nham nua A doan bao nham nua B", mn, orn, pn, "bao nham A", "bao nham B")
_, _, _, _, _, msr, orsr, psr = thu(A_, B_, "sot", "mang", xuoi=False)
in_bang("chieu nguoc: bo sot nua B doan bo sot nua A", msr, orsr, psr, "bo sot B", "bo sot A")

print("\n" + "=" * 30, "chia phu: bay thuoc MIC doan ba thuoc chu")
_, _, _, _, _, mp, orp, pp = thu(A2, B2, "sot", "mang")
in_bang("bo sot bay thuoc MIC doan bo sot CIP NAL GEN", mp, orp, pp, "bo sot MIC", "bo sot chu")

print("\n" + "=" * 30, "nhom TRONG allele (khong vao phep thu chinh)")
selt, cAt, dAt, cBt, dBt, mt, ort_, pt = thu(A_, B_, "sot", "trong")
in_bang("bo sot nua A doan bo sot nua B, bo gen trong allele", mt, ort_, pt, "bo sot A", "bo sot B")

# ------------------------------------------------------------------ hoi quy co chinh
print("\n" + "=" * 30, "hoi quy logistic co chinh so o khang va so allele (bo gen mang allele)")
X = pd.DataFrame({"sot_A": (cA[sel] > 0).astype(float), "log_duB": np.log(dB[sel].astype(float)),
                  "log_allele": np.log(n_al[sel].astype(float))}, index=cA[sel].index)
yv = (cB[sel] > 0).astype(int).to_numpy()
if len(np.unique(yv)) < 2:
    hs, phq, lr = np.nan, np.nan, np.nan
    print(f"khong chay duoc: trong {len(yv)} bo gen xet, so bo co bo sot o nua B la {int(yv.sum())}, "
          f"nen bien phu thuoc chi co mot lop.")
else:
    mdl = LogisticRegression(max_iter=5000, C=1e6).fit(X.to_numpy(), yv)
    m0 = LogisticRegression(max_iter=5000, C=1e6).fit(X.to_numpy()[:, 1:], yv)

    def llf(m_, Xm):
        pr = np.clip(m_.predict_proba(Xm)[:, 1], 1e-12, 1 - 1e-12)
        return float((yv * np.log(pr) + (1 - yv) * np.log(1 - pr)).sum())

    lr = 2 * (llf(mdl, X.to_numpy()) - llf(m0, X.to_numpy()[:, 1:]))
    phq = float(chi2.sf(lr, 1)); hs = float(mdl.coef_[0][0])
    print(pd.Series({"he so sot_A": hs, "he so log_duB": float(mdl.coef_[0][1]),
                     "he so log_allele": float(mdl.coef_[0][2]), "thong ke ti so hop ly": lr,
                     "p": phq}).round(4).to_string())

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
cao = ms[0, 0] / max(ms[0].sum(), 1) > ms[1, 0] / max(ms[1].sum(), 1)
print(f"BE1 du doan: noi bo, bo gen mang allele co bo sot o nua A thi ti le bo sot o nua B cao hon, p duoi "
      f"0,05 -> {ms[0, 0] / max(ms[0].sum(), 1):.4f} so voi {ms[1, 0] / max(ms[1].sum(), 1):.4f}, p {ps:.5f} "
      f"-> {'dat' if cao and ps < 0.05 else 'TRUOT'}")
print(f"BE2 du doan: ti so chenh tu 3 -> {ors_:.3f} -> {'dat' if ors_ >= 3 else 'TRUOT'}")
caon = mn[0, 0] / max(mn[0].sum(), 1) > mn[1, 0] / max(mn[1].sum(), 1)
print(f"BE3 du doan: dieu tuong tu dung cho bao nham, p duoi 0,05 -> ti so chenh {orn:.3f}, p {pn:.5f} -> "
      f"{'dat' if caon and pn < 0.05 else 'TRUOT'}")
print(f"BE4 du doan: trong hoi quy co chinh, he so cua bo sot A duong voi p duoi 0,05 -> " +
      ("khong chay duoc (bien phu thuoc mot lop) -> TRUOT" if np.isnan(phq) else
       f"he so {hs:+.4f}, p {phq:.5f} -> {'dat' if hs > 0 and phq < 0.05 else 'TRUOT'}"))
print(f"BE5 du doan: ti so chenh noi bo nho hon 33 cua cohort ngoai -> {ors_:.3f} -> " +
      ("khong cham duoc (bang suy bien)" if not np.isfinite(ors_) else ('dat' if ors_ < 33 else 'TRUOT')))
print(f"BE6 du doan: chia phu KHONG dat p duoi 0,05 -> p {pp:.5f} -> {'dat' if not (pp < 0.05) else 'TRUOT'}")
ty = sot.to_numpy()[trong.to_numpy()].sum() / sot.to_numpy().sum()
print(f"BE7 du doan (duoc thong tin tu dot AM): tu 40 phan tram o bo sot noi bo nam o bo gen trong allele "
      f"-> {ty:.4f} ({int(sot.to_numpy()[trong.to_numpy()].sum())}/{int(sot.to_numpy().sum())}) -> "
      f"{'dat' if ty >= 0.40 else 'TRUOT'}")

# ------------------------------------------------------------------ danh sach
print("\n" + "=" * 30, "bo gen noi bo MANG allele sai o ca hai nua (chia chinh)")
ca2 = cA[sel].index[(cA[sel] > 0) & (cB[sel] > 0)]
for k in ca2:
    sa = " ".join(d for d in A_ if sot.at[k, d]); sb = " ".join(d for d in B_ if sot.at[k, d])
    print(f"  {k} | nam {s_int.year[k]} | bo sot A: {sa} | bo sot B: {sb} | allele: "
          f"{' '.join(sorted(al_by.get(k, set()) - NEN))}")
seln = ((dem(A_, 'nham')[1] >= 1) & (dem(B_, 'nham')[1] >= 1) & ~trong)
cAn, _ = dem(A_, "nham"); cBn, _ = dem(B_, "nham")
ca2n = cAn[seln].index[(cAn[seln] > 0) & (cBn[seln] > 0)]
print(f"\nbo gen noi bo MANG allele bao nham o ca hai nua: {len(ca2n)}")
for k in list(ca2n)[:12]:
    na = " ".join(d for d in A_ if nham.at[k, d]); nb = " ".join(d for d in B_ if nham.at[k, d])
    print(f"  {k} | nam {s_int.year[k]} | bao nham A: {na} | bao nham B: {nb} | allele: "
          f"{' '.join(sorted(al_by.get(k, set()) - NEN))}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print(f"(a) so bo gen trong tung tap xet: bo sot mang allele {int(sel.sum())}, bao nham mang allele "
      f"{int(seln.sum())}, bo sot trong allele {int(selt.sum())}")
print(f"(b) tong o bo sot noi bo {int(sot.to_numpy().sum())} (nua A {int(sot[A_].to_numpy().sum())}, "
      f"nua B {int(sot[B_].to_numpy().sum())}), tong o bao nham {int(nham.to_numpy().sum())}")
print(f"(c) bo gen noi bo co tu 3 o bo sot: {int((sot.sum(axis=1) >= 3).sum())} | tu 3 o bao nham: "
      f"{int((nham.sum(axis=1) >= 3).sum())}")
pb = sot.sum(axis=1).value_counts().sort_index()
print("(d) phan bo so o bo sot moi bo gen: " + ", ".join(f"{a} o: {b} bo" for a, b in pb.items() if a))

print("(e) SUC DO cua phep thu chinh: trong 183 bo gen mang allele co o khang o ca hai nua, so bo co bo "
      f"sot o nua B la {int((cB[sel] > 0).sum())}. Khi cot ay bang khong thi khong bang 2 nhan 2 nao co the "
      "co y nghia, bat ke lien he that su manh den dau.")
gia = np.array([[1, 3], [0, 179]])
print(f"   neu chi 1 trong 4 bo gen co bo sot o nua A cung bo sot o nua B thi p Fisher se la "
      f"{fisher_exact(gia)[1]:.5f}; voi 2 trong 4 thi {fisher_exact(np.array([[2, 2], [0, 179]]))[1]:.5f}.")
print("   nghia la phep thu co the dat neu hien tuong co that o cohort nay; no khong dat vi luat gan nhu "
      "khong sai o cac bo gen mang allele cua cohort noi bo.")
print(f"(f) o bo sot cua nua B ({int(sot[B_].to_numpy().sum())} o) nam o dau: "
      f"{int(sot[B_].to_numpy()[trong.to_numpy()].sum())} o o bo gen trong allele, "
      f"{int(sot[B_].to_numpy()[~trong.to_numpy()].sum())} o o bo gen mang allele.")
