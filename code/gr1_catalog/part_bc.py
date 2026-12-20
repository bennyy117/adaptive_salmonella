"""Dot BC: bo gen sai o nhom thuoc nay co sai o nhom thuoc kia khong (dem thu chin).

  python code/gr1_catalog/part_bc.py > results/gr1_catalog_20261208/part_bc_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_BC.md.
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
A_ = [d for d in K.DRUGS if d != "CIP"]
B_ = ["TIO", "CTX", "SXT", "TMP", "AZM", "KAN", "STR"]
print(f"nua A ({len(A_)} thuoc): {' '.join(A_)}\nnua B ({len(B_)} thuoc): {' '.join(B_)}")

Xe, Ye, sv = K.load_external()
AW = pd.read_csv(OUT / "aw_nhan.csv", dtype=str).set_index("Unnamed: 0")
BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"'))
             for t in str(s if isinstance(s, str) else "").strip('"').split(",") if t.strip()}
         for k, s in zip(rc.key, rc.AMR_genotypes)}
keys = Xe.index
NEN = {"mdsA", "mdsB"}
n_al = pd.Series({k: len(al_by.get(k, set()) - NEN) for k in keys})
trong = n_al == 0

lab = pd.DataFrame(index=keys, dtype=float)
for d in A_ + B_:
    lab[d] = Ye[d].reindex(keys) if d in K.DRUGS else pd.to_numeric(AW[d].reindex(keys), errors="coerce")
pred = pd.DataFrame({d: [d in set().union(*([thuoc_of.get(a, set()) for a in al_by.get(k, set())] or [set()]))
                         for k in keys] for d in A_ + B_}, index=keys)


def dem(cols, loai):
    L = lab[cols].notna(); T = lab[cols] > 0; P = pred[cols]
    if loai == "sot":
        co = (L & T & ~P).sum(axis=1); du = (L & T).sum(axis=1)
    else:
        co = (L & ~T & P).sum(axis=1); du = (L & ~T).sum(axis=1)
    return co, du


tab = {}
for loai in ("sot", "nham"):
    cA, dA = dem(A_, loai); cB, dB = dem(B_, loai)
    tab[loai] = pd.DataFrame({"soA": cA, "duA": dA, "soB": cB, "duB": dB, "n_allele": n_al,
                              "trong": trong, "serovar": sv.reindex(keys)})
pd.concat(tab, axis=1).to_csv(OUT / "bc_bo_gen.csv")


def thu(loai, nhom, xuoi=True):
    t = tab[loai]
    q = t[(t.duA >= 1) & (t.duB >= 1) & (t.trong if nhom == "trong" else ~t.trong)]
    x = (q.soA > 0) if xuoi else (q.soB > 0)
    y = (q.soB > 0) if xuoi else (q.soA > 0)
    m = np.array([[int((x & y).sum()), int((x & ~y).sum())],
                  [int((~x & y).sum()), int((~x & ~y).sum())]])
    orr, p = fisher_exact(m)
    return q, m, orr, p


def in_bang(ten, m, orr, p, nhanA, nhanB):
    print(f"\n{ten}")
    print(pd.DataFrame(m, index=[f"co {nhanA}", f"khong {nhanA}"],
                       columns=[f"co {nhanB}", f"khong {nhanB}"]).to_string())
    print(f"  ti so chenh {orr:.3f} | p Fisher {p:.5f} | n = {m.sum()}")


print("\n" + "=" * 30, "phep thu chinh, bo gen MANG allele")
qs, ms, ors_, ps = thu("sot", "mang")
in_bang("bo sot nua A doan bo sot nua B", ms, ors_, ps, "bo sot A", "bo sot B")
print(f"  ti le bo gen co bo sot o B: khi co bo sot o A {ms[0, 0] / max(ms[0].sum(), 1):.4f} | "
      f"khi khong {ms[1, 0] / max(ms[1].sum(), 1):.4f}")
qn, mn, orn, pn = thu("nham", "mang")
in_bang("bao nham nua A doan bao nham nua B", mn, orn, pn, "bao nham A", "bao nham B")
qsr, msr, orsr, psr = thu("sot", "mang", xuoi=False)
in_bang("chieu nguoc: bo sot nua B doan bo sot nua A", msr, orsr, psr, "bo sot B", "bo sot A")

print("\n" + "=" * 30, "nhom TRONG allele (khong vao phep thu chinh)")
qt, mt, ort_, pt = thu("sot", "trong")
in_bang("bo sot nua A doan bo sot nua B, bo gen trong allele", mt, ort_, pt, "bo sot A", "bo sot B")
tt = tab["sot"]
qq = tt[tt.trong]
print(f"  bo gen trong allele: {len(qq)} | tong o khang {int(qq.duA.sum() + qq.duB.sum())} | "
      f"tong o bo sot {int(qq.soA.sum() + qq.soB.sum())} | bang nhau: "
      f"{bool((qq.soA == qq.duA).all() and (qq.soB == qq.duB).all())}")

# ------------------------------------------------------------------ hoi quy co chinh
print("\n" + "=" * 30, "hoi quy logistic co chinh so o khang va so allele (bo gen mang allele)")
X = pd.DataFrame({"sot_A": (qs.soA > 0).astype(float), "log_duB": np.log(qs.duB.astype(float)),
                  "log_allele": np.log(qs.n_allele.astype(float))}, index=qs.index)
yv = (qs.soB > 0).astype(int).to_numpy()
mdl = LogisticRegression(penalty=None, max_iter=5000).fit(X.to_numpy(), yv)
hs = float(mdl.coef_[0][0])
# p bang kiem dinh ti so hop ly (bo bien sot_A ra)
m0 = LogisticRegression(penalty=None, max_iter=5000).fit(X.to_numpy()[:, 1:], yv)


def llf(m_, Xm):
    pr = np.clip(m_.predict_proba(Xm)[:, 1], 1e-12, 1 - 1e-12)
    return float((yv * np.log(pr) + (1 - yv) * np.log(1 - pr)).sum())


lr = 2 * (llf(mdl, X.to_numpy()) - llf(m0, X.to_numpy()[:, 1:]))
phq = float(chi2.sf(lr, 1))
print(pd.Series({"he so sot_A": hs, "he so log_duB": float(mdl.coef_[0][1]),
                 "he so log_allele": float(mdl.coef_[0][2]), "thong ke ti so hop ly": lr,
                 "p": phq}).round(4).to_string())

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
cao = ms[0, 0] / max(ms[0].sum(), 1) > ms[1, 0] / max(ms[1].sum(), 1)
print(f"BC1 du doan: bo gen mang allele co bo sot o nua A thi ti le bo sot o nua B cao hon, p duoi 0,05 -> "
      f"{ms[0, 0] / max(ms[0].sum(), 1):.4f} so voi {ms[1, 0] / max(ms[1].sum(), 1):.4f}, p {ps:.5f} -> "
      f"{'dat' if cao and ps < 0.05 else 'TRUOT'}")
print(f"BC2 du doan: ti so chenh tu 3 -> {ors_:.3f} -> {'dat' if ors_ >= 3 else 'TRUOT'}")
caon = mn[0, 0] / max(mn[0].sum(), 1) > mn[1, 0] / max(mn[1].sum(), 1)
print(f"BC3 du doan: dieu tuong tu dung cho bao nham, p duoi 0,05 -> ti so chenh {orn:.3f}, p {pn:.5f} -> "
      f"{'dat' if caon and pn < 0.05 else 'TRUOT'}")
print(f"BC4 du doan: trong hoi quy co chinh, he so cua bo sot A duong voi p duoi 0,05 -> he so {hs:+.4f}, "
      f"p {phq:.5f} -> {'dat' if hs > 0 and phq < 0.05 else 'TRUOT'}")
tuyet = bool((qq.soA == qq.duA).all() and (qq.soB == qq.duB).all())
print(f"BC5 (khong phai phep thu moi) du doan: voi nhom trong allele, moi o khang deu la o bo sot -> "
      f"{tuyet} -> {'dat' if tuyet else 'TRUOT'}")
caor = msr[0, 0] / max(msr[0].sum(), 1) > msr[1, 0] / max(msr[1].sum(), 1)
print(f"BC6 du doan: chieu nguoc cung cho p duoi 0,05 -> p {psr:.5f} -> "
      f"{'dat' if caor and psr < 0.05 else 'TRUOT'}")

# ------------------------------------------------------------------ danh sach
print("\n" + "=" * 30, "bo gen MANG allele sai o ca hai nua")
ca2 = qs[(qs.soA > 0) & (qs.soB > 0)]
for k in ca2.index:
    sa = " ".join(d for d in A_ if lab.at[k, d] == 1 and not pred.at[k, d])
    sb = " ".join(d for d in B_ if lab.at[k, d] == 1 and not pred.at[k, d])
    print(f"  {k} | {sv.get(k)} | bo sot A: {sa} | bo sot B: {sb} | allele: "
          f"{' '.join(sorted(al_by.get(k, set()) - NEN))}")
ca2n = qn[(qn.soA > 0) & (qn.soB > 0)]
print(f"\nbo gen MANG allele bao nham o ca hai nua: {len(ca2n)}")
for k in ca2n.index[:15]:
    na = " ".join(d for d in A_ if lab.at[k, d] == 0 and pred.at[k, d])
    nb = " ".join(d for d in B_ if lab.at[k, d] == 0 and pred.at[k, d])
    print(f"  {k} | {sv.get(k)} | bao nham A: {na} | bao nham B: {nb}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print(f"(a) nua B bi streptomycin chi phoi: {int((lab.STR > 0).sum())} o khang tren "
      f"{int((lab[B_] > 0).sum().sum())} o khang cua nua B")
qb = qs.copy()
cB2, dB2 = dem([d for d in B_ if d != "STR"], "sot")
qb["soB2"] = cB2.reindex(qb.index); qb["duB2"] = dB2.reindex(qb.index)
qb = qb[qb.duB2 >= 1]
x = qb.soA > 0; y = qb.soB2 > 0
m2 = np.array([[int((x & y).sum()), int((x & ~y).sum())], [int((~x & y).sum()), int((~x & ~y).sum())]])
o2, p2 = fisher_exact(m2)
print(f"(b) bo streptomycin ra khoi nua B: ti so chenh {o2:.3f}, p {p2:.5f}, n {m2.sum()}")
print(f"(c) so bo gen trong tung tap xet: bo sot mang allele {len(qs)}, bao nham mang allele {len(qn)}, "
      f"bo sot trong allele {len(qt)}")
