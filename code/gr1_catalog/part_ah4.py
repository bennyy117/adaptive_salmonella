"""Dot AH, phan bon: neu dat 34 o ay sang mot ben thi cac con so cua ca du an doi bao nhieu.

  python code/gr1_catalog/part_ah4.py > results/gr1_catalog_20261208/part_ah4_console.txt

Khong co du doan chot truoc. Day la phep tinh hau qua, va em goi dung ten no: neu bon duong doc
dec lap deu noi bo gen khong mang gene nao, thi 34 o ay do luong duoc kieu hinh chu khong do luong
duoc luat tra gene, va moi ti le bo sot cua luat trong ca du an deu bi chung lam phong len.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd

from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc); M = Xacc[:, band]
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
t_gen = C.genome_table(s)
kt = t_gen.index[t_gen.nFN.values > 0]
la_kt = s.index.isin(kt)
KW = dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)


def top_k(p, k):
    out = np.zeros(len(p), bool)
    if k > 0:
        out[np.argsort(-p)[:min(k, len(p))]] = True
    return out


rows, con = [], []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    r_all = K.rule_pred(Xfam, cat_sua, d)
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        p = LogisticRegression(**KW).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
        t = y[te] == 1; r = r_all[te]; kg = la_kt[te]
        khop = top_k(p, int(r.sum()))
        rows.append(dict(thuoc=d, thoi_ky=e, R=int(t.sum()),
                         R_sach=int((t & ~kg).sum()),
                         luat_FN=int((t & ~r).sum()),
                         luat_FN_kt=int((t & ~r & kg).sum()),
                         luat_FN_sach=int((t & ~r & ~kg).sum()),
                         mh_FN=int((t & ~khop).sum()),
                         mh_FN_kt=int((t & ~khop & kg).sum()),
                         mh_FN_sach=int((t & ~khop & ~kg).sum())))
        for i in np.where(t & ~r & ~kg)[0]:
            g = s.index[te][i]
            con.append(dict(thuoc=d, thoi_ky=e, genome=g,
                            ho=" ".join(Xfam.columns[Xfam.loc[g].to_numpy() > 0]),
                            mic=float(s[f"{d}_mic"].loc[g]), p_mo_hinh=round(float(p[i]), 4)))
A = pd.DataFrame(rows)
A.to_csv(OUT / "ah4_hau_qua.csv", index=False)
print("tung thuoc va thoi ky:")
print(A.to_string(index=False))

print("\n" + "=" * 30, "gop ca hai thoi ky")
g = A.groupby("thoi_ky").sum(numeric_only=True)
g.loc["gop"] = A.sum(numeric_only=True)
for n in ("luat", "mh"):
    g[f"{n}_bo_sot"] = (g[f"{n}_FN"] / g.R).round(4)
    g[f"{n}_bo_sot_sach"] = (g[f"{n}_FN_sach"] / g.R_sach).round(4)
print(g[["R", "R_sach", "luat_FN", "luat_FN_kt", "luat_FN_sach", "luat_bo_sot", "luat_bo_sot_sach",
         "mh_FN", "mh_FN_kt", "mh_FN_sach", "mh_bo_sot", "mh_bo_sot_sach"]].to_string())

for n, ten in (("luat", "luat tra gene"), ("mh", "L1 o ngan sach bang luat")):
    for cot, nhan in ((("FN", "R"), "tinh ca 34 o"), (("FN_sach", "R_sach"), "dat 34 o sang mot ben")):
        k = int(g.loc["gop", f"{n}_{cot[0]}"]); nn = int(g.loc["gop", cot[1]])
        lo, hi = K.wilson(k, nn)
        print(f"{ten}, {nhan}: {k} tren {nn} o = {k / nn:.4f} [{lo:.4f}; {hi:.4f}]")

tong = int(g.loc["gop", "luat_FN"]); kt_ = int(g.loc["gop", "luat_FN_kt"])
print(f"\n{kt_} tren {tong} o ma luat bo sot ({kt_ / tong:.1%}) thuoc cac bo gen ma bon duong doc "
      f"lap deu khong thay gene nao.")
print(f"con lai {tong - kt_} o. Day la cac o duy nhat noi duoc gi ve danh muc:")
CN = pd.DataFrame(con)
CN.to_csv(OUT / "ah4_o_con_lai.csv", index=False)
print(CN.to_string(index=False) if len(CN) else "  (khong con o nao)")

print("\n" + "=" * 30, "mo hinh co doi ngoi khong")
for e in ("cu", "moi", "gop"):
    r_ = g.loc[e]
    print(f"{e}: tinh ca 34 o thi luat {int(r_.luat_FN)} so voi mo hinh {int(r_.mh_FN)}; "
          f"dat sang mot ben thi luat {int(r_.luat_FN_sach)} so voi mo hinh {int(r_.mh_FN_sach)}")
