"""Dot BY: bat dong giua mo hinh va luat, mot chuong bao khong can nhan (dem thu muoi sau).

  /c/Python313/python.exe code/gr1_era/part_by.py > results/gr1_era_20261208/part_by_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BY.md. Khong gian (a) doc tu br_diem.pkl (dot BR);
khong gian (e) khop lai voi C da chon o dot BT, du doan CV ben trong thoi ky huan luyen nhu cv_trong cua part_br.py.
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.to_numpy() <= 2016
M = Xacc[:, C.band(Xacc)]
XE = np.column_stack([M, Xfam.to_numpy().astype(float)])
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
DR = list(K.PRIMARY)
LUAT = {d: K.rule_pred(Xfam, CAT, d) for d in DR}


def fit(X, c, tr, y):
    return LogisticRegression(max_iter=5000, solver="liblinear", penalty="l1", C=c, random_state=0).fit(X[tr], y[tr])


def cv_trong(X, c, tr, y, hat=20261214):
    perm = np.random.default_rng(hat).permutation(tr)
    pr = np.full(len(y), np.nan)
    for f_ in range(5):
        te = perm[f_::5]
        pr[te] = fit(X, c, np.setdiff1d(tr, te), y).predict_proba(X[te])[:, 1]
    return pr[tr]


rows = []
# khong gian (a): doc tu br_diem.pkl
for r in pd.read_pickle(OUT / "br_diem.pkl"):
    if not r["cau_hinh"].startswith("noi bo"):
        continue
    d, e = r["thuoc"], r["thoi_ky"]
    ok = Y[d].notna().to_numpy(); m_ = old if e == "cu" else ~old
    te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
    assert len(te) == len(r["pk"]) and len(tr) == len(r["pcv"])
    rows.append(dict(khong_gian="(a)", thuoc=d, thoi_ky=e, n_tr=len(tr), n_te=len(te),
                     bd_nen=int(((r["pcv"] >= .5) != LUAT[d][tr]).sum()),
                     bd_trien_khai=int(((r["pk"] >= .5) != LUAT[d][te]).sum())))
# khong gian (e): khop lai
BT = pd.read_csv(OUT / "bt_ba_khong_gian.csv")
for d in DR:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        c = float(BT[(BT.khong_gian == "(e) accessory cong 30 ho") & (BT.thuoc == d) & (BT.thoi_ky == e)].C.iloc[0])
        pk = fit(XE, c, tr, y).predict_proba(XE[te])[:, 1]
        pcv = cv_trong(XE, c, tr, y)
        rows.append(dict(khong_gian="(e)", thuoc=d, thoi_ky=e, n_tr=len(tr), n_te=len(te),
                         bd_nen=int(((pcv >= .5) != LUAT[d][tr]).sum()),
                         bd_trien_khai=int(((pk >= .5) != LUAT[d][te]).sum())))
    print(f"   ... (e) {d} xong", flush=True)
S = pd.DataFrame(rows)
S["ti_le_nen"] = S.bd_nen / S.n_tr; S["ti_le_trien_khai"] = S.bd_trien_khai / S.n_te
S["ti_so"] = S.ti_le_trien_khai / S.ti_le_nen.where(S.ti_le_nen > 0)
S.round(4).to_csv(OUT / "by_chuong_bao.csv", index=False)
pd.set_option("display.width", 200)
print(S.round(4).to_string(index=False))

G = S.groupby(["khong_gian", "thoi_ky"])[["bd_nen", "n_tr", "bd_trien_khai", "n_te"]].sum()
G["nen"] = G.bd_nen / G.n_tr; G["trien_khai"] = G.bd_trien_khai / G.n_te; G["ti_so"] = G.trien_khai / G.nen
print("\n" + "=" * 30, "gop bay thuoc")
print(G.round(4).to_string())

br = pd.read_csv(OUT / "br_cho_cat_bang_nhau.csv")
br = br[br.cau_hinh.str.startswith("noi bo") & (br.thoi_ky == "moi")].set_index("thuoc")
pen = ((br.FNk_q - br.FNn_q) / br.R).reindex(DR)
qa = S[(S.khong_gian == "(a)") & (S.thoi_ky == "moi")].set_index("thuoc").reindex(DR)
tang = qa.ti_le_trien_khai - qa.ti_le_nen
rho = spearmanr(tang, pen).correlation
print("\nmuc tang bat dong (a, chieu xuoi) theo thuoc:", tang.round(4).to_dict())
print("muc phat o cho cat bang nhau (dot BR) theo thuoc:", pen.round(4).to_dict())
print(f"Spearman {rho:.3f}")

print("\n" + "=" * 30, "cham du doan")
r1 = float(G.loc[("(a)", "moi"), "ti_so"]); r2 = float(G.loc[("(e)", "moi"), "ti_so"]); r4 = float(G.loc[("(a)", "cu"), "ti_so"])
print(f"BY1 du doan: (a) chieu xuoi, ti so chuong it nhat 1,5 -> {r1:.3f} -> {'dat' if r1 >= 1.5 else 'TRUOT'}")
print(f"BY2 du doan: (e) chieu xuoi, ti so chuong nhieu nhat 1,2 -> {r2:.3f} -> {'dat' if r2 <= 1.2 else 'TRUOT'}")
print(f"BY3 du doan: Spearman it nhat 0,5 -> {rho:.3f} -> {'dat' if rho >= 0.5 else 'TRUOT'}")
print(f"BY4 du doan: (a) chieu nguoc, ti so chuong duoi 1,5 -> {r4:.3f} -> {'dat' if r4 < 1.5 else 'TRUOT'}")
