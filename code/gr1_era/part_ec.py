"""Dot EC: gop nhieu dau hieu khong can nhan lai thi co co khong (dem thu hai muoi sau).

  /c/Python313/python.exe code/gr1_era/part_ec.py > results/gr1_era_20261213/part_ec_console.txt

Moi dinh nghia chep tu results/gr1_era_20261213/PREREGISTRATION_EC.md.
"""
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261213"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
REPS, HAT = 200, 20261213
s, _, _ = C.load()
k150 = s.k150
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
M = pd.read_csv(ROOT / "results/gr1_reannot_20261120/a11_internal_meta.csv", dtype={"key": str}).set_index("key")
COT = ["asm_stats_length_bp", "asm_stats_n_contig", "asm_stats_contig_n50"]
for c in COT:
    M[c] = pd.to_numeric(M[c], errors="coerce")
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
am = set(); sot = set()
for d in K.PRIMARY:
    y = Yi[d].dropna(); lu = K.rule_pred(Xi.loc[y.index], CAT, d)
    am |= set(y.index[~lu]); sot |= set(y.index[(y.to_numpy() > 0) & ~lu])
ids = sorted(am)
yv = np.array([k in sot for k in ids]).astype(int)
cl = k150.reindex(ids)
nhom_co = pd.Series([0] * len(ids), index=ids)
dem_nhom = {}
for k in Xi.index:
    dem_nhom[ALS.get(str(k), "")] = dem_nhom.get(ALS.get(str(k), ""), 0) + 1
F = pd.DataFrame(index=ids)
for c in COT:
    F[c] = M.loc[ids, c].to_numpy()
    g = F[c].groupby(cl.values)
    med = g.transform("median"); mad = g.transform(lambda v: (v - v.median()).abs().median())
    F[c + "_z"] = (F[c].to_numpy() - med.to_numpy()) / np.where(mad.to_numpy() > 0, mad.to_numpy(), 1.0)
F["co_nhom_sinh_doi"] = [dem_nhom.get(ALS.get(str(k), ""), 0) for k in ids]
F["co_cum_k150"] = cl.map(cl.value_counts()).to_numpy()
F["so_allele"] = [len(ALS.get(str(k), "").split()) if ALS.get(str(k), "") else 0 for k in ids]
F = F.fillna(F.median(numeric_only=True))
X = F.to_numpy(dtype=float)
print(f"{X.shape[0]} bo gen, {X.shape[1]} dac trung, {int(yv.sum())} ca duong")
print("dac trung:", list(F.columns))


def l1(c):
    return LogisticRegression(penalty="l1", solver="liblinear", C=c, max_iter=5000, tol=1e-6, random_state=0)


def cv_long(Xm, y, hat=0):
    ngoai = StratifiedKFold(5, shuffle=True, random_state=hat)
    p = np.zeros(len(y))
    for tr, te in ngoai.split(Xm, y):
        best, bc = -1, CS[0]
        trong = StratifiedKFold(5, shuffle=True, random_state=hat)
        for c in CS:
            sc = []
            for a, b in trong.split(Xm[tr], y[tr]):
                if y[tr][a].sum() == 0 or y[tr][b].sum() == 0:
                    continue
                sc.append(roc_auc_score(y[tr][b], l1(c).fit(Xm[tr][a], y[tr][a]).predict_proba(Xm[tr][b])[:, 1]))
            if sc and np.mean(sc) > best:
                best, bc = float(np.mean(sc)), c
        p[te] = l1(bc).fit(Xm[tr], y[tr]).predict_proba(Xm[te])[:, 1]
    return p


p = cv_long(X, yv)
auc = roc_auc_score(yv, p)
pd.DataFrame(dict(bo_gen=ids, diem=p, bi_bo_sot=yv)).round(5).to_csv(OUT / "ec_diem_khong_can_nhan.csv", index=False)
rng = np.random.default_rng(HAT)
null = []
for _ in range(REPS):
    yp = rng.permutation(yv)
    null.append(roc_auc_score(yp, cv_long(X, yp)))
q95 = float(np.percentile(null, 95))
print(f"\ndien tich ROC CV long nhau: {auc:.4f}; doi chung hoan vi {REPS} lan: trung vi {np.median(null):.4f}, "
      f"phan vi 95 {q95:.4f}")
EB = pd.read_csv(OUT / "eb_co_khong_can_nhan.csv")
tot_eb = float(EB.auc.max())
k = int(round(0.05 * len(ids)))
bat = int(yv[np.argsort(-p)[:k]].sum())
print(f"o ngan sach 5 phan tram ({k} bo gen): bat duoc {bat} tren {int(yv.sum())} ca bo sot")

print("\n" + "=" * 30, "cham du doan")
print(f"EC1 du doan: dien tich ROC duoi 0,75 -> {auc:.4f} -> {'dat' if auc < 0.75 else 'TRUOT'}")
print(f"EC2 du doan: cao hon phan vi 95 cua hoan vi -> {auc:.4f} so {q95:.4f} -> {'dat' if auc > q95 else 'TRUOT'}")
print(f"EC3 du doan: khong cao hon dac trung tot nhat cua EB qua 0,05 -> {auc:.4f} so {tot_eb:.4f} -> "
      f"{'dat' if auc - tot_eb <= 0.05 else 'TRUOT'}")
print(f"EC4 du doan: o ngan sach 5 phan tram bat duoc duoi mot nua -> {bat} tren {int(yv.sum())} -> "
      f"{'dat' if bat < yv.sum() / 2 else 'TRUOT'}")
