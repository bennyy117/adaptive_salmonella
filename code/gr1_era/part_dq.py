"""Dot DQ: muc allele co vuot duoc tran khong, o dung cho luat ho gene hong (dem thu hai muoi tu).

  /c/Python313/python.exe code/gr1_era/part_dq.py > results/gr1_era_20261211/part_dq_console.txt

Moi dinh nghia chep tu results/gr1_era_20261211/PREREGISTRATION_DQ.md. Giao thuc chep tu part_dm.py, chi doi dac trung.
"""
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
OUT = ROOT / "results/gr1_era_20261211"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K     # noqa: E402
import allele as AL  # noqa: E402

K.utf8()
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
NGUONG = 10
Xe, Ye, sv = K.load_external()
Xi, Yi, _, _ = K.load_internal()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
A, _ = AL.load()
print(f"ma tran allele: {A.shape[1]} cot, so voi 30 cot ho gene")


def l1(c):
    return LogisticRegression(penalty="l1", solver="liblinear", C=c, max_iter=5000, tol=1e-6, random_state=0)


rows = []
for d in K.PRIMARY:
    out = {}
    for ten, X, Y in (("noi", Xi, Yi), ("ngoai", Xe, Ye)):
        y = Y[d].dropna(); Xs = X.loc[y.index]
        m = ~K.rule_pred(Xs, CAT, d)
        ids = y.index[m]
        out[ten] = (A.reindex(ids).to_numpy().astype(float), (y.to_numpy()[m] > 0).astype(int))
        assert not np.isnan(out[ten][0]).any()
    Xtr, ytr = out["noi"]; Xte, yte = out["ngoai"]
    r = dict(thuoc=d, n_noi=len(ytr), R_noi=int(ytr.sum()), n_ngoai=len(yte), R_ngoai=int(yte.sum()))
    if ytr.sum() >= 2 and yte.sum() >= 1:
        best, bc = -1, CS[0]
        skf = StratifiedKFold(5, shuffle=True, random_state=0)
        for c in CS:
            sc = []
            for tr, va in skf.split(Xtr, ytr):
                if ytr[tr].sum() == 0 or ytr[va].sum() == 0:
                    continue
                sc.append(roc_auc_score(ytr[va], l1(c).fit(Xtr[tr], ytr[tr]).predict_proba(Xtr[va])[:, 1]))
            if sc and np.mean(sc) > best:
                best, bc = float(np.mean(sc)), c
        mdl = l1(bc).fit(Xtr, ytr)
        p = mdl.predict_proba(Xte)[:, 1]
        r["C"] = bc; r["auc_cv_noi"] = best
        r["auc_ngoai"] = roc_auc_score(yte, p) if yte.sum() and (yte == 0).sum() else np.nan
        k = int(yte.sum()); r["bat_duoc"] = int(yte[np.argsort(-p)[:k]].sum())
        co = mdl.coef_[0]
        r["allele_manh_nhat"] = A.columns[int(np.argmax(np.abs(co)))] if np.abs(co).max() > 0 else "(khong he so nao)"
        r["so_allele_khac_khong"] = int((co != 0).sum())
    rows.append(r)
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "dq_allele_nhom_luat_am.csv", index=False)
pd.set_option("display.width", 240)
print(T.round(3).to_string(index=False))
du = T[T.R_ngoai >= NGUONG]
print(f"\nthuoc du dieu kien: {list(du.thuoc)}")
w = du.R_ngoai / du.R_ngoai.sum()
gop = float((du.auc_ngoai * w).sum())
bat = int(du.bat_duoc.sum()); tong = int(du.R_ngoai.sum())
print(f"gop ba thuoc: dien tich ROC {gop:.4f} (muc ho gene o dot DM: 0,4811), bat duoc {bat} tren {tong} (muc ho: 0)")

print("\n" + "=" * 30, "cham du doan")
print(f"DQ1 du doan: gop van duoi 0,70 -> {gop:.4f} -> {'dat' if gop < 0.70 else 'TRUOT'}")
print(f"DQ2 du doan: cao hon 0,4811 cua muc ho gene -> {gop:.4f} -> {'dat' if gop > 0.4811 else 'TRUOT'}")
print(f"DQ3 du doan: bat duoc nhieu hon 0 -> {bat} -> {'dat' if bat > 0 else 'TRUOT'}")
n4 = int((du.auc_ngoai >= 0.70).sum())
print(f"DQ4 du doan: khong thuoc nao dat 0,70 -> {dict(zip(du.thuoc, du.auc_ngoai.round(3)))} -> "
      f"{'dat' if n4 == 0 else 'TRUOT'}")
