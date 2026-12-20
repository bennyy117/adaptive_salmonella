"""Dot DM: o dung cho luat hong, co gi hoc duoc khong (dem thu hai muoi ba).

  /c/Python313/python.exe code/gr1_era/part_dm.py > results/gr1_era_20261210/part_dm_console.txt

Moi dinh nghia chep tu results/gr1_era_20261210/PREREGISTRATION_DM.md. Cach chon C chep tu part_co.py.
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
OUT = ROOT / "results/gr1_era_20261210"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
NGUONG = 10
Xe, Ye, sv = K.load_external()
Xi, Yi, _, _ = K.load_internal()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
HO = list(Xi.columns)


def l1(c):
    return LogisticRegression(penalty="l1", solver="liblinear", C=c, max_iter=5000, tol=1e-6, random_state=0)


rows = []
for d in K.PRIMARY:
    out = {}
    for ten, X, Y in (("noi", Xi, Yi), ("ngoai", Xe, Ye)):
        y = Y[d].dropna(); Xs = X.loc[y.index]
        lu = K.rule_pred(Xs, CAT, d)
        m = ~lu
        out[ten] = (Xs[m].to_numpy().astype(float), (y.to_numpy()[m] > 0).astype(int))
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
                p = l1(c).fit(Xtr[tr], ytr[tr]).predict_proba(Xtr[va])[:, 1]
                sc.append(roc_auc_score(ytr[va], p))
            if sc and np.mean(sc) > best:
                best, bc = float(np.mean(sc)), c
        mdl = l1(bc).fit(Xtr, ytr)
        p = mdl.predict_proba(Xte)[:, 1]
        r["C"] = bc; r["auc_cv_noi"] = best
        r["auc_ngoai"] = roc_auc_score(yte, p) if yte.sum() and (yte == 0).sum() else np.nan
        k = int(yte.sum())
        thu = np.argsort(-p)[:k]
        r["bat_duoc"] = int(yte[thu].sum())
        co = mdl.coef_[0]
        r["ho_manh_nhat"] = HO[int(np.argmax(np.abs(co)))] if np.abs(co).max() > 0 else "(khong he so nao)"
        r["so_ho_khac_khong"] = int((co != 0).sum())
    rows.append(r)
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "dm_nhom_luat_am.csv", index=False)
pd.set_option("display.width", 240)
print(T.round(3).to_string(index=False))
du = T[T.R_ngoai >= NGUONG]
print(f"\nthuoc du dieu kien (it nhat {NGUONG} ca khang trong nhom luat am ngoai cohort): {list(du.thuoc)}")

print("\n" + "=" * 30, "cham du doan")
if len(du) < 2:
    print("DM2, DM3: khong phai phep thu (luat rong chot truoc)")
else:
    w = du.R_ngoai / du.R_ngoai.sum()
    gop = float((du.auc_ngoai * w).sum())
    print(f"DM1 du doan: dien tich ROC gop duoi 0,70 -> {gop:.4f} -> {'dat' if gop < 0.70 else 'TRUOT'}")
    n2 = int((du.auc_ngoai >= 0.70).sum())
    print(f"DM2 du doan: it nhat mot thuoc tu 0,70 tro len -> {n2} ({dict(zip(du.thuoc, du.auc_ngoai.round(3)))}) -> "
          f"{'dat' if n2 >= 1 else 'TRUOT'}")
    bat, tong = int(du.bat_duoc.sum()), int(du.R_ngoai.sum())
    print(f"DM3 du doan: o ngan sach bang so ca khang, bat duoc duoi mot nua -> {bat} tren {tong} -> "
          f"{'dat' if bat < tong / 2 else 'TRUOT'}")
    ho = list(du.ho_manh_nhat)
    print(f"DM4 du doan: ho manh nhat khac nhau giua ba thuoc -> {dict(zip(du.thuoc, ho))} -> "
          f"{'dat' if len(set(ho)) == len(ho) else 'TRUOT'}")
