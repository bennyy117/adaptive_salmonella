"""Dot V: phan hon cua mo hinh hoc o sulfisoxazole co phai chi la 'diem lien tuc hon diem nhi phan'.

  python code/gr1_catalog/part_v.py > results/gr1_catalog_20261208/part_v_console.txt

Chot truoc, viet trong tep nay truoc khi chay:
  V1. Mot luat xep hang tam thuong, 'co sul' lam bac nhat roi dem so ho gene khac lam bac hai,
      dong duoc it nhat MOT NUA phan hon +0,0191 AP cua hoi quy logistic o FIS.
  V2. Cung luat tam thuong do, o sau thuoc chinh con lai, khong lam mo hinh hoc bi thua them
      (tuc hieu AP cua LR tru luat tam thuong khong am qua 0,02 o thuoc nao).
Neu V1 dat thi phan hon o FIS khong phai tri thuc, chi la do thang do.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K   # noqa: E402

K.utf8()
rng = np.random.default_rng(20261208)
X, Y, serovar = K.load_external()
cat_sua = K.revise(K.audit(X, Y, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
SEROVARS = sorted(serovar.dropna().unique())


def boot(v, n=2000):
    v = np.asarray(v, float)
    d = rng.choice(v, size=(n, len(v)), replace=True).mean(axis=1)
    return float(v.mean()), float(np.quantile(d, .025)), float(np.quantile(d, .975))


rows = []
for d in K.DRUGS:
    y_all = Y[d].dropna()
    for held in SEROVARS:
        te = y_all.index[serovar.reindex(y_all.index) == held]
        if len(te) == 0:
            continue
        yte = y_all.loc[te].astype(int).to_numpy()
        if yte.sum() < 10 or (1 - yte).sum() < 10:
            continue
        tr = y_all.index[serovar.reindex(y_all.index) != held]
        ytr = y_all.loc[tr].astype(int).to_numpy()
        if len(np.unique(ytr)) < 2:
            continue
        p = LogisticRegression(C=1.0, max_iter=3000).fit(X.loc[tr], ytr).predict_proba(X.loc[te])[:, 1]
        r = K.rule_pred(X.loc[te], cat_sua, d).astype(float)
        # luat tam thuong: bac mot la co ho gene cua thuoc, bac hai la so ho gene khac mang theo
        other = [c for c in X.columns if c not in cat_sua[d]]
        n_other = X.loc[te, other].to_numpy().sum(axis=1).astype(float)
        grade = r + n_other / (n_other.max() + 1.0) * 0.5
        rows.append(dict(thuoc=d, serovar=held, n=len(te), R=int(yte.sum()),
                         ap_LR=average_precision_score(yte, p),
                         ap_luat=K.ap_tiebreak(yte, r),
                         ap_luat_dem=average_precision_score(yte, grade)))
V = pd.DataFrame(rows)
V.round(4).to_csv(K.OUT / "v_graded_rule.csv", index=False)
print(f"{len(V)} o du luc")
for name, a, b in (("LR tru luat nhi phan", V.ap_LR, V.ap_luat),
                   ("LR tru luat co dem", V.ap_LR, V.ap_luat_dem),
                   ("luat co dem tru luat nhi phan", V.ap_luat_dem, V.ap_luat)):
    m, lo, hi = boot((a - b).to_numpy())
    print(f"gop: {name}: {m:+.4f} [{lo:+.4f}; {hi:+.4f}]")
print("\ntheo thuoc:")
out = []
for d in sorted(V.thuoc.unique()):
    sub = V[V.thuoc == d]
    m1, l1, h1 = boot((sub.ap_LR - sub.ap_luat).to_numpy())
    m2, l2, h2 = boot((sub.ap_LR - sub.ap_luat_dem).to_numpy())
    out.append(dict(thuoc=d, o=len(sub), LR_tru_luat=round(m1, 4), lo1=round(l1, 4), hi1=round(h1, 4),
                    LR_tru_luat_dem=round(m2, 4), lo2=round(l2, 4), hi2=round(h2, 4),
                    dong_duoc=round(1 - m2 / m1, 3) if abs(m1) > 1e-9 else np.nan))
O = pd.DataFrame(out)
print(O.to_string(index=False)); O.to_csv(K.OUT / "v_by_drug.csv", index=False)
f = O[O.thuoc == "FIS"].iloc[0]
print(f"\nV1 du doan: luat co dem dong duoc tu mot nua phan hon o FIS -> dong duoc {f.dong_duoc:.1%} -> "
      f"{'dat' if f.dong_duoc >= 0.5 else 'TRUOT'}")
xau = O[(O.thuoc != "FIS") & (O.LR_tru_luat_dem < -0.02)]
print(f"V2 du doan: khong thuoc nao LR thua luat co dem qua 0,02 -> {list(xau.thuoc)} -> "
      f"{'dat' if len(xau) == 0 else 'TRUOT'}")
