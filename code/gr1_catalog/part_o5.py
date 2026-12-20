"""Bo sung O5 (LAM SAU): phan hon cua mo hinh hoc o sulfisoxazole den tu dau.

  python code/gr1_catalog/part_o5.py > results/gr1_catalog_20261208/part_o5_console.txt
"""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
import cat as K

K.utf8()
X, Y, serovar = K.load_external()
a = K.audit(X, Y, K.CN.FAM_DRUG)
cat_sua = K.revise(a, K.CN.FAM_DRUG)

y = Y["FIS"].dropna()
sul = X.loc[y.index, "sul"].to_numpy() > 0
yb = y.to_numpy() > 0
print(f"FIS: {len(y)} nhan, {int(yb.sum())} khang | mang sul {int(sul.sum())}")
print(f"khang ma khong mang sul (bo sot cua luat): {int((yb & ~sul).sum())}")
print(f"mang sul ma khong khang (bao nham): {int((~yb & sul).sum())}")
miss = y.index[yb & ~sul]
print("serovar cua cac ca bo sot:", serovar.reindex(miss).value_counts().to_dict())
print("ho gene khac mang theo o cac ca bo sot (so bo gen tren", len(miss), "):")
print(X.loc[miss].sum().sort_values(ascending=False).head(12).to_string())
print("so sanh voi nen (khong sul, khong khang):")
nen = y.index[~yb & ~sul]
print((X.loc[nen].mean() * 100).round(1).sort_values(ascending=False).head(12).to_string())

print("=" * 30, "trong so cua LR cho FIS, huan luyen tren toan bo cohort ngoai")
m = LogisticRegression(C=1.0, max_iter=3000).fit(X.loc[y.index], yb.astype(int))
w = pd.Series(m.coef_[0], index=X.columns).sort_values()
print("10 ho co trong so am nhat:"); print(w.head(10).round(3).to_string())
print("10 ho co trong so duong nhat:"); print(w.tail(10).round(3).to_string())
w.round(4).to_csv(K.OUT / "o5_fis_weights.csv")

print("=" * 30, "luat sul cong mot ho lien ket, do ngoai mau theo serovar")
SEROVARS = sorted(serovar.dropna().unique())
rows = []
for extra in [None] + list(X.columns):
    fams = ["sul"] + ([extra] if extra else [])
    tot = dict(FN=0, FP=0, TP=0, TN=0)
    for held in SEROVARS:
        te = y.index[serovar.reindex(y.index) == held]
        if len(te) == 0:
            continue
        p = X.loc[te, fams].to_numpy().max(axis=1) > 0
        t = y.loc[te].to_numpy() > 0
        tot["TP"] += int((t & p).sum()); tot["FN"] += int((t & ~p).sum())
        tot["FP"] += int((~t & p).sum()); tot["TN"] += int((~t & ~p).sum())
    f1 = 2 * tot["TP"] / max(2 * tot["TP"] + tot["FN"] + tot["FP"], 1)
    rows.append(dict(them=extra or "(chi sul)", **tot, f1=round(f1, 4)))
R = pd.DataFrame(rows).sort_values("f1", ascending=False)
print(R.head(8).to_string(index=False))
R.to_csv(K.OUT / "o5_fis_plus_one.csv", index=False)
print("(luat 'sul cong mot ho' khong phai co che; day la do xem phan hon co phai chi la dong kem gene.)")

print("=" * 30, "phan hon cua LR o FIS nam o dau: xep hang trong nhom mang sul")
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import LeaveOneGroupOut
grp = serovar.reindex(y.index)
p = np.zeros(len(y))
for held in SEROVARS:
    te = np.where((grp == held).to_numpy())[0]; tr = np.where((grp != held).to_numpy())[0]
    if len(te) == 0 or len(np.unique(yb[tr])) < 2:
        continue
    p[te] = LogisticRegression(C=1.0, max_iter=3000).fit(X.loc[y.index].iloc[tr], yb[tr].astype(int)) \
        .predict_proba(X.loc[y.index].iloc[te])[:, 1]
print(f"trong nhom MANG sul ({int(sul.sum())} bo gen, {int((yb & sul).sum())} khang): "
      f"AUC cua LR {roc_auc_score(yb[sul], p[sul]):.4f}")
print(f"trong nhom KHONG mang sul ({int((~sul).sum())} bo gen, {int((yb & ~sul).sum())} khang): "
      f"AUC cua LR {roc_auc_score(yb[~sul], p[~sul]):.4f}")
r = pd.Series(p).rank(pct=True).to_numpy()
print(f"thu hang phan tram cua LR: 11 ca khang khong mang sul {np.round(np.sort(r[yb & ~sul]), 3).tolist()}")
print(f"                           12 ca mang sul ma khong khang {np.round(np.sort(r[~yb & sul]), 3).tolist()}")
print("Doc: neu AUC trong nhom mang sul cao va 11 ca kia van xep thap, thi phan hon cua mo hinh la")
print("ha diem cac ca mang sul ma khong khang, chu khong phai tim ra co che moi.")
