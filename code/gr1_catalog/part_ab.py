"""Dot AB: so mo hinh voi luat khi hai ben goi khang dung cung so o.

  python code/gr1_catalog/part_ab.py > results/gr1_catalog_20261208/part_ab_console.txt
"""
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402
K.utf8()
X, Y, serovar = K.load_external()
cat_sua = K.revise(K.audit(X, Y, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
SEROVARS = sorted(serovar.dropna().unique())


def match_rule(p, k):
    """Nguong sao cho so o goi khang dung bang k. Khong dung nhan nao."""
    if k <= 0:
        return np.zeros(len(p), bool)
    if k >= len(p):
        return np.ones(len(p), bool)
    thr = np.sort(p)[::-1][k - 1]
    out = p >= thr
    if out.sum() > k:                 # hoa diem: bo bot tu cuoi
        idx = np.argsort(-p)[:k]
        out = np.zeros(len(p), bool); out[idx] = True
    return out


print("=" * 30, "AB1 cohort ngoai, 41 o LOSO")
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
        r = K.rule_pred(X.loc[te], cat_sua, d)
        m = match_rule(p, int(r.sum()))
        t = yte == 1
        rows.append(dict(thuoc=d, serovar=held, R=int(t.sum()), goi_luat=int(r.sum()), goi_khop=int(m.sum()),
                         FN_luat=int((t & ~r).sum()), FP_luat=int((~t & r).sum()),
                         FN_05=int((t & (p >= .5) == False).sum() if False else (t & (p < .5)).sum()),
                         FP_05=int((~t & (p >= .5)).sum()),
                         FN_khop=int((t & ~m).sum()), FP_khop=int((~t & m).sum())))
A = pd.DataFrame(rows)
A.to_csv(K.OUT / "ab_external_matched.csv", index=False)
g = A[["R", "FN_luat", "FP_luat", "FN_05", "FP_05", "FN_khop", "FP_khop"]].sum()
print(f"{len(A)} o | ca khang {int(g.R)}")
for n, lab in (("luat", "luat sua"), ("05", "mo hinh o nguong 0,5"), ("khop", "mo hinh, khop so o cua luat")):
    print(f"  {lab:32s} bo sot {g[f'FN_{n}'] / g.R:.4f} ({int(g[f'FN_{n}'])} o) | bao nham {int(g[f'FP_{n}'])} o")
print(f"AB1 du doan: mo hinh khop so o VAN bo sot nhieu hon luat -> "
      f"{g.FN_khop} so voi {g.FN_luat} -> {'dat' if g.FN_khop > g.FN_luat else 'TRUOT'}")

print("=" * 30, "AB2 cohort noi bo, chia theo thoi ky")
s, Xacc, _ = C.load()
Xfam, Yi, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Yi = Yi.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc); M = Xacc[:, band]
rows = []
for d in K.PRIMARY:
    yv = Yi[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        p = LogisticRegression(C=1.0, max_iter=3000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
        r = K.rule_pred(Xfam, cat_sua, d)[te]
        m = match_rule(p, int(r.sum()))
        t = y[te] == 1
        rows.append(dict(thuoc=d, thoi_ky=e, R=int(t.sum()),
                         FN_luat=int((t & ~r).sum()), FP_luat=int((~t & r).sum()),
                         FN_05=int((t & (p < .5)).sum()), FP_05=int((~t & (p >= .5)).sum()),
                         FN_khop=int((t & ~m).sum()), FP_khop=int((~t & m).sum())))
B = pd.DataFrame(rows)
B.to_csv(K.OUT / "ab_internal_matched.csv", index=False)
h = B.groupby("thoi_ky")[["R", "FN_luat", "FP_luat", "FN_05", "FP_05", "FN_khop", "FP_khop"]].sum()
for n in ("luat", "05", "khop"):
    h[f"bo_sot_{n}"] = (h[f"FN_{n}"] / h.R).round(4)
print(h[["R", "bo_sot_luat", "bo_sot_05", "bo_sot_khop", "FP_luat", "FP_05", "FP_khop"]].to_string())
ok2 = all(h.at[e, "FN_khop"] > h.at[e, "FN_luat"] for e in ("cu", "moi"))
print(f"AB2 du doan: mo hinh khop so o van bo sot nhieu hon luat o ca hai thoi ky -> "
      f"{'dat' if ok2 else 'TRUOT'}")
for e in ("cu", "moi"):
    a05 = h.at[e, "FN_05"] - h.at[e, "FN_luat"]; ak = h.at[e, "FN_khop"] - h.at[e, "FN_luat"]
    print(f"  {e}: cho thua o nguong 0,5 la {a05} o, khi khop so o con {ak} o")
d_ext = (g.FN_khop - g.FN_luat) / max(g.FN_05 - g.FN_luat, 1)
print(f"AB3 du doan: it nhat mot nua cho thua bien mat | cohort ngoai con {d_ext:.1%} -> "
      f"{'dat' if d_ext <= 0.5 else 'TRUOT'}")
