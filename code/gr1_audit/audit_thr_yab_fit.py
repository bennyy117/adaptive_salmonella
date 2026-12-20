"""Kiem toan thr_yab: khop mo hinh (dung dac ta mo hinh cua ban goc, ma chia tap va cham diem tu viet).

L2 = LogisticRegression(C=1, lbfgs, max_iter=3000); L1 = LogisticRegression(l1, liblinear, C=1, random_state=0).
Nhanh 'khac thoi ky': huan luyen CHI tren thoi ky kia, kiem tren tron mot thoi ky.
Nhanh 'ngau nhien': CV 5 phan tren tat ca bo gen co nhan cua thuoc do; hoan vi bang
numpy default_rng(hat), rut lan luot theo thu tu thuoc AMP..TET, phan f la perm[f::5] (dung giao thuc part_y.py).
"""
import numpy as np
from sklearn.linear_model import LogisticRegression

DRUGS7 = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]


def make(kind="L2", random_state=0, **over):
    if kind == "L2":
        kw = dict(C=1.0, max_iter=3000)
    elif kind == "L1":
        kw = dict(penalty="l1", C=1.0, solver="liblinear", random_state=random_state, max_iter=5000)
    else:
        raise ValueError(kind)
    kw.update(over)
    return LogisticRegression(**kw)


def labels(Y, j):
    ok = ~np.isnan(Y[:, j])
    y = np.where(ok, Y[:, j], 0).astype(int)
    return ok, y


def cross_preds(Xm, Y, old, kind="L2", random_state=0, keep_model=False, **over):
    """dict[(thuoc, thoi_ky_kiem)] -> dict(te, y, p, pi_train, n_train[, model])."""
    out = {}
    for j, d in enumerate(DRUGS7):
        ok, y = labels(Y, j)
        for e, m_ in (("cu", old), ("moi", ~old)):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            mdl = make(kind, random_state, **over).fit(Xm[tr], y[tr])
            rec = dict(te=te, y=y[te], p=mdl.predict_proba(Xm[te])[:, 1],
                       pi_train=float(y[tr].mean()), n_train=len(tr), tr=tr)
            if keep_model:
                rec["model"] = mdl
            out[(d, e)] = rec
    return out


def rand_preds(Xm, Y, seed, kind="L2", rng=None, **over):
    """Tra ve ma tran n x 7 diem CV ngau nhien (NaN o o khong nhan) va rng (de rut tiep neu can)."""
    rng = np.random.default_rng(seed) if rng is None else rng
    P = np.full(Y.shape, np.nan)
    for j, d in enumerate(DRUGS7):
        ok, y = labels(Y, j)
        idx = np.where(ok)[0]
        perm = rng.permutation(idx)
        for f in range(5):
            te = perm[f::5]; tr = np.setdiff1d(idx, te)
            P[te, j] = make(kind, **over).fit(Xm[tr], y[tr]).predict_proba(Xm[te])[:, 1]
    return P, rng
