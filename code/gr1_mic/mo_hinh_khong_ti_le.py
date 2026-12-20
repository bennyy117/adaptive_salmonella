"""Mo hinh thu tu BO gia dinh ti le odds, van giu duoc kiem duyet khoang.

Thay vi mot logit tich luy chung mot vector he so, khop K tru 1 bo phan loai nhi phan RIENG, moi bo
cho mot nguong tich luy F_j(x) = P(muc <= j | x). Moi bo chi huan tren nhung quan sat ma chi bao ay
XAC DINH duoc:

  do chinh xac tai t : moi j, nhan 1 neu j >= t
  chan trai muc <= t : chi j >= t, nhan 1
  chan phai muc > t  : chi j <= t, nhan 0

Nen ca hai kieu kiem duyet deu vao dung cho cua no. F_j khop rieng co the khong tang theo j nen ep
tang bang cuc dai tich luy.
"""
import numpy as np
from sklearn.linear_model import LogisticRegression

TOI_THIEU_LOP = 5                                       # duoi nay thi lui ve ti le nen


def xac_dinh(j, kind, jj):
    """Mat na quan sat ma chi bao 'muc <= jj' xac dinh duoc, va nhan cua chung."""
    co = (kind == 0) | ((kind == 1) & (j <= jj)) | ((kind == 2) & (j >= jj))
    nhan = np.where(kind == 1, 1, np.where(kind == 2, 0, (j <= jj).astype(int)))
    return co, nhan


def fit_khong_ti_le(X, j, kind, K, C=1.0):
    """Tra danh sach K-1 mo hinh, moi phan tu la (kieu, doi tuong) voi kieu 'mo' hoac 'nen'."""
    mo = []
    for jj in range(K - 1):
        co, nhan = xac_dinh(j, kind, jj)
        y = nhan[co]
        if co.sum() < 2 * TOI_THIEU_LOP or min((y == 0).sum(), (y == 1).sum()) < TOI_THIEU_LOP:
            mo.append(("nen", float(y.mean()) if len(y) else 0.5))
            continue
        m = LogisticRegression(max_iter=2000, C=C, class_weight="balanced")
        m.fit(X[co], y)
        mo.append(("mo", m))
    return mo


def du_doan(mo, X, levels):
    """Tra (ky vong, muc co xac suat lon nhat, ma tran xac suat), cung dang voi predict_grid."""
    n, K = len(X), len(mo) + 1
    F = np.zeros((n, K))
    for jj, (kieu, obj) in enumerate(mo):
        F[:, jj] = (np.full(n, obj) if kieu == "nen" else obj.predict_proba(X)[:, 1])
    F[:, K - 1] = 1.0
    F = np.maximum.accumulate(F, axis=1)                # ep tang theo j
    F = np.clip(F, 1e-9, 1.0)
    P = np.diff(np.hstack([np.zeros((n, 1)), F]), axis=1)
    P = np.clip(P, 1e-12, None)
    P = P / P.sum(axis=1, keepdims=True)
    lv = np.asarray(levels, dtype=float)
    return P @ lv, lv[P.argmax(axis=1)], P


def so_lui(mo):
    return int(sum(1 for kieu, _ in mo if kieu == "nen"))
