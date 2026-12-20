"""Conformal CO TRONG SO duoi dich chuyen hiep bien (Tibshirani va cong su, NeurIPS 2019).

Y tuong: diem hieu chuan rut tu phan bo huan luyen P nhung ta muon bao dam duoi phan bo test Q.
Moi diem hieu chuan duoc nhan trong so w(x) = dQ/dP (x), roi lay phan vi cua phan bo co trong so,
CONG mot khoi luong o vo cuc mang trong so cua chinh diem test. Khoi o vo cuc la cho ham y: khi diem
test nam qua xa phan bo huan luyen thi nguong ve vo cuc va tap thanh toan bo luoi, tuc bo thua nhan
la no khong biet, thay vi bao dam hao.

Uoc luong ti so mat do bang bo phan loai phan biet mien:
  d(x) = P(la diem test | x)  thi  dQ/dP (x) = d/(1-d) * (n_huan_luyen / n_test).
"""
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_predict


def ti_so_mat_do(Xtr, Xte, C=1.0, seed=0):
    """Tra (w cho tung diem huan luyen, w cho tung diem test), uoc luong NGOAI gap."""
    Z = np.vstack([Xtr, Xte])
    y = np.r_[np.zeros(len(Xtr)), np.ones(len(Xte))]
    k = int(min(5, (y == 1).sum(), (y == 0).sum()))
    if k < 3:
        return np.ones(len(Xtr)), np.ones(len(Xte))
    cv = StratifiedKFold(n_splits=k, shuffle=True, random_state=seed)
    d = cross_val_predict(LogisticRegression(max_iter=2000, C=C),
                          Z, y, cv=cv, method="predict_proba")[:, 1]
    d = np.clip(d, 1e-6, 1 - 1e-6)
    r = (d / (1.0 - d)) * (len(Xtr) / len(Xte))
    return r[:len(Xtr)], r[len(Xtr):]


def nguong_co_trong_so(diem, w_hc, w_te, alpha=0.10):
    """Nguong conformal co trong so cho MOT diem test. Tra vo cuc neu khoi luong khong du."""
    o = np.argsort(diem, kind="mergesort")
    s, w = np.asarray(diem)[o], np.asarray(w_hc)[o]
    tong = w.sum() + w_te
    if tong <= 0:
        return np.inf
    cw = np.cumsum(w) / tong
    k = int(np.searchsorted(cw, 1.0 - alpha, side="left"))
    return np.inf if k >= len(s) else float(s[k])


def co_hieu_dung(w):
    """Co mau hieu dung Kish: (tong w)^2 / tong (w^2). Bang n khi moi trong so bang nhau."""
    w = np.asarray(w, dtype=float)
    s2 = float((w ** 2).sum())
    return float(w.sum() ** 2 / s2) if s2 > 0 else 0.0
