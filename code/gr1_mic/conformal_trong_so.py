import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_predict


# ước lượng tỉ số mật độ giữa tập kiểm thử và tập hiệu chuẩn ngoài fold
def ti_so_mat_do(Xtr, Xte, C=1.0, seed=0):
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


# tính ngưỡng phân vị conformal có trọng số cho một mẫu kiểm thử
def nguong_co_trong_so(diem, w_hc, w_te, alpha=0.10):
    o = np.argsort(diem, kind="mergesort")
    s, w = np.asarray(diem)[o], np.asarray(w_hc)[o]
    tong = w.sum() + w_te
    if tong <= 0:
        return np.inf
    cw = np.cumsum(w) / tong
    k = int(np.searchsorted(cw, 1.0 - alpha, side="left"))
    return np.inf if k >= len(s) else float(s[k])


# tính cỡ mẫu hiệu dụng kish của vector trọng số
def co_hieu_dung(w):
    w = np.asarray(w, dtype=float)
    s2 = float((w ** 2).sum())
    return float(w.sum() ** 2 / s2) if s2 > 0 else 0.0
