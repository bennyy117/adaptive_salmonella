"""Mo hinh thu tu co kiem duyet, ban DOI HAM MUC TIEU, dung cho dot HS.

KHONG sua `mo_hinh_thu_tu.py`: moi dot truoc va moi phep kiem trong verify.py con phu thuoc vao no.

Hai thay doi, moi cai bat tat rieng:
  trong so w      nhan vao log hop ly tung quan sat. Dat theo kieu "can bang" thi quan sat khang
                  duoc keo len bang tong trong so voi quan sat nhay, y het class_weight cua sklearn.
  phat lech kappa cong kappa nhan trung binh khoi xac suat nam DUOI muc that. Day la cai sinh ra
                  ca bo sot: can tren mot phia tut xuong duoi muc that khi khoi duoi qua lon.
"""
import numpy as np
from scipy.optimize import minimize

from mo_hinh_thu_tu import _cum, predict_grid, loglik       # noqa: F401


def trong_so_can_bang(y):
    """w[i] = n / (2 * so quan sat cung lop), y het class_weight='balanced'."""
    y = np.asarray(y).astype(int)
    n, w = len(y), np.ones(len(y))
    for c in (0, 1):
        m = y == c
        if m.sum() > 0:
            w[m] = n / (2.0 * m.sum())
    return w


def _khoi_duoi_mem(Cf, Cp, j, kind):
    """Khoi xac suat nam DUOI muc that, tinh mem de toi uu duoc.

    Voi quan sat do chinh xac hoac kiem duyet trai, do la P(bac < j) = Cp[i, j].
    Voi quan sat kiem duyet phai (muc that LON HON j), do la P(bac <= j) = Cf[i, j].
    """
    i = np.arange(len(j))
    return np.where(kind == 2, Cf[i, j], Cp[i, j])


def _nll_w(par, Xd, j, kind, K, lam, w, kappa):
    nth = K - 1
    d = np.concatenate([[par[0]], np.exp(np.clip(par[1:nth], -10, 10))])
    theta = np.cumsum(d)
    beta = par[nth:]
    eta = Xd @ beta
    C = _cum(theta, eta)
    Cf = np.hstack([C, np.ones((len(eta), 1))])
    Cp = np.hstack([np.zeros((len(eta), 1)), C])
    i = np.arange(len(j))
    p = np.where(kind == 0, Cf[i, j] - Cp[i, j],
                 np.where(kind == 1, Cf[i, j], 1.0 - Cf[i, j]))
    v = -(w * np.log(np.clip(p, 1e-12, None))).sum() + lam * np.sum(beta ** 2)
    if kappa:
        v += kappa * float((w * _khoi_duoi_mem(Cf, Cp, j, kind)).sum())
    return v


def fit_w(X, j, kind, K, lam=1.0, w=None, kappa=0.0):
    """Nhu `mo_hinh_thu_tu.fit` nhung co trong so va phat lech.

    Voi w toan 1 va kappa 0 thi ham nay phai cho DUNG ket qua cua ban goc; dot HS kiem dieu do.
    """
    n, p = X.shape
    nth = K - 1
    if w is None:
        w = np.ones(n)
    w = np.asarray(w, dtype=float)
    q = np.clip(np.bincount(j, minlength=K).cumsum()[:-1] / n, 1e-3, 1 - 1e-3)
    th0 = np.log(q / (1 - q))
    par0 = np.concatenate([[th0[0]], np.log(np.maximum(np.diff(th0), 1e-2)), np.zeros(p)])
    r = minimize(_nll_w, par0, args=(X, j, kind, K, lam, w, kappa), method="L-BFGS-B",
                 options=dict(maxiter=800))
    par = r.x
    d = np.concatenate([[par[0]], np.exp(np.clip(par[1:nth], -10, 10))])
    return np.cumsum(d), par[nth:]
