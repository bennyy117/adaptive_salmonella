import numpy as np
from scipy.optimize import minimize

from mo_hinh_thu_tu import _cum, predict_grid, loglik


# thực hiện xử lý cho hàm trong so can bang
def trong_so_can_bang(y):
    y = np.asarray(y).astype(int)
    n, w = len(y), np.ones(len(y))
    for c in (0, 1):
        m = y == c
        if m.sum() > 0:
            w[m] = n / (2.0 * m.sum())
    return w


# khoi xac suat nam duoi muc that, tinh mem de toi uu duoc
def _khoi_duoi_mem(Cf, Cp, j, kind):
    i = np.arange(len(j))
    return np.where(kind == 2, Cf[i, j], Cp[i, j])


# thực hiện xử lý cho hàm nll w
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


# huấn luyện và khớp tham số mô hình cho phần fit w
def fit_w(X, j, kind, K, lam=1.0, w=None, kappa=0.0):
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
