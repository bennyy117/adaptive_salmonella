import numpy as np
from scipy.optimize import minimize


# thực hiện xử lý cho hàm cum
def _cum(theta, eta):
    z = theta[None, :] - eta[:, None]
    return 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))


# kind: 0 chinh xac, 1 kiem duyet trai (<=), 2 kiem duyet phai (>)
def _nll(par, Xd, j, kind, K, lam):
    nth = K - 1
    d = np.concatenate([[par[0]], np.exp(np.clip(par[1:nth], -10, 10))])
    theta = np.cumsum(d)
    beta = par[nth:]
    eta = Xd @ beta
    C = _cum(theta, eta)
    Cf = np.hstack([C, np.ones((len(eta), 1))])
    Cp = np.hstack([np.zeros((len(eta), 1)), C])
    p_exact = Cf[np.arange(len(j)), j] - Cp[np.arange(len(j)), j]
    p_left = Cf[np.arange(len(j)), j]
    p_right = 1.0 - Cf[np.arange(len(j)), j]
    p = np.where(kind == 0, p_exact, np.where(kind == 1, p_left, p_right))
    return -np.log(np.clip(p, 1e-12, None)).sum() + lam * np.sum(beta ** 2)


# huấn luyện mô hình trên tập dữ liệu đầu vào
def fit(X, j, kind, K, lam=1.0):
    n, p = X.shape
    nth = K - 1
    q = np.clip(np.bincount(j, minlength=K).cumsum()[:-1] / n, 1e-3, 1 - 1e-3)
    th0 = np.log(q / (1 - q))
    par0 = np.concatenate([[th0[0]], np.log(np.maximum(np.diff(th0), 1e-2)), np.zeros(p)])
    r = minimize(_nll, par0, args=(X, j, kind, K, lam), method="L-BFGS-B",
                 options=dict(maxiter=800))
    par = r.x
    d = np.concatenate([[par[0]], np.exp(np.clip(par[1:nth], -10, 10))])
    return np.cumsum(d), par[nth:]


# thực hiện dự đoán cho phần predict grid
def predict_grid(theta, beta, X, levels):
    eta = X @ beta
    C = _cum(theta, eta)
    Cf = np.hstack([C, np.ones((len(eta), 1))])
    P = np.diff(np.hstack([np.zeros((len(eta), 1)), Cf]), axis=1)
    P = np.clip(P, 1e-12, None)
    P = P / P.sum(axis=1, keepdims=True)
    lv = np.asarray(levels, dtype=float)
    return P @ lv, lv[P.argmax(axis=1)], P


# log hop ly trung binh moi quan sat, tinh thang tu theta va beta
def loglik(theta, beta, X, j, kind):
    n = len(j)
    eta = X @ beta
    C = _cum(theta, eta)
    Cf = np.hstack([C, np.ones((n, 1))])
    Cp = np.hstack([np.zeros((n, 1)), C])
    idx = np.arange(n)
    p = np.where(kind == 0, Cf[idx, j] - Cp[idx, j],
                 np.where(kind == 1, Cf[idx, j], 1.0 - Cf[idx, j]))
    return float(np.log(np.clip(p, 1e-12, None)).mean())
