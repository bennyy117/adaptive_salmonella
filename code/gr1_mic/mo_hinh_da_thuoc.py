"""Mo hinh thu tu co kiem duyet HOC CHUNG nhieu thuoc, bang he so hang thap.

Mo hinh rieng tung thuoc (dot HD) co mot ma tran he so 30 ho gene nhan 14 thuoc, khop roi tung cot.
O day ma tran ay bi buoc thanh hang thap:

    B = U V        U co 30 nhan d, V co d nhan 14

Nguong van rieng tung thuoc, vi moi thuoc co luoi pha loang rieng va so bac rieng. Khi d bang 14 thi
no trung mo hinh cu; d nho buoc 14 thuoc chia nhau mot khong gian co che chung.

Hop ly van la hop ly thu tu co kiem duyet nhu mo_hinh_thu_tu.py, chi cong them qua cac thuoc.
"""
import numpy as np
from scipy.optimize import minimize


def _cum(theta, eta):
    z = theta[None, :] - eta[:, None]
    return 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))


def _ll_mot_thuoc(theta, eta, j, kind):
    n = len(j)
    C = _cum(theta, eta)
    Cf = np.hstack([C, np.ones((n, 1))])
    Cp = np.hstack([np.zeros((n, 1)), C])
    i = np.arange(n)
    p = np.where(kind == 0, Cf[i, j] - Cp[i, j],
                 np.where(kind == 1, Cf[i, j], 1.0 - Cf[i, j]))
    return np.log(np.clip(p, 1e-12, None))


def _tach(par, p, d, Ks):
    """Tra (U, V, danh sach theta) tu vector tham so phang."""
    a = 0
    U = par[a:a + p * d].reshape(p, d); a += p * d
    V = par[a:a + d * len(Ks)].reshape(d, len(Ks)); a += d * len(Ks)
    th = []
    for K in Ks:
        b = par[a:a + K - 1]; a += K - 1
        th.append(np.cumsum(np.concatenate([[b[0]], np.exp(np.clip(b[1:], -10, 10))])))
    return U, V, th


def _nll(par, Xs, js, kinds, p, d, Ks, lam):
    U, V, th = _tach(par, p, d, Ks)
    B = U @ V
    tong = 0.0
    for a in range(len(Ks)):
        if len(js[a]) == 0:
            continue
        tong -= _ll_mot_thuoc(th[a], Xs[a] @ B[:, a], js[a], kinds[a]).sum()
    return tong + lam * (np.sum(U ** 2) + np.sum(V ** 2))


def fit(Xs, js, kinds, Ks, d=3, lam=1.0, seed=0):
    """Xs, js, kinds: danh sach theo thuoc. Ks: so bac luoi cua tung thuoc."""
    p = Xs[0].shape[1]
    rng = np.random.default_rng(seed)
    par0 = [rng.normal(0, 0.05, p * d), rng.normal(0, 0.05, d * len(Ks))]
    for a, K in enumerate(Ks):
        n = len(js[a])
        if n:
            q = np.clip(np.bincount(js[a], minlength=K).cumsum()[:-1] / n, 1e-3, 1 - 1e-3)
            t0 = np.log(q / (1 - q))
        else:
            t0 = np.linspace(-2, 2, K - 1)
        par0.append(np.concatenate([[t0[0]], np.log(np.maximum(np.diff(t0), 1e-2))]))
    par0 = np.concatenate(par0)
    r = minimize(_nll, par0, args=(Xs, js, kinds, p, d, Ks, lam),
                 method="L-BFGS-B", options=dict(maxiter=2000, maxfun=4000))
    return _tach(r.x, p, d, Ks)


def loglik_mot_thuoc(U, V, th, a, X, j, kind):
    """Log hop ly trung binh moi quan sat cho rieng mot thuoc."""
    return float(_ll_mot_thuoc(th[a], X @ (U @ V)[:, a], j, kind).mean())


def du_doan(U, V, th, a, X, levels):
    """Tra (ky vong tren luoi, bac co xac suat lon nhat)."""
    eta = X @ (U @ V)[:, a]
    C = _cum(th[a], eta)
    Cf = np.hstack([C, np.ones((len(eta), 1))])
    P = np.diff(np.hstack([np.zeros((len(eta), 1)), Cf]), axis=1)
    P = np.clip(P, 1e-12, None)
    P = P / P.sum(axis=1, keepdims=True)
    lv = np.asarray(levels, dtype=float)
    return P @ lv, lv[P.argmax(axis=1)]
