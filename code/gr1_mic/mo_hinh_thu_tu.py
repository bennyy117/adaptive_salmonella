"""Mo hinh thu tu co kiem duyet (M2) cho dot HD.

Vi sao can. Dot HC dung Gauss co kiem duyet (M1). Nhung MIC o day chi co 5 toi 9 gia tri roi rac tren
day nhan doi, va phan bo thuong hai dinh (vi du ampicillin: 60,6 phan tram ghi nho hon hoac bang 1, va
26,5 phan tram ghi lon hon 32). Mot Gauss don dinh khong ta duoc hinh do, nen M1 bi thiet mot phan vi
sai dang mo hinh chu khong phai vi phep kiem duyet.

M2 bo gia thiet Gauss: no hoc truc tiep mot phan bo tren cac bac cua luoi, bang hoi quy thu tu kieu
proportional odds (mo hinh logit tich luy). Kiem duyet vao thang mot cach tu nhien: mot so do ghi
"nho hon hoac bang v" chi noi rang bac that nam trong tap cac bac tu v tro xuong, nen hop ly cua no la
TONG xac suat cua cac bac ay.

  P(bac <= j) = sigmoid(theta_j - x . beta)
  ghi chinh xac bac j  -> hop ly = P(bac = j)
  ghi "<= v" tai bac j -> hop ly = P(bac <= j)
  ghi "> v"  tai bac j -> hop ly = P(bac > j)
"""
import numpy as np
from scipy.optimize import minimize


def _cum(theta, eta):
    """P(bac <= j) voi moi j, tra ma tran n x K co cot cuoi bang 1."""
    z = theta[None, :] - eta[:, None]
    return 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))


def _nll(par, Xd, j, kind, K, lam):
    """kind: 0 chinh xac, 1 kiem duyet trai (<=), 2 kiem duyet phai (>)."""
    nth = K - 1
    d = np.concatenate([[par[0]], np.exp(np.clip(par[1:nth], -10, 10))])
    theta = np.cumsum(d)                       # nguong tang dan, tham so hoa bang buoc duong
    beta = par[nth:]
    eta = Xd @ beta
    C = _cum(theta, eta)                       # n x (K-1)
    Cf = np.hstack([C, np.ones((len(eta), 1))])
    Cp = np.hstack([np.zeros((len(eta), 1)), C])
    p_exact = Cf[np.arange(len(j)), j] - Cp[np.arange(len(j)), j]
    p_left = Cf[np.arange(len(j)), j]
    p_right = 1.0 - Cf[np.arange(len(j)), j]
    p = np.where(kind == 0, p_exact, np.where(kind == 1, p_left, p_right))
    return -np.log(np.clip(p, 1e-12, None)).sum() + lam * np.sum(beta ** 2)


def fit(X, j, kind, K, lam=1.0):
    """Khop mo hinh thu tu co kiem duyet. j la chi so bac (0..K-1) cua gia tri GHI."""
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


def predict_grid(theta, beta, X, levels):
    """Tra (ky vong tren thang log2, bac co xac suat lon nhat, ma tran xac suat)."""
    eta = X @ beta
    C = _cum(theta, eta)
    Cf = np.hstack([C, np.ones((len(eta), 1))])
    P = np.diff(np.hstack([np.zeros((len(eta), 1)), Cf]), axis=1)
    P = np.clip(P, 1e-12, None)
    P = P / P.sum(axis=1, keepdims=True)
    lv = np.asarray(levels, dtype=float)
    return P @ lv, lv[P.argmax(axis=1)], P


def loglik(theta, beta, X, j, kind):
    """Log hop ly trung binh moi quan sat, tinh thang tu theta va beta.

    Khong di vong qua cach tham so hoa bang buoc duong nhu `_nll`: vong ay phai lay log cua hieu
    giua cac nguong roi exp lai, va phep clip o giua lam sai ket qua (thu tren du lieu sinh ra tu
    chinh mo hinh: vong cho -6,52 trong khi tinh thang cho khoang -1,2).
    """
    n = len(j)
    eta = X @ beta
    C = _cum(theta, eta)
    Cf = np.hstack([C, np.ones((n, 1))])
    Cp = np.hstack([np.zeros((n, 1)), C])
    idx = np.arange(n)
    p = np.where(kind == 0, Cf[idx, j] - Cp[idx, j],
                 np.where(kind == 1, Cf[idx, j], 1.0 - Cf[idx, j]))
    return float(np.log(np.clip(p, 1e-12, None)).mean())
