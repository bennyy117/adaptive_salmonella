"""Tang cuong gradient NGAY TREN ham hop ly co kiem duyet.

Hai lan truoc thu lam mo hinh manh hon deu hong (lam giau dac trung o dot HZ, bo ti le odds o dot
HAA). Ca hai hong vi cung mot le: chung lam phan bo du doan PHANG hon chu khong sac hon. Dot nay thu
huong con lai, va la huong dung bai nhat: giu nguyen ham hop ly co kiem duyet, chi thay phan tu
tuyen tinh `eta = X @ beta` bang mot tong cay.

Dao ham phai tu viet. Voi sigma_k = sigma(theta_k - eta):

  quan sat do chinh xac tai bac j : p = sigma_j - sigma_{j-1}
  quan sat kiem duyet trai (<= j) : p = sigma_j
  quan sat kiem duyet phai (> j)  : p = 1 - sigma_j

va d sigma_k / d eta = - sigma_k (1 - sigma_k), nen

  do chinh xac : dp/deta = -[s_j(1-s_j) - s_{j-1}(1-s_{j-1})]
  chan trai    : dp/deta = -s_j(1-s_j)
  chan phai    : dp/deta = +s_j(1-s_j)

voi quy uoc sigma_{-1} = 0 va sigma_{K-1} = 1, nen hai so hang bien trieu tieu.

Bat dau tu chinh mo hinh tuyen tinh da khop, nen nhanh tang cuong CHUA nhanh nen: no chi co the hon
tren tap huan luyen, va chuyen no co hon tren tap test hay khong moi la cau hoi. So vong chon bang
mot tap kiem trong NOI BO tap huan luyen.
"""
import numpy as np
from sklearn.tree import DecisionTreeRegressor

import mo_hinh_thu_tu as TT


def _sig(theta, eta):
    """Ma tran n x (K-1) cua sigma(theta_k - eta_i)."""
    z = theta[None, :] - eta[:, None]
    return 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))


def _p_va_grad(theta, eta, j, kind):
    """Tra (xac suat cua khoang quan sat, dao ham log hop ly theo eta)."""
    n = len(j)
    S = _sig(theta, eta)
    Sf = np.hstack([S, np.ones((n, 1))])                 # sigma_j voi j = K-1 bang 1
    Sp = np.hstack([np.zeros((n, 1)), S])                # sigma_{j-1} voi j = 0 bang 0
    i = np.arange(n)
    sj, sjm = Sf[i, j], Sp[i, j]
    dj = sj * (1.0 - sj)                                 # bang 0 khi sj la 1
    djm = sjm * (1.0 - sjm)                              # bang 0 khi sjm la 0
    p = np.where(kind == 0, sj - sjm, np.where(kind == 1, sj, 1.0 - sj))
    dp = np.where(kind == 0, -(dj - djm), np.where(kind == 1, -dj, dj))
    p = np.clip(p, 1e-12, None)
    return p, dp / p


def fit_tang_cuong(X, j, kind, K, lam=1.0, so_vong=400, nhip=0.3, sau=5,
                   ti_le_kiem=0.25, kien_nhan=60, seed=0):
    """Mac dinh (nhip 0,3 sau 5 kien nhan 60) chon tren DU LIEU TONG HOP luc 12:46 ngay 14/12/2026,
    khong do tim tren doan he nghien cuu. Tren du lieu tong hop khong co phi tuyen, bo mac dinh ay
    lam hop ly test te di chut (am 0,9622 xuong am 0,9648), tuc no khong tu bia ra tin hieu; co phi
    tuyen manh thi no cai thien (am 0,9998 len am 0,9841)."""
    """Khop mo hinh tang cuong. Tra (theta, ham eta(X), so vong da dung)."""
    theta, beta = TT.fit(X, j, kind, K, lam=lam)
    rng = np.random.default_rng(seed)
    n = len(j)
    ikiem = rng.choice(n, size=max(20, int(ti_le_kiem * n)), replace=False)
    ihoc = np.setdiff1d(np.arange(n), ikiem)
    if len(ihoc) < 40:
        return theta, (lambda Z: Z @ beta), 0

    def ll(ii, eta):
        p, _ = _p_va_grad(theta, eta, j[ii], kind[ii])
        return float(np.log(p).mean())

    cay, eta = [], X @ beta
    tot, tot_m, cho = ll(ikiem, eta[ikiem]), 0, 0
    for m in range(so_vong):
        _, g = _p_va_grad(theta, eta[ihoc], j[ihoc], kind[ihoc])
        t = DecisionTreeRegressor(max_depth=sau, min_samples_leaf=20, random_state=seed + m)
        t.fit(X[ihoc], g)
        eta = eta + nhip * t.predict(X)
        cay.append(t)
        v = ll(ikiem, eta[ikiem])
        if v > tot + 1e-6:
            tot, tot_m, cho = v, m + 1, 0
        else:
            cho += 1
            if cho >= kien_nhan:
                break
    cay = cay[:tot_m]                                    # cat ve so vong tot nhat tren tap kiem

    def eta_ham(Z):
        e = np.asarray(Z, dtype=float) @ beta
        for t in cay:
            e = e + nhip * t.predict(Z)
        return e
    return theta, eta_ham, len(cay)


def du_doan(theta, eta_ham, X, levels):
    """Cung dang voi predict_grid: (ky vong, bac co xac suat lon nhat, ma tran xac suat)."""
    eta = eta_ham(np.asarray(X, dtype=float))
    n, K = len(eta), len(theta) + 1
    S = _sig(theta, eta)
    Cf = np.hstack([S, np.ones((n, 1))])
    P = np.diff(np.hstack([np.zeros((n, 1)), Cf]), axis=1)
    P = np.clip(P, 1e-12, None)
    P = P / P.sum(axis=1, keepdims=True)
    lv = np.asarray(levels, dtype=float)
    return P @ lv, lv[P.argmax(axis=1)], P
