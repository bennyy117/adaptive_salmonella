"""Hieu chuan Conformal tren khong gian tien luong (Prognostic-Score) va
dieu tiet san co mau hieu dung Kish khong giam sat (Unsupervised ESS-Floor Tempering),
cung ham chon nguong tuong dong tu dong theo phan bo rong xao tron (tau_null).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import chay_ho as O                                      # noqa: E402
import conformal_trong_so as W                           # noqa: E402
import hau_chay as HAU_RUN                               # noqa: E402


def dieu_tiet_ess(w_hc: np.ndarray, w_te: np.ndarray, rho_min: float = 0.15):
    """Tim so mu beta in (0, 1] bang chia doi chinh xac sao cho Kish(w_hc^beta)/n_hc >= rho_min.
    Hoan toan KHONG DUNG NHAN TEST (chi dua tren phan bo trong so hieu chuan).
    Tra ve (w_hc_new, w_te_new, beta, kish_ratio_new).
    """
    wc = np.maximum(np.asarray(w_hc, dtype=np.float64), 1e-12)
    wt = np.maximum(np.asarray(w_te, dtype=np.float64), 1e-12)
    n = len(wc)
    if n == 0:
        return wc, wt, 1.0, np.nan
    r0 = W.co_hieu_dung(wc) / n
    if r0 >= rho_min:
        return wc, wt, 1.0, float(r0)

    log_wc = np.log(wc)
    log_wt = np.log(wt)

    def _ratio(beta):
        lw = beta * log_wc
        lw -= lw.max()
        wb = np.exp(lw)
        return W.co_hieu_dung(wb) / n

    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if _ratio(mid) >= rho_min:
            lo = mid
        else:
            hi = mid
    beta = lo
    # Shift both wc and wt by same constant max(log_wc) to avoid overflow while preserving exact ratios!
    scale = beta * log_wc.max()
    wc_b = np.exp(beta * log_wc - scale)
    wt_b = np.exp(beta * log_wt - scale)
    r_new = W.co_hieu_dung(wc_b) / n
    return wc_b, wt_b, float(beta), float(r_new)


def ti_so_mat_do_chuan_hoa(Xhc, Xte, C=1.0, seed=0):
    """Uoc luong ti so mat do tren khong gian da chuan hoa doi xung (Z-score chung tren [Xhc; Xte]),
    giu nguyen tinh bat bien hoan vi giua tap hieu chuan va tap test."""
    Xhc = np.asarray(Xhc, dtype=np.float64)
    Xte = np.asarray(Xte, dtype=np.float64)
    Z = np.vstack([Xhc, Xte])
    mu = Z.mean(axis=0, keepdims=True)
    sd = Z.std(axis=0, keepdims=True)
    sd = np.where(sd > 1e-8, sd, 1.0)
    return W.ti_so_mat_do((Xhc - mu) / sd, (Xte - mu) / sd, C=C, seed=seed)


def prog_features(eta, P):
    """Dac trung tien luong rieng theo thuoc: [eta, P_0..P_{K-1}] (khong dung P1a hay danh muc)."""
    return np.hstack([np.asarray(eta, dtype=np.float64)[:, None], np.asarray(P, dtype=np.float64)])


def compute_weights_scheme(scheme: str, Xhc_raw, Xte_raw, phi_hc, phi_te, rho_min: float = 0.15):
    """Tinh (w_hc, w_te, beta, kish_ratio) cho 5 che do trong so conformal."""
    n_hc, n_te = len(Xhc_raw), len(Xte_raw)
    if scheme == "w_unweighted":
        return np.ones(n_hc), np.ones(n_te), 0.0, 1.0
    if scheme == "w_raw":
        wc, wt = W.ti_so_mat_do(Xhc_raw, Xte_raw)
        return wc, wt, 1.0, float(W.co_hieu_dung(wc) / n_hc)
    if scheme == "w_raw_ess":
        wc, wt = W.ti_so_mat_do(Xhc_raw, Xte_raw)
        return dieu_tiet_ess(wc, wt, rho_min=rho_min)
    if scheme == "w_prog":
        wc, wt = ti_so_mat_do_chuan_hoa(phi_hc, phi_te)
        return wc, wt, 1.0, float(W.co_hieu_dung(wc) / n_hc)
    if scheme == "w_prog_ess":
        wc, wt = ti_so_mat_do_chuan_hoa(phi_hc, phi_te)
        return dieu_tiet_ess(wc, wt, rho_min=rho_min)
    raise ValueError(f"Unknown scheme: {scheme}")


def eval_scheme_batch(P_te, eta_te, muc, log2_S, j_te, kind_te, khang_te, mang_te,
                      diem1, diem2, Xhc_raw, Xte_raw, P_hc, eta_hc,
                      scheme: str, rho_min: float = 0.15, alpha: float = 0.10):
    """Danh gia 1 lo (serovar x thuoc) theo dung chuan BoDuDoanMIC / HAT voi che do trong so `scheme`."""
    phi_hc = prog_features(eta_hc, P_hc)
    phi_te = prog_features(eta_te, P_te)
    wc, wt, beta, kish = compute_weights_scheme(scheme, Xhc_raw, Xte_raw, phi_hc, phi_te, rho_min=rho_min)
    q1 = np.array([W.nguong_co_trong_so(diem1, wc, float(wt[i]), alpha) for i in range(len(P_te))])
    U = np.array([O.can_tren(P_te[i:i + 1], q1[i])[0] for i in range(len(P_te))], dtype=int)
    mt = muc[U]
    chac = (mt <= log2_S).astype(int)
    ghep = (chac & (mang_te == 0)).astype(int)

    cx = kind_te == 0
    phu = np.full(len(P_te), np.nan)
    rong = np.full(len(P_te), np.nan)
    if cx.sum():
        wc2, wt2, _, _ = compute_weights_scheme(
            scheme, Xhc_raw, Xte_raw[cx], phi_hc, phi_te[cx], rho_min=rho_min
        )
        q2 = np.array([W.nguong_co_trong_so(diem2, wc2, float(wt2[i]), alpha) for i in range(int(cx.sum()))])
        tap = P_te[cx] >= (1.0 - q2[:, None])
        ii = np.arange(int(cx.sum()))
        phu[cx] = tap[ii, j_te[cx]].astype(float)
        rong[cx] = tap.sum(axis=1).astype(float)

    return dict(
        muc_tren=mt, chac=chac, ghep=ghep, phu=phu, rong=rong, kish=kish, beta=beta,
        ll=HAU_RUN.censored_ll_eval(P_te, j_te, kind_te),
        ea=HAU_RUN.essential_agreement(P_te, j_te, kind_te),
        n_chac=int(chac.sum()), n_sot=int((chac & (khang_te == 1)).sum()),
        n_ghep_chac=int(ghep.sum()), n_ghep_sot=int((ghep & (khang_te == 1)).sum()),
        n_cx=int(cx.sum()),
        phu_mean=float(np.nanmean(phu)) if cx.sum() else np.nan,
        rong_mean=float(np.nanmean(rong)) if cx.sum() else np.nan,
    )


def auto_null_threshold(E_shuf: np.ndarray, tr_prot_idx: np.ndarray, q: float = 0.995):
    """Tinh nguong tuong dong tu dong tau_null = phan vi q cua cosine tam hoa tren cac protein xao AA
    trong tap huan luyen (100% khong giam sat, khong chinh tay, khong ro ri G0c)."""
    X = np.asarray(E_shuf[tr_prot_idx], dtype=np.float64)
    Xc = X - X.mean(axis=0, keepdims=True)
    Xn = Xc / np.maximum(np.linalg.norm(Xc, axis=1, keepdims=True), 1e-12)
    C = Xn @ Xn.T
    iu = np.triu_indices(len(tr_prot_idx), k=1)
    return float(np.quantile(C[iu], q))


def check_g0b_ess():
    """Cong G0b: kiem chia doi dieu_tiet_ess chinh xac < 1e-6."""
    rng = np.random.default_rng(7)
    # Collapsed weights (Kish ~ 0.01)
    w_hc = np.exp(rng.normal(0.0, 3.5, size=200))
    w_te = np.exp(rng.normal(0.0, 3.5, size=30))
    r_before = W.co_hieu_dung(w_hc) / len(w_hc)
    assert r_before < 0.15
    wc, wt, beta, r_after = dieu_tiet_ess(w_hc, w_te, rho_min=0.15)
    err1 = abs(r_after - 0.15)
    assert err1 < 1e-6, f"ESS bisection error {err1}"
    # Check ratio invariance wc[i]/wt[j] == (w_hc[i]/w_te[j])^beta
    ratio_err = abs((wc[0] / wt[0]) / ((w_hc[0] / w_te[0]) ** beta) - 1.0)
    assert ratio_err < 1e-9, f"Ratio invariance error {ratio_err}"
    # Already healthy weights -> beta == 1.0 unchanged
    w_ok = np.exp(rng.normal(0.0, 0.2, size=200))
    _, _, beta_ok, _ = dieu_tiet_ess(w_ok, w_te, rho_min=0.15)
    assert beta_ok == 1.0
    return dict(r_before=r_before, r_after=r_after, beta=beta, err=err1, ratio_err=ratio_err)


if __name__ == "__main__":
    res = check_g0b_ess()
    print("G0b ESS bisection PASS:", {k: f"{v:.2e}" for k, v in res.items()})
