import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import chay_ho as O
import conformal_trong_so as W
import hau_chay as HAU_RUN


# tìm số mũ làm dịu trọng số bằng chia đôi để giữ sàn cỡ mẫu hiệu dụng kish
def dieu_tiet_ess(w_hc: np.ndarray, w_te: np.ndarray, rho_min: float = 0.15):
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

    # tính tỷ lệ cỡ mẫu hiệu dụng kish ứng với hệ số mũ beta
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
    scale = beta * log_wc.max()
    wc_b = np.exp(beta * log_wc - scale)
    wt_b = np.exp(beta * log_wt - scale)
    r_new = W.co_hieu_dung(wc_b) / n
    return wc_b, wt_b, float(beta), float(r_new)


# ước lượng tỉ số mật độ sau khi chuẩn hóa z-score đối xứng hai tập
def ti_so_mat_do_chuan_hoa(Xhc, Xte, C=1.0, seed=0):
    Xhc = np.asarray(Xhc, dtype=np.float64)
    Xte = np.asarray(Xte, dtype=np.float64)
    Z = np.vstack([Xhc, Xte])
    mu = Z.mean(axis=0, keepdims=True)
    sd = Z.std(axis=0, keepdims=True)
    sd = np.where(sd > 1e-8, sd, 1.0)
    return W.ti_so_mat_do((Xhc - mu) / sd, (Xte - mu) / sd, C=C, seed=seed)


# ghép điểm rủi ro và phân phối xác suất thành đặc trưng tiên lượng thấp chiều
def prog_features(eta, P):
    return np.hstack([np.asarray(eta, dtype=np.float64)[:, None], np.asarray(P, dtype=np.float64)])


# tính trọng số conformal theo chế độ lựa chọn
def compute_weights_scheme(scheme: str, Xhc_raw, Xte_raw, phi_hc, phi_te, rho_min: float = 0.15):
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


# đánh giá một lô dự đoán mic theo chế độ hiệu chuẩn conformal đã chọn
def eval_scheme_batch(P_te, eta_te, muc, log2_S, j_te, kind_te, khang_te, mang_te,
                      diem1, diem2, Xhc_raw, Xte_raw, P_hc, eta_hc,
                      scheme: str, rho_min: float = 0.15, alpha: float = 0.10):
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


# tính ngưỡng tương đồng tự động từ phân bố protein xáo trộn axit amin
def auto_null_threshold(E_shuf: np.ndarray, tr_prot_idx: np.ndarray, q: float = 0.995):
    X = np.asarray(E_shuf[tr_prot_idx], dtype=np.float64)
    Xc = X - X.mean(axis=0, keepdims=True)
    Xn = Xc / np.maximum(np.linalg.norm(Xc, axis=1, keepdims=True), 1e-12)
    C = Xn @ Xn.T
    iu = np.triu_indices(len(tr_prot_idx), k=1)
    return float(np.quantile(C[iu], q))


# cong g0b: kiem chia doi dieutietess chinh xac < 1e-6
def check_g0b_ess():
    rng = np.random.default_rng(7)
    w_hc = np.exp(rng.normal(0.0, 3.5, size=200))
    w_te = np.exp(rng.normal(0.0, 3.5, size=30))
    r_before = W.co_hieu_dung(w_hc) / len(w_hc)
    assert r_before < 0.15
    wc, wt, beta, r_after = dieu_tiet_ess(w_hc, w_te, rho_min=0.15)
    err1 = abs(r_after - 0.15)
    assert err1 < 1e-6, f"ESS bisection error {err1}"
    ratio_err = abs((wc[0] / wt[0]) / ((w_hc[0] / w_te[0]) ** beta) - 1.0)
    assert ratio_err < 1e-9, f"Ratio invariance error {ratio_err}"
    w_ok = np.exp(rng.normal(0.0, 0.2, size=200))
    _, _, beta_ok, _ = dieu_tiet_ess(w_ok, w_te, rho_min=0.15)
    assert beta_ok == 1.0
    return dict(r_before=r_before, r_after=r_after, beta=beta, err=err1, ratio_err=ratio_err)


if __name__ == "__main__":
    res = check_g0b_ess()
    print("G0b ESS bisection PASS:", {k: f"{v:.2e}" for k, v in res.items()})
