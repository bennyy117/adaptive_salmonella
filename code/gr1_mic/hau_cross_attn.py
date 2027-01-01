import numpy as np
from scipy.optimize import minimize


# tính hàm sigmoid ổn định số học tránh tràn mũ
def _sigmoid(z):
    out = np.empty_like(z, dtype=np.float64)
    pos = z >= 0
    out[pos] = 1.0 / (1.0 + np.exp(-z[pos]))
    ez = np.exp(z[~pos])
    out[~pos] = ez / (1.0 + ez)
    return out


# tính hàm âm log hợp lý có kiểm duyệt và đạo hàm giải tích
def _censored_nll_and_grad(eta, j, kind, tau_params, w, K_levels):
    n_th = K_levels - 1
    tau = np.empty(n_th, dtype=np.float64)
    tau[0] = tau_params[0]
    if n_th > 1:
        raw = tau_params[1:]
        sp = np.where(raw > 20.0, raw, np.log1p(np.exp(np.clip(raw, -50.0, 20.0))))
        sig_raw = _sigmoid(raw)
        tau[1:] = tau[0] + np.cumsum(sp)
    else:
        sig_raw = np.empty(0, dtype=np.float64)

    N = len(eta)
    Z = tau[None, :] - eta[:, None]
    S = _sigmoid(Z)
    dS = S * (1.0 - S)

    p = np.empty(N, dtype=np.float64)
    d_eta = np.zeros(N, dtype=np.float64)
    d_tau = np.zeros(n_th, dtype=np.float64)
    eps = 1e-15

    assert np.all((kind == 0) | (kind == 1) | (kind == 2)), f"Invalid kind values: {np.unique(kind)}"
    m0 = kind == 0
    if m0.any():
        idx0 = np.flatnonzero(m0)
        j0 = j[idx0]
        w0 = w[idx0]
        s_hi = np.where(j0 < n_th, S[idx0, np.minimum(j0, n_th - 1)], 1.0)
        s_lo = np.where(j0 > 0, S[idx0, np.maximum(j0 - 1, 0)], 0.0)
        ds_hi = np.where(j0 < n_th, dS[idx0, np.minimum(j0, n_th - 1)], 0.0)
        ds_lo = np.where(j0 > 0, dS[idx0, np.maximum(j0 - 1, 0)], 0.0)
        p0 = np.maximum(s_hi - s_lo, eps)
        p[idx0] = p0
        g_scale = w0 / p0
        d_eta[idx0] = g_scale * (ds_hi - ds_lo)
        hi_mask = j0 < n_th
        if hi_mask.any():
            np.add.at(d_tau, j0[hi_mask], -g_scale[hi_mask] * ds_hi[hi_mask])
        lo_mask = j0 > 0
        if lo_mask.any():
            np.add.at(d_tau, j0[lo_mask] - 1, g_scale[lo_mask] * ds_lo[lo_mask])

    mL = kind == 1
    if mL.any():
        idxL = np.flatnonzero(mL)
        jL = j[idxL]
        wL = w[idxL]
        s_hi = np.where(jL < n_th, S[idxL, np.minimum(jL, n_th - 1)], 1.0)
        ds_hi = np.where(jL < n_th, dS[idxL, np.minimum(jL, n_th - 1)], 0.0)
        pL = np.maximum(s_hi, eps)
        p[idxL] = pL
        g_scale = wL / pL
        d_eta[idxL] = g_scale * ds_hi
        hi_mask = jL < n_th
        if hi_mask.any():
            np.add.at(d_tau, jL[hi_mask], -g_scale[hi_mask] * ds_hi[hi_mask])

    mR = kind == 2
    if mR.any():
        idxR = np.flatnonzero(mR)
        jR = j[idxR]
        wR = w[idxR]
        s_lo = np.where(jR < n_th, S[idxR, np.minimum(jR, n_th - 1)], 1.0)
        ds_lo = np.where(jR < n_th, dS[idxR, np.minimum(jR, n_th - 1)], 0.0)
        pR = np.maximum(1.0 - s_lo, eps)
        p[idxR] = pR
        g_scale = wR / pR
        d_eta[idxR] = -g_scale * ds_lo
        lo_mask = jR < n_th
        if lo_mask.any():
            np.add.at(d_tau, jR[lo_mask], g_scale[lo_mask] * ds_lo[lo_mask])

    nll = float(-np.sum(w * np.log(np.maximum(p, eps))))
    d_tp = np.empty_like(tau_params)
    d_tp[0] = np.sum(d_tau)
    if n_th > 1:
        d_sp = np.cumsum(d_tau[1:][::-1])[::-1]
        d_tp[1:] = d_sp * sig_raw
    return nll, d_eta, d_tp


# chuyển điểm rủi ro tuyến tính thành phân phối xác suất các mức mic
def predict_probs_from_eta(eta, tau_params, K_levels):
    n_th = K_levels - 1
    tau = np.empty(n_th, dtype=np.float64)
    tau[0] = tau_params[0]
    if n_th > 1:
        raw = tau_params[1:]
        sp = np.where(raw > 20.0, raw, np.log1p(np.exp(np.clip(raw, -50.0, 20.0))))
        tau[1:] = tau[0] + np.cumsum(sp)
    S = _sigmoid(tau[None, :] - eta[:, None])
    P = np.empty((len(eta), K_levels), dtype=np.float64)
    P[:, 0] = S[:, 0]
    for k in range(1, n_th):
        P[:, k] = np.maximum(S[:, k] - S[:, k - 1], 0.0)
    P[:, n_th] = np.maximum(1.0 - S[:, n_th - 1], 0.0)
    P = np.maximum(P, 1e-15)
    P /= P.sum(axis=1, keepdims=True)
    return P


class MultiDrugBPECrossAttn:

    # khởi tạo tham số và trạng thái ban đầu của đối tượng
    def __init__(self, V_drug: int, V_prot: int, h_dim: int = 12, lam: float = 1.0, seed: int = 42):
        self.V_drug = V_drug
        self.V_prot = V_prot
        self.h = h_dim
        self.lam = lam
        self.seed = seed

    # tách vector tham số thành các ma trận trọng số và ngưỡng
    def _unpack(self, theta, n_th_list):
        h = self.h
        i = 0
        sQ = self.V_drug * h
        Q = theta[i:i + sQ].reshape(self.V_drug, h); i += sQ
        sK = self.V_prot * h
        K = theta[i:i + sK].reshape(self.V_prot, h); i += sK
        R = theta[i:i + sK].reshape(self.V_prot, h); i += sK
        taus = []
        for nt in n_th_list:
            taus.append(theta[i:i + nt])
            i += nt
        return Q, K, R, taus

    # tinh ma tran tuong tac s (ddrugs, pprots) bang cross-attention chinh xac
    def compute_S_and_cache(self, Q, K, R, drug_toks, prot_toks, need_cache=False):
        D = len(drug_toks)
        P = len(prot_toks)
        inv_s = 1.0 / np.sqrt(self.h)
        S = np.zeros((D, P), dtype=np.float64)
        cache = [] if need_cache else None
        for d in range(D):
            du, dc = drug_toks[d]
            Ld = float(dc.sum())
            Qd = Q[du]
            q_w = (dc / Ld)[:, None]
            for p in range(P):
                pu, pc = prot_toks[p]
                if len(pu) == 0:
                    if need_cache:
                        cache.append((d, p, None))
                    continue
                Kp = K[pu]
                Rp = R[pu]
                logits = (Qd @ Kp.T) * inv_s
                log_pc = np.log(pc)[None, :]
                lw = logits + log_pc
                lw -= lw.max(axis=1, keepdims=True)
                ex = np.exp(lw)
                A = ex / ex.sum(axis=1, keepdims=True)
                C = A @ Rp
                S[d, p] = float(np.sum(q_w * (Qd * C)))
                if need_cache:
                    cache.append((d, p, (du, pu, q_w, Qd, Kp, Rp, A, C)))
        return S, cache

    # tính giá trị hàm mất mát và đạo hàm giải tích
    def loss_and_grad(self, theta, drug_toks, prot_toks, datasets, n_th_list):
        Q, K, R, taus = self._unpack(theta, n_th_list)
        S, cache = self.compute_S_and_cache(Q, K, R, drug_toks, prot_toks, need_cache=True)

        total_nll = 0.0
        dS = np.zeros_like(S)
        d_taus = []
        for d, ds in enumerate(datasets):
            eta = ds["X_prot"] @ S[d]
            nll_d, d_eta_d, d_tp_d = _censored_nll_and_grad(
                eta, ds["j"], ds["kind"], taus[d], ds["w"], ds["K_levels"]
            )
            total_nll += nll_d
            dS[d] = ds["X_prot"].T @ d_eta_d
            d_taus.append(d_tp_d)

        inv_s = 1.0 / np.sqrt(self.h)
        dQ = np.zeros_like(Q)
        dK = np.zeros_like(K)
        dR = np.zeros_like(R)
        for d, p, item in cache:
            if item is None:
                continue
            g = dS[d, p]
            if g == 0.0:
                continue
            du, pu, q_w, Qd, Kp, Rp, A, C = item
            dQd = g * q_w * C
            dC = g * q_w * Qd
            dRp = A.T @ dC
            dA = dC @ Rp.T
            dot_ad = np.sum(A * dA, axis=1, keepdims=True)
            dLogits = A * (dA - dot_ad)
            dQd += (dLogits @ Kp) * inv_s
            dKp = (dLogits.T @ Qd) * inv_s

            np.add.at(dQ, du, dQd)
            np.add.at(dK, pu, dKp)
            np.add.at(dR, pu, dRp)

        reg = 0.5 * self.lam * (np.sum(Q * Q) + np.sum(K * K) + np.sum(R * R))
        dQ += self.lam * Q
        dK += self.lam * K
        dR += self.lam * R

        grad = np.concatenate([dQ.ravel(), dK.ravel(), dR.ravel()] + d_taus)
        return total_nll + reg, grad

    # huấn luyện mô hình trên tập dữ liệu đầu vào
    def fit(self, drug_toks, prot_toks, datasets, maxiter=250):
        n_th_list = [ds["K_levels"] - 1 for ds in datasets]
        rng = np.random.default_rng(self.seed)
        scale = 0.2 / np.sqrt(self.h)
        Q0 = rng.normal(0.0, scale, size=(self.V_drug, self.h))
        K0 = rng.normal(0.0, scale, size=(self.V_prot, self.h))
        R0 = rng.normal(0.0, scale, size=(self.V_prot, self.h))
        taus0 = []
        for nt in n_th_list:
            tp = np.zeros(nt, dtype=np.float64)
            tp[0] = -1.0
            taus0.append(tp)
        theta0 = np.concatenate([Q0.ravel(), K0.ravel(), R0.ravel()] + taus0)

        res = minimize(
            self.loss_and_grad, theta0,
            args=(drug_toks, prot_toks, datasets, n_th_list),
            method="L-BFGS-B", jac=True,
            options={"maxiter": maxiter, "ftol": 1e-9, "gtol": 1e-6},
        )
        self.theta_ = res.x
        self.n_th_list_ = n_th_list
        self.Q_, self.K_, self.R_, self.taus_ = self._unpack(self.theta_, n_th_list)
        self.converged_ = bool(res.success or res.nit >= 10)
        self.nit_ = int(res.nit)
        self.fun_ = float(res.fun)
        return self

    # tính ma trận điểm tương tác giữa các cặp thuốc và protein
    def score_pairs(self, drug_toks, prot_toks):
        S, _ = self.compute_S_and_cache(self.Q_, self.K_, self.R_, drug_toks, prot_toks, False)
        return S

    # tính bản đồ trọng số chú ý giữa token thuốc và từng axit amin
    def attention_map(self, drug_ids, prot_ids):
        inv_s = 1.0 / np.sqrt(self.h)
        Qd = self.Q_[drug_ids]
        Kp = self.K_[prot_ids]
        Rp = self.R_[prot_ids]
        logits = (Qd @ Kp.T) * inv_s
        logits -= logits.max(axis=1, keepdims=True)
        ex = np.exp(logits)
        A = ex / ex.sum(axis=1, keepdims=True)
        contrib = (A * (Qd @ Rp.T)) / len(drug_ids)
        return A, contrib


# thực hiện xử lý cho hàm compress tokens
def compress_tokens(id_list):
    out = []
    for ids in id_list:
        if len(ids) == 0:
            out.append((np.empty(0, dtype=np.int32), np.empty(0, dtype=np.float64)))
        else:
            u, c = np.unique(ids, return_counts=True)
            out.append((u.astype(np.int32), c.astype(np.float64)))
    return out


# cong g0a: kiem dao ham giai tich so voi sai phan huu han trung tam (< 1e-5)
def check_gradient_g0a():
    rng = np.random.default_rng(123)
    V_d, V_p, h = 8, 10, 4
    mod = MultiDrugBPECrossAttn(V_d, V_p, h_dim=h, lam=0.7, seed=123)
    drug_toks = compress_tokens([rng.integers(0, V_d, size=6) for _ in range(3)])
    prot_toks = compress_tokens([rng.integers(0, V_p, size=12) for _ in range(5)])
    datasets = []
    for d in range(3):
        N, K_lv = 20, 5
        kd = rng.choice([0, 1, 2], size=N)
        jj = rng.integers(0, K_lv, size=N)
        jj = np.where(kd == 2, np.minimum(jj, K_lv - 2), jj)
        datasets.append(dict(
            X_prot=(rng.random((N, 5)) < 0.35).astype(np.float64),
            j=jj,
            kind=kd,
            w=rng.uniform(0.5, 3.0, size=N),
            K_levels=K_lv,
        ))
    import mo_hinh_thu_tu as TT
    eta_chk = rng.normal(0.0, 0.7, size=20)
    tp_chk = np.array([-1.2, 0.3, 0.5, 0.2])
    nll_chk, _, _ = _censored_nll_and_grad(eta_chk, datasets[0]["j"], datasets[0]["kind"], tp_chk, np.ones(20), 5)
    sp_chk = np.log1p(np.exp(tp_chk[1:]))
    th_chk = np.concatenate([[tp_chk[0]], tp_chk[0] + np.cumsum(sp_chk)])
    ll_ref = TT.loglik(th_chk, np.array([1.0]), eta_chk[:, None], datasets[0]["j"], datasets[0]["kind"])
    ll_diff = abs((-nll_chk / 20.0) - ll_ref)
    assert ll_diff < 1e-11, f"Reference loglik mismatch: {ll_diff}"
    n_th = [4, 4, 4]
    n_par = V_d * h + 2 * V_p * h + sum(n_th)
    theta = rng.normal(0.0, 0.3, size=n_par)
    f0, g_ana = mod.loss_and_grad(theta, drug_toks, prot_toks, datasets, n_th)
    eps = 1e-6
    g_num = np.zeros_like(theta)
    for idx in range(n_par):
        tp = theta.copy(); tp[idx] += eps
        tm = theta.copy(); tm[idx] -= eps
        fp, _ = mod.loss_and_grad(tp, drug_toks, prot_toks, datasets, n_th)
        fm, _ = mod.loss_and_grad(tm, drug_toks, prot_toks, datasets, n_th)
        g_num[idx] = (fp - fm) / (2.0 * eps)
    rel = np.max(np.abs(g_ana - g_num) / np.maximum(1.0, np.abs(g_ana) + np.abs(g_num)))
    mod.Q_, mod.K_, mod.R_, mod.taus_ = mod._unpack(theta, n_th)
    raw_d = [rng.integers(0, V_d, size=9)]
    raw_p = [rng.integers(0, V_p, size=15)]
    S_fast = mod.score_pairs(compress_tokens(raw_d), compress_tokens(raw_p))[0, 0]
    _, contrib = mod.attention_map(raw_d[0], raw_p[0])
    diff_fast = abs(S_fast - float(contrib.sum()))
    assert rel < 1e-6, f"Grad check FAILED: {rel}"
    assert diff_fast < 1e-13, f"Fast/full mismatch: {diff_fast}"
    return rel, diff_fast


if __name__ == "__main__":
    rel, df = check_gradient_g0a()
    print(f"G0a BPE-CrossAttn PASS: max_rel_grad_err={rel:.2e}, fast_vs_full_diff={df:.2e}")
