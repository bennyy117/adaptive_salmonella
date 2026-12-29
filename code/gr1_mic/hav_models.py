"""Cac mo hinh dot HAV voi dao ham giai tich chinh xac (kiem cong G0a < 1e-6):
  1. MultiDrugBilinearOrdinal    : ESM2_Mean_ChemBERTa & ESM2_ShufSeq_ChemBERTa
  2. MultiDrugResCrossAttnOrdinal: ESM2_ResCrossAttn & ESM2_ResCrossAttn_ShufSeq (tung vi tri AA)
  3. NodeGateDualEmbGraphOrdinal : DualEmb + cong thang du rieng tung nut gamma_v khoi tao gan 0
  4. HomologyGraphFeatures       : Do thi tuong dong trinh tu ESM-2 / 3-mer / ShufESM2 tren 179 protein
"""
import numpy as np
from scipy.optimize import minimize

from hau_cross_attn import _censored_nll_and_grad, _sigmoid, predict_probs_from_eta


# =============================================================================
# 1. MULTI-DRUG BILINEAR (ESM-2 MEAN x CHEMBERTA MEAN)
# =============================================================================

class MultiDrugBilinearOrdinal:
    """s(d, p) = (u_d W_D) . (v_p W_P) / sqrt(h), eta_{i,d} = sum_{p in P_i} s(d, p)."""

    def __init__(self, d_drug: int, d_prot: int, h_dim: int = 12, lam: float = 1.0, seed: int = 42):
        self.d_drug = d_drug
        self.d_prot = d_prot
        self.h = h_dim
        self.lam = lam
        self.seed = seed

    def _unpack(self, theta, n_th_list):
        i = 0
        sD = self.d_drug * self.h
        WD = theta[i:i + sD].reshape(self.d_drug, self.h); i += sD
        sP = self.d_prot * self.h
        WP = theta[i:i + sP].reshape(self.d_prot, self.h); i += sP
        taus = []
        for nt in n_th_list:
            taus.append(theta[i:i + nt]); i += nt
        return WD, WP, taus

    def loss_and_grad(self, theta, U_drug, V_prot, datasets, n_th_list):
        WD, WP, taus = self._unpack(theta, n_th_list)
        inv_s = 1.0 / np.sqrt(self.h)
        Q = U_drug @ WD                           # (D, h)
        K = V_prot @ WP                           # (P, h)
        S = (Q @ K.T) * inv_s                     # (D, P)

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

        dQ = (dS @ K) * inv_s                     # (D, h)
        dK = (dS.T @ Q) * inv_s                   # (P, h)
        dWD = U_drug.T @ dQ + self.lam * WD
        dWP = V_prot.T @ dK + self.lam * WP
        reg = 0.5 * self.lam * (float(np.sum(WD * WD)) + float(np.sum(WP * WP)))
        grad = np.concatenate([dWD.ravel(), dWP.ravel()] + d_taus)
        return total_nll + reg, grad

    def fit(self, U_drug, V_prot, datasets, maxiter=300):
        n_th_list = [ds["K_levels"] - 1 for ds in datasets]
        rng = np.random.default_rng(self.seed)
        WD0 = rng.normal(0.0, 0.2 / np.sqrt(self.d_drug), size=(self.d_drug, self.h))
        WP0 = rng.normal(0.0, 0.2 / np.sqrt(self.d_prot), size=(self.d_prot, self.h))
        taus0 = []
        for nt in n_th_list:
            tp = np.zeros(nt, dtype=np.float64); tp[0] = -1.0
            taus0.append(tp)
        theta0 = np.concatenate([WD0.ravel(), WP0.ravel()] + taus0)
        res = minimize(
            self.loss_and_grad, theta0,
            args=(U_drug, V_prot, datasets, n_th_list),
            method="L-BFGS-B", jac=True,
            options={"maxiter": maxiter, "ftol": 1e-9, "gtol": 1e-6},
        )
        self.theta_ = res.x
        self.WD_, self.WP_, self.taus_ = self._unpack(self.theta_, n_th_list)
        self.converged_ = bool(res.success or res.nit >= 10)
        self.nit_ = int(res.nit)
        return self

    def score_pairs(self, U_drug, V_prot):
        inv_s = 1.0 / np.sqrt(self.h)
        return ((U_drug @ self.WD_) @ (V_prot @ self.WP_).T) * inv_s


# =============================================================================
# 2. MULTI-DRUG PER-RESIDUE ESM-2 CROSS-ATTENTION (CHEMBERTA TOKENS -> ESM-2 RESIDUES)
# =============================================================================

class MultiDrugResCrossAttnOrdinal:
    """Cross-Attention theo TUNG VI TRI AXIT AMIN tu nhung ngu canh ESM-2 va token ChemBERTa.
      Q_d = U_d W_Q  (L_d, h)
      K_p = H_p W_K  (L_p, h)
      V_p = H_p W_V  (L_p, h)
      alpha_{d,p}(a, b) = softmax_b( (Q_d[a] . K_p[b]) / sqrt(h) )
      c_{d,p,a} = sum_b alpha_{d,p}(a, b) V_p[b]
      s(d, p) = (1 / L_d) sum_a Q_d[a] . c_{d,p,a}
    """

    def __init__(self, d_drug: int, d_prot: int, h_dim: int = 12, lam: float = 1.0, seed: int = 42):
        self.d_drug = d_drug
        self.d_prot = d_prot
        self.h = h_dim
        self.lam = lam
        self.seed = seed

    def _unpack(self, theta, n_th_list):
        i = 0
        sQ = self.d_drug * self.h
        WQ = theta[i:i + sQ].reshape(self.d_drug, self.h); i += sQ
        sK = self.d_prot * self.h
        WK = theta[i:i + sK].reshape(self.d_prot, self.h); i += sK
        WV = theta[i:i + sK].reshape(self.d_prot, self.h); i += sK
        taus = []
        for nt in n_th_list:
            taus.append(theta[i:i + nt]); i += nt
        return WQ, WK, WV, taus

    def _forward_scores(self, WQ, WK, WV, U_list, H_list, active_p_idx=None, need_cache=False):
        D = len(U_list)
        P = len(H_list)
        inv_s = 1.0 / np.sqrt(self.h)
        Q_list = [U @ WQ for U in U_list]                     # list of (L_d, h)
        Q_all = np.vstack(Q_list)                             # (L_d_tot, h)
        d_slices = []
        off = 0
        for U in U_list:
            L_d = U.shape[0]
            d_slices.append((off, off + L_d, 1.0 / L_d))
            off += L_d

        S = np.zeros((D, P), dtype=np.float64)
        cache = {} if need_cache else None
        p_iter = range(P) if active_p_idx is None else active_p_idx

        for p in p_iter:
            Hp = H_list[p]
            if Hp.shape[0] == 0:
                continue
            Kp = Hp @ WK                                      # (L_p, h)
            Vp = Hp @ WV                                      # (L_p, h)
            logits = (Q_all @ Kp.T) * inv_s                   # (L_d_tot, L_p)
            logits -= logits.max(axis=1, keepdims=True)
            ex = np.exp(logits)
            A = ex / ex.sum(axis=1, keepdims=True)            # (L_d_tot, L_p)
            C = A @ Vp                                        # (L_d_tot, h)
            dots = np.sum(Q_all * C, axis=1)                  # (L_d_tot,)
            for d, (s0, s1, inv_Ld) in enumerate(d_slices):
                S[d, p] = float(dots[s0:s1].sum()) * inv_Ld
            if need_cache:
                cache[p] = (Kp, Vp, A, C)
        return S, Q_all, d_slices, cache

    def loss_and_grad(self, theta, U_list, H_list, datasets, n_th_list, active_p_idx):
        WQ, WK, WV, taus = self._unpack(theta, n_th_list)
        S, Q_all, d_slices, cache = self._forward_scores(
            WQ, WK, WV, U_list, H_list, active_p_idx=active_p_idx, need_cache=True
        )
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
        L_d_tot = Q_all.shape[0]
        dQ_all = np.zeros_like(Q_all)
        dWK = np.zeros_like(WK)
        dWV = np.zeros_like(WV)

        for p in active_p_idx:
            if p not in cache:
                continue
            g_col = dS[:, p]
            if not np.any(g_col):
                continue
            Kp, Vp, A, C = cache[p]
            # Per-query-row scalar g_row[a] = dS[d(a), p] / L_{d(a)}
            g_row = np.empty((L_d_tot, 1), dtype=np.float64)
            for d, (s0, s1, inv_Ld) in enumerate(d_slices):
                g_row[s0:s1, 0] = g_col[d] * inv_Ld
            # Direct path: S = sum_a g_row[a] * (Q_all[a] . C[a])
            dQ_all += g_row * C
            dC = g_row * Q_all                                # (L_d_tot, h)
            # C = A @ Vp -> dVp = A.T @ dC, dA = dC @ Vp.T
            dVp = A.T @ dC                                    # (L_p, h)
            dA = dC @ Vp.T                                    # (L_d_tot, L_p)
            dot_ad = np.sum(A * dA, axis=1, keepdims=True)
            dLogits = A * (dA - dot_ad)                       # (L_d_tot, L_p)
            dQ_all += (dLogits @ Kp) * inv_s
            dKp = (dLogits.T @ Q_all) * inv_s                 # (L_p, h)

            Hp = H_list[p]
            dWK += Hp.T @ dKp
            dWV += Hp.T @ dVp

        U_all = np.vstack(U_list)
        dWQ = U_all.T @ dQ_all

        reg = 0.5 * self.lam * (float(np.sum(WQ * WQ)) + float(np.sum(WK * WK)) + float(np.sum(WV * WV)))
        dWQ += self.lam * WQ
        dWK += self.lam * WK
        dWV += self.lam * WV
        grad = np.concatenate([dWQ.ravel(), dWK.ravel(), dWV.ravel()] + d_taus)
        return total_nll + reg, grad

    def fit(self, U_list, H_list, datasets, maxiter=200):
        n_th_list = [ds["K_levels"] - 1 for ds in datasets]
        # Only proteins present in at least one training observation participate (speed + G0b!)
        present = np.zeros(len(H_list), dtype=bool)
        for ds in datasets:
            present |= (ds["X_prot"].sum(axis=0) > 0)
        active_p_idx = np.flatnonzero(present).tolist()

        rng = np.random.default_rng(self.seed)
        WQ0 = rng.normal(0.0, 0.2 / np.sqrt(self.d_drug), size=(self.d_drug, self.h))
        WK0 = rng.normal(0.0, 0.2 / np.sqrt(self.d_prot), size=(self.d_prot, self.h))
        WV0 = rng.normal(0.0, 0.2 / np.sqrt(self.d_prot), size=(self.d_prot, self.h))
        taus0 = []
        for nt in n_th_list:
            tp = np.zeros(nt, dtype=np.float64); tp[0] = -1.0
            taus0.append(tp)
        theta0 = np.concatenate([WQ0.ravel(), WK0.ravel(), WV0.ravel()] + taus0)

        res = minimize(
            self.loss_and_grad, theta0,
            args=(U_list, H_list, datasets, n_th_list, active_p_idx),
            method="L-BFGS-B", jac=True,
            options={"maxiter": maxiter, "ftol": 1e-8, "gtol": 1e-5},
        )
        self.theta_ = res.x
        self.WQ_, self.WK_, self.WV_, self.taus_ = self._unpack(self.theta_, n_th_list)
        self.converged_ = bool(res.success or res.nit >= 10)
        self.nit_ = int(res.nit)
        return self

    def score_pairs(self, U_list, H_list):
        S, _, _, _ = self._forward_scores(self.WQ_, self.WK_, self.WV_, U_list, H_list, None, False)
        return S

    def attention_map(self, U_d, H_p):
        inv_s = 1.0 / np.sqrt(self.h)
        Qd = U_d @ self.WQ_
        Kp = H_p @ self.WK_
        Vp = H_p @ self.WV_
        logits = (Qd @ Kp.T) * inv_s
        logits -= logits.max(axis=1, keepdims=True)
        ex = np.exp(logits)
        A = ex / ex.sum(axis=1, keepdims=True)                # (L_d, L_p)
        contrib = (A * (Qd @ Vp.T)) / U_d.shape[0]
        return A, contrib


# =============================================================================
# 3. PER-NODE GATED RESIDUAL DUAL-EMBEDDING GRAPH (FIXING floR SINGLE-GENE DILUTION)
# =============================================================================

class NodeGateDualEmbGraphOrdinal:
    """Nang cap DualEmb_ResGCN cua dot HAU voi cong thang du RIENG TUNG NUT:
      gamma_v = sigmoid(g_v), khoi tao g_v = g_init (-3.0 -> gamma_v ~ 0.047)
      M(gamma) = diag(1 - gamma) + diag(gamma) @ A_off
      Phat L2 keo g_v ve g_init de cac gene don doc khong bi hang xom plasmid pha loang.
    """

    def __init__(self, N_nodes: int, D_prot: int, K_state: int = 8, H_dim: int = 16,
                 lam: float = 1.0, lam_gate: float = 0.5, g_init: float = -3.0, seed: int = 42):
        self.N = N_nodes
        self.D = D_prot
        self.K = K_state
        self.H = H_dim
        self.lam = lam
        self.lam_gate = lam_gate
        self.g_init = g_init
        self.seed = seed

    def _unpack(self, theta, n_th):
        K, D, H, N = self.K, self.D, self.H, self.N
        i = 0
        e0 = theta[i:i + K]; i += K
        e1 = theta[i:i + K]; i += K
        W_st = theta[i:i + K * H].reshape(K, H); i += K * H
        W_pr = theta[i:i + D * H].reshape(D, H); i += D * H
        b = theta[i:i + H]; i += H
        w_out = theta[i:i + H]; i += H
        g_raw = theta[i:i + N]; i += N
        tau_p = theta[i:i + n_th]
        return e0, e1, W_st, W_pr, b, w_out, g_raw, tau_p

    def _forward_unique(self, X_u, Z_prot, A_off, params):
        e0, e1, W_st, W_pr, b, w_out, g_raw, _ = params
        gamma = _sigmoid(g_raw)                               # (N,)
        v0 = e0 @ W_st
        dv = (e1 - e0) @ W_st
        base = (Z_prot @ W_pr) + v0[None, :]                  # (N, H)
        F = base[None, :, :] + X_u[:, :, None] * dv[None, None, :]  # (U, N, H)
        AF = np.einsum("ij,ujh->uih", A_off, F)               # (U, N, H)
        S = (1.0 - gamma)[None, :, None] * F + gamma[None, :, None] * AF + b[None, None, :]
        Y = np.tanh(S)
        inv_sN = 1.0 / np.sqrt(self.N)
        eta_u = np.einsum("unh,h->u", Y, w_out) * inv_sN
        return eta_u, F, AF, Y, gamma

    def loss_and_grad(self, theta, X_u, inv_idx, Z_prot, A_off, j, kind, w, K_levels):
        n_th = K_levels - 1
        params = self._unpack(theta, n_th)
        e0, e1, W_st, W_pr, b, w_out, g_raw, tau_p = params

        eta_u, F, AF, Y, gamma = self._forward_unique(X_u, Z_prot, A_off, params)
        eta = eta_u[inv_idx]
        nll, d_eta, d_tp = _censored_nll_and_grad(eta, j, kind, tau_p, w, K_levels)

        d_eta_u = np.zeros(len(X_u), dtype=np.float64)
        np.add.at(d_eta_u, inv_idx, d_eta)

        inv_sN = 1.0 / np.sqrt(self.N)
        d_wout = np.einsum("u,unh->h", d_eta_u, Y) * inv_sN
        G_S = ((d_eta_u * inv_sN)[:, None, None] * w_out[None, None, :]) * (1.0 - Y * Y)
        d_b = G_S.sum(axis=(0, 1))

        # Backprop through S = (1-gamma)*F + gamma*(A_off @ F) + b
        d_gamma = np.sum(G_S * (AF - F), axis=(0, 2))         # (N,)
        d_g = d_gamma * gamma * (1.0 - gamma)

        # G_F = (1-gamma)*G_S + A_off^T @ (gamma * G_S)
        G_F = (1.0 - gamma)[None, :, None] * G_S + np.einsum(
            "ji,ujh->uih", A_off, gamma[None, :, None] * G_S
        )

        A1 = np.einsum("un,unh->h", X_u, G_F)
        A0 = G_F.sum(axis=(0, 1)) - A1
        d_e0 = W_st @ A0
        d_e1 = W_st @ A1
        d_Wst = np.outer(e0, A0) + np.outer(e1, A1)
        d_Wpr = Z_prot.T @ G_F.sum(axis=0)

        reg = 0.5 * self.lam * (
            np.sum(e0 * e0) + np.sum(e1 * e1) + np.sum(W_st * W_st)
            + np.sum(W_pr * W_pr) + np.sum(w_out * w_out)
        ) + 0.5 * self.lam_gate * float(np.sum((g_raw - self.g_init) ** 2))

        d_e0 += self.lam * e0
        d_e1 += self.lam * e1
        d_Wst += self.lam * W_st
        d_Wpr += self.lam * W_pr
        d_wout += self.lam * w_out
        d_g += self.lam_gate * (g_raw - self.g_init)

        grad = np.concatenate([d_e0, d_e1, d_Wst.ravel(), d_Wpr.ravel(), d_b, d_wout, d_g, d_tp])
        return nll + reg, grad

    def fit(self, X_train, Z_prot, A_off, j, kind, w, K_levels, maxiter=250):
        Xb = (X_train > 0).astype(np.float64)
        X_u, inv_idx = np.unique(Xb, axis=0, return_inverse=True)
        n_th = K_levels - 1
        rng = np.random.default_rng(self.seed)
        e0 = rng.normal(0.0, 0.25, size=self.K)
        e1 = rng.normal(0.0, 0.25, size=self.K)
        W_st = rng.normal(0.0, 0.25 / np.sqrt(self.K), size=(self.K, self.H))
        W_pr = rng.normal(0.0, 0.25 / np.sqrt(self.D), size=(self.D, self.H))
        b = np.zeros(self.H, dtype=np.float64)
        w_out = rng.normal(0.0, 0.25 / np.sqrt(self.H), size=self.H)
        g_raw = np.full(self.N, self.g_init, dtype=np.float64)
        tp = np.zeros(n_th, dtype=np.float64); tp[0] = -1.0
        theta0 = np.concatenate([e0, e1, W_st.ravel(), W_pr.ravel(), b, w_out, g_raw, tp])

        res = minimize(
            self.loss_and_grad, theta0,
            args=(X_u, inv_idx, Z_prot, A_off, j, kind, w, K_levels),
            method="L-BFGS-B", jac=True,
            options={"maxiter": maxiter, "ftol": 1e-9, "gtol": 1e-6},
        )
        self.theta_ = res.x
        self.n_th_ = n_th
        self.K_levels_ = K_levels
        self.Z_prot_ = Z_prot
        self.A_off_ = A_off
        self.params_ = self._unpack(self.theta_, n_th)
        self.gamma_vec_ = _sigmoid(self.params_[6])
        self.gamma_mean_ = float(self.gamma_vec_.mean())
        self.converged_ = bool(res.success or res.nit >= 10)
        return self

    def predict_eta(self, X_test):
        Xb = (X_test > 0).astype(np.float64)
        X_u, inv_idx = np.unique(Xb, axis=0, return_inverse=True)
        eta_u, _, _, _, _ = self._forward_unique(X_u, self.Z_prot_, self.A_off_, self.params_)
        return eta_u[inv_idx]

    def predict_probs(self, X_test):
        return predict_probs_from_eta(self.predict_eta(X_test), self.params_[7], self.K_levels_)


# =============================================================================
# 4. SEQUENCE-HOMOLOGY GRAPH AGGREGATION (ALL 179 PROTEINS -> TRAIN NODES, ZERO CATALOG)
# =============================================================================

def fit_homology_operator_esm2(E_all: np.ndarray, tr_prot_idx: np.ndarray, tau: float = 0.85):
    """Xay toan tu do thi tuong dong ESM-2 (centered cosine fit THUAN tren tr_prot_idx).
    Tra ve (A_hom [P_all, P_tr], deg_sqrt_inv [P_tr], n_train_edges).
    """
    E = np.asarray(E_all, dtype=np.float64)
    mu = E[tr_prot_idx].mean(axis=0, keepdims=True)
    Ec = E - mu
    En = Ec / np.maximum(np.linalg.norm(Ec, axis=1, keepdims=True), 1e-12)
    C = En @ En[tr_prot_idx].T                                # (P_all, P_tr)
    A = np.where(C >= tau, C, 0.0)
    # Enforce exact 1.0 self-loop on every training node
    for col_i, p_i in enumerate(tr_prot_idx):
        A[p_i, col_i] = 1.0
    A_tt = A[tr_prot_idx, :]                                  # (P_tr, P_tr)
    deg = np.maximum(A_tt.sum(axis=1), 1.0)
    inv_sqrt_deg = 1.0 / np.sqrt(deg)
    n_edges = int(((A_tt > 0).sum() - len(tr_prot_idx)) // 2)
    return A, inv_sqrt_deg, n_edges


def fit_homology_operator_kmer3(seqs_all, tr_prot_idx: np.ndarray, tau: float = 0.30):
    """Xay toan tu do thi tuong dong 3-mer TF-IDF (fit THUAN tren tr_prot_idx)."""
    AA_SET = set("ACDEFGHIKLMNPQRSTVWY")
    clean = ["".join(c for c in s.strip().upper() if c in AA_SET) for s in seqs_all]
    vocab = {}
    for p_i in tr_prot_idx:
        aa = clean[p_i]
        for k in range(len(aa) - 2):
            km = aa[k:k + 3]
            if km not in vocab:
                vocab[km] = len(vocab)
    V = len(vocab)
    M = np.zeros((len(clean), V), dtype=np.float64)
    for r, aa in enumerate(clean):
        L = max(len(aa) - 2, 1)
        for k in range(len(aa) - 2):
            idx = vocab.get(aa[k:k + 3])
            if idx is not None:
                M[r, idx] += 1.0
        M[r] /= L
    df = (M[tr_prot_idx] > 0).sum(axis=0)
    idf = np.log((len(tr_prot_idx) + 1.0) / (df + 1.0)) + 1.0
    Tf = M * idf[None, :]
    Tn = Tf / np.maximum(np.linalg.norm(Tf, axis=1, keepdims=True), 1e-12)
    C = Tn @ Tn[tr_prot_idx].T
    A = np.where(C >= tau, C, 0.0)
    for col_i, p_i in enumerate(tr_prot_idx):
        A[p_i, col_i] = 1.0
    A_tt = A[tr_prot_idx, :]
    deg = np.maximum(A_tt.sum(axis=1), 1.0)
    inv_sqrt_deg = 1.0 / np.sqrt(deg)
    n_edges = int(((A_tt > 0).sum() - len(tr_prot_idx)) // 2)
    return A, inv_sqrt_deg, n_edges


def apply_homology_max_pool(X_bin_all: np.ndarray, A_hom: np.ndarray, inv_sqrt_deg: np.ndarray):
    """Tinh X_tilde[i, v] = inv_sqrt_deg[v] * max_{u in P_i} A_hom[u, v].
    Nhanh, vecto hoa qua cac profile duy nhat.
    """
    Xb = (X_bin_all > 0)
    X_u, inv_idx = np.unique(Xb, axis=0, return_inverse=True)
    U, _ = X_u.shape
    P_tr = A_hom.shape[1]
    out_u = np.zeros((U, P_tr), dtype=np.float64)
    for i in range(U):
        p_idx = np.flatnonzero(X_u[i])
        if len(p_idx):
            out_u[i] = A_hom[p_idx].max(axis=0) * inv_sqrt_deg
    return out_u[inv_idx]


# =============================================================================
# GATE G0a: ANALYTICAL GRADIENT CHECK FOR ALL THREE NEW MODELS (< 1e-6)
# =============================================================================

def check_gradient_g0a_hav():
    rng = np.random.default_rng(2026)
    errs = {}

    # 1. MultiDrugBilinearOrdinal
    D_dr, P_pr, d_c, d_p, h = 3, 5, 4, 6, 3
    U_d = rng.normal(0.0, 1.0, size=(D_dr, d_c))
    V_p = rng.normal(0.0, 1.0, size=(P_pr, d_p))
    datasets = []
    for _ in range(D_dr):
        N, K_lv = 18, 5
        kd = rng.choice([0, 1, 2], size=N)
        jj = rng.integers(0, K_lv, size=N)
        jj = np.where(kd == 2, np.minimum(jj, K_lv - 2), jj)
        datasets.append(dict(
            X_prot=(rng.random((N, P_pr)) < 0.4).astype(np.float64),
            j=jj, kind=kd, w=rng.uniform(0.5, 2.5, size=N), K_levels=K_lv,
        ))
    n_th = [4, 4, 4]
    m1 = MultiDrugBilinearOrdinal(d_c, d_p, h_dim=h, lam=0.8)
    th1 = rng.normal(0.0, 0.3, size=d_c * h + d_p * h + sum(n_th))
    _, g1 = m1.loss_and_grad(th1, U_d, V_p, datasets, n_th)
    eps = 1e-6
    g1_num = np.zeros_like(th1)
    for i in range(len(th1)):
        tp = th1.copy(); tp[i] += eps
        tm = th1.copy(); tm[i] -= eps
        g1_num[i] = (m1.loss_and_grad(tp, U_d, V_p, datasets, n_th)[0]
                     - m1.loss_and_grad(tm, U_d, V_p, datasets, n_th)[0]) / (2 * eps)
    errs["bilinear"] = float(np.max(np.abs(g1 - g1_num) / np.maximum(1.0, np.abs(g1) + np.abs(g1_num))))

    # 2. MultiDrugResCrossAttnOrdinal
    U_list = [rng.normal(0.0, 1.0, size=(4 + d, d_c)) for d in range(D_dr)]
    H_list = [rng.normal(0.0, 1.0, size=(6 + p, d_p)) for p in range(P_pr)]
    m2 = MultiDrugResCrossAttnOrdinal(d_c, d_p, h_dim=h, lam=0.7)
    th2 = rng.normal(0.0, 0.25, size=d_c * h + 2 * d_p * h + sum(n_th))
    act = list(range(P_pr))
    _, g2 = m2.loss_and_grad(th2, U_list, H_list, datasets, n_th, act)
    g2_num = np.zeros_like(th2)
    for i in range(len(th2)):
        tp = th2.copy(); tp[i] += eps
        tm = th2.copy(); tm[i] -= eps
        g2_num[i] = (m2.loss_and_grad(tp, U_list, H_list, datasets, n_th, act)[0]
                     - m2.loss_and_grad(tm, U_list, H_list, datasets, n_th, act)[0]) / (2 * eps)
    errs["res_cross_attn"] = float(np.max(np.abs(g2 - g2_num) / np.maximum(1.0, np.abs(g2) + np.abs(g2_num))))

    # 3. NodeGateDualEmbGraphOrdinal
    N_n, D_z, K_s, H_d, B, K_lv = 7, 5, 3, 4, 22, 5
    X = (rng.random((B, N_n)) < 0.35).astype(np.float64)
    X_u, inv = np.unique(X, axis=0, return_inverse=True)
    Z = rng.normal(0.0, 1.0, size=(N_n, D_z))
    adj = np.zeros((N_n, N_n))
    for u, v in [(0, 1), (1, 2), (2, 3), (4, 5), (0, 3)]:
        adj[u, v] = adj[v, u] = 1.0
    deg = adj.sum(axis=1)
    inv_s = np.zeros_like(deg)
    nz = deg > 0
    inv_s[nz] = 1.0 / np.sqrt(deg[nz])
    A_off = (inv_s[:, None] * adj) * inv_s[None, :]
    kd = rng.choice([0, 1, 2], size=B)
    jj = rng.integers(0, K_lv, size=B)
    jj = np.where(kd == 2, np.minimum(jj, K_lv - 2), jj)
    ww = rng.uniform(0.5, 2.5, size=B)
    m3 = NodeGateDualEmbGraphOrdinal(N_n, D_z, K_s, H_d, lam=0.8, lam_gate=0.5, g_init=-3.0)
    n_par3 = 2 * K_s + K_s * H_d + D_z * H_d + 2 * H_d + N_n + (K_lv - 1)
    th3 = rng.normal(0.0, 0.3, size=n_par3)
    _, g3 = m3.loss_and_grad(th3, X_u, inv, Z, A_off, jj, kd, ww, K_lv)
    g3_num = np.zeros_like(th3)
    for i in range(n_par3):
        tp = th3.copy(); tp[i] += eps
        tm = th3.copy(); tm[i] -= eps
        g3_num[i] = (m3.loss_and_grad(tp, X_u, inv, Z, A_off, jj, kd, ww, K_lv)[0]
                     - m3.loss_and_grad(tm, X_u, inv, Z, A_off, jj, kd, ww, K_lv)[0]) / (2 * eps)
    errs["node_gate_resgcn"] = float(np.max(np.abs(g3 - g3_num) / np.maximum(1.0, np.abs(g3) + np.abs(g3_num))))

    for k, v in errs.items():
        assert v < 1e-6, f"G0a FAILED for {k}: {v}"
    return errs


if __name__ == "__main__":
    e = check_gradient_g0a_hav()
    print("G0a HAV PASS:", {k: f"{v:.2e}" for k, v in e.items()})
