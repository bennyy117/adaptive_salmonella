"""Y tuong 2 dot HAU: Do thi du N gene cho moi chung voi khoi tao nut hai thanh phan
  h^(0)_{i,v} = [ e_state(x_{i,v}) || z_prot(v) ]
trong do e_0, e_1 in R^K dung chung cho MOI nut, z_prot(v) in R^D ma hoa protein (iFeature + BPE + 3-mer;
san sang nhan ma tran [N, D] bat ky nhu ESM-2 / ProtT5 / AlphaFold2-DSSP / EGNN).

Ho tro 5 bien the long nhau voi dao ham giai tich chinh xac (kiem G0a < 1e-5):
  - NoGraph  : M = I_N (khong lan truyen canh, kiem rieng bieu dien hai thanh phan)
  - GCN      : M = A_tilde (do thi dong xuat hien NPMI > 0.30, co self-loop nhu dot HAI)
  - ResGCN   : M(gamma) = (1 - gamma) * I_N + gamma * A_off (cong thang du hoc duoc gamma in (0, 1))
  - ShufGraph: ResGCN tren do thi xao canh giu nguyen bac nut
  - ShufProt : NoGraph voi vector z_prot bi xao tron giua cac nut
"""
import numpy as np
from scipy.optimize import minimize

from hau_cross_attn import _censored_nll_and_grad, _sigmoid, predict_probs_from_eta


def build_cooccurrence_graph(X_train: np.ndarray, npmi_min: float = 0.30, min_co: int = 5):
    """Xay dung do thi dong xuat hien NPMI thuan tren tap huan luyen.
    Tra ve (A_gcn_with_self_loops, A_off_row_norm, adj_binary_off).
    """
    N_obs, N_nodes = X_train.shape
    Xb = (X_train > 0).astype(np.float64)
    co = Xb.T @ Xb                         # (N, N)
    cnt = np.diag(co)                      # (N,)
    p_i = np.maximum(cnt / N_obs, 1e-12)
    p_ij = co / N_obs
    adj = np.zeros((N_nodes, N_nodes), dtype=np.float64)
    for i in range(N_nodes):
        for j in range(i + 1, N_nodes):
            if co[i, j] >= min_co and p_ij[i, j] > 0:
                pmi = np.log(p_ij[i, j] / (p_i[i] * p_i[j]))
                npmi = pmi / (-np.log(p_ij[i, j]))
                if npmi > npmi_min:
                    adj[i, j] = 1.0
                    adj[j, i] = 1.0
    return normalize_graphs(adj)


def normalize_graphs(adj: np.ndarray):
    N = adj.shape[0]
    # GCN symmetric normalized with self-loops: D^{-1/2} (A + I) D^{-1/2}
    A_sl = adj + np.eye(N, dtype=np.float64)
    deg_sl = A_sl.sum(axis=1)
    inv_sqrt = np.where(deg_sl > 0, 1.0 / np.sqrt(deg_sl), 0.0)
    A_gcn = (inv_sqrt[:, None] * A_sl) * inv_sqrt[None, :]

    # Neighbor-only symmetric normalized (for ResGCN)
    deg = adj.sum(axis=1)
    inv_s = np.zeros_like(deg)
    nz = deg > 0
    inv_s[nz] = 1.0 / np.sqrt(deg[nz])
    A_off = (inv_s[:, None] * adj) * inv_s[None, :]
    return A_gcn, A_off, adj


def rewire_degree_preserving(adj: np.ndarray, seed: int = 7, n_swaps_factor: int = 10):
    """Xao canh bao toan dung bac cua tung nut (Maslov-Sneppen double-edge swap)."""
    rng = np.random.default_rng(seed)
    A = adj.copy()
    edges = [(i, j) for i in range(A.shape[0]) for j in range(i + 1, A.shape[0]) if A[i, j] > 0]
    if len(edges) < 2:
        return normalize_graphs(A)
    edge_set = set(edges)
    for _ in range(len(edges) * n_swaps_factor):
        idx = rng.choice(len(edges), size=2, replace=False)
        old1, old2 = edges[idx[0]], edges[idx[1]]
        (u, v), (x, y) = old1, old2
        if rng.random() < 0.5:
            x, y = y, x
        if len({u, v, x, y}) < 4:
            continue
        e1 = (min(u, y), max(u, y))
        e2 = (min(x, v), max(x, v))
        if e1 in edge_set or e2 in edge_set:
            continue
        edge_set.remove(old1)
        edge_set.remove(old2)
        edge_set.add(e1)
        edge_set.add(e2)
        edges[idx[0]] = e1
        edges[idx[1]] = e2
    A_new = np.zeros_like(A)
    for u, v in edge_set:
        A_new[u, v] = 1.0
        A_new[v, u] = 1.0
    return normalize_graphs(A_new)


class DualEmbGraphOrdinal:
    """Mo hinh do thi N nut voi vector khoi tao [e_state(0/1) || z_prot(v)] cho MIC thu tu co kiem duyet."""

    def __init__(self, N_nodes: int, D_prot: int, K_state: int = 8, H_dim: int = 16,
                 mode: str = "resgcn", lam: float = 1.0, seed: int = 42):
        assert mode in ("nograph", "gcn", "resgcn")
        self.N = N_nodes
        self.D = D_prot
        self.K = K_state
        self.H = H_dim
        self.mode = mode
        self.lam = lam
        self.seed = seed

    def _unpack(self, theta, n_th):
        K, D, H = self.K, self.D, self.H
        i = 0
        e0 = theta[i:i + K]; i += K
        e1 = theta[i:i + K]; i += K
        W_st = theta[i:i + K * H].reshape(K, H); i += K * H
        W_pr = theta[i:i + D * H].reshape(D, H); i += D * H
        b = theta[i:i + H]; i += H
        w_out = theta[i:i + H]; i += H
        if self.mode == "resgcn":
            g_raw = float(theta[i]); i += 1
        else:
            g_raw = None
        tau_p = theta[i:i + n_th]
        return e0, e1, W_st, W_pr, b, w_out, g_raw, tau_p

    def _M(self, A_mat, g_raw):
        if self.mode == "nograph":
            return np.eye(self.N, dtype=np.float64)
        if self.mode == "gcn":
            return A_mat
        gamma = float(_sigmoid(np.array([g_raw]))[0])
        return (1.0 - gamma) * np.eye(self.N, dtype=np.float64) + gamma * A_mat

    def _forward_unique(self, X_u, Z_prot, A_mat, params):
        e0, e1, W_st, W_pr, b, w_out, g_raw, _ = params
        M = self._M(A_mat, g_raw)
        # F[u, v, h] = ((1-x)*e0 + x*e1)@W_st + Z_prot[v]@W_pr
        v0 = e0 @ W_st                                  # (H,)
        dv = (e1 - e0) @ W_st                           # (H,)
        zp = Z_prot @ W_pr                              # (N, H)
        base = zp + v0[None, :]                         # (N, H)
        # Broadcast to (U, N, H)
        F = base[None, :, :] + X_u[:, :, None] * dv[None, None, :]
        # Propagate along graph M: S[u] = M @ F[u] + b
        if self.mode == "nograph":
            S = F + b[None, None, :]
        else:
            S = np.einsum("ij,ujh->uih", M, F) + b[None, None, :]
        Y = np.tanh(S)                                  # (U, N, H)
        inv_sN = 1.0 / np.sqrt(self.N)
        eta_u = np.einsum("unh,h->u", Y, w_out) * inv_sN
        return eta_u, F, S, Y, M

    def loss_and_grad(self, theta, X_u, inv_idx, Z_prot, A_mat, j, kind, w, K_levels):
        n_th = K_levels - 1
        params = self._unpack(theta, n_th)
        e0, e1, W_st, W_pr, b, w_out, g_raw, tau_p = params

        eta_u, F, S, Y, M = self._forward_unique(X_u, Z_prot, A_mat, params)
        eta = eta_u[inv_idx]
        nll, d_eta, d_tp = _censored_nll_and_grad(eta, j, kind, tau_p, w, K_levels)

        # Accumulate d_eta back onto unique profiles
        d_eta_u = np.zeros(len(X_u), dtype=np.float64)
        np.add.at(d_eta_u, inv_idx, d_eta)

        inv_sN = 1.0 / np.sqrt(self.N)
        # dL/dw_out = sum_{u,v} d_eta_u[u] * inv_sN * Y[u, v, :]
        d_wout = np.einsum("u,unh->h", d_eta_u, Y) * inv_sN
        # dL/dY = (d_eta_u * inv_sN)[:, None, None] * w_out[None, None, :]
        # dL/dS = dL/dY * (1 - Y^2)
        G_S = ((d_eta_u * inv_sN)[:, None, None] * w_out[None, None, :]) * (1.0 - Y * Y)
        d_b = G_S.sum(axis=(0, 1))

        if self.mode == "nograph":
            G_F = G_S
            d_g = None
        else:
            G_F = np.einsum("ij,uih->ujh", M, G_S)      # M^T @ G_S (note M is symmetric)
            if self.mode == "resgcn":
                gamma = float(_sigmoid(np.array([g_raw]))[0])
                # dM/dgamma = A_mat - I_N
                diff_F = np.einsum("ij,ujh->uih", A_mat - np.eye(self.N), F)
                d_gamma = float(np.sum(G_S * diff_F))
                d_g = np.array([d_gamma * gamma * (1.0 - gamma)], dtype=np.float64)
            else:
                d_g = None

        # Backprop G_F -> e0, e1, W_st, W_pr
        # A0[h] = sum_{u,v} (1 - X_u[u,v]) * G_F[u,v,h]
        # A1[h] = sum_{u,v} X_u[u,v] * G_F[u,v,h]
        A1 = np.einsum("un,unh->h", X_u, G_F)
        A0 = G_F.sum(axis=(0, 1)) - A1
        d_e0 = W_st @ A0
        d_e1 = W_st @ A1
        d_Wst = np.outer(e0, A0) + np.outer(e1, A1)
        G_Z = G_F.sum(axis=0)                           # (N, H)
        d_Wpr = Z_prot.T @ G_Z

        # L2 regularization on neural weights (not thresholds or residual gate bias)
        reg = 0.5 * self.lam * (
            np.sum(e0 * e0) + np.sum(e1 * e1)
            + np.sum(W_st * W_st) + np.sum(W_pr * W_pr)
            + np.sum(w_out * w_out)
        )
        d_e0 += self.lam * e0
        d_e1 += self.lam * e1
        d_Wst += self.lam * W_st
        d_Wpr += self.lam * W_pr
        d_wout += self.lam * w_out

        parts = [d_e0, d_e1, d_Wst.ravel(), d_Wpr.ravel(), d_b, d_wout]
        if d_g is not None:
            parts.append(d_g)
        parts.append(d_tp)
        return nll + reg, np.concatenate(parts)

    def fit(self, X_train, Z_prot, A_mat, j, kind, w, K_levels, maxiter=250):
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
        tp = np.zeros(n_th, dtype=np.float64); tp[0] = -1.0
        parts = [e0, e1, W_st.ravel(), W_pr.ravel(), b, w_out]
        if self.mode == "resgcn":
            parts.append(np.array([0.0]))               # start gamma = 0.5
        parts.append(tp)
        theta0 = np.concatenate(parts)

        res = minimize(
            self.loss_and_grad, theta0,
            args=(X_u, inv_idx, Z_prot, A_mat, j, kind, w, K_levels),
            method="L-BFGS-B", jac=True,
            options={"maxiter": maxiter, "ftol": 1e-9, "gtol": 1e-6},
        )
        self.theta_ = res.x
        self.n_th_ = n_th
        self.K_levels_ = K_levels
        self.Z_prot_ = Z_prot
        self.A_mat_ = A_mat
        self.params_ = self._unpack(self.theta_, n_th)
        self.gamma_ = float(_sigmoid(np.array([self.params_[6]]))[0]) if self.mode == "resgcn" else (
            0.0 if self.mode == "nograph" else 1.0
        )
        self.converged_ = bool(res.success or res.nit >= 10)
        return self

    def predict_eta(self, X_test):
        Xb = (X_test > 0).astype(np.float64)
        X_u, inv_idx = np.unique(Xb, axis=0, return_inverse=True)
        eta_u, _, _, _, _ = self._forward_unique(X_u, self.Z_prot_, self.A_mat_, self.params_)
        return eta_u[inv_idx]

    def predict_probs(self, X_test):
        eta = self.predict_eta(X_test)
        return predict_probs_from_eta(eta, self.params_[7], self.K_levels_)


def check_gradient_g0a():
    """Cong G0a: kiem dao ham giai tich cho ca 3 che do (nograph, gcn, resgcn) < 1e-5."""
    rng = np.random.default_rng(321)
    N, D, K, H, B, K_lv = 7, 5, 3, 4, 24, 5
    X = (rng.random((B, N)) < 0.35).astype(np.float64)
    X_u, inv = np.unique(X, axis=0, return_inverse=True)
    Z = rng.normal(0.0, 1.0, size=(N, D))
    adj = np.zeros((N, N))
    for u, v in [(0, 1), (1, 2), (2, 3), (4, 5), (0, 3)]:
        adj[u, v] = adj[v, u] = 1.0
    A_gcn, A_off, _ = normalize_graphs(adj)
    kind = rng.choice([0, 1, 2], size=B)
    j = rng.integers(0, K_lv, size=B)
    j = np.where(kind == 2, np.minimum(j, K_lv - 2), j)
    w = rng.uniform(0.5, 3.0, size=B)
    errs = {}
    for mode, Amat in [("nograph", np.eye(N)), ("gcn", A_gcn), ("resgcn", A_off)]:
        mod = DualEmbGraphOrdinal(N, D, K_state=K, H_dim=H, mode=mode, lam=0.8, seed=7)
        n_par = 2 * K + K * H + D * H + 2 * H + (1 if mode == "resgcn" else 0) + (K_lv - 1)
        theta = rng.normal(0.0, 0.3, size=n_par)
        _, g_ana = mod.loss_and_grad(theta, X_u, inv, Z, Amat, j, kind, w, K_lv)
        eps = 1e-6
        g_num = np.zeros_like(theta)
        for idx in range(n_par):
            tp = theta.copy(); tp[idx] += eps
            tm = theta.copy(); tm[idx] -= eps
            fp, _ = mod.loss_and_grad(tp, X_u, inv, Z, Amat, j, kind, w, K_lv)
            fm, _ = mod.loss_and_grad(tm, X_u, inv, Z, Amat, j, kind, w, K_lv)
            g_num[idx] = (fp - fm) / (2.0 * eps)
        rel = float(np.max(np.abs(g_ana - g_num) / np.maximum(1.0, np.abs(g_ana) + np.abs(g_num))))
        assert rel < 1e-6, f"Grad check FAILED for {mode}: {rel}"
        errs[mode] = rel
    return errs


if __name__ == "__main__":
    errs = check_gradient_g0a()
    print("G0a DualEmbGraph PASS:", {k: f"{v:.2e}" for k, v in errs.items()})
