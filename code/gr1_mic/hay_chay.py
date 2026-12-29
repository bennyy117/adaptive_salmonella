"""Chay toan bo dot HAY (chot truoc tai results/mic_coremask_fewshot_20270228/PREREGISTRATION_HAY.md):
  Phan 1: EvoCoreMask khong giam sat (p_core=0.80, cos_horiz=0.985, 0% nhan dich)
          tren Salmonella 10 serovar moi, E. coli (2.944 obs) va K. pneumoniae (2.400 obs).
  Phan 2: Duong cong thich nghi it nhan (n_lab in {0, 20, 50, 100, 200}, 5 splits phan tang)
          tren E. coli (6 thuoc) & K. pneumoniae (4 thuoc):
          ZeroShot_CoreMask vs Recalib_Only vs Thresh_Shift vs Transfer_FineTune
          vs Scratch_ESM2_HomGraph vs Scratch_LinRaw.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))

import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import chay_ho as O                                      # noqa: E402
import hag_chay as HC                                    # noqa: E402
import hah_kha_thi as HH                                 # noqa: E402
import hal_allele as HA                                  # noqa: E402
import hal_dem as HD                                     # noqa: E402
import hau_chay as HAU_RUN                               # noqa: E402
import hau_cross_attn as HCA                             # noqa: E402
import hav_models as HM                                  # noqa: E402
import haw_conformal as HWC                              # noqa: E402
import hax_chay as HAX_RUN                               # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAV = ROOT / "results/mic_esm2_homgraph_20270225"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
HAL = ROOT / "results/mic_ghep_ngoai_20270222"
OUT = ROOT / "results/mic_coremask_fewshot_20270228"
OUT.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1. UNSUPERVISED EVOLUTIONARY CORE-ORTHOLOG MASKING (ZERO TARGET LABELS!)
# =============================================================================

def compute_evocore_mask(E_all: np.ndarray, tr_prot_idx: np.ndarray, X_target_unlabeled: np.ndarray,
                         tau_hom: float = 0.85, cos_horiz: float = 0.985, p_core: float = 0.80):
    """Phat hien protein loi noi tai phan ky theo loai (EvoCoreMask) HOAN TOAN KHONG GIAM SAT:
      1. Chi xet protein u KHONG nam trong tap huan luyen tr_prot_idx VA phan ky (max_tr_cos < cos_horiz).
      2. Gom cum tuong dong ESM-2 (>= tau_hom) trong nhom protein phan ky do.
      3. Neu ti le hien dien cum trong tap bo gen dich khong nhan >= p_core -> danh dau masked=True.
    """
    E = np.asarray(E_all, dtype=np.float64)
    mu = E[tr_prot_idx].mean(axis=0, keepdims=True)
    Ec = E - mu
    En = Ec / np.maximum(np.linalg.norm(Ec, axis=1, keepdims=True), 1e-12)
    C_all = En @ En.T
    tr_set = set(int(i) for i in tr_prot_idx)
    Xt = (X_target_unlabeled > 0)

    # Diverged unseen candidates present in target
    cands = []
    for u in range(len(E)):
        if u in tr_set or not Xt[:, u].any():
            continue
        max_tr_c = float(C_all[u, tr_prot_idx].max())
        if max_tr_c < cos_horiz:
            cands.append(u)

    masked = np.zeros(len(E), dtype=bool)
    details = []
    for u in cands:
        cl = [v for v in cands if C_all[u, v] >= tau_hom]
        prev = float(Xt[:, cl].any(axis=1).mean())
        if prev >= p_core:
            masked[u] = True
            details.append((u, prev, len(cl), float(C_all[u, tr_prot_idx].max())))
    return masked, details


def apply_masked_homology(X_bin_all: np.ndarray, A_hom: np.ndarray, inv_sqrt_deg: np.ndarray,
                          masked_prots: np.ndarray = None):
    if masked_prots is None or not np.any(masked_prots):
        return HM.apply_homology_max_pool(X_bin_all, A_hom, inv_sqrt_deg)
    A_m = A_hom.copy()
    A_m[masked_prots, :] = 0.0
    return HM.apply_homology_max_pool(X_bin_all, A_m, inv_sqrt_deg)


# =============================================================================
# 2. FEW-SHOT ADAPTATION MODELS (ANALYTIC GRADIENTS VERIFIED BY G0b < 1e-6)
# =============================================================================

def fit_thresh_shift(eta_base, j, kind, w, K_levels, lam_s=0.5):
    """Chi khop lai he so ty le s (quanh 1.0) va K-1 nguong thu tu tau_d (7-8 tham so)."""
    n_th = K_levels - 1
    theta0 = np.zeros(1 + n_th, dtype=np.float64)
    theta0[0] = 1.0
    theta0[1] = -1.0

    def fg(th):
        s = th[0]
        tp = th[1:]
        eta = s * eta_base
        nll, d_eta, d_tp = HCA._censored_nll_and_grad(eta, j, kind, tp, w, K_levels)
        reg = 0.5 * lam_s * (s - 1.0) ** 2
        d_s = float(np.dot(d_eta, eta_base)) + lam_s * (s - 1.0)
        return nll + reg, np.concatenate([[d_s], d_tp])

    res = minimize(fg, theta0, method="L-BFGS-B", jac=True,
                   options={"maxiter": 250, "ftol": 1e-9, "gtol": 1e-6})
    return float(res.x[0]), res.x[1:]


def fit_prior_anchored_ordinal(X_tr, j, kind, w, K_levels, beta_prior, lam_vec):
    """Hoi quy logit tich luy co kiem duyet voi phat Gaussian neo quanh beta_prior:
       loss = NLL(X @ beta, tau) + 0.5 * sum_k lam_vec[k] * (beta[k] - beta_prior[k])^2.
    """
    P_dim = X_tr.shape[1]
    n_th = K_levels - 1
    theta0 = np.zeros(P_dim + n_th, dtype=np.float64)
    theta0[:P_dim] = beta_prior
    theta0[P_dim] = -1.0

    def fg(th):
        beta = th[:P_dim]
        tp = th[P_dim:]
        eta = X_tr @ beta
        nll, d_eta, d_tp = HCA._censored_nll_and_grad(eta, j, kind, tp, w, K_levels)
        diff = beta - beta_prior
        reg = 0.5 * float(np.sum(lam_vec * diff * diff))
        d_beta = X_tr.T @ d_eta + lam_vec * diff
        return nll + reg, np.concatenate([d_beta, d_tp])

    res = minimize(fg, theta0, method="L-BFGS-B", jac=True,
                   options={"maxiter": 250, "ftol": 1e-9, "gtol": 1e-6})
    return res.x[:P_dim], res.x[P_dim:]


def check_g0b_gradients_hay():
    rng = np.random.default_rng(99)
    N, P, K_lv = 25, 8, 5
    X = rng.normal(0.0, 0.5, size=(N, P))
    eta_b = rng.normal(0.0, 1.0, size=N)
    kd = rng.choice([0, 1, 2], size=N)
    jj = rng.integers(0, K_lv, size=N)
    jj = np.where(kd == 2, np.minimum(jj, K_lv - 2), jj)
    ww = rng.uniform(0.5, 2.5, size=N)
    eps = 1e-6

    # 1. Thresh_Shift gradient check
    th1 = rng.normal(0.0, 0.3, size=1 + (K_lv - 1)); th1[0] = 1.2
    def fg1(th):
        s, tp = th[0], th[1:]
        nll, de, dtp = HCA._censored_nll_and_grad(s * eta_b, jj, kd, tp, ww, K_lv)
        return nll + 0.25 * (s - 1.0) ** 2, np.concatenate([[float(np.dot(de, eta_b)) + 0.5 * (s - 1.0)], dtp])
    _, g1 = fg1(th1)
    g1n = np.array([(fg1(th1 + eps * np.eye(len(th1))[i])[0] - fg1(th1 - eps * np.eye(len(th1))[i])[0]) / (2 * eps)
                    for i in range(len(th1))])
    e1 = float(np.max(np.abs(g1 - g1n) / np.maximum(1.0, np.abs(g1) + np.abs(g1n))))

    # 2. Prior-anchored ordinal gradient check
    bp = rng.normal(0.0, 0.4, size=P)
    lv = np.r_[np.full(4, 2.0), np.full(4, 1.0)]
    th2 = rng.normal(0.0, 0.3, size=P + (K_lv - 1))
    def fg2(th):
        b, tp = th[:P], th[P:]
        nll, de, dtp = HCA._censored_nll_and_grad(X @ b, jj, kd, tp, ww, K_lv)
        df = b - bp
        return nll + 0.5 * float(np.sum(lv * df * df)), np.concatenate([X.T @ de + lv * df, dtp])
    _, g2 = fg2(th2)
    g2n = np.array([(fg2(th2 + eps * np.eye(len(th2))[i])[0] - fg2(th2 - eps * np.eye(len(th2))[i])[0]) / (2 * eps)
                    for i in range(len(th2))])
    e2 = float(np.max(np.abs(g2 - g2n) / np.maximum(1.0, np.abs(g2) + np.abs(g2n))))
    assert e1 < 1e-6 and e2 < 1e-6
    return dict(thresh_shift=e1, prior_anchored=e2)


def unweighted_conformal_eval(P_te, muc, log2_S, j_te, kind_te, khang_te, diem1, diem2, alpha=0.10):
    """Hieu chuan conformal split/CV (khong trong so) tren diem lech dich (hoac fallback Salmonella)."""
    def _q(s):
        n = len(s)
        return float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1.0 - alpha)) / n), method="higher"))
    q1 = _q(diem1)
    q2 = _q(diem2)
    U = O.can_tren(P_te, q1)
    mt = muc[U]
    chac = (mt <= log2_S).astype(int)
    cx = kind_te == 0
    phu, rong = np.nan, np.nan
    if cx.sum():
        tap = P_te[cx] >= (1.0 - q2)
        ii = np.arange(int(cx.sum()))
        phu = float(tap[ii, j_te[cx]].mean())
        rong = float(tap.sum(axis=1).mean())
    return dict(
        ll=HAU_RUN.censored_ll_eval(P_te, j_te, kind_te),
        ea=HAU_RUN.essential_agreement(P_te, j_te, kind_te),
        chac=float(chac.mean()),
        n_chac=int(chac.sum()),
        n_sot=int((chac & (khang_te == 1)).sum()),
        n_R=int(khang_te.sum()),
        phu=phu, rong=rong, n_cx=int(cx.sum()),
    )


def oof_conformal_scores(X_adapt, j_a, k_a, kh_a, K_lv, fit_pred_fn, fallback_d1, fallback_d2, seed=0):
    """5-fold out-of-fold conformal scores tren n_lab mau dich (dung toan bo mau do chinh xac)."""
    n = len(j_a)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    n_folds = min(5, max(2, n // 4))
    folds = np.array_split(perm, n_folds)
    d1_l, d2_l = [], []
    for f_i in range(n_folds):
        val_idx = folds[f_i]
        tr_idx = np.concatenate([folds[k] for k in range(n_folds) if k != f_i])
        if len(np.unique(j_a[tr_idx])) < 2:
            continue
        cx_v = k_a[val_idx] == 0
        if not cx_v.any():
            continue
        P_v = fit_pred_fn(tr_idx, val_idx)
        jj = j_a[val_idx][cx_v]
        kk = k_a[val_idx][cx_v]
        d1_l.append(O.khoi_duoi(P_v[cx_v], jj))
        d2_l.append(1.0 - I.khoi_quan_sat(P_v[cx_v], jj, kk))
    if d1_l:
        d1 = np.concatenate(d1_l)
        d2 = np.concatenate(d2_l)
        if len(d1) >= 10:
            return d1, d2
    return fallback_d1, fallback_d2


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()

    g0b = check_g0b_gradients_hay()
    print(f"[G0b HAY PASS] { {k: f'{v:.2e}' for k, v in g0b.items()} }", flush=True)

    # === NAP DU LIEU SALMONELLA + CROSS-GENUS ===
    lab, _ = HC.huan_luyen(None)
    lab["genome_id"] = lab.genome_id.astype(str)
    sal_gids = sorted(lab.genome_id.unique())
    p1a_sal = pd.read_csv(HAG / "hag_dac_trung_P1a.csv", dtype={"genome_id": str}).set_index("genome_id")
    sp_sal = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype={"genome_id": str})
    alB_sal = pd.read_csv(HAL / "hal_allele_bo_gen_B.csv", dtype={"genome_id": str}).set_index("genome_id")
    sal_meta = pd.read_csv(HAU / "ndaro_179_meta.csv")

    M_sal_ext = HD.gan_nhan(HD.du_lieu_test())
    M_sal_ext["genome_id"] = M_sal_ext.genome_id.astype(str)
    M_sal_moi = M_sal_ext[M_sal_ext.tap == "moi"].copy()

    M_raw = pd.read_csv(HAX / "hax_mic_sach.csv", dtype={"genome_id": str})
    M_cg = M_raw[M_raw.laboratory_typing_method.fillna("") != "Disk diffusion"].copy().reset_index(drop=True)
    p1a_cg = pd.read_csv(HAX / "hax_dac_trung_P1a.csv", dtype={"genome_id": str}).set_index("genome_id")
    alB_cg = pd.read_csv(HAX / "hax_allele_bo_gen_B.csv", dtype={"genome_id": str}).set_index("genome_id")
    sp_cg = pd.read_csv(HAX / "hax_sp_gene_ndaro.csv", dtype={"genome_id": str})
    new_meta = pd.read_csv(HAX / "hax_new_proteins_meta.csv")

    sal_accs = sal_meta.source_id.tolist()
    new_accs = new_meta.source_id.tolist()
    all_accs = sal_accs + new_accs

    E150_r = np.vstack([np.load(HAW / "esm2_150m_mean_real.npy"), np.load(HAX / "hax_new_esm2_150m_real.npy")])
    E150_s = np.vstack([np.load(HAW / "esm2_150m_mean_shuf.npy"), np.load(HAX / "hax_new_esm2_150m_shuf.npy")])
    E35_r = np.vstack([np.load(HAV / "esm2_mean_real.npy"), np.load(HAX / "hax_new_esm2_35m_real.npy")])

    all_gids = sorted(set(sal_gids) | set(M_sal_moi.genome_id.unique()) | set(M_cg.genome_id.unique()))
    X362_df = HAX_RUN.build_combined_protein_matrix(sp_sal, sp_cg, sorted(set(sal_gids) | set(M_sal_moi.genome_id.unique())),
                                                    sorted(M_cg.genome_id.unique()), all_accs)
    drugs = list(HD.BAY)
    drug_grids, coh_by_drug = {}, {}
    for ab in drugs:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        kind = HC.kieu(g.sign.values)
        muc = I.luoi(g.t.values, kind)
        khang = HH.nhan_khang(g.t.values, kind, H.CLSI[ab][1], "kiem_duyet").astype(int)
        j = np.searchsorted(muc, g.t.values)
        drug_grids[ab] = muc
        coh_by_drug[ab] = (g, muc, j, kind, khang)

    # =========================================================================
    # PHAN 1: UNSUPERVISED EVOCOREMASK (n_lab = 0) ON SALMONELLA 10 + E. COLI + K. PNEUMONIAE
    # =========================================================================
    print("\n=== PHAN 1: EvoCoreMask khong giam sat (n_lab = 0, p_core=0.80, cos_horiz=0.985) ===", flush=True)
    # Fit Salmonella full models once per drug
    sal_models_150 = {}
    sal_models_35 = {}
    for ab in drugs:
        g, muc, j_all, kind_all, khang_all = coh_by_drug[ab]
        K_lv = len(muc)
        Xtr_362 = X362_df.loc[g.genome_id].values
        sv_all = g.serovar.values

        def _fit_sal(E_mat, tau_v):
            tr_i = np.flatnonzero(Xtr_362.sum(axis=0) > 0)
            A_full, inv_full, _ = HM.fit_homology_operator_esm2(E_mat, tr_i, tau=tau_v)
            cx = kind_all == 0
            d1_l, d2_l, ihc_l = [], [], []
            for d_sv in sorted(set(sv_all)):
                ihc = np.flatnonzero((sv_all == d_sv) & cx)
                ipt = np.flatnonzero(sv_all != d_sv)
                if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j_all[ipt])) < 2:
                    continue
                ti_sub = np.flatnonzero(Xtr_362[ipt].sum(axis=0) > 0)
                A_sub, inv_sub, _ = HM.fit_homology_operator_esm2(E_mat, ti_sub, tau=tau_v)
                Xipt_h = HM.apply_homology_max_pool(Xtr_362[ipt], A_sub, inv_sub)
                Xihc_h = HM.apply_homology_max_pool(Xtr_362[ihc], A_sub, inv_sub)
                be, tp = HAU_RUN.fit_linear_ordinal(Xipt_h, j_all[ipt], kind_all[ipt],
                                                    HAU_RUN.balanced_weights(khang_all[ipt]), K_lv, lam=1.0)
                P_hc = HCA.predict_probs_from_eta(Xihc_h @ be, tp, K_lv)
                d1_l.append(O.khoi_duoi(P_hc, j_all[ihc]))
                d2_l.append(1.0 - I.khoi_quan_sat(P_hc, j_all[ihc], kind_all[ihc]))
                ihc_l.append(ihc)
            Xtr_h = HM.apply_homology_max_pool(Xtr_362, A_full, inv_full)
            beta, tp = HAU_RUN.fit_linear_ordinal(Xtr_h, j_all, kind_all, HAU_RUN.balanced_weights(khang_all), K_lv, lam=1.0)
            ihc_all = np.concatenate(ihc_l)
            eta_hc = Xtr_h[ihc_all] @ beta
            P_hc = HCA.predict_probs_from_eta(eta_hc, tp, K_lv)
            return dict(tr_i=tr_i, A=A_full, inv_d=inv_full, beta=beta, tp=tp,
                        diem1=np.concatenate(d1_l), diem2=np.concatenate(d2_l),
                        ihc_all=ihc_all, eta_hc=eta_hc, P_hc=P_hc, E_mat=E_mat, tau=tau_v)

        sal_models_150[ab] = _fit_sal(E150_r, 0.85)
        sal_models_35[ab] = _fit_sal(E35_r, 0.85)

    # Compute unlabeled species-level EvoCoreMask ONCE per target species (purely unsupervised!)
    # Note: tr_prot_idx for mask uses Salmonella cohort proteins present in training (tr_prots_99)
    tr_prots_99_idx = sal_meta.index[sal_meta.n_train_1677 >= 1].values
    target_gids_map = {
        "Salmonella_10": sorted(M_sal_moi.genome_id.unique()),
        "E_coli": sorted(M_cg[M_cg.species_tag == "E_coli"].genome_id.unique()),
        "K_pneumoniae": sorted(M_cg[M_cg.species_tag == "K_pneumoniae"].genome_id.unique()),
    }
    masks_150, masks_35, mask_report = {}, {}, {}
    for sp_nm, gids_sp in target_gids_map.items():
        X_unlab = X362_df.loc[gids_sp].values
        m150, d150 = compute_evocore_mask(E150_r, tr_prots_99_idx, X_unlab, 0.85, 0.985, 0.80)
        m35, d35 = compute_evocore_mask(E35_r, tr_prots_99_idx, X_unlab, 0.85, 0.985, 0.80)
        masks_150[sp_nm] = m150
        masks_35[sp_nm] = m35
        mask_report[sp_nm] = dict(
            n_masked_150=int(m150.sum()),
            n_masked_35=int(m35.sum()),
            masked_accs_150=[all_accs[i] for i in np.flatnonzero(m150)],
        )
        print(f"  [EvoCoreMask {sp_nm:14s}] 150M masked={int(m150.sum()):2d} proteins, 35M masked={int(m35.sum()):2d}", flush=True)

    p1_rows = []
    # Evaluate Raw vs EvoCoreMask on Salmonella_10 (per serovar x drug), E_coli, K_pneumoniae
    for sp_nm, df_eval, group_col, p1a_te, alB_te in [
        ("Salmonella_10", M_sal_moi, "nhom", p1a_sal, alB_sal),
        ("E_coli", M_cg[M_cg.species_tag == "E_coli"], "species_tag", p1a_cg, alB_cg),
        ("K_pneumoniae", M_cg[M_cg.species_tag == "K_pneumoniae"], "species_tag", p1a_cg, alB_cg),
    ]:
        for ab in drugs:
            sub_ab = df_eval[df_eval.antibiotic == ab]
            if len(sub_ab) == 0:
                continue
            ma = HA.MA[ab]
            muc = drug_grids[ab]
            K_lv = len(muc)
            log2_S = float(np.log2(H.CLSI[ab][0]))
            g_tr = coh_by_drug[ab][0]
            Xtr_30 = p1a_sal.loc[g_tr.genome_id].values

            for grp, gdf in sub_ab.groupby(group_col):
                gids = gdf.genome_id.values
                kind_te = gdf.kind.values.astype(int)
                j_te = np.clip(np.searchsorted(muc, gdf.t.values, side="left"), 0, K_lv - 1)
                j_te = np.where(kind_te == 2, np.minimum(j_te, K_lv - 2), j_te)
                kh_te = gdf.khang.values.astype(int)
                mg_te = alB_te.loc[gids, ma].values.astype(int)
                Xte_362 = X362_df.loc[gids].values
                Xte_30 = p1a_te.loc[gids].values

                for tag, fo, mask_arr in [
                    ("ESM2_150M_Raw", sal_models_150[ab], None),
                    ("ESM2_150M_CoreMask", sal_models_150[ab], masks_150[sp_nm]),
                    ("ESM2_35M_Raw", sal_models_35[ab], None),
                    ("ESM2_35M_CoreMask", sal_models_35[ab], masks_35[sp_nm]),
                ]:
                    Xte_h = apply_masked_homology(Xte_362, fo["A"], fo["inv_d"], mask_arr)
                    eta_te = Xte_h @ fo["beta"]
                    P_te = HCA.predict_probs_from_eta(eta_te, fo["tp"], K_lv)
                    ev = HWC.eval_scheme_batch(
                        P_te, eta_te, muc, log2_S, j_te, kind_te, kh_te, mg_te,
                        fo["diem1"], fo["diem2"], Xtr_30[fo["ihc_all"]], Xte_30, fo["P_hc"], fo["eta_hc"],
                        scheme="w_prog_ess", rho_min=0.15, alpha=0.10,
                    )
                    p1_rows.append(dict(
                        species=sp_nm, group=grp, thuoc=ab, arm=tag,
                        n=len(gdf), n_R=int(kh_te.sum()), n_cx=ev["n_cx"],
                        ll=ev["ll"], ea=ev["ea"],
                        n_chac=ev["n_chac"], n_sot=ev["n_sot"], n_ghep_sot=ev["n_ghep_sot"],
                        phu_mean=ev["phu_mean"], rong_mean=ev["rong_mean"], kish=ev["kish"],
                    ))

    pd.DataFrame(p1_rows).to_csv(OUT / "hay_p1_coremask.csv", index=False)
    print(f"  [P1] Done ({time.time() - t_all:.1f}s)", flush=True)

    # =========================================================================
    # PHAN 2: FEW-SHOT ADAPTATION LEARNING CURVE (n_lab in {0, 20, 50, 100, 200}, 5 SEEDS)
    # =========================================================================
    print("\n=== PHAN 2: Few-Shot Adaptation Curves (E. coli 6 drugs + K. pneumoniae 4 drugs, 5 splits) ===", flush=True)
    eval_tasks = [
        ("E_coli", ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol",
                    "ciprofloxacin", "gentamicin", "nalidixic acid"]),
        ("K_pneumoniae", ["amoxicillin/clavulanic acid", "cefoxitin", "ciprofloxacin", "gentamicin"]),
    ]
    budgets = [20, 50, 100, 200]
    seeds = [0, 1, 2, 3, 4]
    p2_rows = []

    for sp_nm, sp_drugs in eval_tasks:
        sp_df = M_cg[M_cg.species_tag == sp_nm].copy()
        sp_gids_all = sorted(sp_df.genome_id.unique())
        for ab in sp_drugs:
            t0 = time.time()
            sub = sp_df[sp_df.antibiotic == ab].reset_index(drop=True)
            muc = drug_grids[ab]
            K_lv = len(muc)
            log2_S = float(np.log2(H.CLSI[ab][0]))
            fo = sal_models_150[ab]
            tr_sal_set = set(int(i) for i in fo["tr_i"])
            kind_all = sub.kind.values.astype(int)
            j_all = np.clip(np.searchsorted(muc, sub.t.values, side="left"), 0, K_lv - 1)
            j_all = np.where(kind_all == 2, np.minimum(j_all, K_lv - 2), j_all)
            kh_all = sub.khang.values.astype(int)
            X_all_362 = X362_df.loc[sub.genome_id.values].values

            for sd in seeds:
                rng = np.random.default_rng(1000 + sd * 37 + len(ab))
                # Stratified 50/50 split on resistance label (guaranteeing clean held-out test set!)
                idx_pos = np.flatnonzero(kh_all == 1)
                idx_neg = np.flatnonzero(kh_all == 0)
                rng.shuffle(idx_pos); rng.shuffle(idx_neg)
                hp, hn = len(idx_pos) // 2, len(idx_neg) // 2
                pool_idx = np.concatenate([idx_pos[:hp], idx_neg[:hn]])
                test_idx = np.concatenate([idx_pos[hp:], idx_neg[hn:]])
                rng.shuffle(pool_idx)

                X_te_362 = X_all_362[test_idx]
                j_te, k_te, kh_te = j_all[test_idx], kind_all[test_idx], kh_all[test_idx]

                # Unsupervised EvoCoreMask computed STRICTLY on unlabeled pool_idx (0% test leakage G0c!)
                mask_pool, _ = compute_evocore_mask(E150_r, tr_prots_99_idx, X_all_362[pool_idx], 0.85, 0.985, 0.80)
                X_pool_salh = apply_masked_homology(X_all_362[pool_idx], fo["A"], fo["inv_d"], mask_pool)
                X_te_salh = apply_masked_homology(X_te_362, fo["A"], fo["inv_d"], mask_pool)
                eta_pool_zs = X_pool_salh @ fo["beta"]
                eta_te_zs = X_te_salh @ fo["beta"]
                P_pool_zs = HCA.predict_probs_from_eta(eta_pool_zs, fo["tp"], K_lv)
                P_te_zs = HCA.predict_probs_from_eta(eta_te_zs, fo["tp"], K_lv)

                # n_lab = 0 baseline: ZeroShot_CoreMask (w_prog_ess)
                ev0 = HWC.eval_scheme_batch(
                    P_te_zs, eta_te_zs, muc, log2_S, j_te, k_te, kh_te, np.zeros_like(kh_te),
                    fo["diem1"], fo["diem2"],
                    np.zeros((len(fo["ihc_all"]), 1)), np.zeros((len(test_idx), 1)),
                    fo["P_hc"], fo["eta_hc"], scheme="w_prog_ess", rho_min=0.15, alpha=0.10,
                )
                p2_rows.append(dict(
                    species=sp_nm, thuoc=ab, seed=sd, n_lab=0, method="ZeroShot_CoreMask",
                    n_test=len(test_idx), n_R=int(kh_te.sum()), n_cx=ev0["n_cx"],
                    ll=ev0["ll"], ea=ev0["ea"], chac=ev0["n_chac"] / len(test_idx),
                    n_sot=ev0["n_sot"], vme=ev0["n_sot"] / max(int(kh_te.sum()), 1),
                    phu=ev0["phu_mean"], rong=ev0["rong_mean"],
                ))

                # Nested stratified budgets n_lab in {20, 50, 100, 200}
                for nb in budgets:
                    if nb > len(pool_idx):
                        continue
                    # Stratified sample of size nb from pool_idx (preserving R rate!)
                    p_pos = [i for i in pool_idx if kh_all[i] == 1]
                    p_neg = [i for i in pool_idx if kh_all[i] == 0]
                    n_pos = int(round(nb * len(p_pos) / len(pool_idx)))
                    n_pos = max(min(n_pos, len(p_pos)), min(2, len(p_pos)))
                    n_neg = min(nb - n_pos, len(p_neg))
                    n_pos = min(nb - n_neg, len(p_pos))
                    # Pool_idx was shuffled once per seed -> nested prefixes!
                    ad_idx = np.array(p_pos[:n_pos] + p_neg[:n_neg], dtype=int)
                    ad_pos_in_pool = {g_i: loc for loc, g_i in enumerate(pool_idx)}
                    ad_loc = np.array([ad_pos_in_pool[i] for i in ad_idx], dtype=int)

                    X_ad_362 = X_all_362[ad_idx]
                    X_ad_salh = X_pool_salh[ad_loc]
                    eta_ad_zs = eta_pool_zs[ad_loc]
                    P_ad_zs = P_pool_zs[ad_loc]
                    j_ad, k_ad, kh_ad = j_all[ad_idx], kind_all[ad_idx], kh_all[ad_idx]
                    w_ad = HAU_RUN.balanced_weights(kh_ad)

                    # --- Method 1: Recalib_Only (frozen Salmonella model, target exact calibration) ---
                    cx_a = k_ad == 0
                    if cx_a.sum() >= 10:
                        d1_rec = O.khoi_duoi(P_ad_zs[cx_a], j_ad[cx_a])
                        d2_rec = 1.0 - I.khoi_quan_sat(P_ad_zs[cx_a], j_ad[cx_a], k_ad[cx_a])
                    else:
                        d1_rec, d2_rec = fo["diem1"], fo["diem2"]
                    ev_rec = unweighted_conformal_eval(P_te_zs, muc, log2_S, j_te, k_te, kh_te, d1_rec, d2_rec)
                    p2_rows.append(dict(
                        species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method="Recalib_Only",
                        n_test=len(test_idx), n_R=ev_rec["n_R"], n_cx=ev_rec["n_cx"],
                        ll=ev_rec["ll"], ea=ev_rec["ea"], chac=ev_rec["chac"],
                        n_sot=ev_rec["n_sot"], vme=ev_rec["n_sot"] / max(ev_rec["n_R"], 1),
                        phu=ev_rec["phu"], rong=ev_rec["rong"],
                    ))

                    # --- Method 2: Thresh_Shift (refit scalar slope + K-1 thresholds on n_lab) ---
                    def _fp_th(tri, vai):
                        s_f, tp_f = fit_thresh_shift(eta_ad_zs[tri], j_ad[tri], k_ad[tri],
                                                     HAU_RUN.balanced_weights(kh_ad[tri]), K_lv)
                        return HCA.predict_probs_from_eta(s_f * eta_ad_zs[vai], tp_f, K_lv)
                    d1_th, d2_th = oof_conformal_scores(X_ad_salh, j_ad, k_ad, kh_ad, K_lv, _fp_th,
                                                        fo["diem1"], fo["diem2"], seed=sd + nb)
                    s_full, tp_full = fit_thresh_shift(eta_ad_zs, j_ad, k_ad, w_ad, K_lv)
                    P_te_th = HCA.predict_probs_from_eta(s_full * eta_te_zs, tp_full, K_lv)
                    ev_th = unweighted_conformal_eval(P_te_th, muc, log2_S, j_te, k_te, kh_te, d1_th, d2_th)
                    p2_rows.append(dict(
                        species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method="Thresh_Shift",
                        n_test=len(test_idx), n_R=ev_th["n_R"], n_cx=ev_th["n_cx"],
                        ll=ev_th["ll"], ea=ev_th["ea"], chac=ev_th["chac"],
                        n_sot=ev_th["n_sot"], vme=ev_th["n_sot"] / max(ev_th["n_R"], 1),
                        phu=ev_th["phu"], rong=ev_th["rong"],
                    ))

                    # Build target-specific novel-protein ESM2 homology block (ONLY proteins in X_ad_362 not in tr_sal_set!)
                    new_tr_i = np.array([i for i in np.flatnonzero(X_ad_362.sum(axis=0) > 0) if i not in tr_sal_set], dtype=int)
                    if len(new_tr_i) > 0:
                        A_new, inv_new, _ = HM.fit_homology_operator_esm2(E150_r, new_tr_i, tau=0.85)
                        X_ad_newh = HM.apply_homology_max_pool(X_ad_362, A_new, inv_new)
                        X_te_newh = HM.apply_homology_max_pool(X_te_362, A_new, inv_new)
                        X_ad_ft = np.hstack([X_ad_salh, X_ad_newh])
                        X_te_ft = np.hstack([X_te_salh, X_te_newh])
                        beta_pr = np.r_[fo["beta"], np.zeros(len(new_tr_i))]
                        lam_ft = np.r_[np.full(len(fo["beta"]), 2.0), np.full(len(new_tr_i), 1.0)]
                    else:
                        X_ad_ft, X_te_ft = X_ad_salh, X_te_salh
                        beta_pr = fo["beta"].copy()
                        lam_ft = np.full(len(fo["beta"]), 2.0)

                    # --- Method 3: Transfer_FineTune (Prior-Anchored ESM2 HomGraph) ---
                    def _fp_ft(tri, vai):
                        be_f, tp_f = fit_prior_anchored_ordinal(
                            X_ad_ft[tri], j_ad[tri], k_ad[tri], HAU_RUN.balanced_weights(kh_ad[tri]),
                            K_lv, beta_pr, lam_ft)
                        return HCA.predict_probs_from_eta(X_ad_ft[vai] @ be_f, tp_f, K_lv)
                    d1_ft, d2_ft = oof_conformal_scores(X_ad_ft, j_ad, k_ad, kh_ad, K_lv, _fp_ft,
                                                        fo["diem1"], fo["diem2"], seed=sd + nb + 7)
                    be_ft, tp_ft = fit_prior_anchored_ordinal(X_ad_ft, j_ad, k_ad, w_ad, K_lv, beta_pr, lam_ft)
                    P_te_ft = HCA.predict_probs_from_eta(X_te_ft @ be_ft, tp_ft, K_lv)
                    ev_ft = unweighted_conformal_eval(P_te_ft, muc, log2_S, j_te, k_te, kh_te, d1_ft, d2_ft)
                    p2_rows.append(dict(
                        species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method="Transfer_FineTune",
                        n_test=len(test_idx), n_R=ev_ft["n_R"], n_cx=ev_ft["n_cx"],
                        ll=ev_ft["ll"], ea=ev_ft["ea"], chac=ev_ft["chac"],
                        n_sot=ev_ft["n_sot"], vme=ev_ft["n_sot"] / max(ev_ft["n_R"], 1),
                        phu=ev_ft["phu"], rong=ev_ft["rong"],
                    ))

                    # --- Method 4: Scratch_ESM2_HomGraph (NO Salmonella prior!) ---
                    ad_tr_i = np.flatnonzero(X_ad_362.sum(axis=0) > 0)
                    A_sc, inv_sc, _ = HM.fit_homology_operator_esm2(E150_r, ad_tr_i, tau=0.85)
                    X_ad_sc = HM.apply_homology_max_pool(X_ad_362, A_sc, inv_sc)
                    X_te_sc = HM.apply_homology_max_pool(X_te_362, A_sc, inv_sc)
                    def _fp_sc(tri, vai):
                        be_f, tp_f = HAU_RUN.fit_linear_ordinal(
                            X_ad_sc[tri], j_ad[tri], k_ad[tri], HAU_RUN.balanced_weights(kh_ad[tri]), K_lv, lam=1.0)
                        return HCA.predict_probs_from_eta(X_ad_sc[vai] @ be_f, tp_f, K_lv)
                    d1_sc, d2_sc = oof_conformal_scores(X_ad_sc, j_ad, k_ad, kh_ad, K_lv, _fp_sc,
                                                        fo["diem1"], fo["diem2"], seed=sd + nb + 13)
                    be_sc, tp_sc = HAU_RUN.fit_linear_ordinal(X_ad_sc, j_ad, k_ad, w_ad, K_lv, lam=1.0)
                    P_te_sc = HCA.predict_probs_from_eta(X_te_sc @ be_sc, tp_sc, K_lv)
                    ev_sc = unweighted_conformal_eval(P_te_sc, muc, log2_S, j_te, k_te, kh_te, d1_sc, d2_sc)
                    p2_rows.append(dict(
                        species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method="Scratch_ESM2_HomGraph",
                        n_test=len(test_idx), n_R=ev_sc["n_R"], n_cx=ev_sc["n_cx"],
                        ll=ev_sc["ll"], ea=ev_sc["ea"], chac=ev_sc["chac"],
                        n_sot=ev_sc["n_sot"], vme=ev_sc["n_sot"] / max(ev_sc["n_R"], 1),
                        phu=ev_sc["phu"], rong=ev_sc["rong"],
                    ))

                    # --- Method 5: Scratch_LinRaw (discrete raw proteins, NO ESM-2, NO Salmonella prior!) ---
                    X_ad_lr = X_ad_362[:, ad_tr_i]
                    X_te_lr = X_te_362[:, ad_tr_i]
                    def _fp_lr(tri, vai):
                        be_f, tp_f = HAU_RUN.fit_linear_ordinal(
                            X_ad_lr[tri], j_ad[tri], k_ad[tri], HAU_RUN.balanced_weights(kh_ad[tri]), K_lv, lam=1.0)
                        return HCA.predict_probs_from_eta(X_ad_lr[vai] @ be_f, tp_f, K_lv)
                    d1_lr, d2_lr = oof_conformal_scores(X_ad_lr, j_ad, k_ad, kh_ad, K_lv, _fp_lr,
                                                        fo["diem1"], fo["diem2"], seed=sd + nb + 19)
                    be_lr, tp_lr = HAU_RUN.fit_linear_ordinal(X_ad_lr, j_ad, k_ad, w_ad, K_lv, lam=1.0)
                    P_te_lr = HCA.predict_probs_from_eta(X_te_lr @ be_lr, tp_lr, K_lv)
                    ev_lr = unweighted_conformal_eval(P_te_lr, muc, log2_S, j_te, k_te, kh_te, d1_lr, d2_lr)
                    p2_rows.append(dict(
                        species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method="Scratch_LinRaw",
                        n_test=len(test_idx), n_R=ev_lr["n_R"], n_cx=ev_lr["n_cx"],
                        ll=ev_lr["ll"], ea=ev_lr["ea"], chac=ev_lr["chac"],
                        n_sot=ev_lr["n_sot"], vme=ev_lr["n_sot"] / max(ev_lr["n_R"], 1),
                        phu=ev_lr["phu"], rong=ev_lr["rong"],
                    ))
            print(f"  [P2 FewShot] {sp_nm:12s} | {ab:28s} ({time.time() - t0:.1f}s)", flush=True)

    pd.DataFrame(p2_rows).to_csv(OUT / "hay_p2_fewshot.csv", index=False)
    meta_out = dict(g0b=g0b, mask_report=mask_report, elapsed_sec=round(time.time() - t_all, 1))
    (OUT / "hay_meta_run.json").write_text(json.dumps(meta_out, indent=2), encoding="utf-8")
    print(f"\nHOAN TAT hay_chay.py trong {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
