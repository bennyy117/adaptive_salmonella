"""Chay toan bo dot HBA (chot truoc tai results/mic_tauprior_panel_20270302/PREREGISTRATION_HBA.md):
  Phan 1: Giai cuu chuyen giao xuyen luc dia thuc te (4 huong, n_lab <= 100, 5 seeds):
          NoTau (G0a=HAZ) vs SelfTau (khong loai nguon) vs SalTau (neo hinh hoc Salmonella).
  Phan 2: Giai cuu nghich ly cuc it nhan (n_lab in {20, 50, 100}, 5 splits = HAY/HAZ):
          AdaptiveTransfer_SalTau & Scratch_ESM2_Decoupled_SelfTau.
  Phan 3: Tai kiem tra chon mau chu dong khong nhan (Active_Hybrid + SalTau + w_prog_ess, n=20, 50).
  Phan 4: Thi nghiem cat bo nhan qua thu hep panel (NA rong -> the lam sang kieu Vitek -> EU nguyen ven).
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
import hal_dem as HD                                     # noqa: E402
import hau_chay as HAU_RUN                               # noqa: E402
import hau_cross_attn as HCA                             # noqa: E402
import hav_models as HM                                  # noqa: E402
import hax_chay as HAX_RUN                               # noqa: E402
import haz_chay as HAZ_RUN                               # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"
HAZ = ROOT / "results/mic_unified_adaptive_20270301"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
OUT = ROOT / "results/mic_tauprior_panel_20270302"
OUT.mkdir(parents=True, exist_ok=True)

R_BAR_UNIT = float(np.log(np.expm1(1.0)))  # softplus(R_BAR_UNIT) == 1.0


# =============================================================================
# 1. THRESHOLD-GEOMETRY PRIOR ANCHORED ORDINAL REGRESSION (G0b < 1e-6)
# =============================================================================

def make_tau_prior(mode: str, K_levels: int, tp_sal: np.ndarray = None):
    n_th = K_levels - 1
    if mode == "NoTau":
        return None, None
    if mode == "SelfTau":
        tp0 = np.r_[0.0, np.full(max(n_th - 1, 0), R_BAR_UNIT)]
        lv = np.r_[0.05, np.full(max(n_th - 1, 0), 2.0)]
        return tp0, lv
    if mode == "SalTau":
        assert tp_sal is not None and len(tp_sal) == n_th
        lv = np.r_[0.10, np.full(max(n_th - 1, 0), 2.0)]
        return tp_sal.astype(np.float64).copy(), lv
    raise ValueError(f"Unknown tau mode: {mode}")


def fit_ordinal_with_tau_prior(X_tr, j, kind, w, K_levels, beta_prior, lam_vec,
                               tp_prior=None, lam_tau_vec=None):
    """Hoi quy logit tich luy co kiem duyet voi phat neo ca beta lan hinh hoc nguong tau_params."""
    P_dim = X_tr.shape[1]
    n_th = K_levels - 1
    theta0 = np.zeros(P_dim + n_th, dtype=np.float64)
    theta0[:P_dim] = beta_prior
    if tp_prior is not None:
        theta0[P_dim:] = tp_prior
    else:
        theta0[P_dim] = -1.0

    def fg(th):
        beta = th[:P_dim]
        tp = th[P_dim:]
        eta = X_tr @ beta
        nll, d_eta, d_tp = HCA._censored_nll_and_grad(eta, j, kind, tp, w, K_levels)
        diff_b = beta - beta_prior
        reg_b = 0.5 * float(np.sum(lam_vec * diff_b * diff_b))
        d_beta = X_tr.T @ d_eta + lam_vec * diff_b
        if tp_prior is not None:
            diff_t = tp - tp_prior
            reg_t = 0.5 * float(np.sum(lam_tau_vec * diff_t * diff_t))
            d_tp = d_tp + lam_tau_vec * diff_t
        else:
            reg_t = 0.0
        return nll + reg_b + reg_t, np.concatenate([d_beta, d_tp])

    res = minimize(fg, theta0, method="L-BFGS-B", jac=True,
                   options={"maxiter": 250, "ftol": 1e-9, "gtol": 1e-6})
    return res.x[:P_dim], res.x[P_dim:]


def check_g0b_gradients_hba():
    rng = np.random.default_rng(2028)
    N, P, K_lv = 24, 8, 6
    X = rng.normal(0.0, 0.5, size=(N, P))
    kd = rng.choice([0, 1, 2], size=N)
    jj = rng.integers(0, K_lv, size=N)
    jj = np.where(kd == 2, np.minimum(jj, K_lv - 2), jj)
    ww = rng.uniform(0.5, 2.5, size=N)
    bp = rng.normal(0.0, 0.4, size=P)
    lv = np.r_[np.full(4, 2.0), np.full(4, 1.0)]
    tp_sal = np.r_[-2.5, rng.normal(0.5, 0.3, size=K_lv - 2)]
    eps = 1e-6
    errs = {}
    for mode in ["SelfTau", "SalTau"]:
        tpp, ltv = make_tau_prior(mode, K_lv, tp_sal)
        th = rng.normal(0.0, 0.3, size=P + (K_lv - 1))

        def fg(t):
            b, tp = t[:P], t[P:]
            nll, de, dtp = HCA._censored_nll_and_grad(X @ b, jj, kd, tp, ww, K_lv)
            db = b - bp
            dt = tp - tpp
            loss = nll + 0.5 * float(np.sum(lv * db * db)) + 0.5 * float(np.sum(ltv * dt * dt))
            return loss, np.concatenate([X.T @ de + lv * db, dtp + ltv * dt])

        _, g = fg(th)
        gn = np.array([(fg(th + eps * np.eye(len(th))[i])[0] - fg(th - eps * np.eye(len(th))[i])[0]) / (2 * eps)
                       for i in range(len(th))])
        errs[mode] = float(np.max(np.abs(g - gn) / np.maximum(1.0, np.abs(g) + np.abs(gn))))
        assert errs[mode] < 1e-6
    return errs


def select_and_fit_adaptive_tau(X_tr, j_tr, k_tr, kh_tr, K_lv,
                                n_sal_cols: int, beta_sal_prior: np.ndarray,
                                tp_prior=None, lam_tau_vec=None, seed: int = 0):
    """Chon (alpha0, lam0) qua inner 3-fold CV thuan trong X_tr (ho tro ca panel chi co 2 lop kiem duyet!)."""
    n = len(j_tr)
    n_new = X_tr.shape[1] - n_sal_cols
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    n_in = min(3, max(2, n // 5))
    folds = np.array_split(perm, n_in)

    best_ll = -1e18
    best_cand = (1.0, 2.0)
    for a0, l0 in HAZ_RUN.TRANSFER_CANDS:
        bp = np.r_[a0 * beta_sal_prior, np.zeros(n_new)]
        lv = np.r_[np.full(n_sal_cols, l0), np.full(n_new, 1.0)]
        lls = []
        for f_i in range(n_in):
            va = folds[f_i]
            tr = np.concatenate([folds[k] for k in range(n_in) if k != f_i])
            if len(np.unique(j_tr[tr] * 3 + k_tr[tr])) < 2 or len(va) == 0:
                continue
            be, tp = fit_ordinal_with_tau_prior(
                X_tr[tr], j_tr[tr], k_tr[tr], HAU_RUN.balanced_weights(kh_tr[tr]),
                K_lv, bp, lv, tp_prior=tp_prior, lam_tau_vec=lam_tau_vec,
            )
            Pv = HCA.predict_probs_from_eta(X_tr[va] @ be, tp, K_lv)
            lls.append(HAU_RUN.censored_ll_eval(Pv, j_tr[va], k_tr[va]))
        m_ll = float(np.mean(lls)) if lls else -1e18
        if m_ll > best_ll:
            best_ll = m_ll
            best_cand = (a0, l0)

    a0_b, l0_b = best_cand
    bp_b = np.r_[a0_b * beta_sal_prior, np.zeros(n_new)]
    lv_b = np.r_[np.full(n_sal_cols, l0_b), np.full(n_new, 1.0)]
    be_f, tp_f = fit_ordinal_with_tau_prior(
        X_tr, j_tr, k_tr, HAU_RUN.balanced_weights(kh_tr),
        K_lv, bp_b, lv_b, tp_prior=tp_prior, lam_tau_vec=lam_tau_vec,
    )
    return be_f, tp_f, float(a0_b), float(l0_b)


def oof_conformal_bundle_safe(j_a, k_a, K_lv, fit_pred_eta_P_fn,
                              fb_d1, fb_d2, fb_eta, fb_P, seed: int = 0):
    n = len(j_a)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    n_folds = min(5, max(2, n // 4))
    folds = np.array_split(perm, n_folds)
    d1_l, d2_l, eta_l, P_l = [], [], [], []
    for f_i in range(n_folds):
        va = folds[f_i]
        tr = np.concatenate([folds[k] for k in range(n_folds) if k != f_i])
        if len(np.unique(j_a[tr] * 3 + k_a[tr])) < 2:
            continue
        cx_v = k_a[va] == 0
        if not cx_v.any():
            continue
        eta_v, P_v = fit_pred_eta_P_fn(tr, va)
        jj = j_a[va][cx_v]
        kk = k_a[va][cx_v]
        d1_l.append(O.khoi_duoi(P_v[cx_v], jj))
        d2_l.append(1.0 - I.khoi_quan_sat(P_v[cx_v], jj, kk))
        eta_l.append(eta_v[cx_v])
        P_l.append(P_v[cx_v])
    if d1_l:
        d1 = np.concatenate(d1_l)
        if len(d1) >= 10:
            return d1, np.concatenate(d2_l), np.concatenate(eta_l), np.vstack(P_l)
    return fb_d1, fb_d2, fb_eta, fb_P


def run_adaptive_tau_block(X_ad_362, X_te_362, j_ad, k_ad, kh_ad,
                           j_te, k_te, kh_te, muc, log2_S,
                           fo_sal, tr_sal_set, E150_r, is_core,
                           tau_mode: str, seed: int):
    K_lv = len(muc)
    tp_pr, ltv = make_tau_prior(tau_mode, K_lv, fo_sal["tp"])
    A_sal_d, _, _ = HAZ_RUN.decouple_homology_operator(
        fo_sal["A"], fo_sal["tr_i"], is_core, recompute_deg=False, inv_d_orig=fo_sal["inv_d"]
    )
    X_ad_salh = HM.apply_homology_max_pool(X_ad_362, A_sal_d, fo_sal["inv_d"])
    X_te_salh = HM.apply_homology_max_pool(X_te_362, A_sal_d, fo_sal["inv_d"])

    new_tr_i = np.array([i for i in np.flatnonzero(X_ad_362.sum(axis=0) > 0) if i not in tr_sal_set], dtype=int)
    if len(new_tr_i) > 0:
        A_new, inv_new, _ = HAZ_RUN.fit_decoupled_homology_esm2(E150_r, new_tr_i, is_core, tau_hom=0.85)
        X_ad_ft = np.hstack([X_ad_salh, HM.apply_homology_max_pool(X_ad_362, A_new, inv_new)])
        X_te_ft = np.hstack([X_te_salh, HM.apply_homology_max_pool(X_te_362, A_new, inv_new)])
    else:
        X_ad_ft, X_te_ft = X_ad_salh, X_te_salh

    n_sal_cols = X_ad_salh.shape[1]

    def _fp(tri, vai):
        be_f, tp_f, _, _ = select_and_fit_adaptive_tau(
            X_ad_ft[tri], j_ad[tri], k_ad[tri], kh_ad[tri], K_lv,
            n_sal_cols, fo_sal["beta"], tp_prior=tp_pr, lam_tau_vec=ltv, seed=seed + len(tri),
        )
        et = X_ad_ft[vai] @ be_f
        return et, HCA.predict_probs_from_eta(et, tp_f, K_lv)

    d1, d2, eta_hc, P_hc = oof_conformal_bundle_safe(
        j_ad, k_ad, K_lv, _fp,
        fo_sal["diem1"], fo_sal["diem2"], fo_sal["eta_hc"], fo_sal["P_hc"], seed=seed + 31,
    )
    be_full, tp_full, a0_s, l0_s = select_and_fit_adaptive_tau(
        X_ad_ft, j_ad, k_ad, kh_ad, K_lv, n_sal_cols, fo_sal["beta"],
        tp_prior=tp_pr, lam_tau_vec=ltv, seed=seed + 97,
    )
    eta_te = X_te_ft @ be_full
    P_te = HCA.predict_probs_from_eta(eta_te, tp_full, K_lv)
    ev_unw = HAZ_RUN.eval_with_bundle(P_te, eta_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, eta_hc, P_hc, "w_unweighted")
    ev_ess = HAZ_RUN.eval_with_bundle(P_te, eta_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, eta_hc, P_hc, "w_prog_ess")
    return ev_unw, ev_ess, a0_s, l0_s


def apply_narrow_vitek_censoring(j_orig: np.ndarray, k_orig: np.ndarray, muc: np.ndarray, ab: str):
    """Kiem duyet nhan tao theo the lam sang kieu Vitek:
       moi MIC <= S_max thanh kiem duyet trai (<= S_max); moi MIC >= R_min thanh kiem duyet phai (> muc[j_R-1]).
    """
    K_lv = len(muc)
    smax, rmin = H.CLSI[ab]
    j_S = int(np.clip(np.searchsorted(muc, np.log2(smax), side="left"), 0, K_lv - 1))
    j_R = int(np.clip(np.searchsorted(muc, np.log2(rmin), side="left"), 1, K_lv - 1))
    j_c = j_orig.copy()
    k_c = k_orig.copy()

    # Susceptible (exact or left-censored at/below j_S) -> left-censored at j_S
    m_lo = (j_orig <= j_S) & (k_orig != 2)
    j_c[m_lo] = j_S
    k_c[m_lo] = 1

    # Resistant (exact at/above j_R, or right-censored > j_R-1) -> right-censored at j_R - 1
    m_hi = ((k_orig == 0) & (j_orig >= j_R)) | ((k_orig == 2) & (j_orig >= j_R - 1))
    j_c[m_hi] = min(j_R - 1, K_lv - 2)
    k_c[m_hi] = 2
    return j_c, k_c


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()

    g0b = check_g0b_gradients_hba()
    print(f"[G0b HBA PASS] { {k: f'{v:.2e}' for k, v in g0b.items()} }", flush=True)

    # === NAP DU LIEU ===
    lab, _ = HC.huan_luyen(None)
    lab["genome_id"] = lab.genome_id.astype(str)
    sal_gids = sorted(lab.genome_id.unique())
    sp_sal = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype={"genome_id": str})
    sal_meta = pd.read_csv(HAU / "ndaro_179_meta.csv")

    M_raw = pd.read_csv(HAX / "hax_mic_sach.csv", dtype={"genome_id": str})
    M_cg = M_raw[M_raw.laboratory_typing_method.fillna("") != "Disk diffusion"].copy().reset_index(drop=True)
    sp_cg = pd.read_csv(HAX / "hax_sp_gene_ndaro.csv", dtype={"genome_id": str})
    new_meta = pd.read_csv(HAX / "hax_new_proteins_meta.csv")

    all_accs = sal_meta.source_id.tolist() + new_meta.source_id.tolist()
    E150_r = np.vstack([np.load(HAW / "esm2_150m_mean_real.npy"), np.load(HAX / "hax_new_esm2_150m_real.npy")])
    X362_df = HAX_RUN.build_combined_protein_matrix(sp_sal, sp_cg, sal_gids, sorted(M_cg.genome_id.unique()), all_accs)

    drugs = list(HD.BAY)
    drug_grids, sal_models_150 = {}, {}
    for ab in drugs:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        kind = HC.kieu(g.sign.values)
        muc = I.luoi(g.t.values, kind)
        khang = HH.nhan_khang(g.t.values, kind, H.CLSI[ab][1], "kiem_duyet").astype(int)
        j = np.searchsorted(muc, g.t.values)
        drug_grids[ab] = muc
        K_lv = len(muc)
        Xtr_362 = X362_df.loc[g.genome_id].values
        sv_all = g.serovar.values
        tr_i = np.flatnonzero(Xtr_362.sum(axis=0) > 0)
        A_full, inv_full, _ = HM.fit_homology_operator_esm2(E150_r, tr_i, tau=0.85)
        cx = kind == 0
        d1_l, d2_l, ihc_l = [], [], []
        for d_sv in sorted(set(sv_all)):
            ihc = np.flatnonzero((sv_all == d_sv) & cx)
            ipt = np.flatnonzero(sv_all != d_sv)
            if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                continue
            ti_sub = np.flatnonzero(Xtr_362[ipt].sum(axis=0) > 0)
            A_sub, inv_sub, _ = HM.fit_homology_operator_esm2(E150_r, ti_sub, tau=0.85)
            be, tp = HAU_RUN.fit_linear_ordinal(
                HM.apply_homology_max_pool(Xtr_362[ipt], A_sub, inv_sub), j[ipt], kind[ipt],
                HAU_RUN.balanced_weights(khang[ipt]), K_lv, lam=1.0,
            )
            P_hc = HCA.predict_probs_from_eta(HM.apply_homology_max_pool(Xtr_362[ihc], A_sub, inv_sub) @ be, tp, K_lv)
            d1_l.append(O.khoi_duoi(P_hc, j[ihc]))
            d2_l.append(1.0 - I.khoi_quan_sat(P_hc, j[ihc], kind[ihc]))
            ihc_l.append(ihc)
        Xtr_h = HM.apply_homology_max_pool(Xtr_362, A_full, inv_full)
        beta, tp = HAU_RUN.fit_linear_ordinal(Xtr_h, j, kind, HAU_RUN.balanced_weights(khang), K_lv, lam=1.0)
        ihc_all = np.concatenate(ihc_l)
        eta_hc = Xtr_h[ihc_all] @ beta
        P_hc = HCA.predict_probs_from_eta(eta_hc, tp, K_lv)
        sal_models_150[ab] = dict(
            tr_i=tr_i, A=A_full, inv_d=inv_full, beta=beta, tp=tp,
            diem1=np.concatenate(d1_l), diem2=np.concatenate(d2_l),
            ihc_all=ihc_all, eta_hc=eta_hc, P_hc=P_hc,
        )

    M_cg_reg = M_cg.copy()
    M_cg_reg["reg"] = np.where(
        M_cg_reg.species_tag == "E_coli",
        np.where(M_cg_reg.isolation_country.isin(["USA", "Canada"]), "NorthAmerica", "Europe_Other"),
        np.where(M_cg_reg.isolation_country.isin(["Vietnam", "Thailand"]), "SE_Asia", "Europe_Americas"),
    )
    haz_p4 = pd.read_csv(HAZ / "haz_p4_cross_continent.csv")

    # =========================================================================
    # CONG G0a: KIEM TAI LAP CHINH XAC NoTau == HAZ (NA->EU FOX & SEA->EUAm FOX)
    # =========================================================================
    g0a_diffs = {}
    for sp_nm, dir_tag, src_reg, tgt_reg, ab in [
        ("E_coli", "NA->EU", "NorthAmerica", "Europe_Other", "cefoxitin"),
        ("K_pneumoniae", "SEA->EUAm", "SE_Asia", "Europe_Americas", "cefoxitin"),
    ]:
        sp_df = M_cg_reg[M_cg_reg.species_tag == sp_nm]
        ic_sp = HAZ_RUN.compute_self_core_mask(E150_r, X362_df.loc[sorted(sp_df.genome_id.unique())].values, 0.97, 0.80)
        sub_s = sp_df[(sp_df.antibiotic == ab) & (sp_df.reg == src_reg)].reset_index(drop=True)
        sub_t = sp_df[(sp_df.antibiotic == ab) & (sp_df.reg == tgt_reg)].reset_index(drop=True)
        muc = drug_grids[ab]; K_lv = len(muc); log2_S = float(np.log2(H.CLSI[ab][0]))
        fo = sal_models_150[ab]; tr_set = set(int(i) for i in fo["tr_i"])
        X_s = X362_df.loc[sub_s.genome_id.values].values; X_t = X362_df.loc[sub_t.genome_id.values].values
        k_s = sub_s.kind.values.astype(int); j_s = np.clip(np.searchsorted(muc, sub_s.t.values, side="left"), 0, K_lv - 1); j_s = np.where(k_s == 2, np.minimum(j_s, K_lv - 2), j_s); kh_s = sub_s.khang.values.astype(int)
        k_t = sub_t.kind.values.astype(int); j_t = np.clip(np.searchsorted(muc, sub_t.t.values, side="left"), 0, K_lv - 1); j_t = np.where(k_t == 2, np.minimum(j_t, K_lv - 2), j_t); kh_t = sub_t.khang.values.astype(int)
        nb = min(100, len(sub_s))
        rng = np.random.default_rng(7000 + 0 * 53 + len(ab) + len(dir_tag))
        pp = np.flatnonzero(kh_s == 1); rng.shuffle(pp); pn = np.flatnonzero(kh_s == 0); rng.shuffle(pn)
        np_c = max(min(int(round(nb * len(pp) / len(sub_s))), len(pp)), min(2, len(pp)))
        nn_c = min(nb - np_c, len(pn)); np_c = min(nb - nn_c, len(pp))
        ai = np.concatenate([pp[:np_c], pn[:nn_c]])
        _, ev_e, _, _ = run_adaptive_tau_block(X_s[ai], X_t, j_s[ai], k_s[ai], kh_s[ai], j_t, k_t, kh_t,
                                               muc, log2_S, fo, tr_set, E150_r, ic_sp, "NoTau", seed=0 * 2000 + len(ab))
        ref_ll = float(haz_p4[(haz_p4.species == sp_nm) & (haz_p4.direction == dir_tag) & (haz_p4.thuoc == ab)
                              & (haz_p4.seed == 0) & (haz_p4.method == "AdaptiveTransfer_ProgESS")].ll.iloc[0])
        g0a_diffs[f"{sp_nm}_{dir_tag}_ll_diff"] = abs(float(ev_e["ll"]) - ref_ll)
        assert g0a_diffs[f"{sp_nm}_{dir_tag}_ll_diff"] < 1e-10
    print(f"[G0a HBA PASS] { {k: f'{v:.2e}' for k, v in g0a_diffs.items()} }", flush=True)

    seeds = [0, 1, 2, 3, 4]

    # =========================================================================
    # PHAN 1: CHUYEN GIAO XUYEN LUC DIA THUC TE (SelfTau & SalTau, 4 HUONG)
    # =========================================================================
    print("\n=== PHAN 1: Chuyen giao xuyen luc dia voi SelfTau & SalTau (4 huong, 5 seeds) ===", flush=True)
    directions = [
        ("E_coli", "NA->EU", "NorthAmerica", "Europe_Other",
         ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol", "ciprofloxacin", "gentamicin", "nalidixic acid"]),
        ("E_coli", "EU->NA", "Europe_Other", "NorthAmerica",
         ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol", "ciprofloxacin", "gentamicin", "nalidixic acid"]),
        ("K_pneumoniae", "EUAm->SEA", "Europe_Americas", "SE_Asia",
         ["amoxicillin/clavulanic acid", "cefoxitin", "ciprofloxacin", "gentamicin"]),
        ("K_pneumoniae", "SEA->EUAm", "SE_Asia", "Europe_Americas",
         ["amoxicillin/clavulanic acid", "cefoxitin", "ciprofloxacin", "gentamicin"]),
    ]
    p1_rows = []
    for sp_nm, dir_tag, src_reg, tgt_reg, sp_drugs in directions:
        t0 = time.time()
        sp_df = M_cg_reg[M_cg_reg.species_tag == sp_nm]
        ic_sp = HAZ_RUN.compute_self_core_mask(E150_r, X362_df.loc[sorted(sp_df.genome_id.unique())].values, 0.97, 0.80)
        for ab in sp_drugs:
            sub_s = sp_df[(sp_df.antibiotic == ab) & (sp_df.reg == src_reg)].reset_index(drop=True)
            sub_t = sp_df[(sp_df.antibiotic == ab) & (sp_df.reg == tgt_reg)].reset_index(drop=True)
            muc = drug_grids[ab]; K_lv = len(muc); log2_S = float(np.log2(H.CLSI[ab][0]))
            fo = sal_models_150[ab]; tr_set = set(int(i) for i in fo["tr_i"])
            X_s = X362_df.loc[sub_s.genome_id.values].values; X_t = X362_df.loc[sub_t.genome_id.values].values
            k_s = sub_s.kind.values.astype(int); j_s = np.clip(np.searchsorted(muc, sub_s.t.values, side="left"), 0, K_lv - 1); j_s = np.where(k_s == 2, np.minimum(j_s, K_lv - 2), j_s); kh_s = sub_s.khang.values.astype(int)
            k_t = sub_t.kind.values.astype(int); j_t = np.clip(np.searchsorted(muc, sub_t.t.values, side="left"), 0, K_lv - 1); j_t = np.where(k_t == 2, np.minimum(j_t, K_lv - 2), j_t); kh_t = sub_t.khang.values.astype(int)
            nb = min(100, len(sub_s))

            for sd in seeds:
                rng = np.random.default_rng(7000 + sd * 53 + len(ab) + len(dir_tag))
                pp = np.flatnonzero(kh_s == 1); rng.shuffle(pp); pn = np.flatnonzero(kh_s == 0); rng.shuffle(pn)
                np_c = max(min(int(round(nb * len(pp) / len(sub_s))), len(pp)), min(2, len(pp)))
                nn_c = min(nb - np_c, len(pn)); np_c = min(nb - nn_c, len(pp))
                ai = np.concatenate([pp[:np_c], pn[:nn_c]])

                for t_mode in ["SelfTau", "SalTau"]:
                    ev_u, ev_e, _, _ = run_adaptive_tau_block(
                        X_s[ai], X_t, j_s[ai], k_s[ai], kh_s[ai], j_t, k_t, kh_t,
                        muc, log2_S, fo, tr_set, E150_r, ic_sp, t_mode, seed=sd * 2000 + len(ab),
                    )
                    for suf, ev_m in [("Unw", ev_u), ("ProgESS", ev_e)]:
                        p1_rows.append(dict(
                            species=sp_nm, direction=dir_tag, thuoc=ab, seed=sd, n_lab=nb,
                            method=f"AdaptiveTransfer_{t_mode}_{suf}",
                            n_test=len(sub_t), n_R=ev_m["n_R"], n_cx=ev_m["n_cx"],
                            ll=ev_m["ll"], ea=ev_m["ea"], chac=ev_m["chac"], n_sot=ev_m["n_sot"],
                            vme=ev_m["n_sot"] / max(ev_m["n_R"], 1), phu=ev_m["phu"], rong=ev_m["rong"],
                        ))
        print(f"  [P1 CrossCont] {sp_nm:12s} | {dir_tag:10s} ({time.time() - t0:.1f}s)", flush=True)
    pd.DataFrame(p1_rows).to_csv(OUT / "hba_p1_cross_continent.csv", index=False)

    # =========================================================================
    # PHAN 2 & 3: FEW-SHOT (n=20, 50, 100) + ACTIVE (n=20, 50) VOI SalTau & SelfTau
    # =========================================================================
    print("\n=== PHAN 2 & 3: Few-Shot (20, 50, 100) + Active (20, 50) voi SalTau & SelfTau ===", flush=True)
    eval_tasks = [
        ("E_coli", ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol",
                    "ciprofloxacin", "gentamicin", "nalidixic acid"]),
        ("K_pneumoniae", ["amoxicillin/clavulanic acid", "cefoxitin", "ciprofloxacin", "gentamicin"]),
    ]
    p23_rows = []
    for sp_nm, sp_drugs in eval_tasks:
        sp_df = M_cg[M_cg.species_tag == sp_nm].copy()
        for ab in sp_drugs:
            t0 = time.time()
            sub = sp_df[sp_df.antibiotic == ab].reset_index(drop=True)
            muc = drug_grids[ab]; K_lv = len(muc); log2_S = float(np.log2(H.CLSI[ab][0]))
            fo = sal_models_150[ab]; tr_set = set(int(i) for i in fo["tr_i"])
            kind_all = sub.kind.values.astype(int)
            j_all = np.clip(np.searchsorted(muc, sub.t.values, side="left"), 0, K_lv - 1)
            j_all = np.where(kind_all == 2, np.minimum(j_all, K_lv - 2), j_all)
            kh_all = sub.khang.values.astype(int)
            X_all_362 = X362_df.loc[sub.genome_id.values].values
            tp_self, ltv_self = make_tau_prior("SelfTau", K_lv)

            for sd in seeds:
                rng = np.random.default_rng(1000 + sd * 37 + len(ab))
                idx_pos = np.flatnonzero(kh_all == 1); idx_neg = np.flatnonzero(kh_all == 0)
                rng.shuffle(idx_pos); rng.shuffle(idx_neg)
                hp, hn = len(idx_pos) // 2, len(idx_neg) // 2
                pool_idx = np.concatenate([idx_pos[:hp], idx_neg[:hn]])
                test_idx = np.concatenate([idx_pos[hp:], idx_neg[hn:]])
                rng.shuffle(pool_idx)

                X_pool = X_all_362[pool_idx]; X_te = X_all_362[test_idx]
                j_te, k_te, kh_te = j_all[test_idx], kind_all[test_idx], kh_all[test_idx]
                ic_pool = HAZ_RUN.compute_self_core_mask(E150_r, X_pool, 0.97, 0.80)
                A_sal_d, _, _ = HAZ_RUN.decouple_homology_operator(fo["A"], fo["tr_i"], ic_pool, False, fo["inv_d"])
                eta_pool_zs = HM.apply_homology_max_pool(X_pool, A_sal_d, fo["inv_d"]) @ fo["beta"]

                p_pos = [i for i in pool_idx if kh_all[i] == 1]
                p_neg = [i for i in pool_idx if kh_all[i] == 0]
                for nb in [20, 50, 100]:
                    n_pos = max(min(int(round(nb * len(p_pos) / len(pool_idx))), len(p_pos)), min(2, len(p_pos)))
                    n_neg = min(nb - n_pos, len(p_neg)); n_pos = min(nb - n_neg, len(p_pos))
                    ad_idx = np.array(p_pos[:n_pos] + p_neg[:n_neg], dtype=int)
                    X_ad = X_all_362[ad_idx]; j_ad, k_ad, kh_ad = j_all[ad_idx], kind_all[ad_idx], kh_all[ad_idx]
                    w_ad = HAU_RUN.balanced_weights(kh_ad)

                    # 1. AdaptiveTransfer_SalTau (Random)
                    ev_u, ev_e, _, _ = run_adaptive_tau_block(
                        X_ad, X_te, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                        muc, log2_S, fo, tr_set, E150_r, ic_pool, "SalTau", seed=sd * 1000 + nb,
                    )
                    for m_nm, ev_m in [("AdaptiveTransfer_SalTau", ev_u), ("AdaptiveTransfer_SalTau_ProgESS", ev_e)]:
                        p23_rows.append(dict(
                            species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method=m_nm,
                            n_test=len(test_idx), n_R=ev_m["n_R"], n_cx=ev_m["n_cx"],
                            ll=ev_m["ll"], ea=ev_m["ea"], chac=ev_m["chac"], n_sot=ev_m["n_sot"],
                            vme=ev_m["n_sot"] / max(ev_m["n_R"], 1), phu=ev_m["phu"], rong=ev_m["rong"],
                        ))

                    # 2. Scratch_ESM2_Decoupled_SelfTau (n=20, 50)
                    if nb in (20, 50):
                        ad_tr_i = np.flatnonzero(X_ad.sum(axis=0) > 0)
                        A_sc, inv_sc, _ = HAZ_RUN.fit_decoupled_homology_esm2(E150_r, ad_tr_i, ic_pool, tau_hom=0.85)
                        X_ad_sc = HM.apply_homology_max_pool(X_ad, A_sc, inv_sc)
                        X_te_sc = HM.apply_homology_max_pool(X_te, A_sc, inv_sc)
                        bp_0 = np.zeros(X_ad_sc.shape[1]); lv_1 = np.ones(X_ad_sc.shape[1])

                        def _fp_sc(tri, vai):
                            be_f, tp_f = fit_ordinal_with_tau_prior(
                                X_ad_sc[tri], j_ad[tri], k_ad[tri], HAU_RUN.balanced_weights(kh_ad[tri]),
                                K_lv, bp_0, lv_1, tp_prior=tp_self, lam_tau_vec=ltv_self,
                            )
                            et = X_ad_sc[vai] @ be_f
                            return et, HCA.predict_probs_from_eta(et, tp_f, K_lv)

                        d1_s, d2_s, et_s, P_s = oof_conformal_bundle_safe(
                            j_ad, k_ad, K_lv, _fp_sc, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"], seed=sd + nb + 13)
                        be_sc, tp_sc = fit_ordinal_with_tau_prior(
                            X_ad_sc, j_ad, k_ad, w_ad, K_lv, bp_0, lv_1, tp_prior=tp_self, lam_tau_vec=ltv_self)
                        et_te_sc = X_te_sc @ be_sc
                        P_te_sc = HCA.predict_probs_from_eta(et_te_sc, tp_sc, K_lv)
                        ev_sc = HAZ_RUN.eval_with_bundle(P_te_sc, et_te_sc, muc, log2_S, j_te, k_te, kh_te,
                                                         d1_s, d2_s, et_s, P_s, "w_unweighted")
                        p23_rows.append(dict(
                            species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method="Scratch_ESM2_Decoupled_SelfTau",
                            n_test=len(test_idx), n_R=ev_sc["n_R"], n_cx=ev_sc["n_cx"],
                            ll=ev_sc["ll"], ea=ev_sc["ea"], chac=ev_sc["chac"], n_sot=ev_sc["n_sot"],
                            vme=ev_sc["n_sot"] / max(ev_sc["n_R"], 1), phu=ev_sc["phu"], rong=ev_sc["rong"],
                        ))

                        # 3. PHAN 3: Active_Hybrid + SalTau
                        act_loc = HAZ_RUN.select_active_hybrid(X_pool, eta_pool_zs, ic_pool, nb)
                        act_idx = pool_idx[act_loc]
                        ev_au, ev_ae, _, _ = run_adaptive_tau_block(
                            X_all_362[act_idx], X_te, j_all[act_idx], kind_all[act_idx], kh_all[act_idx],
                            j_te, k_te, kh_te, muc, log2_S, fo, tr_set, E150_r, ic_pool, "SalTau",
                            seed=sd * 1000 + nb + 555,
                        )
                        for m_nm, ev_m in [("Active_SalTau_Unw", ev_au), ("Active_SalTau_ProgESS", ev_ae)]:
                            p23_rows.append(dict(
                                species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method=m_nm,
                                n_test=len(test_idx), n_R=ev_m["n_R"], n_cx=ev_m["n_cx"],
                                ll=ev_m["ll"], ea=ev_m["ea"], chac=ev_m["chac"], n_sot=ev_m["n_sot"],
                                vme=ev_m["n_sot"] / max(ev_m["n_R"], 1), phu=ev_m["phu"], rong=ev_m["rong"],
                            ))
            print(f"  [P2/3] {sp_nm:12s} | {ab:28s} ({time.time() - t0:.1f}s)", flush=True)
    pd.DataFrame(p23_rows).to_csv(OUT / "hba_p23_fewshot_active.csv", index=False)

    # =========================================================================
    # PHAN 4: CAT BO NHAN QUA — THU HEP PANEL BAC MY (VITEK CARD) -> CHAU AU
    # =========================================================================
    print("\n=== PHAN 4: Cat bo nhan qua thu hep panel (NA Vitek-narrow -> EU full, 6 thuoc E. coli) ===", flush=True)
    ec_df = M_cg_reg[M_cg_reg.species_tag == "E_coli"]
    ic_ec = HAZ_RUN.compute_self_core_mask(E150_r, X362_df.loc[sorted(ec_df.genome_id.unique())].values, 0.97, 0.80)
    ec_drugs = ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol",
                "ciprofloxacin", "gentamicin", "nalidixic acid"]
    p4_rows = []
    for ab in ec_drugs:
        t0 = time.time()
        sub_s = ec_df[(ec_df.antibiotic == ab) & (ec_df.reg == "NorthAmerica")].reset_index(drop=True)
        sub_t = ec_df[(ec_df.antibiotic == ab) & (ec_df.reg == "Europe_Other")].reset_index(drop=True)
        muc = drug_grids[ab]; K_lv = len(muc); log2_S = float(np.log2(H.CLSI[ab][0]))
        fo = sal_models_150[ab]; tr_set = set(int(i) for i in fo["tr_i"])
        X_s = X362_df.loc[sub_s.genome_id.values].values; X_t = X362_df.loc[sub_t.genome_id.values].values
        k_s = sub_s.kind.values.astype(int); j_s = np.clip(np.searchsorted(muc, sub_s.t.values, side="left"), 0, K_lv - 1); j_s = np.where(k_s == 2, np.minimum(j_s, K_lv - 2), j_s); kh_s = sub_s.khang.values.astype(int)
        k_t = sub_t.kind.values.astype(int); j_t = np.clip(np.searchsorted(muc, sub_t.t.values, side="left"), 0, K_lv - 1); j_t = np.where(k_t == 2, np.minimum(j_t, K_lv - 2), j_t); kh_t = sub_t.khang.values.astype(int)

        # Apply controlled causal Vitek-style clinical breakpoint censoring to source training MICs!
        j_s_nar, k_s_nar = apply_narrow_vitek_censoring(j_s, k_s, muc, ab)
        nb = min(100, len(sub_s))

        for sd in seeds:
            rng = np.random.default_rng(7000 + sd * 53 + len(ab) + len("NA->EU"))
            pp = np.flatnonzero(kh_s == 1); rng.shuffle(pp); pn = np.flatnonzero(kh_s == 0); rng.shuffle(pn)
            np_c = max(min(int(round(nb * len(pp) / len(sub_s))), len(pp)), min(2, len(pp)))
            nn_c = min(nb - np_c, len(pn)); np_c = min(nb - nn_c, len(pp))
            ai = np.concatenate([pp[:np_c], pn[:nn_c]])

            for t_mode in ["NoTau", "SelfTau", "SalTau"]:
                ev_u, ev_e, _, _ = run_adaptive_tau_block(
                    X_s[ai], X_t, j_s_nar[ai], k_s_nar[ai], kh_s[ai], j_t, k_t, kh_t,
                    muc, log2_S, fo, tr_set, E150_r, ic_ec, t_mode, seed=sd * 3000 + len(ab),
                )
                p4_rows.append(dict(
                    thuoc=ab, seed=sd, n_lab=nb, method=f"NarrowCard_{t_mode}_ProgESS",
                    n_exact_src=int((k_s_nar[ai] == 0).sum()), n_test=len(sub_t), n_R=ev_e["n_R"],
                    ll=ev_e["ll"], ea=ev_e["ea"], chac=ev_e["chac"], n_sot=ev_e["n_sot"],
                    vme=ev_e["n_sot"] / max(ev_e["n_R"], 1), phu=ev_e["phu"], rong=ev_e["rong"],
                ))
        print(f"  [P4 CausalNarrow] {ab:28s} (exact_src={int((k_s_nar==0).sum()):3d}/{len(k_s_nar)}, {time.time() - t0:.1f}s)", flush=True)
    pd.DataFrame(p4_rows).to_csv(OUT / "hba_p4_causal_narrow.csv", index=False)

    meta_out = dict(g0a=g0a_diffs, g0b=g0b, elapsed_sec=round(time.time() - t_all, 1))
    (OUT / "hba_meta_run.json").write_text(json.dumps(meta_out, indent=2), encoding="utf-8")
    print(f"\nHOAN TAT hba_chay.py trong {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
