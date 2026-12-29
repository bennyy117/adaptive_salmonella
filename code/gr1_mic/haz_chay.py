"""Chay toan bo dot HAZ (chot truoc tai results/mic_unified_adaptive_20270301/PREREGISTRATION_HAZ.md):
  Phan 1: SelfCoreDecouple khong can loai nguon (tau_tight=0.97, p_core=0.80)
          tren zero-shot (Salmonella 10 sv, E. coli, K. pneumoniae) & Scratch_ESM2_Decoupled.
  Phan 2: AdaptiveTransfer (Empirical-Bayes inner 3-fold CV chon (alpha0, lam0) trong 4 ung vien)
          tren cung 5 splits phan tang cua HAY (n_lab in {20, 50, 100, 200}).
  Phan 3: Chon mau chu dong khong nhan (Active_Hybrid) + khu lech dich phan bo (w_prog_ess)
          tai n_lab in {20, 50} (5 splits).
  Phan 4: Kiem dinh chuyen giao xuyen luc dia thuc te (4 huong: NA<->EU E. coli; EU/Am<->SEA K. pneumo).
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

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
import hay_chay as HAY_RUN                               # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"
HAY = ROOT / "results/mic_coremask_fewshot_20270228"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
HAL = ROOT / "results/mic_ghep_ngoai_20270222"
OUT = ROOT / "results/mic_unified_adaptive_20270301"
OUT.mkdir(parents=True, exist_ok=True)

TRANSFER_CANDS = [(0.0, 1.0), (1.0, 0.5), (1.0, 2.0), (1.0, 8.0)]


# =============================================================================
# 1. SOURCE-FREE UNSUPERVISED CORE-ACCESSORY DECOUPLING (SelfCoreDecouple)
# =============================================================================

def compute_self_core_mask(E_all: np.ndarray, X_unlab: np.ndarray,
                           tau_tight: float = 0.97, p_core: float = 0.80) -> np.ndarray:
    """Phat hien tap protein loi chat (is_core) HOAN TOAN KHONG CAN LOAI NGUON, KHONG NHAN, KHONG TEN GENE:
       u in is_core <=> cum alen chat (cos >= tau_tight) co tan suat hien dien >= p_core trong X_unlab.
    """
    E = np.asarray(E_all, dtype=np.float64)
    Xb = (X_unlab > 0)
    is_core = np.zeros(len(E), dtype=bool)
    pres = np.flatnonzero(Xb.any(axis=0))
    if len(pres) == 0:
        return is_core
    Ec = E - E[pres].mean(axis=0, keepdims=True)
    En = Ec / np.maximum(np.linalg.norm(Ec, axis=1, keepdims=True), 1e-12)
    C = En @ En.T
    for u in pres:
        cl = pres[C[u, pres] >= tau_tight]
        if float(Xb[:, cl].any(axis=1).mean()) >= p_core:
            is_core[u] = True
    return is_core


def decouple_homology_operator(A_hom: np.ndarray, tr_prot_idx: np.ndarray,
                               is_core: np.ndarray, recompute_deg: bool = True,
                               inv_d_orig: np.ndarray = None):
    """Cat moi canh tuong dong giua loi (is_core=True) va phu kien (is_core=False).
       Giu nguyen canh tu than va moi canh cung nhom (loi-loi, phu kien-phu kien).
    """
    A_new = A_hom.copy()
    core_col = is_core[tr_prot_idx]                          # (P_tr,)
    mismatch = is_core[:, None] != core_col[None, :]         # (P_all, P_tr)
    n_cut = int((A_new[mismatch] > 0).sum())
    A_new[mismatch] = 0.0
    if recompute_deg:
        A_tt = A_new[tr_prot_idx, :]
        deg = np.maximum(A_tt.sum(axis=1), 1.0)
        inv_d = 1.0 / np.sqrt(deg)
    else:
        inv_d = inv_d_orig.copy()
    return A_new, inv_d, n_cut


def fit_decoupled_homology_esm2(E_all: np.ndarray, tr_prot_idx: np.ndarray,
                                is_core: np.ndarray, tau_hom: float = 0.85):
    A, inv_d, _ = HM.fit_homology_operator_esm2(E_all, tr_prot_idx, tau=tau_hom)
    return decouple_homology_operator(A, tr_prot_idx, is_core, recompute_deg=True)


# =============================================================================
# 2. ADAPTIVE EMPIRICAL-BAYES TRANSFER (INNER-CV SELECTION + NESTED OOF CONFORMAL)
# =============================================================================

def check_g0b_gradients_haz():
    """Kiem dao ham giai tich cho ham muc tieu AdaptiveTransfer voi ca alpha0=0 va alpha0=1."""
    rng = np.random.default_rng(2027)
    N, P, K_lv = 24, 9, 5
    X = rng.normal(0.0, 0.5, size=(N, P))
    kd = rng.choice([0, 1, 2], size=N)
    jj = rng.integers(0, K_lv, size=N)
    jj = np.where(kd == 2, np.minimum(jj, K_lv - 2), jj)
    ww = rng.uniform(0.5, 2.5, size=N)
    bp_sal = rng.normal(0.0, 0.4, size=5)
    eps = 1e-6
    errs = {}
    for tag, (a0, l0) in [("alpha0_0", (0.0, 1.0)), ("alpha0_1_l8", (1.0, 8.0))]:
        bp = np.r_[a0 * bp_sal, np.zeros(4)]
        lv = np.r_[np.full(5, l0), np.full(4, 1.0)]
        th = rng.normal(0.0, 0.3, size=P + (K_lv - 1))

        def fg(t):
            b, tp = t[:P], t[P:]
            nll, de, dtp = HCA._censored_nll_and_grad(X @ b, jj, kd, tp, ww, K_lv)
            df = b - bp
            return nll + 0.5 * float(np.sum(lv * df * df)), np.concatenate([X.T @ de + lv * df, dtp])

        _, g = fg(th)
        gn = np.array([(fg(th + eps * np.eye(len(th))[i])[0] - fg(th - eps * np.eye(len(th))[i])[0]) / (2 * eps)
                       for i in range(len(th))])
        errs[tag] = float(np.max(np.abs(g - gn) / np.maximum(1.0, np.abs(g) + np.abs(gn))))
        assert errs[tag] < 1e-6
    return errs


def select_and_fit_adaptive_transfer(X_tr, j_tr, k_tr, kh_tr, K_lv,
                                     n_sal_cols: int, beta_sal_prior: np.ndarray,
                                     seed: int = 0):
    """Chon (alpha0, lam0) qua inner 3-fold CV thuan trong X_tr (0% ro ri!), roi khop tren full X_tr."""
    n = len(j_tr)
    n_new = X_tr.shape[1] - n_sal_cols
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    n_in = min(3, max(2, n // 5))
    folds = np.array_split(perm, n_in)

    best_ll = -1e18
    best_cand = (1.0, 2.0)
    for a0, l0 in TRANSFER_CANDS:
        bp = np.r_[a0 * beta_sal_prior, np.zeros(n_new)]
        lv = np.r_[np.full(n_sal_cols, l0), np.full(n_new, 1.0)]
        lls = []
        for f_i in range(n_in):
            va = folds[f_i]
            tr = np.concatenate([folds[k] for k in range(n_in) if k != f_i])
            if len(np.unique(j_tr[tr])) < 2 or len(va) == 0:
                continue
            be, tp = HAY_RUN.fit_prior_anchored_ordinal(
                X_tr[tr], j_tr[tr], k_tr[tr], HAU_RUN.balanced_weights(kh_tr[tr]), K_lv, bp, lv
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
    be_f, tp_f = HAY_RUN.fit_prior_anchored_ordinal(
        X_tr, j_tr, k_tr, HAU_RUN.balanced_weights(kh_tr), K_lv, bp_b, lv_b
    )
    return be_f, tp_f, float(a0_b), float(l0_b)


def oof_conformal_bundle(j_a, k_a, K_lv, fit_pred_eta_P_fn,
                         fb_d1, fb_d2, fb_eta, fb_P, seed: int = 0):
    """5-fold out-of-fold conformal scores + prognostic features (eta_oof, P_oof) cho ca Unweighted va w_prog_ess."""
    n = len(j_a)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    n_folds = min(5, max(2, n // 4))
    folds = np.array_split(perm, n_folds)
    d1_l, d2_l, eta_l, P_l = [], [], [], []
    for f_i in range(n_folds):
        va = folds[f_i]
        tr = np.concatenate([folds[k] for k in range(n_folds) if k != f_i])
        if len(np.unique(j_a[tr])) < 2:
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


def eval_with_bundle(P_te, eta_te, muc, log2_S, j_te, k_te, kh_te,
                     d1, d2, eta_hc, P_hc, scheme: str = "w_unweighted",
                     rho_min: float = 0.15, alpha: float = 0.10):
    if scheme == "w_unweighted":
        return HAY_RUN.unweighted_conformal_eval(P_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, alpha=alpha)
    ev = HWC.eval_scheme_batch(
        P_te, eta_te, muc, log2_S, j_te, k_te, kh_te, np.zeros_like(kh_te),
        d1, d2, np.zeros((len(d1), 1)), np.zeros((len(P_te), 1)), P_hc, eta_hc,
        scheme=scheme, rho_min=rho_min, alpha=alpha,
    )
    return dict(
        ll=ev["ll"], ea=ev["ea"], chac=float(ev["n_chac"] / len(P_te)),
        n_chac=ev["n_chac"], n_sot=ev["n_sot"], n_R=int(kh_te.sum()),
        phu=ev["phu_mean"], rong=ev["rong_mean"], n_cx=ev["n_cx"], kish=ev["kish"],
    )


# =============================================================================
# 3. ZERO-LABEL ACTIVE ISOLATE SELECTION (0% MIC LABELS!)
# =============================================================================

def select_active_hybrid(X_pool_362: np.ndarray, eta_pool_zs: np.ndarray,
                         is_core_pool: np.ndarray, nb: int) -> np.ndarray:
    """Chon nb chung tu pool HOAN TOAN KHONG DUNG NHAN MIC:
       50% phan tang theo diem rui ro zero-shot eta_zs (chon chung giau phu kien nhat moi khoang)
       + 50% tham lam phu toi da cac protein phu kien moi voi trong so suy giam w_p *= 0.5.
    """
    N = len(X_pool_362)
    nb = min(nb, N)
    n_strat = nb // 2
    n_cov = nb - n_strat

    acc_cols = np.flatnonzero((~is_core_pool) & ((X_pool_362 > 0).sum(axis=0) > 0))
    X_acc = (X_pool_362[:, acc_cols] > 0).astype(np.float64)
    acc_cnt = X_acc.sum(axis=1)

    # Step A: prognostic-stratified coverage
    order = np.argsort(eta_pool_zs, kind="mergesort")
    chunks = np.array_split(order, max(n_strat, 1))
    chosen = []
    chosen_set = set()
    for ch in chunks[:n_strat]:
        if len(ch) == 0:
            continue
        best_i = int(ch[int(np.argmax(acc_cnt[ch]))])
        chosen.append(best_i)
        chosen_set.add(best_i)

    # Step B: greedy facility-location cover on accessory proteins
    if len(acc_cols) > 0:
        w_p = 1.0 / np.sqrt(np.maximum(X_acc.sum(axis=0), 1.0))
        for idx in chosen:
            w_p[X_acc[idx] > 0] *= 0.5
        for _ in range(n_cov):
            scores = X_acc @ w_p
            for idx in chosen_set:
                scores[idx] = -1e18
            best_i = int(np.argmax(scores))
            chosen.append(best_i)
            chosen_set.add(best_i)
            w_p[X_acc[best_i] > 0] *= 0.5
    else:
        for i in order:
            if len(chosen) >= nb:
                break
            if int(i) not in chosen_set:
                chosen.append(int(i))
                chosen_set.add(int(i))
    return np.array(chosen[:nb], dtype=int)


def run_adaptive_transfer_block(X_ad_362, X_te_362, j_ad, k_ad, kh_ad,
                                j_te, k_te, kh_te, muc, log2_S,
                                fo_sal, tr_sal_set, E150_r, is_core, seed: int):
    """Chay tron ven AdaptiveTransfer voi SelfCoreDecouple cho 1 cap (ad, te), tra ve ca Unw lan ProgESS."""
    K_lv = len(muc)
    A_sal_d, _, _ = decouple_homology_operator(fo_sal["A"], fo_sal["tr_i"], is_core,
                                               recompute_deg=False, inv_d_orig=fo_sal["inv_d"])
    X_ad_salh = HM.apply_homology_max_pool(X_ad_362, A_sal_d, fo_sal["inv_d"])
    X_te_salh = HM.apply_homology_max_pool(X_te_362, A_sal_d, fo_sal["inv_d"])

    new_tr_i = np.array([i for i in np.flatnonzero(X_ad_362.sum(axis=0) > 0) if i not in tr_sal_set], dtype=int)
    if len(new_tr_i) > 0:
        A_new, inv_new, _ = fit_decoupled_homology_esm2(E150_r, new_tr_i, is_core, tau_hom=0.85)
        X_ad_ft = np.hstack([X_ad_salh, HM.apply_homology_max_pool(X_ad_362, A_new, inv_new)])
        X_te_ft = np.hstack([X_te_salh, HM.apply_homology_max_pool(X_te_362, A_new, inv_new)])
    else:
        X_ad_ft, X_te_ft = X_ad_salh, X_te_salh

    n_sal_cols = X_ad_salh.shape[1]

    def _fp_adapt(tri, vai):
        be_f, tp_f, _, _ = select_and_fit_adaptive_transfer(
            X_ad_ft[tri], j_ad[tri], k_ad[tri], kh_ad[tri], K_lv,
            n_sal_cols, fo_sal["beta"], seed=seed + len(tri),
        )
        et = X_ad_ft[vai] @ be_f
        return et, HCA.predict_probs_from_eta(et, tp_f, K_lv)

    d1, d2, eta_hc, P_hc = oof_conformal_bundle(
        j_ad, k_ad, K_lv, _fp_adapt,
        fo_sal["diem1"], fo_sal["diem2"], fo_sal["eta_hc"], fo_sal["P_hc"],
        seed=seed + 31,
    )
    be_full, tp_full, a0_sel, l0_sel = select_and_fit_adaptive_transfer(
        X_ad_ft, j_ad, k_ad, kh_ad, K_lv, n_sal_cols, fo_sal["beta"], seed=seed + 97
    )
    eta_te = X_te_ft @ be_full
    P_te = HCA.predict_probs_from_eta(eta_te, tp_full, K_lv)
    ev_unw = eval_with_bundle(P_te, eta_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, eta_hc, P_hc, "w_unweighted")
    ev_ess = eval_with_bundle(P_te, eta_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, eta_hc, P_hc, "w_prog_ess")
    return ev_unw, ev_ess, a0_sel, l0_sel


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()

    g0b = check_g0b_gradients_haz()
    print(f"[G0b HAZ PASS] { {k: f'{v:.2e}' for k, v in g0b.items()} }", flush=True)

    # === NAP DU LIEU ===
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

    all_accs = sal_meta.source_id.tolist() + new_meta.source_id.tolist()
    E150_r = np.vstack([np.load(HAW / "esm2_150m_mean_real.npy"), np.load(HAX / "hax_new_esm2_150m_real.npy")])
    X362_df = HAX_RUN.build_combined_protein_matrix(
        sp_sal, sp_cg, sorted(set(sal_gids) | set(M_sal_moi.genome_id.unique())),
        sorted(M_cg.genome_id.unique()), all_accs,
    )
    drugs = list(HD.BAY)
    drug_grids, coh_by_drug, sal_models_150 = {}, {}, {}

    for ab in drugs:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        kind = HC.kieu(g.sign.values)
        muc = I.luoi(g.t.values, kind)
        khang = HH.nhan_khang(g.t.values, kind, H.CLSI[ab][1], "kiem_duyet").astype(int)
        j = np.searchsorted(muc, g.t.values)
        drug_grids[ab] = muc
        coh_by_drug[ab] = (g, muc, j, kind, khang)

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

    # =========================================================================
    # PHAN 1: ZERO-SHOT SelfCoreDecouple (SOURCE-FREE, n_lab = 0)
    # =========================================================================
    print("\n=== PHAN 1: Zero-Shot SelfCoreDecouple (tau_tight=0.97, p_core=0.80) ===", flush=True)
    target_gids_map = {
        "Salmonella_10": sorted(M_sal_moi.genome_id.unique()),
        "E_coli": sorted(M_cg[M_cg.species_tag == "E_coli"].genome_id.unique()),
        "K_pneumoniae": sorted(M_cg[M_cg.species_tag == "K_pneumoniae"].genome_id.unique()),
    }
    self_core_map, core_report = {}, {}
    for sp_nm, gids_sp in target_gids_map.items():
        ic = compute_self_core_mask(E150_r, X362_df.loc[gids_sp].values, 0.97, 0.80)
        self_core_map[sp_nm] = ic
        # Count total decoupled edges against Salmonella drug-union operator (using gentamicin full tr_i as ref)
        ref_cuts = [decouple_homology_operator(sal_models_150[ab]["A"], sal_models_150[ab]["tr_i"], ic, False, sal_models_150[ab]["inv_d"])[2] for ab in drugs]
        core_report[sp_nm] = dict(n_core=int(ic.sum()), max_sal_edges_cut=int(max(ref_cuts)), sum_sal_edges_cut=int(sum(ref_cuts)))
        print(f"  [SelfCore {sp_nm:14s}] n_core={int(ic.sum()):2d}, max_edges_cut_sal={max(ref_cuts):3d}", flush=True)

    p1_rows = []
    for sp_nm, df_eval, group_col, p1a_te, alB_te in [
        ("Salmonella_10", M_sal_moi, "nhom", p1a_sal, alB_sal),
        ("E_coli", M_cg[M_cg.species_tag == "E_coli"], "species_tag", p1a_cg, alB_cg),
        ("K_pneumoniae", M_cg[M_cg.species_tag == "K_pneumoniae"], "species_tag", p1a_cg, alB_cg),
    ]:
        ic = self_core_map[sp_nm]
        for ab in drugs:
            sub_ab = df_eval[df_eval.antibiotic == ab]
            if len(sub_ab) == 0:
                continue
            ma = HA.MA[ab]
            muc = drug_grids[ab]
            K_lv = len(muc)
            log2_S = float(np.log2(H.CLSI[ab][0]))
            fo = sal_models_150[ab]
            A_dec, _, _ = decouple_homology_operator(fo["A"], fo["tr_i"], ic, False, fo["inv_d"])
            g_tr = coh_by_drug[ab][0]
            Xtr_30 = p1a_sal.loc[g_tr.genome_id].values

            for grp, gdf in sub_ab.groupby(group_col):
                gids = gdf.genome_id.values
                k_te = gdf.kind.values.astype(int)
                j_te = np.clip(np.searchsorted(muc, gdf.t.values, side="left"), 0, K_lv - 1)
                j_te = np.where(k_te == 2, np.minimum(j_te, K_lv - 2), j_te)
                kh_te = gdf.khang.values.astype(int)
                mg_te = alB_te.loc[gids, ma].values.astype(int)
                Xte_362 = X362_df.loc[gids].values
                Xte_30 = p1a_te.loc[gids].values

                for tag, A_use in [("ESM2_150M_Raw", fo["A"]), ("ESM2_150M_SelfDecouple", A_dec)]:
                    eta_te = HM.apply_homology_max_pool(Xte_362, A_use, fo["inv_d"]) @ fo["beta"]
                    P_te = HCA.predict_probs_from_eta(eta_te, fo["tp"], K_lv)
                    ev = HWC.eval_scheme_batch(
                        P_te, eta_te, muc, log2_S, j_te, k_te, kh_te, mg_te,
                        fo["diem1"], fo["diem2"], Xtr_30[fo["ihc_all"]], Xte_30, fo["P_hc"], fo["eta_hc"],
                        scheme="w_prog_ess", rho_min=0.15, alpha=0.10,
                    )
                    p1_rows.append(dict(
                        species=sp_nm, group=grp, thuoc=ab, arm=tag,
                        n=len(gdf), n_R=int(kh_te.sum()), n_cx=ev["n_cx"],
                        ll=ev["ll"], ea=ev["ea"], n_chac=ev["n_chac"], n_sot=ev["n_sot"],
                        phu_mean=ev["phu_mean"], rong_mean=ev["rong_mean"], kish=ev["kish"],
                    ))
    pd.DataFrame(p1_rows).to_csv(OUT / "haz_p1_zeroshot.csv", index=False)
    print(f"  [P1] Done ({time.time() - t_all:.1f}s)", flush=True)

    # =========================================================================
    # PHAN 2 & 3: Scratch_ESM2_Decoupled, AdaptiveTransfer, Active_Hybrid (5 SPLITS = HAY!)
    # =========================================================================
    print("\n=== PHAN 2 & 3: Few-Shot AdaptiveTransfer + Scratch_Decoupled + Active_Hybrid ===", flush=True)
    eval_tasks = [
        ("E_coli", ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol",
                    "ciprofloxacin", "gentamicin", "nalidixic acid"]),
        ("K_pneumoniae", ["amoxicillin/clavulanic acid", "cefoxitin", "ciprofloxacin", "gentamicin"]),
    ]
    budgets = [20, 50, 100, 200]
    seeds = [0, 1, 2, 3, 4]
    p2_rows = []
    sel_rows = []

    for sp_nm, sp_drugs in eval_tasks:
        sp_df = M_cg[M_cg.species_tag == sp_nm].copy()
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
                # IDENTICAL stratified 50/50 split RNG to HAY (G0a reproducibility!)
                rng = np.random.default_rng(1000 + sd * 37 + len(ab))
                idx_pos = np.flatnonzero(kh_all == 1)
                idx_neg = np.flatnonzero(kh_all == 0)
                rng.shuffle(idx_pos); rng.shuffle(idx_neg)
                hp, hn = len(idx_pos) // 2, len(idx_neg) // 2
                pool_idx = np.concatenate([idx_pos[:hp], idx_neg[:hn]])
                test_idx = np.concatenate([idx_pos[hp:], idx_neg[hn:]])
                rng.shuffle(pool_idx)

                X_pool_362 = X_all_362[pool_idx]
                X_te_362 = X_all_362[test_idx]
                j_te, k_te, kh_te = j_all[test_idx], kind_all[test_idx], kh_all[test_idx]

                # SelfCoreDecouple STRICTLY on unlabeled pool_idx (0% test leakage G0c!)
                is_core_pool = compute_self_core_mask(E150_r, X_pool_362, 0.97, 0.80)
                A_sal_d, _, _ = decouple_homology_operator(fo["A"], fo["tr_i"], is_core_pool, False, fo["inv_d"])
                eta_pool_zs = HM.apply_homology_max_pool(X_pool_362, A_sal_d, fo["inv_d"]) @ fo["beta"]

                p_pos = [i for i in pool_idx if kh_all[i] == 1]
                p_neg = [i for i in pool_idx if kh_all[i] == 0]
                for nb in budgets:
                    if nb > len(pool_idx):
                        continue
                    n_pos = int(round(nb * len(p_pos) / len(pool_idx)))
                    n_pos = max(min(n_pos, len(p_pos)), min(2, len(p_pos)))
                    n_neg = min(nb - n_pos, len(p_neg))
                    n_pos = min(nb - n_neg, len(p_pos))
                    ad_idx = np.array(p_pos[:n_pos] + p_neg[:n_neg], dtype=int)
                    X_ad_362 = X_all_362[ad_idx]
                    j_ad, k_ad, kh_ad = j_all[ad_idx], kind_all[ad_idx], kh_all[ad_idx]
                    w_ad = HAU_RUN.balanced_weights(kh_ad)

                    # 1. Scratch_ESM2_Decoupled (SelfCoreDecouple fixes HAY10!)
                    ad_tr_i = np.flatnonzero(X_ad_362.sum(axis=0) > 0)
                    A_sc, inv_sc, _ = fit_decoupled_homology_esm2(E150_r, ad_tr_i, is_core_pool, tau_hom=0.85)
                    X_ad_sc = HM.apply_homology_max_pool(X_ad_362, A_sc, inv_sc)
                    X_te_sc = HM.apply_homology_max_pool(X_te_362, A_sc, inv_sc)

                    def _fp_sc(tri, vai):
                        be_f, tp_f = HAU_RUN.fit_linear_ordinal(
                            X_ad_sc[tri], j_ad[tri], k_ad[tri], HAU_RUN.balanced_weights(kh_ad[tri]), K_lv, lam=1.0)
                        et = X_ad_sc[vai] @ be_f
                        return et, HCA.predict_probs_from_eta(et, tp_f, K_lv)

                    d1_s, d2_s, et_s, P_s = oof_conformal_bundle(
                        j_ad, k_ad, K_lv, _fp_sc, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"], seed=sd + nb + 13)
                    be_sc, tp_sc = HAU_RUN.fit_linear_ordinal(X_ad_sc, j_ad, k_ad, w_ad, K_lv, lam=1.0)
                    et_te_sc = X_te_sc @ be_sc
                    P_te_sc = HCA.predict_probs_from_eta(et_te_sc, tp_sc, K_lv)
                    ev_sc = eval_with_bundle(P_te_sc, et_te_sc, muc, log2_S, j_te, k_te, kh_te, d1_s, d2_s, et_s, P_s, "w_unweighted")
                    p2_rows.append(dict(
                        species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method="Scratch_ESM2_Decoupled",
                        n_test=len(test_idx), n_R=ev_sc["n_R"], n_cx=ev_sc["n_cx"],
                        ll=ev_sc["ll"], ea=ev_sc["ea"], chac=ev_sc["chac"],
                        n_sot=ev_sc["n_sot"], vme=ev_sc["n_sot"] / max(ev_sc["n_R"], 1),
                        phu=ev_sc["phu"], rong=ev_sc["rong"],
                    ))

                    # 2. AdaptiveTransfer (Random sampling, inner-CV alpha0/lam0, SelfCoreDecouple)
                    ev_at_u, ev_at_e, a0_s, l0_s = run_adaptive_transfer_block(
                        X_ad_362, X_te_362, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                        muc, log2_S, fo, tr_sal_set, E150_r, is_core_pool, seed=sd * 1000 + nb,
                    )
                    sel_rows.append(dict(species=sp_nm, thuoc=ab, seed=sd, n_lab=nb,
                                         alpha0=a0_s, lam0=l0_s, eff_lam=a0_s * l0_s))
                    for m_nm, ev_m in [("AdaptiveTransfer", ev_at_u), ("AdaptiveTransfer_ProgESS", ev_at_e)]:
                        p2_rows.append(dict(
                            species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method=m_nm,
                            n_test=len(test_idx), n_R=ev_m["n_R"], n_cx=ev_m["n_cx"],
                            ll=ev_m["ll"], ea=ev_m["ea"], chac=ev_m["chac"],
                            n_sot=ev_m["n_sot"], vme=ev_m["n_sot"] / max(ev_m["n_R"], 1),
                            phu=ev_m["phu"], rong=ev_m["rong"],
                        ))

                    # 3. PHAN 3: Zero-Label Active Selection (Active_Hybrid) at nb in {20, 50}
                    if nb in (20, 50):
                        act_loc = select_active_hybrid(X_pool_362, eta_pool_zs, is_core_pool, nb)
                        act_idx = pool_idx[act_loc]
                        ev_ac_u, ev_ac_e, _, _ = run_adaptive_transfer_block(
                            X_all_362[act_idx], X_te_362, j_all[act_idx], kind_all[act_idx], kh_all[act_idx],
                            j_te, k_te, kh_te, muc, log2_S, fo, tr_sal_set, E150_r, is_core_pool,
                            seed=sd * 1000 + nb + 555,
                        )
                        for m_nm, ev_m in [("Active_Unweighted", ev_ac_u), ("Active_ProgESS", ev_ac_e)]:
                            p2_rows.append(dict(
                                species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method=m_nm,
                                n_test=len(test_idx), n_R=ev_m["n_R"], n_cx=ev_m["n_cx"],
                                ll=ev_m["ll"], ea=ev_m["ea"], chac=ev_m["chac"],
                                n_sot=ev_m["n_sot"], vme=ev_m["n_sot"] / max(ev_m["n_R"], 1),
                                phu=ev_m["phu"], rong=ev_m["rong"],
                            ))
            print(f"  [P2/3] {sp_nm:12s} | {ab:28s} ({time.time() - t0:.1f}s)", flush=True)

    pd.DataFrame(p2_rows).to_csv(OUT / "haz_p23_fewshot_active.csv", index=False)
    pd.DataFrame(sel_rows).to_csv(OUT / "haz_adaptive_selected_lambda.csv", index=False)

    # =========================================================================
    # PHAN 4: REAL CROSS-CONTINENT HOSPITAL DEPLOYMENT (4 DIRECTIONS, 5 SEEDS)
    # =========================================================================
    print("\n=== PHAN 4: Chuyen giao xuyen luc dia thuc te (4 huong, n_lab <= 100) ===", flush=True)
    M_cg_reg = M_cg.copy()
    M_cg_reg["reg"] = np.where(
        M_cg_reg.species_tag == "E_coli",
        np.where(M_cg_reg.isolation_country.isin(["USA", "Canada"]), "NorthAmerica", "Europe_Other"),
        np.where(M_cg_reg.isolation_country.isin(["Vietnam", "Thailand"]), "SE_Asia", "Europe_Americas"),
    )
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
    p4_rows = []
    for sp_nm, dir_tag, src_reg, tgt_reg, sp_drugs in directions:
        t0 = time.time()
        sp_df = M_cg_reg[M_cg_reg.species_tag == sp_nm]
        # Unsupervised SelfCoreDecouple on unlabeled species genomes (0% target MIC labels!)
        is_core_sp = compute_self_core_mask(E150_r, X362_df.loc[sorted(sp_df.genome_id.unique())].values, 0.97, 0.80)

        for ab in sp_drugs:
            sub_s = sp_df[(sp_df.antibiotic == ab) & (sp_df.reg == src_reg)].reset_index(drop=True)
            sub_t = sp_df[(sp_df.antibiotic == ab) & (sp_df.reg == tgt_reg)].reset_index(drop=True)
            muc = drug_grids[ab]
            K_lv = len(muc)
            log2_S = float(np.log2(H.CLSI[ab][0]))
            fo = sal_models_150[ab]
            tr_sal_set = set(int(i) for i in fo["tr_i"])

            X_src = X362_df.loc[sub_s.genome_id.values].values
            X_tgt = X362_df.loc[sub_t.genome_id.values].values
            k_s = sub_s.kind.values.astype(int)
            j_s = np.clip(np.searchsorted(muc, sub_s.t.values, side="left"), 0, K_lv - 1)
            j_s = np.where(k_s == 2, np.minimum(j_s, K_lv - 2), j_s)
            kh_s = sub_s.khang.values.astype(int)

            k_t = sub_t.kind.values.astype(int)
            j_t = np.clip(np.searchsorted(muc, sub_t.t.values, side="left"), 0, K_lv - 1)
            j_t = np.where(k_t == 2, np.minimum(j_t, K_lv - 2), j_t)
            kh_t = sub_t.khang.values.astype(int)

            # Arm 0: ZeroShot_SelfDecouple (0% target & 0% source continent labels)
            A_sal_d, _, _ = decouple_homology_operator(fo["A"], fo["tr_i"], is_core_sp, False, fo["inv_d"])
            eta_zs = HM.apply_homology_max_pool(X_tgt, A_sal_d, fo["inv_d"]) @ fo["beta"]
            P_zs = HCA.predict_probs_from_eta(eta_zs, fo["tp"], K_lv)
            ev_zs = eval_with_bundle(P_zs, eta_zs, muc, log2_S, j_t, k_t, kh_t,
                                     fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"], "w_prog_ess")

            nb = min(100, len(sub_s))
            for sd in seeds:
                p4_rows.append(dict(
                    species=sp_nm, direction=dir_tag, thuoc=ab, seed=sd, n_lab=0,
                    method="ZeroShot_SelfDecouple", n_test=len(sub_t), n_R=ev_zs["n_R"], n_cx=ev_zs["n_cx"],
                    ll=ev_zs["ll"], ea=ev_zs["ea"], chac=ev_zs["chac"], n_sot=ev_zs["n_sot"],
                    vme=ev_zs["n_sot"] / max(ev_zs["n_R"], 1), phu=ev_zs["phu"], rong=ev_zs["rong"],
                ))

                # Stratified sample of size nb from source continent
                rng = np.random.default_rng(7000 + sd * 53 + len(ab) + len(dir_tag))
                p_pos = np.flatnonzero(kh_s == 1); rng.shuffle(p_pos)
                p_neg = np.flatnonzero(kh_s == 0); rng.shuffle(p_neg)
                n_pos = int(round(nb * len(p_pos) / len(sub_s)))
                n_pos = max(min(n_pos, len(p_pos)), min(2, len(p_pos)))
                n_neg = min(nb - n_pos, len(p_neg))
                n_pos = min(nb - n_neg, len(p_pos))
                ad_i = np.concatenate([p_pos[:n_pos], p_neg[:n_neg]])

                X_ad, j_a, k_a, kh_a = X_src[ad_i], j_s[ad_i], k_s[ad_i], kh_s[ad_i]
                w_a = HAU_RUN.balanced_weights(kh_a)

                # Arm 1: Scratch_LinRaw (source continent only, unweighted conformal)
                ad_cols = np.flatnonzero(X_ad.sum(axis=0) > 0)
                X_ad_lr, X_te_lr = X_ad[:, ad_cols], X_tgt[:, ad_cols]

                def _fp_lr(tri, vai):
                    be_f, tp_f = HAU_RUN.fit_linear_ordinal(
                        X_ad_lr[tri], j_a[tri], k_a[tri], HAU_RUN.balanced_weights(kh_a[tri]), K_lv, lam=1.0)
                    et = X_ad_lr[vai] @ be_f
                    return et, HCA.predict_probs_from_eta(et, tp_f, K_lv)

                d1_l, d2_l, et_l, P_l = oof_conformal_bundle(
                    j_a, k_a, K_lv, _fp_lr, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"], seed=sd + 19)
                be_lr, tp_lr = HAU_RUN.fit_linear_ordinal(X_ad_lr, j_a, k_a, w_a, K_lv, lam=1.0)
                et_te_lr = X_te_lr @ be_lr
                P_te_lr = HCA.predict_probs_from_eta(et_te_lr, tp_lr, K_lv)
                ev_lr = eval_with_bundle(P_te_lr, et_te_lr, muc, log2_S, j_t, k_t, kh_t, d1_l, d2_l, et_l, P_l, "w_unweighted")
                p4_rows.append(dict(
                    species=sp_nm, direction=dir_tag, thuoc=ab, seed=sd, n_lab=nb,
                    method="Scratch_LinRaw", n_test=len(sub_t), n_R=ev_lr["n_R"], n_cx=ev_lr["n_cx"],
                    ll=ev_lr["ll"], ea=ev_lr["ea"], chac=ev_lr["chac"], n_sot=ev_lr["n_sot"],
                    vme=ev_lr["n_sot"] / max(ev_lr["n_R"], 1), phu=ev_lr["phu"], rong=ev_lr["rong"],
                ))

                # Arms 2 & 3: AdaptiveTransfer_Unw & AdaptiveTransfer_ProgESS
                ev_u, ev_e, _, _ = run_adaptive_transfer_block(
                    X_ad, X_tgt, j_a, k_a, kh_a, j_t, k_t, kh_t,
                    muc, log2_S, fo, tr_sal_set, E150_r, is_core_sp, seed=sd * 2000 + len(ab),
                )
                for m_nm, ev_m in [("AdaptiveTransfer_Unw", ev_u), ("AdaptiveTransfer_ProgESS", ev_e)]:
                    p4_rows.append(dict(
                        species=sp_nm, direction=dir_tag, thuoc=ab, seed=sd, n_lab=nb,
                        method=m_nm, n_test=len(sub_t), n_R=ev_m["n_R"], n_cx=ev_m["n_cx"],
                        ll=ev_m["ll"], ea=ev_m["ea"], chac=ev_m["chac"], n_sot=ev_m["n_sot"],
                        vme=ev_m["n_sot"] / max(ev_m["n_R"], 1), phu=ev_m["phu"], rong=ev_m["rong"],
                    ))
        print(f"  [P4 CrossCont] {sp_nm:12s} | {dir_tag:10s} ({time.time() - t0:.1f}s)", flush=True)

    pd.DataFrame(p4_rows).to_csv(OUT / "haz_p4_cross_continent.csv", index=False)
    meta_out = dict(g0b=g0b, core_report=core_report, elapsed_sec=round(time.time() - t_all, 1))
    (OUT / "haz_meta_run.json").write_text(json.dumps(meta_out, indent=2), encoding="utf-8")
    print(f"\nHOAN TAT haz_chay.py trong {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
