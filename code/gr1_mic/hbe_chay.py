"""Chay toan bo dot HBE (chot truoc tai results/mic_q1_hbe_extensions_20270306/PREREGISTRATION_HBE.md):
  Phan 1A: Mo rong mo-dun QRDR (gyrA/parC) + Porin (OmpF/OmpC) tren E. coli (6 thuoc) & K. pneumoniae (4 thuoc)
           tai n_lab = 100 (dung 5 splits goc HAY/HBB/HBC/HBD): UniMIC_CDS vs UniMIC_QRDR_Porin vs GBDT_Fair+QRDR_Porin.
  Phan 1B: Mo rong QRDR/Porin tren truot thoi gian thuc te (E. coli <=2012->2013-22; K. pneumo <=2010->2011-16).
  Phan 2 : Mo rong WHO Priority-1 CRAB Acinetobacter baumannii len 6 khang sinh (imipenem, meropenem,
           ceftazidime, tobramycin, amikacin, gentamicin; 600 bo gen, 3.170 MIC, 828 doc chinh xac, 30 cap).
  Phan 3 : Bo vi khuan thu 3 — Pseudomonas aeruginosa (bo Pseudomonadales, 500 bo gen, 3.000 MIC, 1.490 doc chinh xac)
           tren 6 khang sinh (meropenem, imipenem, ceftazidime, cefepime, amikacin, ciprofloxacin, 30 cap).
  Phan 4 : Thong ke Bootstrap CI 95% (B=2.000) & Wilcoxon ghep cap hai phia tren toan bo cap thuoc-split.
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))

import chay_hc as H                                      # noqa: E402
import hag_chay as HC                                    # noqa: E402
import hal_dem as HD                                     # noqa: E402
import hau_chay as HAU_RUN                               # noqa: E402
import hau_cross_attn as HCA                             # noqa: E402
import hav_models as HM                                  # noqa: E402
import haz_chay as HAZ_RUN                               # noqa: E402
import hba_chay as HBA_RUN                               # noqa: E402
import hbb_chay as HBB_RUN                               # noqa: E402
import hbc_chay as HBC_RUN                               # noqa: E402
import hbd_chay as HBD_RUN                               # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"
HBC = ROOT / "results/mic_q1_reviewer_proof_20270304"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
OUT = ROOT / "results/mic_q1_hbe_extensions_20270306"
OUT.mkdir(parents=True, exist_ok=True)

QP_COLS = ["gyrA_S83", "gyrA_D87", "gyrA_dbl", "parC_S80", "parC_E84", "ompF_loss", "ompC_loss", "porin_dual_loss"]

CLSI_AB6 = {
    "imipenem": (2.0, 8.0),
    "meropenem": (2.0, 8.0),
    "ceftazidime": (8.0, 32.0),
    "tobramycin": (4.0, 16.0),
    "amikacin": (16.0, 64.0),
    "gentamicin": (4.0, 16.0),
}
CLSI_PA6 = {
    "meropenem": (2.0, 8.0),
    "imipenem": (2.0, 8.0),
    "ceftazidime": (8.0, 32.0),
    "cefepime": (8.0, 32.0),
    "amikacin": (16.0, 64.0),
    "ciprofloxacin": (0.5, 2.0),
}


def bootstrap_wilcoxon(a: np.ndarray, b: np.ndarray, n_boot: int = 2000, seed: int = 42):
    d = np.asarray(a, dtype=np.float64) - np.asarray(b, dtype=np.float64)
    d = d[np.isfinite(d)]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(d), size=(n_boot, len(d)))
    means = d[idx].mean(axis=1)
    lo, hi = float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))
    try:
        _, p_val = wilcoxon(d)
        p_val = float(p_val)
    except Exception:
        p_val = 1.0
    return dict(n_pairs=len(d), wins=int((d > 0).sum()), diff_mean=float(d.mean()),
                ci95_lo=lo, ci95_hi=hi, wilcoxon_p=p_val)


def build_protein_matrix(sp_dfs: list, gids_all: list, all_accs: list) -> pd.DataFrame:
    idx_map = {a: i for i, a in enumerate(all_accs)}
    g2r = {g: i for i, g in enumerate(gids_all)}
    X = np.zeros((len(gids_all), len(all_accs)), dtype=np.float64)
    for sp in sp_dfs:
        sub = sp[sp.genome_id.isin(g2r) & sp.source_id.isin(idx_map)]
        for g, s in zip(sub.genome_id.values, sub.source_id.values):
            X[g2r[g], idx_map[s]] = 1.0
    return pd.DataFrame(X, index=gids_all, columns=all_accs)


def make_grid_from_obs(t_vals: np.ndarray) -> np.ndarray:
    lo = float(np.floor(np.min(t_vals)))
    hi = float(np.ceil(np.max(t_vals))) + 1.0
    return np.arange(lo, hi + 0.5, 1.0, dtype=np.float64)


def run_adaptive_with_extra(X_ad, X_te, X_ad_ex, X_te_ex, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                            muc, log2_S, log2_R, fo_sal, tr_sal_set, E_mat, is_core,
                            scheme="w_unweighted", seed=0):
    """AdaptiveTransfer + SelfTau voi khoi dac trung bo sung (QRDR/Porin) gan thang vao dau tuyen tinh cong."""
    K_lv = len(muc)
    tp_pr, ltv = HBA_RUN.make_tau_prior("SelfTau", K_lv)
    A_sal_d, _, _ = HAZ_RUN.decouple_homology_operator(fo_sal["A"], fo_sal["tr_i"], is_core, False, fo_sal["inv_d"])
    X_ad_s = HM.apply_homology_max_pool(X_ad, A_sal_d, fo_sal["inv_d"])
    X_te_s = HM.apply_homology_max_pool(X_te, A_sal_d, fo_sal["inv_d"])
    new_i = np.array([i for i in np.flatnonzero(X_ad.sum(axis=0) > 0) if i not in tr_sal_set], dtype=int)

    blocks_ad = [X_ad_s]
    blocks_te = [X_te_s]
    if len(new_i):
        A_n, inv_n, _ = HAZ_RUN.fit_decoupled_homology_esm2(E_mat, new_i, is_core, tau_hom=0.85)
        blocks_ad.append(HM.apply_homology_max_pool(X_ad, A_n, inv_n))
        blocks_te.append(HM.apply_homology_max_pool(X_te, A_n, inv_n))
    if X_ad_ex is not None and X_ad_ex.shape[1] > 0:
        blocks_ad.append(X_ad_ex)
        blocks_te.append(X_te_ex)

    X_ad_ft = np.hstack(blocks_ad)
    X_te_ft = np.hstack(blocks_te)
    n_sc = X_ad_s.shape[1]

    def _fp(tri, vai):
        bf, tf, _, _ = HBA_RUN.select_and_fit_adaptive_tau(
            X_ad_ft[tri], j_ad[tri], k_ad[tri], kh_ad[tri], K_lv,
            n_sc, fo_sal["beta"], tp_prior=tp_pr, lam_tau_vec=ltv, seed=seed + len(tri))
        et = X_ad_ft[vai] @ bf
        return et, HCA.predict_probs_from_eta(et, tf, K_lv)

    d1, d2, eth, Ph = HBA_RUN.oof_conformal_bundle_safe(
        j_ad, k_ad, K_lv, _fp, fo_sal["diem1"], fo_sal["diem2"], fo_sal["eta_hc"], fo_sal["P_hc"], seed=seed + 13)
    bf, tf, _, _ = HBA_RUN.select_and_fit_adaptive_tau(
        X_ad_ft, j_ad, k_ad, kh_ad, K_lv, n_sc, fo_sal["beta"], tp_prior=tp_pr, lam_tau_vec=ltv, seed=seed + 77)
    et_te = X_te_ft @ bf
    P_te = HCA.predict_probs_from_eta(et_te, tf, K_lv)
    ev = HAZ_RUN.eval_with_bundle(P_te, et_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, eth, Ph, scheme)
    auroc, f1, _ = HBC_RUN.compute_sr_metrics(P_te, muc, log2_R, kh_te)
    ev["auroc"] = auroc; ev["f1"] = f1
    return ev, bf


def eval_inspecies_esm2_ordinal(X_ad, X_te, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                                muc, log2_S, log2_R, E_mat, is_core, tau_mode: str, seed: int = 0):
    """UniMIC-ESM2 tren khang sinh moi (khong co trong 7 thuoc Salmonella):
       ESM-2 150M HomGraph (SelfCoreDecouple) + SelfTau (hoac NoTau) + 5-fold OOF Conformal.
    """
    K_lv = len(muc)
    tp_pr, ltv = HBA_RUN.make_tau_prior(tau_mode, K_lv)
    act = np.flatnonzero(X_ad.sum(axis=0) > 0)
    if len(act) == 0:
        act = np.array([0], dtype=int)
    A_sc, inv_sc, _ = HAZ_RUN.fit_decoupled_homology_esm2(E_mat, act, is_core, tau_hom=0.85)
    X_ad_h = HM.apply_homology_max_pool(X_ad, A_sc, inv_sc)
    X_te_h = HM.apply_homology_max_pool(X_te, A_sc, inv_sc)
    P_dim = X_ad_h.shape[1]
    bp = np.zeros(P_dim, dtype=np.float64)
    lv = np.ones(P_dim, dtype=np.float64)

    def _fp(tri, vai):
        bf, tf = HBA_RUN.fit_ordinal_with_tau_prior(
            X_ad_h[tri], j_ad[tri], k_ad[tri], HAU_RUN.balanced_weights(kh_ad[tri]), K_lv,
            bp, lv, tp_prior=tp_pr, lam_tau_vec=ltv)
        et = X_ad_h[vai] @ bf
        return et, HCA.predict_probs_from_eta(et, tf, K_lv)

    fb_d1 = np.array([0.5], dtype=np.float64)
    fb_d2 = np.array([0.5], dtype=np.float64)
    fb_et = np.array([0.0], dtype=np.float64)
    fb_P = np.full((1, K_lv), 1.0 / K_lv, dtype=np.float64)
    d1, d2, eth, Ph = HBA_RUN.oof_conformal_bundle_safe(j_ad, k_ad, K_lv, _fp, fb_d1, fb_d2, fb_et, fb_P, seed=seed + 11)
    bf, tf = HBA_RUN.fit_ordinal_with_tau_prior(
        X_ad_h, j_ad, k_ad, HAU_RUN.balanced_weights(kh_ad), K_lv, bp, lv, tp_prior=tp_pr, lam_tau_vec=ltv)
    et_te = X_te_h @ bf
    P_te = HCA.predict_probs_from_eta(et_te, tf, K_lv)
    ev = HAZ_RUN.eval_with_bundle(P_te, et_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, eth, Ph, "w_unweighted")
    auroc, f1, _ = HBC_RUN.compute_sr_metrics(P_te, muc, log2_R, kh_te)
    ev["auroc"] = auroc; ev["f1"] = f1
    return ev, X_ad_h, X_te_h


def run_new_order_benchmark(tag: str, M_sp: pd.DataFrame, drugs: list, clsi: dict,
                            X669_df: pd.DataFrame, E150_669: np.ndarray,
                            sal_notau: dict, acc_meta_map: dict, seeds=(0, 1, 2, 3, 4)):
    print(f"\n=== BENCHMARK {tag.upper()}: {M_sp.genome_id.nunique()} genomes, {len(M_sp):,} MICs, {int((M_sp.kind==0).sum()):,} exact ===", flush=True)
    sp_gids = sorted(M_sp.genome_id.unique().tolist())
    X_sp_all = X669_df.loc[sp_gids].values
    ic_all = HAZ_RUN.compute_self_core_mask(E150_669, X_sp_all, 0.97, 0.80)
    core_idx = np.flatnonzero(ic_all)
    all_accs = list(X669_df.columns)
    core_rows = []
    for ci in core_idx:
        acc = all_accs[ci]
        meta = acc_meta_map.get(acc, {})
        prev = float(X_sp_all[:, ci].mean())
        core_rows.append(dict(cohort=tag, source_id=acc, gene=meta.get("ky_hieu", ""),
                              product=meta.get("product", ""), prevalence=prev))
    print(f"  SelfCoreDecouple detected {len(core_rows)} core proteins on {tag}:",
          [(r["gene"], round(r["prevalence"], 3), r["product"][:32]) for r in core_rows[:8]], flush=True)

    rows = []
    for ab in drugs:
        t0 = time.time()
        sub = M_sp[M_sp.antibiotic == ab].reset_index(drop=True)
        muc = make_grid_from_obs(sub.t.values)
        K_lv = len(muc)
        log2_S, log2_R = float(np.log2(clsi[ab][0])), float(np.log2(clsi[ab][1]))
        k_all = sub.kind.values.astype(int)
        j_all = np.clip(np.searchsorted(muc, sub.t.values, side="left"), 0, K_lv - 1)
        j_all = np.where(k_all == 2, np.minimum(j_all, K_lv - 2), j_all)
        kh_all = sub.khang.values.astype(int)
        X_all = X669_df.loc[sub.genome_id.values].values

        has_sal = (ab in sal_notau)
        fo_sal = sal_notau[ab] if has_sal else None
        tr_sal_set = set(int(i) for i in fo_sal["tr_i"]) if has_sal else set()

        for sd in seeds:
            rng = np.random.default_rng(7000 + sd * 53 + len(tag) * 13 + len(ab))
            ip = np.flatnonzero(kh_all == 1); ineg = np.flatnonzero(kh_all == 0)
            rng.shuffle(ip); rng.shuffle(ineg)
            pool_idx = np.concatenate([ip[:len(ip)//2], ineg[:len(ineg)//2]])
            test_idx = np.concatenate([ip[len(ip)//2:], ineg[len(ineg)//2:]])
            rng.shuffle(pool_idx)

            X_pool, X_te = X_all[pool_idx], X_all[test_idx]
            j_te, k_te, kh_te = j_all[test_idx], k_all[test_idx], kh_all[test_idx]
            ic_pool = HAZ_RUN.compute_self_core_mask(E150_669, X_pool, 0.97, 0.80)

            p_pos = [i for i in pool_idx if kh_all[i] == 1]
            p_neg = [i for i in pool_idx if kh_all[i] == 0]
            nb = min(100, len(pool_idx))
            n_pos = max(min(int(round(nb * len(p_pos) / len(pool_idx))), len(p_pos)), min(2, len(p_pos)))
            n_neg = min(nb - n_pos, len(p_neg)); n_pos = min(nb - n_neg, len(p_pos))
            ad_idx = np.array(p_pos[:n_pos] + p_neg[:n_neg], dtype=int)
            X_ad = X_all[ad_idx]; j_ad, k_ad, kh_ad = j_all[ad_idx], k_all[ad_idx], kh_all[ad_idx]
            act_cols = np.flatnonzero(X_ad.sum(axis=0) > 0)
            if len(act_cols) == 0:
                act_cols = np.array([0], dtype=int)
            X_ad_r, X_te_r = X_ad[:, act_cols], X_te[:, act_cols]

            fb_d1 = np.array([0.5]); fb_d2 = np.array([0.5]); fb_et = np.array([0.0]); fb_P = np.full((1, K_lv), 1.0 / K_lv)

            # 1. UniMIC_SelfTau & NoTau
            if has_sal:
                for m_nm, t_mode in [("UniMIC_SelfTau", "SelfTau"), ("NoTau", "NoTau")]:
                    tp_pr, ltv = HBA_RUN.make_tau_prior(t_mode, K_lv)
                    A_sal_d, _, _ = HAZ_RUN.decouple_homology_operator(fo_sal["A"], fo_sal["tr_i"], ic_pool, False, fo_sal["inv_d"])
                    X_ad_s = HM.apply_homology_max_pool(X_ad, A_sal_d, fo_sal["inv_d"])
                    X_te_s = HM.apply_homology_max_pool(X_te, A_sal_d, fo_sal["inv_d"])
                    new_i = np.array([i for i in act_cols if i not in tr_sal_set], dtype=int)
                    if len(new_i):
                        A_n, inv_n, _ = HAZ_RUN.fit_decoupled_homology_esm2(E150_669, new_i, ic_pool, tau_hom=0.85)
                        X_ad_ft = np.hstack([X_ad_s, HM.apply_homology_max_pool(X_ad, A_n, inv_n)])
                        X_te_ft = np.hstack([X_te_s, HM.apply_homology_max_pool(X_te, A_n, inv_n)])
                    else:
                        X_ad_ft, X_te_ft = X_ad_s, X_te_s
                    n_sc = X_ad_s.shape[1]

                    def _fp_ad(tri, vai):
                        bf, tf, _, _ = HBA_RUN.select_and_fit_adaptive_tau(
                            X_ad_ft[tri], j_ad[tri], k_ad[tri], kh_ad[tri], K_lv,
                            n_sc, fo_sal["beta"], tp_prior=tp_pr, lam_tau_vec=ltv, seed=sd * 1000 + len(tri))
                        et = X_ad_ft[vai] @ bf
                        return et, HCA.predict_probs_from_eta(et, tf, K_lv)
                    d1, d2, eth, Ph = HBA_RUN.oof_conformal_bundle_safe(j_ad, k_ad, K_lv, _fp_ad, fb_d1, fb_d2, fb_et, fb_P, seed=sd + 11)
                    bf, tf, _, _ = HBA_RUN.select_and_fit_adaptive_tau(
                        X_ad_ft, j_ad, k_ad, kh_ad, K_lv, n_sc, fo_sal["beta"], tp_prior=tp_pr, lam_tau_vec=ltv, seed=sd * 1000 + 77)
                    et_te = X_te_ft @ bf; P_te = HCA.predict_probs_from_eta(et_te, tf, K_lv)
                    ev = HAZ_RUN.eval_with_bundle(P_te, et_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, eth, Ph, "w_unweighted")
                    auroc, f1, _ = HBC_RUN.compute_sr_metrics(P_te, muc, log2_R, kh_te)
                    ev["auroc"] = auroc; ev["f1"] = f1
                    rows.append(dict(cohort=tag, thuoc=ab, seed=sd, n_lab=nb, method=m_nm, n_test=len(test_idx),
                                     n_R=ev["n_R"], ll=ev["ll"], ea=ev["ea"], vme=ev["n_sot"]/max(ev["n_R"],1),
                                     phu=ev["phu"], rong=ev["rong"], auroc=ev["auroc"], f1=ev["f1"]))
                A_sc, inv_sc, _ = HAZ_RUN.fit_decoupled_homology_esm2(E150_669, act_cols, ic_pool, tau_hom=0.85)
                X_ad_h = HM.apply_homology_max_pool(X_ad, A_sc, inv_sc)
                X_te_h = HM.apply_homology_max_pool(X_te, A_sc, inv_sc)
            else:
                ev_st, X_ad_h, X_te_h = eval_inspecies_esm2_ordinal(
                    X_ad, X_te, j_ad, k_ad, kh_ad, j_te, k_te, kh_te, muc, log2_S, log2_R, E150_669, ic_pool, "SelfTau", seed=sd * 100)
                rows.append(dict(cohort=tag, thuoc=ab, seed=sd, n_lab=nb, method="UniMIC_SelfTau", n_test=len(test_idx),
                                 n_R=ev_st["n_R"], ll=ev_st["ll"], ea=ev_st["ea"], vme=ev_st["n_sot"]/max(ev_st["n_R"],1),
                                 phu=ev_st["phu"], rong=ev_st["rong"], auroc=ev_st["auroc"], f1=ev_st["f1"]))
                ev_nt, _, _ = eval_inspecies_esm2_ordinal(
                    X_ad, X_te, j_ad, k_ad, kh_ad, j_te, k_te, kh_te, muc, log2_S, log2_R, E150_669, ic_pool, "NoTau", seed=sd * 100 + 3)
                rows.append(dict(cohort=tag, thuoc=ab, seed=sd, n_lab=nb, method="NoTau", n_test=len(test_idx),
                                 n_R=ev_nt["n_R"], ll=ev_nt["ll"], ea=ev_nt["ea"], vme=ev_nt["n_sot"]/max(ev_nt["n_R"],1),
                                 phu=ev_nt["phu"], rong=ev_nt["rong"], auroc=ev_nt["auroc"], f1=ev_nt["f1"]))

            # 2. Scratch_LinRaw
            def _fp_lr(tri, vai):
                bl, tl = HAU_RUN.fit_linear_ordinal(X_ad_r[tri], j_ad[tri], k_ad[tri], HAU_RUN.balanced_weights(kh_ad[tri]), K_lv, lam=1.0)
                et = X_ad_r[vai] @ bl
                return et, HCA.predict_probs_from_eta(et, tl, K_lv)
            d1l, d2l, etl, Pl = HBA_RUN.oof_conformal_bundle_safe(j_ad, k_ad, K_lv, _fp_lr, fb_d1, fb_d2, fb_et, fb_P, seed=sd + 7)
            bl, tl = HAU_RUN.fit_linear_ordinal(X_ad_r, j_ad, k_ad, HAU_RUN.balanced_weights(kh_ad), K_lv, lam=1.0)
            et_tl = X_te_r @ bl; P_tl = HCA.predict_probs_from_eta(et_tl, tl, K_lv)
            ev_lr = HAZ_RUN.eval_with_bundle(P_tl, et_tl, muc, log2_S, j_te, k_te, kh_te, d1l, d2l, etl, Pl, "w_unweighted")
            auc_lr, f1_lr, _ = HBC_RUN.compute_sr_metrics(P_tl, muc, log2_R, kh_te)
            rows.append(dict(cohort=tag, thuoc=ab, seed=sd, n_lab=nb, method="Scratch_LinRaw", n_test=len(test_idx),
                             n_R=ev_lr["n_R"], ll=ev_lr["ll"], ea=ev_lr["ea"], vme=ev_lr["n_sot"]/max(ev_lr["n_R"],1),
                             phu=ev_lr["phu"], rong=ev_lr["rong"], auroc=auc_lr, f1=f1_lr))

            # 3. Fair unweighted community ML baselines (GBDT_Fair, RF_Fair, GBDT_on_ESM2_HomGraph)
            for m_nm, k_ml, Xa, Xt in [
                ("GBDT_Fair", "GBDT", X_ad_r, X_te_r),
                ("RF_Fair", "RF", X_ad_r, X_te_r),
                ("GBDT_on_ESM2_HomGraph", "GBDT", X_ad_h, X_te_h),
            ]:
                ev_m = HBD_RUN.eval_fair_ml_fewshot(
                    k_ml, Xa, Xt, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                    muc, log2_S, log2_R, fb_d1, fb_d2, fb_et, fb_P, seed=sd * 100 + nb)
                rows.append(dict(cohort=tag, thuoc=ab, seed=sd, n_lab=nb, method=m_nm, n_test=len(test_idx),
                                 n_R=ev_m["n_R"], ll=ev_m["ll"], ea=ev_m["ea"], vme=ev_m["n_sot"]/max(ev_m["n_R"],1),
                                 phu=ev_m["phu"], rong=ev_m["rong"], auroc=ev_m["auroc"], f1=ev_m["f1"]))

        print(f"  [{tag}] {ab:15s} done ({time.time() - t0:.1f}s)", flush=True)

    return pd.DataFrame(rows), pd.DataFrame(core_rows)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()

    # === 0. NAP TOAN BO DU LIEU 5 CHI, 3 BO (669 PROTEINS) ===
    lab, _ = HC.huan_luyen(None)
    lab["genome_id"] = lab.genome_id.astype(str)
    sal_gids = sorted(lab.genome_id.unique())
    sp_sal = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype={"genome_id": str})
    sal_meta = pd.read_csv(HAU / "ndaro_179_meta.csv")
    hax_meta = pd.read_csv(HAX / "hax_new_proteins_meta.csv")
    hbc_meta = pd.read_csv(HBC / "hbc_abau_new_proteins_meta.csv")
    hbe_meta = pd.read_csv(OUT / "hbe_new_proteins_meta.csv")

    M_raw = pd.read_csv(HAX / "hax_mic_sach.csv", dtype={"genome_id": str})
    M_cg = M_raw[M_raw.laboratory_typing_method.fillna("") != "Disk diffusion"].copy().reset_index(drop=True)
    sp_cg = pd.read_csv(HAX / "hax_sp_gene_ndaro.csv", dtype={"genome_id": str})

    M_ab6 = pd.read_csv(OUT / "hbe_abau6_mic_sach.csv", dtype={"genome_id": str})
    sp_ab6 = pd.read_csv(OUT / "hbe_abau6_sp_gene_ndaro.csv", dtype={"genome_id": str})
    M_pa6 = pd.read_csv(OUT / "hbe_paer6_mic_sach.csv", dtype={"genome_id": str})
    sp_pa6 = pd.read_csv(OUT / "hbe_paer6_sp_gene_ndaro.csv", dtype={"genome_id": str})
    sp_ab_old = pd.read_csv(HBC / "hbc_abau_sp_gene_ndaro.csv", dtype={"genome_id": str})

    qp_df = pd.read_csv(OUT / "hbe_cg_qrdr_porin_features.csv", dtype={"genome_id": str}).set_index("genome_id")

    all_669_accs = (sal_meta.source_id.tolist() + hax_meta.source_id.tolist() +
                    hbc_meta.source_id.tolist() + hbe_meta.source_id.tolist())
    assert len(all_669_accs) == len(set(all_669_accs)), "Duplicate RefSeq accs!"
    acc_meta_map = {}
    for dfm in [sal_meta, hax_meta, hbc_meta, hbe_meta]:
        for _, r in dfm.iterrows():
            acc_meta_map[r["source_id"]] = dict(ky_hieu=str(r.get("ky_hieu", "")), product=str(r.get("product", "")))

    E150_669 = np.vstack([
        np.load(HAW / "esm2_150m_mean_real.npy"),
        np.load(HAX / "hax_new_esm2_150m_real.npy"),
        np.load(HBC / "hbc_abau_new_esm2_150m_real.npy"),
        np.load(OUT / "hbe_new_esm2_150m_real.npy"),
    ]).astype(np.float64)
    print(f"Loaded 669-protein universe: E150={E150_669.shape}", flush=True)

    gids_all = sorted(set(sal_gids) | set(M_cg.genome_id.unique()) | set(M_ab6.genome_id.unique()) | set(M_pa6.genome_id.unique()))
    X669_df = build_protein_matrix([sp_sal, sp_cg, sp_ab_old, sp_ab6, sp_pa6], gids_all, all_669_accs)

    # Fit Salmonella source models once (exact same grids & weights via HBB_RUN)
    sal_notau, drug_grids, _ = HBB_RUN.fit_sal_cohort_models(lab, X669_df, E150_669, list(HD.BAY), use_selftau=False)
    print(f"Fitted Salmonella source priors for 7 drugs ({time.time() - t_all:.1f}s)", flush=True)

    # =========================================================================
    # PHAN 1A: QRDR/PORIN MODULAR EXTENSION ON E. COLI & K. PNEUMONIAE @100
    # =========================================================================
    print("\n=== PHAN 1A: Modular QRDR/Porin Extension on E. coli (6 drugs) & K. pneumoniae (4 drugs) @100 ===", flush=True)
    eval_tasks = [
        ("E_coli", ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol",
                    "ciprofloxacin", "gentamicin", "nalidixic acid"]),
        ("K_pneumoniae", ["amoxicillin/clavulanic acid", "cefoxitin", "ciprofloxacin", "gentamicin"]),
    ]
    seeds = [0, 1, 2, 3, 4]
    p1a_rows = []
    for sp_nm, sp_drugs in eval_tasks:
        sp_df = M_cg[M_cg.species_tag == sp_nm].copy()
        for ab in sp_drugs:
            t0 = time.time()
            sub = sp_df[sp_df.antibiotic == ab].reset_index(drop=True)
            muc = drug_grids[ab]; K_lv = len(muc)
            log2_S, log2_R = float(np.log2(H.CLSI[ab][0])), float(np.log2(H.CLSI[ab][1]))
            fo = sal_notau[ab]; tr_set = set(int(i) for i in fo["tr_i"])
            k_all = sub.kind.values.astype(int)
            j_all = np.clip(np.searchsorted(muc, sub.t.values, side="left"), 0, K_lv - 1)
            j_all = np.where(k_all == 2, np.minimum(j_all, K_lv - 2), j_all)
            kh_all = sub.khang.values.astype(int)
            X_all = X669_df.loc[sub.genome_id.values].values
            X_qp_all = qp_df.loc[sub.genome_id.values, QP_COLS].values.astype(np.float64)

            for sd in seeds:
                rng = np.random.default_rng(1000 + sd * 37 + len(ab))
                ip = np.flatnonzero(kh_all == 1); ineg = np.flatnonzero(kh_all == 0)
                rng.shuffle(ip); rng.shuffle(ineg)
                pool_idx = np.concatenate([ip[:len(ip)//2], ineg[:len(ineg)//2]])
                test_idx = np.concatenate([ip[len(ip)//2:], ineg[len(ineg)//2:]])
                rng.shuffle(pool_idx)
                X_pool, X_te = X_all[pool_idx], X_all[test_idx]
                X_qp_te = X_qp_all[test_idx]
                j_te, k_te, kh_te = j_all[test_idx], k_all[test_idx], kh_all[test_idx]
                ic_pool = HAZ_RUN.compute_self_core_mask(E150_669, X_pool, 0.97, 0.80)
                p_pos = [i for i in pool_idx if kh_all[i] == 1]; p_neg = [i for i in pool_idx if kh_all[i] == 0]

                nb = 100
                n_pos = max(min(int(round(nb * len(p_pos) / len(pool_idx))), len(p_pos)), min(2, len(p_pos)))
                n_neg = min(nb - n_pos, len(p_neg)); n_pos = min(nb - n_neg, len(p_pos))
                ad_idx = np.array(p_pos[:n_pos] + p_neg[:n_neg], dtype=int)
                X_ad, X_qp_ad = X_all[ad_idx], X_qp_all[ad_idx]
                j_ad, k_ad, kh_ad = j_all[ad_idx], k_all[ad_idx], kh_all[ad_idx]

                # 1. UniMIC CDS-only vs UniMIC + QRDR/Porin
                for m_nm, ex_a, ex_t in [
                    ("UniMIC_CDS_Only", None, None),
                    ("UniMIC_QRDR_Porin", X_qp_ad, X_qp_te),
                ]:
                    ev, _ = run_adaptive_with_extra(
                        X_ad, X_te, ex_a, ex_t, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                        muc, log2_S, log2_R, fo, tr_set, E150_669, ic_pool,
                        scheme="w_unweighted", seed=sd * 1000 + nb)
                    p1a_rows.append(dict(
                        species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method=m_nm,
                        n_test=len(test_idx), n_R=ev["n_R"], ll=ev["ll"], ea=ev["ea"],
                        vme=ev["n_sot"]/max(ev["n_R"],1), phu=ev["phu"], rong=ev["rong"],
                        auroc=ev["auroc"], f1=ev["f1"],
                    ))

                # 2. Fair GBDT + QRDR/Porin & RF_Fair + QRDR/Porin
                act_cols = np.flatnonzero(X_ad.sum(axis=0) > 0)
                Xa_gb = np.hstack([X_ad[:, act_cols], X_qp_ad])
                Xt_gb = np.hstack([X_te[:, act_cols], X_qp_te])
                for m_nm, k_ml in [("GBDT_Fair_QRDR_Porin", "GBDT"), ("RF_Fair_QRDR_Porin", "RF")]:
                    ev_g = HBD_RUN.eval_fair_ml_fewshot(
                        k_ml, Xa_gb, Xt_gb, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                        muc, log2_S, log2_R, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"], seed=sd * 100 + nb)
                    p1a_rows.append(dict(
                        species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method=m_nm,
                        n_test=len(test_idx), n_R=ev_g["n_R"], ll=ev_g["ll"], ea=ev_g["ea"],
                        vme=ev_g["n_sot"]/max(ev_g["n_R"],1), phu=ev_g["phu"], rong=ev_g["rong"],
                        auroc=ev_g["auroc"], f1=ev_g["f1"],
                    ))
            print(f"  [P1A QRDR/Porin] {sp_nm:12s} | {ab:28s} ({time.time() - t0:.1f}s)", flush=True)
    df_p1a = pd.DataFrame(p1a_rows)
    df_p1a.to_csv(OUT / "hbe_p1a_qrdr_porin_fewshot.csv", index=False)

    # =========================================================================
    # PHAN 1B: QRDR/PORIN ON PROSPECTIVE TEMPORAL SHIFT (E. coli & K. pneumoniae)
    # =========================================================================
    print("\n=== PHAN 1B: QRDR/Porin on Prospective Temporal Shift ===", flush=True)
    temp_specs = [
        ("E_coli", 2012, ["cefoxitin", "chloramphenicol", "ciprofloxacin", "gentamicin", "nalidixic acid"]),
        ("K_pneumoniae", 2010, ["amoxicillin/clavulanic acid", "cefoxitin", "ciprofloxacin", "gentamicin"]),
    ]
    p1b_rows = []
    for sp_nm, yr_cut, sp_drugs in temp_specs:
        sp_df = M_cg[(M_cg.species_tag == sp_nm) & M_cg.collection_year.notna()].copy()
        ic_sp = HAZ_RUN.compute_self_core_mask(E150_669, X669_df.loc[sorted(sp_df.genome_id.unique())].values, 0.97, 0.80)
        for ab in sp_drugs:
            sub_s = sp_df[(sp_df.antibiotic == ab) & (sp_df.collection_year <= yr_cut)].reset_index(drop=True)
            sub_t = sp_df[(sp_df.antibiotic == ab) & (sp_df.collection_year > yr_cut)].reset_index(drop=True)
            muc = drug_grids[ab]; K_lv = len(muc)
            log2_S, log2_R = float(np.log2(H.CLSI[ab][0])), float(np.log2(H.CLSI[ab][1]))
            fo = sal_notau[ab]; tr_set = set(int(i) for i in fo["tr_i"])
            X_s = X669_df.loc[sub_s.genome_id.values].values; X_t = X669_df.loc[sub_t.genome_id.values].values
            X_qps = qp_df.loc[sub_s.genome_id.values, QP_COLS].values.astype(np.float64)
            X_qpt = qp_df.loc[sub_t.genome_id.values, QP_COLS].values.astype(np.float64)
            k_s = sub_s.kind.values.astype(int); j_s = np.clip(np.searchsorted(muc, sub_s.t.values, side="left"), 0, K_lv - 1); j_s = np.where(k_s == 2, np.minimum(j_s, K_lv - 2), j_s); kh_s = sub_s.khang.values.astype(int)
            k_t = sub_t.kind.values.astype(int); j_t = np.clip(np.searchsorted(muc, sub_t.t.values, side="left"), 0, K_lv - 1); j_t = np.where(k_t == 2, np.minimum(j_t, K_lv - 2), j_t); kh_t = sub_t.khang.values.astype(int)

            nb = min(100, len(sub_s))
            for sd in seeds:
                rng = np.random.default_rng(5000 + sd * 61 + len(ab))
                pp = np.flatnonzero(kh_s == 1); rng.shuffle(pp); pn = np.flatnonzero(kh_s == 0); rng.shuffle(pn)
                np_c = max(min(int(round(nb * len(pp) / len(sub_s))), len(pp)), min(2, len(pp)))
                nn_c = min(nb - np_c, len(pn)); np_c = min(nb - nn_c, len(pp))
                ai = np.concatenate([pp[:np_c], pn[:nn_c]])
                X_a, X_qpa, j_a, k_a, kh_a = X_s[ai], X_qps[ai], j_s[ai], k_s[ai], kh_s[ai]

                for m_nm, ex_a, ex_t in [
                    ("UniMIC_CDS_ProgESS", None, None),
                    ("UniMIC_QRDR_Porin_ProgESS", X_qpa, X_qpt),
                ]:
                    ev, _ = run_adaptive_with_extra(
                        X_a, X_t, ex_a, ex_t, j_a, k_a, kh_a, j_t, k_t, kh_t,
                        muc, log2_S, log2_R, fo, tr_set, E150_669, ic_sp,
                        scheme="w_prog_ess", seed=sd * 4000 + len(ab))
                    p1b_rows.append(dict(
                        species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method=m_nm,
                        n_test=len(sub_t), n_R=ev["n_R"], ll=ev["ll"], ea=ev["ea"],
                        vme=ev["n_sot"]/max(ev["n_R"],1), phu=ev["phu"], rong=ev["rong"],
                        auroc=ev["auroc"], f1=ev["f1"],
                    ))
    df_p1b = pd.DataFrame(p1b_rows)
    df_p1b.to_csv(OUT / "hbe_p1b_qrdr_porin_temporal.csv", index=False)

    # =========================================================================
    # PHAN 2: EXPANDED 6-DRUG WHO PRIORITY-1 CRAB A. BAUMANNII (30 DRUG-SEEDS)
    # =========================================================================
    df_ab6, core_ab6 = run_new_order_benchmark(
        "abau6", M_ab6, list(CLSI_AB6.keys()), CLSI_AB6, X669_df, E150_669, sal_notau, acc_meta_map, seeds)
    df_ab6.to_csv(OUT / "hbe_p2_abau6_crab.csv", index=False)

    # =========================================================================
    # PHAN 3: 3RD BACTERIAL ORDER — P. AERUGINOSA 6 DRUGS (30 DRUG-SEEDS)
    # =========================================================================
    df_pa6, core_pa6 = run_new_order_benchmark(
        "paer6", M_pa6, list(CLSI_PA6.keys()), CLSI_PA6, X669_df, E150_669, sal_notau, acc_meta_map, seeds)
    df_pa6.to_csv(OUT / "hbe_p3_paer6_order3.csv", index=False)

    pd.concat([core_ab6, core_pa6], ignore_index=True).to_csv(OUT / "hbe_selfcore_new_orders.csv", index=False)

    # =========================================================================
    # PHAN 4: BOOTSTRAP 95% CIs & TWO-SIDED PAIRED WILCOXON TESTS
    # =========================================================================
    stat_rows = []
    # P1A QRDR/Porin vs CDS-only & GBDT_Fair_QRDR_Porin
    for sp_nm in ["E_coli", "K_pneumoniae"]:
        s = df_p1a[df_p1a.species == sp_nm]
        u_q = s[s.method == "UniMIC_QRDR_Porin"].set_index(["thuoc", "seed"])["ll"]
        for base in ["UniMIC_CDS_Only", "GBDT_Fair_QRDR_Porin", "RF_Fair_QRDR_Porin"]:
            b_s = s[s.method == base].set_index(["thuoc", "seed"])["ll"]
            idx = u_q.index.intersection(b_s.index)
            st = bootstrap_wilcoxon(u_q.loc[idx].values, b_s.loc[idx].values)
            stat_rows.append(dict(benchmark=f"QRDR_{sp_nm}_LL", baseline=base, **st))

    # P2 Abau6 & P3 Paer6 (30 pairs each!)
    for tag, df_ord in [("Abau6_CRAB_LL", df_ab6), ("Paer6_Order3_LL", df_pa6)]:
        u_s = df_ord[df_ord.method == "UniMIC_SelfTau"].set_index(["thuoc", "seed"])["ll"]
        for base in ["NoTau", "Scratch_LinRaw", "GBDT_Fair", "RF_Fair", "GBDT_on_ESM2_HomGraph"]:
            b_s = df_ord[df_ord.method == base].set_index(["thuoc", "seed"])["ll"]
            idx = u_s.index.intersection(b_s.index)
            st = bootstrap_wilcoxon(u_s.loc[idx].values, b_s.loc[idx].values)
            stat_rows.append(dict(benchmark=tag, baseline=base, **st))

    df_stats = pd.DataFrame(stat_rows)
    df_stats.to_csv(OUT / "hbe_p4_stats_bootstrap_wilcoxon.csv", index=False)

    print("\n================ HBE SUMMARY ================", flush=True)
    print("\n--- P1A QRDR/Porin Few-Shot @100 ---")
    print(df_p1a.groupby(["species", "method"])[["ll", "ea", "vme", "phu", "auroc", "f1"]].mean().round(4).to_string())
    print("\n--- P1A E. coli CIP & NAL specifically ---")
    print(df_p1a[(df_p1a.species == "E_coli") & (df_p1a.thuoc.isin(["ciprofloxacin", "nalidixic acid"]))].groupby(["thuoc", "method"])[["ll", "ea", "vme", "auroc"]].mean().round(4).to_string())
    print("\n--- P1B Temporal Shift QRDR/Porin ---")
    print(df_p1b.groupby(["species", "method"])[["ll", "ea", "vme", "phu", "auroc"]].mean().round(4).to_string())
    print("\n--- P2 Abau6 CRAB (6 drugs, 30 pairs) ---")
    print(df_ab6.groupby("method")[["ll", "ea", "vme", "phu", "auroc", "f1"]].mean().round(4).to_string())
    print("\n--- P3 Paer6 3rd Order (6 drugs, 30 pairs) ---")
    print(df_pa6.groupby("method")[["ll", "ea", "vme", "phu", "auroc", "f1"]].mean().round(4).to_string())
    print("\n--- P4 Bootstrap & Wilcoxon Stats ---")
    print(df_stats.to_string(index=False))
    print(f"\nHOAN TAT hbe_chay.py trong {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
