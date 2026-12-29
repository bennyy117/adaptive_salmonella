"""Chay toan bo dot HBD (chot truoc tai results/mic_q1_fair_sensitivity_20270305/PREREGISTRATION_HBD.md):
  Phan 1: Doi chung ML hieu chuan cong bang (class_weight=None -> khong bop meo xac suat nguong cuc bien!)
          + GBDT_on_ESM2_HomGraph (tach bach Bieu dien ESM-2 vs Bo phan loai SelfTau)
          tren Salmonella 10 sv, E. coli / K. pneumoniae (n=50, 100), va A. baumannii (n=0, 100).
  Phan 2: Phan tich do nhay sieu tham so (SelfCoreDecouple 5 diem, SelfTau 6 diem, w_prog_ess 5 diem).
"""
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.metrics import f1_score, roc_auc_score
from sklearn.neural_network import MLPClassifier

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))

import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import chay_ho as O                                      # noqa: E402
import hag_chay as HC                                    # noqa: E402
import hal_dem as HD                                     # noqa: E402
import hau_cross_attn as HCA                             # noqa: E402
import hav_models as HM                                  # noqa: E402
import haw_conformal as HWC                              # noqa: E402
import haz_chay as HAZ_RUN                               # noqa: E402
import hba_chay as HBA_RUN                               # noqa: E402
import hbb_chay as HBB_RUN                               # noqa: E402
import hbc_chay as HBC_RUN                               # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"
HBC = ROOT / "results/mic_q1_reviewer_proof_20270304"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
OUT = ROOT / "results/mic_q1_fair_sensitivity_20270305"
OUT.mkdir(parents=True, exist_ok=True)


def fit_predict_ml_fair(kind_ml: str, X_tr: np.ndarray, j_tr: np.ndarray, k_tr: np.ndarray,
                        K_lv: int, X_te: np.ndarray, seed: int = 0):
    """Doi chung ML hieu chuan CONG BANG: class_weight=None de khong bop meo xac suat nguong cuc bien!"""
    n_th = K_lv - 1
    N_te = len(X_te)
    S_raw = np.zeros((N_te, n_th), dtype=np.float64)

    for m in range(n_th):
        known = (k_tr == 0) | ((k_tr == 1) & (j_tr <= m)) | ((k_tr == 2) & (j_tr >= m))
        if not known.any():
            S_raw[:, m] = (m + 1.0) / K_lv
            continue
        yk = np.where(k_tr[known] == 2, 1, np.where(k_tr[known] == 1, 0, (j_tr[known] > m).astype(int)))
        u_cls = np.unique(yk)
        if len(u_cls) < 2:
            p_gt = 0.99 if u_cls[0] == 1 else 0.01
            S_raw[:, m] = 1.0 - p_gt
            continue
        Xk = X_tr[known]
        if kind_ml == "GBDT":
            msl = max(2, min(8, len(yk) // 6))
            clf = HistGradientBoostingClassifier(
                max_iter=80, max_depth=5, learning_rate=0.08,
                min_samples_leaf=msl, l2_regularization=1.0,
                random_state=seed + m,
            )
        elif kind_ml == "RF":
            clf = RandomForestClassifier(
                n_estimators=100, min_samples_leaf=2, n_jobs=1, random_state=seed + m,
            )
        elif kind_ml == "MLP":
            clf = MLPClassifier(hidden_layer_sizes=(64, 32), alpha=1.0, max_iter=150, random_state=seed + m)
        else:
            raise ValueError(kind_ml)
        clf.fit(Xk, yk)
        S_raw[:, m] = np.clip(1.0 - clf.predict_proba(X_te)[:, 1], 1e-5, 1.0 - 1e-5)

    S = np.maximum.accumulate(S_raw, axis=1)
    P = np.empty((N_te, K_lv), dtype=np.float64)
    P[:, 0] = S[:, 0]
    for m in range(1, n_th):
        P[:, m] = S[:, m] - S[:, m - 1]
    P[:, n_th] = 1.0 - S[:, n_th - 1]
    P = np.maximum(P, 1e-5)
    P /= P.sum(axis=1, keepdims=True)
    eta = P @ np.arange(K_lv, dtype=np.float64)
    assert np.all(np.isfinite(P)) and np.all(P >= 1e-6) and np.allclose(P.sum(axis=1), 1.0, atol=1e-6)
    return eta, P


def eval_fair_ml_fewshot(kind_ml, X_ad, X_te, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                         muc, log2_S, log2_R, fb_d1, fb_d2, fb_eta, fb_P, seed=0):
    K_lv = len(muc)
    def _fp(tri, vai):
        return fit_predict_ml_fair(kind_ml, X_ad[tri], j_ad[tri], k_ad[tri], K_lv, X_ad[vai], seed=seed + len(tri))
    d1, d2, et_hc, P_hc = HBA_RUN.oof_conformal_bundle_safe(
        j_ad, k_ad, K_lv, _fp, fb_d1, fb_d2, fb_eta, fb_P, seed=seed + 17)
    et_te, P_te = fit_predict_ml_fair(kind_ml, X_ad, j_ad, k_ad, K_lv, X_te, seed=seed + 41)
    ev = HAZ_RUN.eval_with_bundle(P_te, et_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, et_hc, P_hc, "w_unweighted")
    auroc, f1, _ = HBC_RUN.compute_sr_metrics(P_te, muc, log2_R, kh_te)
    ev["auroc"] = auroc; ev["f1"] = f1
    return ev


def run_adaptive_custom_lam(X_ad, X_te, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                            muc, log2_S, fo_sal, tr_sal_set, E_mat, is_core,
                            lam_delta: float, rho_list=(0.15,), seed: int = 0):
    """Chay AdaptiveTransfer voi SelfTau tuy bien lam_delta, tra ve ket qua cho nhieu muc rho_min."""
    K_lv = len(muc)
    n_th = K_lv - 1
    if lam_delta <= 0.0:
        tp_pr, ltv = None, None
    else:
        tp_pr = np.r_[0.0, np.full(max(n_th - 1, 0), HBA_RUN.R_BAR_UNIT)]
        ltv = np.r_[0.05, np.full(max(n_th - 1, 0), float(lam_delta))]

    A_sal_d, _, _ = HAZ_RUN.decouple_homology_operator(fo_sal["A"], fo_sal["tr_i"], is_core, False, fo_sal["inv_d"])
    X_ad_s = HM.apply_homology_max_pool(X_ad, A_sal_d, fo_sal["inv_d"])
    X_te_s = HM.apply_homology_max_pool(X_te, A_sal_d, fo_sal["inv_d"])
    new_i = np.array([i for i in np.flatnonzero(X_ad.sum(axis=0) > 0) if i not in tr_sal_set], dtype=int)
    if len(new_i):
        A_n, inv_n, _ = HAZ_RUN.fit_decoupled_homology_esm2(E_mat, new_i, is_core, tau_hom=0.85)
        X_ad_ft = np.hstack([X_ad_s, HM.apply_homology_max_pool(X_ad, A_n, inv_n)])
        X_te_ft = np.hstack([X_te_s, HM.apply_homology_max_pool(X_te, A_n, inv_n)])
    else:
        X_ad_ft, X_te_ft = X_ad_s, X_te_s
    n_sc = X_ad_s.shape[1]

    def _fp(tri, vai):
        bf, tf, _, _ = HBA_RUN.select_and_fit_adaptive_tau(
            X_ad_ft[tri], j_ad[tri], k_ad[tri], kh_ad[tri], K_lv,
            n_sc, fo_sal["beta"], tp_prior=tp_pr, lam_tau_vec=ltv, seed=seed + len(tri))
        et = X_ad_ft[vai] @ bf
        return et, HCA.predict_probs_from_eta(et, tf, K_lv)

    d1, d2, eth, Ph = HBA_RUN.oof_conformal_bundle_safe(
        j_ad, k_ad, K_lv, _fp, fo_sal["diem1"], fo_sal["diem2"], fo_sal["eta_hc"], fo_sal["P_hc"], seed=seed + 31)
    bf, tf, _, _ = HBA_RUN.select_and_fit_adaptive_tau(
        X_ad_ft, j_ad, k_ad, kh_ad, K_lv, n_sc, fo_sal["beta"], tp_prior=tp_pr, lam_tau_vec=ltv, seed=seed + 97)
    et_te = X_te_ft @ bf
    P_te = HCA.predict_probs_from_eta(et_te, tf, K_lv)

    out = {"unw": HAZ_RUN.eval_with_bundle(P_te, et_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, eth, Ph, "w_unweighted")}
    for rm in rho_list:
        out[rm] = HAZ_RUN.eval_with_bundle(P_te, et_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, eth, Ph, "w_prog_ess", rho_min=rm)
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()

    # === NAP DU LIEU 4 CHI (492 PROTEINS) ===
    lab, _ = HC.huan_luyen(None)
    lab["genome_id"] = lab.genome_id.astype(str)
    sal_gids = sorted(lab.genome_id.unique())
    sp_sal = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype={"genome_id": str})
    sal_meta = pd.read_csv(HAU / "ndaro_179_meta.csv")

    M_sal_ext = HD.gan_nhan(HD.du_lieu_test())
    M_sal_ext["genome_id"] = M_sal_ext.genome_id.astype(str)
    M_sal_moi = M_sal_ext[M_sal_ext.tap == "moi"].copy()

    M_raw = pd.read_csv(HAX / "hax_mic_sach.csv", dtype={"genome_id": str})
    M_cg = M_raw[M_raw.laboratory_typing_method.fillna("") != "Disk diffusion"].copy().reset_index(drop=True)
    sp_cg = pd.read_csv(HAX / "hax_sp_gene_ndaro.csv", dtype={"genome_id": str})
    hax_meta = pd.read_csv(HAX / "hax_new_proteins_meta.csv")

    M_ab = pd.read_csv(HBC / "hbc_abau_mic_sach.csv", dtype={"genome_id": str})
    sp_ab = pd.read_csv(HBC / "hbc_abau_sp_gene_ndaro.csv", dtype={"genome_id": str})
    ab_meta = pd.read_csv(HBC / "hbc_abau_new_proteins_meta.csv")

    sal_accs = sal_meta.source_id.tolist()
    all_492_accs = sal_accs + hax_meta.source_id.tolist() + ab_meta.source_id.tolist()
    E150_492 = np.vstack([
        np.load(HAW / "esm2_150m_mean_real.npy"),
        np.load(HAX / "hax_new_esm2_150m_real.npy"),
        np.load(HBC / "hbc_abau_new_esm2_150m_real.npy"),
    ])
    gids_all = sorted(set(sal_gids) | set(M_sal_moi.genome_id.unique()) | set(M_cg.genome_id.unique()) | set(M_ab.genome_id.unique()))
    X492_df = HBC_RUN.build_492_protein_matrix(sp_sal, sp_cg, sp_ab, gids_all, all_492_accs)
    drugs = list(HD.BAY)

    sal_notau, drug_grids, coh_by_drug = HBB_RUN.fit_sal_cohort_models(lab, X492_df, E150_492, drugs, use_selftau=False)
    sal_selftau, _, _ = HBB_RUN.fit_sal_cohort_models(lab, X492_df, E150_492, drugs, use_selftau=True)

    # =========================================================================
    # PHAN 1A: FAIR UNWEIGHTED ML + GBDT_on_ESM2_HomGraph ON SALMONELLA 10 SV
    # =========================================================================
    print("\n=== PHAN 1A: Fair ML Baselines + GBDT_on_ESM2_HomGraph (Salmonella 10 sv) ===", flush=True)
    ic_sal10 = HAZ_RUN.compute_self_core_mask(E150_492, X492_df.loc[sorted(M_sal_moi.genome_id.unique())].values, 0.97, 0.80)
    sal_rows, sal_auc_rows = [], []
    sal_gbdt_gen_bundle = None

    for ab in drugs:
        t0 = time.time()
        g, muc, j_all, kind_all, khang_all = coh_by_drug[ab]
        K_lv = len(muc); log2_S = float(np.log2(H.CLSI[ab][0])); log2_R = float(np.log2(H.CLSI[ab][1]))
        Xtr_492 = X492_df.loc[g.genome_id].values
        Xtr_179 = X492_df.loc[g.genome_id, sal_accs].values
        sub_ab = M_sal_moi[M_sal_moi.antibiotic == ab].copy().reset_index(drop=True)
        Xte_492 = X492_df.loc[sub_ab.genome_id.values].values
        Xte_179 = X492_df.loc[sub_ab.genome_id.values, sal_accs].values
        sv_all = g.serovar.values; cx = kind_all == 0

        G_tr_km, G_te_km = HBC_RUN.build_kmer3_genome_features(HAU / "ndaro_179_proteins.fasta", sal_accs, Xtr_179, Xte_179, n_comp=48)
        fo_u = sal_selftau[ab]
        A_dec, _, _ = HAZ_RUN.decouple_homology_operator(fo_u["A"], fo_u["tr_i"], ic_sal10, False, fo_u["inv_d"])
        Xtr_hom = HM.apply_homology_max_pool(Xtr_492, fo_u["A"], fo_u["inv_d"])
        Xte_hom = HM.apply_homology_max_pool(Xte_492, A_dec, fo_u["inv_d"])
        et_u = Xte_hom @ fo_u["beta"]; P_u = HCA.predict_probs_from_eta(et_u, fo_u["tp"], K_lv)

        bundles = {"UniMIC_ZeroShot_SelfTau": (et_u, P_u, fo_u["diem1"], fo_u["diem2"], fo_u["eta_hc"], fo_u["P_hc"])}
        for ml_nm, kind_ml, Xm_tr, Xm_te, is_hom in [
            ("GBDT_Fair", "GBDT", Xtr_179, Xte_179, False),
            ("RF_Fair", "RF", Xtr_179, Xte_179, False),
            ("MLP_Fair", "MLP", Xtr_179, Xte_179, False),
            ("GBDT_Kmer3_Fair", "GBDT", G_tr_km, G_te_km, False),
            ("GBDT_on_ESM2_HomGraph", "GBDT", Xtr_hom, Xte_hom, True),
        ]:
            d1_l, d2_l, et_l, P_l = [], [], [], []
            for d_sv in sorted(set(sv_all)):
                ihc = np.flatnonzero((sv_all == d_sv) & cx)
                ipt = np.flatnonzero(sv_all != d_sv)
                if len(ihc) < 10 or len(ipt) < 80:
                    continue
                if is_hom:
                    ti_s = np.flatnonzero(Xtr_492[ipt].sum(axis=0) > 0)
                    As, invs, _ = HM.fit_homology_operator_esm2(E150_492, ti_s, tau=0.85)
                    X_f_tr = HM.apply_homology_max_pool(Xtr_492[ipt], As, invs)
                    X_f_va = HM.apply_homology_max_pool(Xtr_492[ihc], As, invs)
                else:
                    X_f_tr, X_f_va = Xm_tr[ipt], Xm_tr[ihc]
                et_v, P_v = fit_predict_ml_fair(kind_ml, X_f_tr, j_all[ipt], kind_all[ipt], K_lv, X_f_va, seed=42)
                d1_l.append(O.khoi_duoi(P_v, j_all[ihc]))
                d2_l.append(1.0 - I.khoi_quan_sat(P_v, j_all[ihc], kind_all[ihc]))
                et_l.append(et_v); P_l.append(P_v)
            et_te, P_te = fit_predict_ml_fair(kind_ml, Xm_tr, j_all, kind_all, K_lv, Xm_te, seed=99)
            bundles[ml_nm] = (et_te, P_te, np.concatenate(d1_l), np.concatenate(d2_l), np.concatenate(et_l), np.vstack(P_l))
            if ab == "gentamicin" and ml_nm == "GBDT_Fair":
                sal_gbdt_gen_bundle = (Xm_tr, j_all, kind_all, K_lv, np.concatenate(d1_l), np.concatenate(d2_l), np.concatenate(et_l), np.vstack(P_l))

        k_te_a = sub_ab.kind.values.astype(int)
        j_te_a = np.clip(np.searchsorted(muc, sub_ab.t.values, side="left"), 0, K_lv - 1)
        j_te_a = np.where(k_te_a == 2, np.minimum(j_te_a, K_lv - 2), j_te_a)
        kh_te_a = sub_ab.khang.values.astype(int)

        for arm_nm, (et_all, P_all, d1, d2, eth, Ph) in bundles.items():
            auc_d, f1_d, _ = HBC_RUN.compute_sr_metrics(P_all, muc, log2_R, kh_te_a)
            sal_auc_rows.append(dict(arm=arm_nm, thuoc=ab, auroc=auc_d, f1=f1_d))
            for grp, gdf in sub_ab.groupby("nhom"):
                ii = gdf.index.values
                ev = HWC.eval_scheme_batch(
                    P_all[ii], et_all[ii], muc, log2_S, j_te_a[ii], k_te_a[ii], kh_te_a[ii],
                    np.zeros(len(ii), dtype=int), d1, d2, np.zeros((len(d1), 1)), np.zeros((len(ii), 1)),
                    Ph, eth, scheme="w_prog_ess", rho_min=0.15, alpha=0.10,
                )
                sal_rows.append(dict(
                    thuoc=ab, nhom=grp, arm=arm_nm, n=len(ii), n_R=int(kh_te_a[ii].sum()), n_cx=ev["n_cx"],
                    ll=ev["ll"], ea=ev["ea"], n_chac=ev["n_chac"], n_sot=ev["n_sot"],
                    phu_mean=ev["phu_mean"], rong_mean=ev["rong_mean"],
                ))
        print(f"  [P1A Sal10 Fair] {ab:28s} ({time.time() - t0:.1f}s)", flush=True)
    pd.DataFrame(sal_rows).to_csv(OUT / "hbd_p1a_sal10_fair_cells.csv", index=False)
    pd.DataFrame(sal_auc_rows).to_csv(OUT / "hbd_p1a_sal10_fair_auc.csv", index=False)

    # =========================================================================
    # PHAN 1B: FAIR ML + GBDT_on_ESM2_HomGraph ON E. COLI & K. PNEUMONIAE (n=50, 100)
    # =========================================================================
    print("\n=== PHAN 1B: Fair ML + GBDT_on_ESM2_HomGraph (E. coli & K. pneumo, n=50, 100) ===", flush=True)
    eval_tasks = [
        ("E_coli", ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol",
                    "ciprofloxacin", "gentamicin", "nalidixic acid"]),
        ("K_pneumoniae", ["amoxicillin/clavulanic acid", "cefoxitin", "ciprofloxacin", "gentamicin"]),
    ]
    seeds = [0, 1, 2, 3, 4]
    p1b_rows = []
    for sp_nm, sp_drugs in eval_tasks:
        sp_df = M_cg[M_cg.species_tag == sp_nm].copy()
        for ab in sp_drugs:
            t0 = time.time()
            sub = sp_df[sp_df.antibiotic == ab].reset_index(drop=True)
            muc = drug_grids[ab]; K_lv = len(muc)
            log2_S = float(np.log2(H.CLSI[ab][0])); log2_R = float(np.log2(H.CLSI[ab][1]))
            fo = sal_notau[ab]
            k_all = sub.kind.values.astype(int)
            j_all = np.clip(np.searchsorted(muc, sub.t.values, side="left"), 0, K_lv - 1)
            j_all = np.where(k_all == 2, np.minimum(j_all, K_lv - 2), j_all)
            kh_all = sub.khang.values.astype(int)
            X_all = X492_df.loc[sub.genome_id.values].values

            for sd in seeds:
                rng = np.random.default_rng(1000 + sd * 37 + len(ab))
                ip = np.flatnonzero(kh_all == 1); ineg = np.flatnonzero(kh_all == 0)
                rng.shuffle(ip); rng.shuffle(ineg)
                pool_idx = np.concatenate([ip[:len(ip)//2], ineg[:len(ineg)//2]])
                test_idx = np.concatenate([ip[len(ip)//2:], ineg[len(ineg)//2:]])
                rng.shuffle(pool_idx)
                X_pool, X_te = X_all[pool_idx], X_all[test_idx]
                j_te, k_te, kh_te = j_all[test_idx], k_all[test_idx], kh_all[test_idx]
                ic_pool = HAZ_RUN.compute_self_core_mask(E150_492, X_pool, 0.97, 0.80)
                p_pos = [i for i in pool_idx if kh_all[i] == 1]; p_neg = [i for i in pool_idx if kh_all[i] == 0]

                for nb in [50, 100]:
                    n_pos = max(min(int(round(nb * len(p_pos) / len(pool_idx))), len(p_pos)), min(2, len(p_pos)))
                    n_neg = min(nb - n_pos, len(p_neg)); n_pos = min(nb - n_neg, len(p_pos))
                    ad_idx = np.array(p_pos[:n_pos] + p_neg[:n_neg], dtype=int)
                    X_ad = X_all[ad_idx]; j_ad, k_ad, kh_ad = j_all[ad_idx], k_all[ad_idx], kh_all[ad_idx]
                    act_cols = np.flatnonzero(X_ad.sum(axis=0) > 0)
                    X_ad_r, X_te_r = X_ad[:, act_cols], X_te[:, act_cols]

                    A_sc, inv_sc, _ = HAZ_RUN.fit_decoupled_homology_esm2(E150_492, act_cols, ic_pool, tau_hom=0.85)
                    X_ad_h = HM.apply_homology_max_pool(X_ad, A_sc, inv_sc)
                    X_te_h = HM.apply_homology_max_pool(X_te, A_sc, inv_sc)

                    for m_nm, k_ml, Xa, Xt in [
                        ("GBDT_Fair", "GBDT", X_ad_r, X_te_r),
                        ("RF_Fair", "RF", X_ad_r, X_te_r),
                        ("MLP_Fair", "MLP", X_ad_r, X_te_r),
                        ("GBDT_on_ESM2_HomGraph", "GBDT", X_ad_h, X_te_h),
                    ]:
                        ev = eval_fair_ml_fewshot(k_ml, Xa, Xt, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                                                  muc, log2_S, log2_R, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"],
                                                  seed=sd * 100 + nb)
                        p1b_rows.append(dict(
                            species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method=m_nm,
                            n_test=len(test_idx), n_R=ev["n_R"], ll=ev["ll"], ea=ev["ea"],
                            vme=ev["n_sot"] / max(ev["n_R"], 1), phu=ev["phu"], rong=ev["rong"],
                            auroc=ev["auroc"], f1=ev["f1"],
                        ))
            print(f"  [P1B Fair] {sp_nm:12s} | {ab:28s} ({time.time() - t0:.1f}s)", flush=True)
    pd.DataFrame(p1b_rows).to_csv(OUT / "hbd_p1b_cg_fair_ml.csv", index=False)

    # =========================================================================
    # PHAN 1C: FAIR ML ON A. BAUMANNII (ZERO-SHOT GEN + FEW-SHOT n=100 GEN+CIP)
    # =========================================================================
    print("\n=== PHAN 1C: Fair ML on Cross-Order A. baumannii (n=0 GEN, n=100 GEN+CIP) ===", flush=True)
    CLSI_AB = {"gentamicin": (4.0, 16.0), "ciprofloxacin": (1.0, 4.0)}
    AB_GRIDS = {"gentamicin": drug_grids["gentamicin"], "ciprofloxacin": np.array([-2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0])}

    # Zero-shot GEN
    sub_g = M_ab[M_ab.antibiotic == "gentamicin"].reset_index(drop=True)
    muc_g = AB_GRIDS["gentamicin"]; K_g = len(muc_g); ls_g, lr_g = np.log2(4.0), np.log2(16.0)
    k_g = sub_g.kind.values.astype(int); j_g = np.clip(np.searchsorted(muc_g, sub_g.t.values, side="left"), 0, K_g - 1); j_g = np.where(k_g == 2, np.minimum(j_g, K_g - 2), j_g); kh_g = sub_g.khang.values.astype(int)
    X_ab_g179 = X492_df.loc[sub_g.genome_id.values, sal_accs].values
    Xm_tr_g, j_mg, k_mg, K_mg, d1_mg, d2_mg, et_mg, P_mg = sal_gbdt_gen_bundle
    et_gb, P_gb = fit_predict_ml_fair("GBDT", Xm_tr_g, j_mg, k_mg, K_mg, X_ab_g179, seed=99)
    ev_gb = HAZ_RUN.eval_with_bundle(P_gb, et_gb, muc_g, ls_g, j_g, k_g, kh_g, d1_mg, d2_mg, et_mg, P_mg, "w_prog_ess")
    auc_gb, f1_gb, _ = HBC_RUN.compute_sr_metrics(P_gb, muc_g, lr_g, kh_g)
    pd.DataFrame([dict(method="GBDT_Fair", ll=ev_gb["ll"], ea=ev_gb["ea"], vme=ev_gb["n_sot"]/max(ev_gb["n_R"],1),
                       phu=ev_gb["phu"], auroc=auc_gb, f1=f1_gb)]).to_csv(OUT / "hbd_p1c_abau_zs_fair.csv", index=False)

    # Few-shot @100 GEN + CIP
    ab_fair_rows = []
    for ab in ["gentamicin", "ciprofloxacin"]:
        sub = M_ab[M_ab.antibiotic == ab].reset_index(drop=True)
        muc = AB_GRIDS[ab]; K_lv = len(muc)
        log2_S, log2_R = float(np.log2(CLSI_AB[ab][0])), float(np.log2(CLSI_AB[ab][1]))
        fo = sal_notau[ab]
        k_all = sub.kind.values.astype(int); j_all = np.clip(np.searchsorted(muc, sub.t.values, side="left"), 0, K_lv - 1); j_all = np.where(k_all == 2, np.minimum(j_all, K_lv - 2), j_all); kh_all = sub.khang.values.astype(int)
        X_all = X492_df.loc[sub.genome_id.values].values
        fb_d1, fb_d2, fb_et, fb_P = fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"]
        if fb_P.shape[1] != K_lv:
            fb_P = np.full((len(fb_d1), K_lv), 1.0 / K_lv)

        for sd in seeds:
            rng = np.random.default_rng(9000 + sd * 41 + len(ab))
            ip = np.flatnonzero(kh_all == 1); ineg = np.flatnonzero(kh_all == 0)
            rng.shuffle(ip); rng.shuffle(ineg)
            pool_idx = np.concatenate([ip[:len(ip)//2], ineg[:len(ineg)//2]])
            test_idx = np.concatenate([ip[len(ip)//2:], ineg[len(ineg)//2:]])
            rng.shuffle(pool_idx)
            X_pool, X_te = X_all[pool_idx], X_all[test_idx]
            j_te, k_te, kh_te = j_all[test_idx], k_all[test_idx], kh_all[test_idx]
            ic_pool = HAZ_RUN.compute_self_core_mask(E150_492, X_pool, 0.97, 0.80)
            p_pos = [i for i in pool_idx if kh_all[i] == 1]; p_neg = [i for i in pool_idx if kh_all[i] == 0]
            nb = 100
            n_pos = max(min(int(round(nb * len(p_pos) / len(pool_idx))), len(p_pos)), min(2, len(p_pos)))
            n_neg = min(nb - n_pos, len(p_neg)); n_pos = min(nb - n_neg, len(p_pos))
            ad_idx = np.array(p_pos[:n_pos] + p_neg[:n_neg], dtype=int)
            X_ad = X_all[ad_idx]; j_ad, k_ad, kh_ad = j_all[ad_idx], k_all[ad_idx], kh_all[ad_idx]
            act_cols = np.flatnonzero(X_ad.sum(axis=0) > 0)
            A_sc, inv_sc, _ = HAZ_RUN.fit_decoupled_homology_esm2(E150_492, act_cols, ic_pool, tau_hom=0.85)
            for m_nm, k_ml, Xa, Xt in [
                ("GBDT_Fair", "GBDT", X_ad[:, act_cols], X_te[:, act_cols]),
                ("RF_Fair", "RF", X_ad[:, act_cols], X_te[:, act_cols]),
                ("GBDT_on_ESM2_HomGraph", "GBDT", HM.apply_homology_max_pool(X_ad, A_sc, inv_sc), HM.apply_homology_max_pool(X_te, A_sc, inv_sc)),
            ]:
                ev = eval_fair_ml_fewshot(k_ml, Xa, Xt, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                                          muc, log2_S, log2_R, fb_d1, fb_d2, fb_et, fb_P, seed=sd * 100 + nb)
                ab_fair_rows.append(dict(
                    thuoc=ab, seed=sd, n_lab=nb, method=m_nm, n_R=ev["n_R"],
                    ll=ev["ll"], ea=ev["ea"], vme=ev["n_sot"]/max(ev["n_R"], 1), phu=ev["phu"], auroc=ev["auroc"],
                ))
    pd.DataFrame(ab_fair_rows).to_csv(OUT / "hbd_p1c_abau_fs100_fair.csv", index=False)

    # =========================================================================
    # PHAN 2A: HYPERPARAMETER SENSITIVITY — SelfCoreDecouple (5 GRID POINTS)
    # =========================================================================
    print("\n=== PHAN 2A: Sensitivity — SelfCoreDecouple (tau_tight, p_core) ===", flush=True)
    core_grid = [(0.95, 0.80), (0.97, 0.70), (0.97, 0.80), (0.97, 0.90), (0.98, 0.80)]
    s_core_rows = []
    sal_gids_10 = sorted(M_sal_moi.genome_id.unique())
    ec_df = M_cg[M_cg.species_tag == "E_coli"]
    ec_gids = sorted(ec_df.genome_id.unique())

    for tt, pc in core_grid:
        ic_s = HAZ_RUN.compute_self_core_mask(E150_492, X492_df.loc[sal_gids_10].values, tt, pc)
        ic_e = HAZ_RUN.compute_self_core_mask(E150_492, X492_df.loc[ec_gids].values, tt, pc)

        # Evaluate Salmonella 10 sv (all 7 drugs)
        sal_sot, sal_n, sal_nR, sal_covs = 0, 0, 0, []
        for ab in drugs:
            fo = sal_selftau[ab]; muc = drug_grids[ab]; K_lv = len(muc); ls = float(np.log2(H.CLSI[ab][0]))
            A_d, _, _ = HAZ_RUN.decouple_homology_operator(fo["A"], fo["tr_i"], ic_s, False, fo["inv_d"])
            sub_ab = M_sal_moi[M_sal_moi.antibiotic == ab]
            for _, gdf in sub_ab.groupby("nhom"):
                k_t = gdf.kind.values.astype(int); j_t = np.clip(np.searchsorted(muc, gdf.t.values, side="left"), 0, K_lv - 1); j_t = np.where(k_t == 2, np.minimum(j_t, K_lv - 2), j_t); kh_t = gdf.khang.values.astype(int)
                et = HM.apply_homology_max_pool(X492_df.loc[gdf.genome_id.values].values, A_d, fo["inv_d"]) @ fo["beta"]
                Pt = HCA.predict_probs_from_eta(et, fo["tp"], K_lv)
                ev = HAZ_RUN.eval_with_bundle(Pt, et, muc, ls, j_t, k_t, kh_t, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"], "w_prog_ess")
                sal_sot += ev["n_sot"]; sal_n += len(gdf); sal_nR += ev["n_R"]
                if ev["n_cx"] >= 20:
                    sal_covs.append(ev["phu"])

        # Evaluate E. coli zero-shot (7 drugs)
        ec_lls, ec_covs = [], []
        fox_chac, aug_chac = np.nan, np.nan
        for ab in drugs:
            sub_ab = ec_df[ec_df.antibiotic == ab]
            if len(sub_ab) == 0:
                continue
            fo = sal_selftau[ab]; muc = drug_grids[ab]; K_lv = len(muc); ls = float(np.log2(H.CLSI[ab][0]))
            A_d, _, _ = HAZ_RUN.decouple_homology_operator(fo["A"], fo["tr_i"], ic_e, False, fo["inv_d"])
            k_t = sub_ab.kind.values.astype(int); j_t = np.clip(np.searchsorted(muc, sub_ab.t.values, side="left"), 0, K_lv - 1); j_t = np.where(k_t == 2, np.minimum(j_t, K_lv - 2), j_t); kh_t = sub_ab.khang.values.astype(int)
            et = HM.apply_homology_max_pool(X492_df.loc[sub_ab.genome_id.values].values, A_d, fo["inv_d"]) @ fo["beta"]
            Pt = HCA.predict_probs_from_eta(et, fo["tp"], K_lv)
            ev = HAZ_RUN.eval_with_bundle(Pt, et, muc, ls, j_t, k_t, kh_t, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"], "w_prog_ess")
            ec_lls.append(ev["ll"])
            if ev["n_cx"] >= 20:
                ec_covs.append(ev["phu"])
            if ab == "cefoxitin":
                fox_chac = ev["chac"]
            if ab == "amoxicillin/clavulanic acid":
                aug_chac = ev["chac"]

        s_core_rows.append(dict(
            tau_tight=tt, p_core=pc, n_core_sal=int(ic_s.sum()), n_core_ec=int(ic_e.sum()),
            sal10_sot=sal_sot, sal10_cov62=float(np.mean(sal_covs)),
            ec_fox_chac=float(fox_chac), ec_aug_chac=float(aug_chac),
            ec_cov6=float(np.mean(ec_covs)), ec_ll=float(np.mean(ec_lls)),
        ))
        print(f"  SelfCore ({tt:.2f}, {pc:.2f}): Sal sot={sal_sot}, EC FOX={fox_chac:.3f}, AUG={aug_chac:.3f}, LL={np.mean(ec_lls):.3f}", flush=True)
    pd.DataFrame(s_core_rows).to_csv(OUT / "hbd_p2a_sens_selfcore.csv", index=False)

    # =========================================================================
    # PHAN 2B & 2C: SENSITIVITY — SelfTau (lam_delta) & w_prog_ess (rho_min)
    #               ON 4 CONTINENTS (5 SEEDS) + FEW-SHOT n=20 + SALMONELLA rho_min
    # =========================================================================
    print("\n=== PHAN 2B/2C: Sensitivity — SelfTau (lam_delta) & w_prog_ess (rho_min) ===", flush=True)
    lam_grid = [0.0, 0.5, 1.0, 2.0, 4.0, 8.0]
    rho_grid = [0.05, 0.10, 0.15, 0.25, 0.35]

    # Salmonella rho_min sensitivity (fast, ~3s!)
    sal_rho_rows = []
    for rm in rho_grid:
        sot_r, cov_r = 0, []
        for ab in drugs:
            fo = sal_selftau[ab]; muc = drug_grids[ab]; K_lv = len(muc); ls = float(np.log2(H.CLSI[ab][0]))
            A_d, _, _ = HAZ_RUN.decouple_homology_operator(fo["A"], fo["tr_i"], ic_sal10, False, fo["inv_d"])
            for _, gdf in M_sal_moi[M_sal_moi.antibiotic == ab].groupby("nhom"):
                k_t = gdf.kind.values.astype(int); j_t = np.clip(np.searchsorted(muc, gdf.t.values, side="left"), 0, K_lv - 1); j_t = np.where(k_t == 2, np.minimum(j_t, K_lv - 2), j_t); kh_t = gdf.khang.values.astype(int)
                et = HM.apply_homology_max_pool(X492_df.loc[gdf.genome_id.values].values, A_d, fo["inv_d"]) @ fo["beta"]
                Pt = HCA.predict_probs_from_eta(et, fo["tp"], K_lv)
                ev = HAZ_RUN.eval_with_bundle(Pt, et, muc, ls, j_t, k_t, kh_t, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"], "w_prog_ess", rho_min=rm)
                sot_r += ev["n_sot"]
                if ev["n_cx"] >= 20:
                    cov_r.append(ev["phu"])
        sal_rho_rows.append(dict(rho_min=rm, sal10_sot=sot_r, sal10_cov62=float(np.mean(cov_r))))
    pd.DataFrame(sal_rho_rows).to_csv(OUT / "hbd_p2c_sens_sal_rho.csv", index=False)

    # Cross-continent sensitivity over lam_delta (6 values) + rho_min (at default lam_delta=2.0)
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
    cc_sens_rows = []
    cc_rho_rows = []
    for sp_nm, dir_tag, src_reg, tgt_reg, sp_drugs in directions:
        t0 = time.time()
        sp_df = M_cg_reg[M_cg_reg.species_tag == sp_nm]
        ic_sp = HAZ_RUN.compute_self_core_mask(E150_492, X492_df.loc[sorted(sp_df.genome_id.unique())].values, 0.97, 0.80)
        for ab in sp_drugs:
            sub_s = sp_df[(sp_df.antibiotic == ab) & (sp_df.reg == src_reg)].reset_index(drop=True)
            sub_t = sp_df[(sp_df.antibiotic == ab) & (sp_df.reg == tgt_reg)].reset_index(drop=True)
            muc = drug_grids[ab]; K_lv = len(muc); ls = float(np.log2(H.CLSI[ab][0]))
            fo = sal_notau[ab]; tr_set = set(int(i) for i in fo["tr_i"])
            X_s = X492_df.loc[sub_s.genome_id.values].values; X_t = X492_df.loc[sub_t.genome_id.values].values
            k_s = sub_s.kind.values.astype(int); j_s = np.clip(np.searchsorted(muc, sub_s.t.values, side="left"), 0, K_lv - 1); j_s = np.where(k_s == 2, np.minimum(j_s, K_lv - 2), j_s); kh_s = sub_s.khang.values.astype(int)
            k_t = sub_t.kind.values.astype(int); j_t = np.clip(np.searchsorted(muc, sub_t.t.values, side="left"), 0, K_lv - 1); j_t = np.where(k_t == 2, np.minimum(j_t, K_lv - 2), j_t); kh_t = sub_t.khang.values.astype(int)
            nb = min(100, len(sub_s))

            for sd in seeds:
                rng = np.random.default_rng(7000 + sd * 53 + len(ab) + len(dir_tag))
                pp = np.flatnonzero(kh_s == 1); rng.shuffle(pp); pn = np.flatnonzero(kh_s == 0); rng.shuffle(pn)
                np_c = max(min(int(round(nb * len(pp) / len(sub_s))), len(pp)), min(2, len(pp)))
                nn_c = min(nb - np_c, len(pn)); np_c = min(nb - nn_c, len(pp))
                ai = np.concatenate([pp[:np_c], pn[:nn_c]])

                for ld in lam_grid:
                    r_list = rho_grid if ld == 2.0 else (0.15,)
                    res_d = run_adaptive_custom_lam(
                        X_s[ai], X_t, j_s[ai], k_s[ai], kh_s[ai], j_t, k_t, kh_t,
                        muc, ls, fo, tr_set, E150_492, ic_sp, ld, rho_list=r_list, seed=sd * 2000 + len(ab),
                    )
                    ev15 = res_d[0.15]
                    cc_sens_rows.append(dict(
                        species=sp_nm, direction=dir_tag, thuoc=ab, seed=sd, lam_delta=ld,
                        n_R=ev15["n_R"], ll=ev15["ll"], ea=ev15["ea"], n_sot=ev15["n_sot"], phu=ev15["phu"], rong=ev15["rong"],
                    ))
                    if ld == 2.0:
                        for rm in rho_grid:
                            evr = res_d[rm]
                            cc_rho_rows.append(dict(
                                species=sp_nm, direction=dir_tag, thuoc=ab, seed=sd, rho_min=rm,
                                n_R=evr["n_R"], n_sot=evr["n_sot"], phu=evr["phu"], rong=evr["rong"],
                            ))
        print(f"  [P2B CC Sens] {sp_nm:12s} | {dir_tag:10s} ({time.time() - t0:.1f}s)", flush=True)
    pd.DataFrame(cc_sens_rows).to_csv(OUT / "hbd_p2b_sens_cc_lam.csv", index=False)
    pd.DataFrame(cc_rho_rows).to_csv(OUT / "hbd_p2c_sens_cc_rho.csv", index=False)

    # Few-shot n=20 lam_delta sensitivity (E. coli 6 drugs + K. pneumoniae 4 drugs, 5 splits)
    fs20_rows = []
    for sp_nm, sp_drugs in eval_tasks:
        t0 = time.time()
        sp_df = M_cg[M_cg.species_tag == sp_nm].copy()
        for ab in sp_drugs:
            sub = sp_df[sp_df.antibiotic == ab].reset_index(drop=True)
            muc = drug_grids[ab]; K_lv = len(muc); ls = float(np.log2(H.CLSI[ab][0]))
            fo = sal_notau[ab]; tr_set = set(int(i) for i in fo["tr_i"])
            k_all = sub.kind.values.astype(int); j_all = np.clip(np.searchsorted(muc, sub.t.values, side="left"), 0, K_lv - 1); j_all = np.where(k_all == 2, np.minimum(j_all, K_lv - 2), j_all); kh_all = sub.khang.values.astype(int)
            X_all = X492_df.loc[sub.genome_id.values].values
            for sd in seeds:
                rng = np.random.default_rng(1000 + sd * 37 + len(ab))
                ip = np.flatnonzero(kh_all == 1); ineg = np.flatnonzero(kh_all == 0)
                rng.shuffle(ip); rng.shuffle(ineg)
                pool_idx = np.concatenate([ip[:len(ip)//2], ineg[:len(ineg)//2]])
                test_idx = np.concatenate([ip[len(ip)//2:], ineg[len(ineg)//2:]])
                rng.shuffle(pool_idx)
                X_pool, X_te = X_all[pool_idx], X_all[test_idx]
                j_te, k_te, kh_te = j_all[test_idx], k_all[test_idx], kh_all[test_idx]
                ic_pool = HAZ_RUN.compute_self_core_mask(E150_492, X_pool, 0.97, 0.80)
                p_pos = [i for i in pool_idx if kh_all[i] == 1]; p_neg = [i for i in pool_idx if kh_all[i] == 0]
                nb = 20
                n_pos = max(min(int(round(nb * len(p_pos) / len(pool_idx))), len(p_pos)), min(2, len(p_pos)))
                n_neg = min(nb - n_pos, len(p_neg)); n_pos = min(nb - n_neg, len(p_pos))
                ad_idx = np.array(p_pos[:n_pos] + p_neg[:n_neg], dtype=int)
                for ld in lam_grid:
                    res_d = run_adaptive_custom_lam(
                        X_all[ad_idx], X_te, j_all[ad_idx], k_all[ad_idx], kh_all[ad_idx],
                        j_te, k_te, kh_te, muc, ls, fo, tr_set, E150_492, ic_pool, ld,
                        rho_list=(0.15,), seed=sd * 1000 + nb,
                    )
                    evu = res_d["unw"]
                    fs20_rows.append(dict(
                        species=sp_nm, thuoc=ab, seed=sd, lam_delta=ld,
                        n_R=evu["n_R"], ll=evu["ll"], ea=evu["ea"], n_sot=evu["n_sot"], phu=evu["phu"],
                    ))
        print(f"  [P2B n=20 Sens] {sp_nm:12s} ({time.time() - t0:.1f}s)", flush=True)
    pd.DataFrame(fs20_rows).to_csv(OUT / "hbd_p2b_sens_fs20_lam.csv", index=False)

    (OUT / "hbd_meta_run.json").write_text(json.dumps(dict(elapsed_sec=round(time.time() - t_all, 1)), indent=2), encoding="utf-8")
    print(f"\nHOAN TAT hbd_chay.py trong {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
