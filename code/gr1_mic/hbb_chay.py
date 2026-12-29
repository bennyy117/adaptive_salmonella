"""Chay toan bo dot HBB (chot truoc tai results/mic_unimic_final_20270303/PREREGISTRATION_HBB.md):
  Phan 1: Dua SelfTau vao huan luyen goc Salmonella -> kiem dinh mu Salmonella 10 sv, E. coli, K. pneumo.
  Phan 2: AdaptiveTransfer_SelfTau (Unw + ProgESS) tren n_lab in {20, 50, 100, 200}
          + Scratch_ESM2_Decoupled_SelfTau tren n_lab in {100, 200} (dung 5 splits HAY/HAZ/HBA).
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
import haz_chay as HAZ_RUN                               # noqa: E402
import hba_chay as HBA_RUN                               # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"
HBA = ROOT / "results/mic_tauprior_panel_20270302"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
HAL = ROOT / "results/mic_ghep_ngoai_20270222"
OUT = ROOT / "results/mic_unimic_final_20270303"
OUT.mkdir(parents=True, exist_ok=True)


def fit_sal_cohort_models(lab, X362_df, E150_r, drugs, use_selftau: bool = False):
    models, grids, coh = {}, {}, {}
    for ab in drugs:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        kind = HC.kieu(g.sign.values)
        muc = I.luoi(g.t.values, kind)
        khang = HH.nhan_khang(g.t.values, kind, H.CLSI[ab][1], "kiem_duyet").astype(int)
        j = np.searchsorted(muc, g.t.values)
        grids[ab] = muc
        coh[ab] = (g, muc, j, kind, khang)
        K_lv = len(muc)
        Xtr_362 = X362_df.loc[g.genome_id].values
        sv_all = g.serovar.values
        tr_i = np.flatnonzero(Xtr_362.sum(axis=0) > 0)
        A_full, inv_full, _ = HM.fit_homology_operator_esm2(E150_r, tr_i, tau=0.85)
        tp_s, ltv_s = HBA_RUN.make_tau_prior("SelfTau" if use_selftau else "NoTau", K_lv)

        def _fit_one(Xm, jm, km, khm):
            if not use_selftau:
                return HAU_RUN.fit_linear_ordinal(Xm, jm, km, HAU_RUN.balanced_weights(khm), K_lv, lam=1.0)
            P_d = Xm.shape[1]
            return HBA_RUN.fit_ordinal_with_tau_prior(
                Xm, jm, km, HAU_RUN.balanced_weights(khm), K_lv,
                np.zeros(P_d), np.ones(P_d), tp_prior=tp_s, lam_tau_vec=ltv_s,
            )

        cx = kind == 0
        d1_l, d2_l, ihc_l = [], [], []
        for d_sv in sorted(set(sv_all)):
            ihc = np.flatnonzero((sv_all == d_sv) & cx)
            ipt = np.flatnonzero(sv_all != d_sv)
            if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                continue
            ti_sub = np.flatnonzero(Xtr_362[ipt].sum(axis=0) > 0)
            A_sub, inv_sub, _ = HM.fit_homology_operator_esm2(E150_r, ti_sub, tau=0.85)
            be, tp = _fit_one(HM.apply_homology_max_pool(Xtr_362[ipt], A_sub, inv_sub), j[ipt], kind[ipt], khang[ipt])
            P_hc = HCA.predict_probs_from_eta(HM.apply_homology_max_pool(Xtr_362[ihc], A_sub, inv_sub) @ be, tp, K_lv)
            d1_l.append(O.khoi_duoi(P_hc, j[ihc]))
            d2_l.append(1.0 - I.khoi_quan_sat(P_hc, j[ihc], kind[ihc]))
            ihc_l.append(ihc)
        Xtr_h = HM.apply_homology_max_pool(Xtr_362, A_full, inv_full)
        beta, tp = _fit_one(Xtr_h, j, kind, khang)
        ihc_all = np.concatenate(ihc_l)
        eta_hc = Xtr_h[ihc_all] @ beta
        P_hc = HCA.predict_probs_from_eta(eta_hc, tp, K_lv)
        models[ab] = dict(
            tr_i=tr_i, A=A_full, inv_d=inv_full, beta=beta, tp=tp,
            diem1=np.concatenate(d1_l), diem2=np.concatenate(d2_l),
            ihc_all=ihc_all, eta_hc=eta_hc, P_hc=P_hc,
        )
    return models, grids, coh


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()

    g0b = HBA_RUN.check_g0b_gradients_hba()
    print(f"[G0b HBB PASS] { {k: f'{v:.2e}' for k, v in g0b.items()} }", flush=True)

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

    sal_notau, drug_grids, coh_by_drug = fit_sal_cohort_models(lab, X362_df, E150_r, drugs, use_selftau=False)
    sal_selftau, _, _ = fit_sal_cohort_models(lab, X362_df, E150_r, drugs, use_selftau=True)

    # =========================================================================
    # PHAN 1: ZERO-SHOT UniMIC (SelfTau trong huan luyen Salmonella + SelfCoreDecouple + w_prog_ess)
    # =========================================================================
    print("\n=== PHAN 1: Zero-Shot UniMIC (SelfTau tren Salmonella + SelfCoreDecouple) ===", flush=True)
    target_gids_map = {
        "Salmonella_10": sorted(M_sal_moi.genome_id.unique()),
        "E_coli": sorted(M_cg[M_cg.species_tag == "E_coli"].genome_id.unique()),
        "K_pneumoniae": sorted(M_cg[M_cg.species_tag == "K_pneumoniae"].genome_id.unique()),
    }
    self_core_map = {
        sp: HAZ_RUN.compute_self_core_mask(E150_r, X362_df.loc[gids].values, 0.97, 0.80)
        for sp, gids in target_gids_map.items()
    }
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
            muc = drug_grids[ab]; K_lv = len(muc); log2_S = float(np.log2(H.CLSI[ab][0]))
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

                for tag, fo_dict in [("ZeroShot_SelfDecouple_NoTau", sal_notau),
                                     ("UniMIC_ZeroShot_SelfTau", sal_selftau)]:
                    fo = fo_dict[ab]
                    A_dec, _, _ = HAZ_RUN.decouple_homology_operator(fo["A"], fo["tr_i"], ic, False, fo["inv_d"])
                    eta_te = HM.apply_homology_max_pool(Xte_362, A_dec, fo["inv_d"]) @ fo["beta"]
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
    pd.DataFrame(p1_rows).to_csv(OUT / "hbb_p1_zeroshot.csv", index=False)
    print(f"  [P1] Done ({time.time() - t_all:.1f}s)", flush=True)

    # =========================================================================
    # PHAN 2: UniMIC (AdaptiveTransfer_SelfTau) + Scratch_ESM2_Decoupled_SelfTau
    #         tren TOAN BO n_lab in {20, 50, 100, 200} (dung 5 splits HAY/HAZ/HBA)
    # =========================================================================
    print("\n=== PHAN 2: UniMIC (AdaptiveTransfer_SelfTau) tren n_lab = 20, 50, 100, 200 ===", flush=True)
    eval_tasks = [
        ("E_coli", ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol",
                    "ciprofloxacin", "gentamicin", "nalidixic acid"]),
        ("K_pneumoniae", ["amoxicillin/clavulanic acid", "cefoxitin", "ciprofloxacin", "gentamicin"]),
    ]
    seeds = [0, 1, 2, 3, 4]
    p2_rows = []
    for sp_nm, sp_drugs in eval_tasks:
        sp_df = M_cg[M_cg.species_tag == sp_nm].copy()
        for ab in sp_drugs:
            t0 = time.time()
            sub = sp_df[sp_df.antibiotic == ab].reset_index(drop=True)
            muc = drug_grids[ab]; K_lv = len(muc); log2_S = float(np.log2(H.CLSI[ab][0]))
            # Note: use sal_notau["beta"] as Salmonella prior to stay 100% comparable with HAZ/HBA Part 2!
            fo = sal_notau[ab]; tr_set = set(int(i) for i in fo["tr_i"])
            kind_all = sub.kind.values.astype(int)
            j_all = np.clip(np.searchsorted(muc, sub.t.values, side="left"), 0, K_lv - 1)
            j_all = np.where(kind_all == 2, np.minimum(j_all, K_lv - 2), j_all)
            kh_all = sub.khang.values.astype(int)
            X_all_362 = X362_df.loc[sub.genome_id.values].values
            tp_self, ltv_self = HBA_RUN.make_tau_prior("SelfTau", K_lv)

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

                p_pos = [i for i in pool_idx if kh_all[i] == 1]
                p_neg = [i for i in pool_idx if kh_all[i] == 0]
                for nb in [20, 50, 100, 200]:
                    if nb > len(pool_idx):
                        continue
                    n_pos = max(min(int(round(nb * len(p_pos) / len(pool_idx))), len(p_pos)), min(2, len(p_pos)))
                    n_neg = min(nb - n_pos, len(p_neg)); n_pos = min(nb - n_neg, len(p_pos))
                    ad_idx = np.array(p_pos[:n_pos] + p_neg[:n_neg], dtype=int)
                    X_ad = X_all_362[ad_idx]; j_ad, k_ad, kh_ad = j_all[ad_idx], kind_all[ad_idx], kh_all[ad_idx]
                    w_ad = HAU_RUN.balanced_weights(kh_ad)

                    # 1. UniMIC: AdaptiveTransfer_SelfTau (Unw & ProgESS)
                    ev_u, ev_e, _, _ = HBA_RUN.run_adaptive_tau_block(
                        X_ad, X_te, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                        muc, log2_S, fo, tr_set, E150_r, ic_pool, "SelfTau", seed=sd * 1000 + nb,
                    )
                    for m_nm, ev_m in [("AdaptiveTransfer_SelfTau", ev_u), ("AdaptiveTransfer_SelfTau_ProgESS", ev_e)]:
                        p2_rows.append(dict(
                            species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method=m_nm,
                            n_test=len(test_idx), n_R=ev_m["n_R"], n_cx=ev_m["n_cx"],
                            ll=ev_m["ll"], ea=ev_m["ea"], chac=ev_m["chac"], n_sot=ev_m["n_sot"],
                            vme=ev_m["n_sot"] / max(ev_m["n_R"], 1), phu=ev_m["phu"], rong=ev_m["rong"],
                        ))

                    # 2. Scratch_ESM2_Decoupled_SelfTau for n=100, 200 (and n=20 seed=0 for G0a check!)
                    if nb in (100, 200) or (nb == 20 and sd == 0):
                        ad_tr_i = np.flatnonzero(X_ad.sum(axis=0) > 0)
                        A_sc, inv_sc, _ = HAZ_RUN.fit_decoupled_homology_esm2(E150_r, ad_tr_i, ic_pool, tau_hom=0.85)
                        X_ad_sc = HM.apply_homology_max_pool(X_ad, A_sc, inv_sc)
                        X_te_sc = HM.apply_homology_max_pool(X_te, A_sc, inv_sc)
                        bp_0 = np.zeros(X_ad_sc.shape[1]); lv_1 = np.ones(X_ad_sc.shape[1])

                        def _fp_sc(tri, vai):
                            be_f, tp_f = HBA_RUN.fit_ordinal_with_tau_prior(
                                X_ad_sc[tri], j_ad[tri], k_ad[tri], HAU_RUN.balanced_weights(kh_ad[tri]),
                                K_lv, bp_0, lv_1, tp_prior=tp_self, lam_tau_vec=ltv_self,
                            )
                            et = X_ad_sc[vai] @ be_f
                            return et, HCA.predict_probs_from_eta(et, tp_f, K_lv)

                        d1_s, d2_s, et_s, P_s = HBA_RUN.oof_conformal_bundle_safe(
                            j_ad, k_ad, K_lv, _fp_sc, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"], seed=sd + nb + 13)
                        be_sc, tp_sc = HBA_RUN.fit_ordinal_with_tau_prior(
                            X_ad_sc, j_ad, k_ad, w_ad, K_lv, bp_0, lv_1, tp_prior=tp_self, lam_tau_vec=ltv_self)
                        et_te_sc = X_te_sc @ be_sc
                        P_te_sc = HCA.predict_probs_from_eta(et_te_sc, tp_sc, K_lv)
                        ev_sc = HAZ_RUN.eval_with_bundle(P_te_sc, et_te_sc, muc, log2_S, j_te, k_te, kh_te,
                                                         d1_s, d2_s, et_s, P_s, "w_unweighted")
                        p2_rows.append(dict(
                            species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method="Scratch_ESM2_Decoupled_SelfTau",
                            n_test=len(test_idx), n_R=ev_sc["n_R"], n_cx=ev_sc["n_cx"],
                            ll=ev_sc["ll"], ea=ev_sc["ea"], chac=ev_sc["chac"], n_sot=ev_sc["n_sot"],
                            vme=ev_sc["n_sot"] / max(ev_sc["n_R"], 1), phu=ev_sc["phu"], rong=ev_sc["rong"],
                        ))
            print(f"  [P2 UniMIC] {sp_nm:12s} | {ab:28s} ({time.time() - t0:.1f}s)", flush=True)

    df_p2 = pd.DataFrame(p2_rows)
    # G0a check on n=20 seed=0 Scratch_SelfTau vs HBA
    hba_p23 = pd.read_csv(HBA / "hba_p23_fewshot_active.csv")
    chk = df_p2[(df_p2.n_lab == 20) & (df_p2.seed == 0) & (df_p2.method == "Scratch_ESM2_Decoupled_SelfTau")]
    ref = hba_p23[(hba_p23.n_lab == 20) & (hba_p23.seed == 0) & (hba_p23.method == "Scratch_ESM2_Decoupled_SelfTau")]
    mrg = chk.merge(ref, on=["species", "thuoc", "seed", "n_lab", "method"], suffixes=("_new", "_ref"))
    max_g0a = float((mrg.ll_new - mrg.ll_ref).abs().max())
    assert max_g0a < 1e-10, f"G0a diff too large: {max_g0a}"
    print(f"[G0a HBB PASS] Scratch_SelfTau@20 seed=0 max_abs_diff={max_g0a:.2e}", flush=True)

    # Save only clean rows (remove duplicate n=20 seed=0 Scratch_SelfTau already in HBA!)
    df_p2_clean = df_p2[~((df_p2.n_lab == 20) & (df_p2.method == "Scratch_ESM2_Decoupled_SelfTau"))].copy()
    df_p2_clean.to_csv(OUT / "hbb_p2_unimic_curves.csv", index=False)

    meta_out = dict(g0a_hba_diff=max_g0a, g0b=g0b, elapsed_sec=round(time.time() - t_all, 1))
    (OUT / "hbb_meta_run.json").write_text(json.dumps(meta_out, indent=2), encoding="utf-8")
    print(f"\nHOAN TAT hbb_chay.py trong {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
