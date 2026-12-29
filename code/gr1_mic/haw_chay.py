"""Chay toan bo dot HAW (chot truoc tai results/mic_prog_scale_20270226/PREREGISTRATION_HAW.md):
  Phan 1: Prognostic-Score & ESS-Floor Weighted Conformal (w_unweighted, w_raw, w_raw_ess, w_prog, w_prog_ess)
          tren HAT_A (30 ho), HAT_B (67 allele), ESM2_HomGraph_179 (35M), va ghep giao khong danh muc
          ESM2_HomGraph ∩ ESM2_ResCrossAttn!
  Phan 2: Dinh luat ty le ESM-2 (8M -> 35M -> 150M + ShufSeq) tren HomGraph_179 (tau=0.85 & tau_null)
          va Zero-Shot 48 protein moi (ESM2_Mean_ChemBERTa).
  Phan 3: Chuyen giao cheo ho nghiem ngat Leave-One-Family-Out (LOFO, 5 ho khang bi an hoan toan).
  Phan 4: Kiem toan da hat giong (seeds = {42, 7, 123}) cho do giau chu y tui xuc tac blaCMY-2.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))

import bo_du_doan_mic as BD                              # noqa: E402
import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import chay_ho as O                                      # noqa: E402
import hag_chay as HC                                    # noqa: E402
import hah_kha_thi as HH                                 # noqa: E402
import hal_allele as HA                                  # noqa: E402
import hal_dem as HD                                     # noqa: E402
import hat_chay as HAT_RUN                               # noqa: E402
import hau_chay as HAU_RUN                               # noqa: E402
import hau_cross_attn as HCA                             # noqa: E402
import hav_chay as HAV_RUN                               # noqa: E402
import hav_models as HM                                  # noqa: E402
import haw_conformal as HWC                              # noqa: E402
import mo_hinh_thu_tu as TT                              # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAV = ROOT / "results/mic_esm2_homgraph_20270225"
HAT = ROOT / "results/mic_dac_trung_mo_rong_20270223"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
HAL = ROOT / "results/mic_ghep_ngoai_20270222"
OUT = ROOT / "results/mic_prog_scale_20270226"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()

    # === CONG G0b: KIEM CHIA DOI ESS ===
    g0b = HWC.check_g0b_ess()
    print(f"[G0b ESS] PASS: err={g0b['err']:.2e} ratio_err={g0b['ratio_err']:.2e}", flush=True)

    # === NAP DU LIEU ===
    meta = pd.read_csv(HAU / "ndaro_179_meta.csv")
    seqs = HAU_RUN.read_fasta(HAU / "ndaro_179_proteins.fasta")
    smi_df = pd.read_csv(HAU / "drug_smiles.csv")
    sp = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype={"genome_id": str})
    p1a_df = pd.read_csv(HAG / "hag_dac_trung_P1a.csv", dtype={"genome_id": str}).set_index("genome_id")
    alB = pd.read_csv(HAL / "hal_allele_bo_gen_B.csv", dtype={"genome_id": str}).set_index("genome_id")

    accs = meta.source_id.tolist()
    seqs_list = [seqs[a] for a in accs]
    meta["causal_drugs"] = [sorted(HAU_RUN.prot_causal_drugs(r["product"], r["ky_hieu"])) for _, r in meta.iterrows()]

    E8_r = np.load(OUT / "esm2_8m_mean_real.npy")
    E8_s = np.load(OUT / "esm2_8m_mean_shuf.npy")
    E35_r = np.load(HAV / "esm2_mean_real.npy")
    E35_s = np.load(HAV / "esm2_mean_shuf.npy")
    E150_r = np.load(OUT / "esm2_150m_mean_real.npy")
    E150_s = np.load(OUT / "esm2_150m_mean_shuf.npy")
    esm_res_real = np.load(HAV / "esm2_res_real.npz")
    chem_mean_22 = np.load(HAV / "chemberta_mean.npy")
    chem_toks_22 = np.load(HAV / "chemberta_tok.npz")

    lab, _ = HC.huan_luyen(None)
    lab["genome_id"] = lab.genome_id.astype(str)
    tr_ids = sorted(lab[lab.antibiotic.isin(HD.BAY)].genome_id.unique())
    FA, FB, _, _, _ = HAT_RUN.dung_ma_tran(tr_ids)

    M_ext = HD.gan_nhan(HD.du_lieu_test())
    M_ext["genome_id"] = M_ext.genome_id.astype(str)
    M_moi = M_ext[M_ext.tap == "moi"].copy()
    M_dc = M_ext[M_ext.tap == "doi_chung"].copy()

    drugs = list(HD.BAY)
    serovars = sorted(lab.serovar.unique().tolist())
    all_gids = sorted(set(lab.genome_id) | set(M_ext.genome_id))
    X179_df = pd.DataFrame(HAU_RUN.build_genome_protein_matrix(sp, all_gids, accs), index=all_gids, columns=accs)

    tr_prots_99_idx = meta.index[meta.n_train_1677 >= 1].values
    tr_prots_99_accs = meta.iloc[tr_prots_99_idx].source_id.tolist()
    unseen_48 = meta[(meta.n_train_1677 == 0) & (meta.n_unseen10 > 0)].source_id.tolist()
    idx_unseen48 = [i for i, a in enumerate(accs) if a in set(unseen_48)]
    novel_fold_syms = {"armA", "catA1", "catA2", "gyrB"}
    unseen_hom_idx = [i for i in idx_unseen48 if str(meta.iloc[i].ky_hieu) not in novel_fold_syms]
    unseen_nov_idx = [i for i in idx_unseen48 if str(meta.iloc[i].ky_hieu) in novel_fold_syms]

    drug_grids, coh_by_drug = {}, {}
    for ab in drugs:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        kind = HC.kieu(g.sign.values)
        muc = I.luoi(g.t.values, kind)
        khang = HH.nhan_khang(g.t.values, kind, H.CLSI[ab][1], "kiem_duyet").astype(int)
        j = np.searchsorted(muc, g.t.values)
        drug_grids[ab] = muc
        coh_by_drug[ab] = (g, muc, j, kind, khang)

    # Helper: fit linear ordinal model with cross-lineage scores for any static matrix OR ESM2-HomGraph
    def fit_homgraph_cl(E_mat, E_shuf_for_null, tau, X_tr_179, j_tr, k_tr, kh_tr, sv_tr, K_lv, use_pca_raw=True):
        """Fit cross-lineage conformal scores + full model for ESM2_HomGraph (with tau fixed or 'auto_null')."""
        def _xform(Xtr_sub, Xev_list):
            tr_i = np.flatnonzero(Xtr_sub.sum(axis=0) > 0)
            t_use = HWC.auto_null_threshold(E_shuf_for_null, tr_i, q=0.995) if tau == "auto_null" else float(tau)
            A, inv_d, ne = HM.fit_homology_operator_esm2(E_mat, tr_i, tau=t_use)
            return HM.apply_homology_max_pool(Xtr_sub, A, inv_d), [
                HM.apply_homology_max_pool(Xe, A, inv_d) for Xe in Xev_list
            ], ne, t_use

        cx = k_tr == 0
        d1_l, d2_l, ihc_l = [], [], []
        for d_sv in sorted(set(sv_tr)):
            ihc = np.flatnonzero((sv_tr == d_sv) & cx)
            ipt = np.flatnonzero(sv_tr != d_sv)
            if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j_tr[ipt])) < 2:
                continue
            Xipt_h, [Xihc_h], _, _ = _xform(X_tr_179[ipt], [X_tr_179[ihc]])
            be, tp = HAU_RUN.fit_linear_ordinal(Xipt_h, j_tr[ipt], k_tr[ipt], HAU_RUN.balanced_weights(kh_tr[ipt]), K_lv, lam=1.0)
            P_hc = HCA.predict_probs_from_eta(Xihc_h @ be, tp, K_lv)
            d1_l.append(O.khoi_duoi(P_hc, j_tr[ihc]))
            d2_l.append(1.0 - I.khoi_quan_sat(P_hc, j_tr[ihc], k_tr[ihc]))
            ihc_l.append(ihc)
        diem1 = np.concatenate(d1_l)
        diem2 = np.concatenate(d2_l)
        ihc_all = np.concatenate(ihc_l)

        Xtr_h, _, n_edges, tau_used = _xform(X_tr_179, [])
        beta, tp = HAU_RUN.fit_linear_ordinal(Xtr_h, j_tr, k_tr, HAU_RUN.balanced_weights(kh_tr), K_lv, lam=1.0)
        eta_hc = Xtr_h[ihc_all] @ beta
        P_hc = HCA.predict_probs_from_eta(eta_hc, tp, K_lv)

        pca_params = None
        Xhc_pca = None
        if use_pca_raw:
            Z_pca, mu_p, Vk_p, sd_p = HAV_RUN.fit_pca_proj(Xtr_h, Xtr_h, n_comp=16)
            Xhc_pca = Z_pca[ihc_all]
            pca_params = (mu_p, Vk_p, sd_p)
        return dict(beta=beta, tp=tp, diem1=diem1, diem2=diem2, ihc_all=ihc_all,
                    eta_hc=eta_hc, P_hc=P_hc, Xhc_pca=Xhc_pca, pca_params=pca_params,
                    n_edges=n_edges, tau_used=tau_used, xform=_xform)

    def fit_static_bo(X_mat, g_df, ab):
        """Fit exact BoDuDoanMIC (matching HAT_A / HAT_B bit-for-bit!) and return full P_hc, eta_hc."""
        kind = HC.kieu(g_df.sign.values)
        khang = HH.nhan_khang(g_df.t.values, kind, H.CLSI[ab][1], "kiem_duyet").astype(int)
        m = BD.BoDuDoanMIC(alpha=HC.ALPHA, can_bang=True, cheo_dong=True, trong_so=True)
        m.fit(X_mat, g_df.t.values, g_df.sign.values, g_df.serovar.values, khang=khang)
        eta_hc = m.X_hc_ @ m.beta_
        _, _, P_hc = TT.predict_grid(m.theta_, m.beta_, m.X_hc_, m.muc_)
        return m, eta_hc, P_hc

    # =========================================================================
    # PHAN 1: PROGNOSTIC-SCORE & ESS-STABILIZED WEIGHTED CONFORMAL (5 SCHEMES x 3 MODELS)
    # =========================================================================
    print("\n=== PHAN 1: Prognostic-Score & ESS-Floor Weighted Conformal (HAT_A, HAT_B, ESM2_HomGraph_179) ===", flush=True)
    schemes = ["w_unweighted", "w_raw", "w_raw_ess", "w_prog", "w_prog_ess"]
    p1_ext_rows, p1_ctrl_rows, p1_loso_rows = [], [], []
    # Store per-genome calls for ESM2_HomGraph_179 (w30 & w_prog_ess) to intersect with ESM2_ResCrossAttn in HAW5
    hom_moi_calls = {}

    for ab in drugs:
        t0 = time.time()
        ma = HA.MA[ab]
        g, muc, j_all, kind_all, khang_all = coh_by_drug[ab]
        K_lv = len(muc)
        log2_S = float(np.log2(H.CLSI[ab][0]))
        Xtr_A = FA.loc[g.genome_id].values
        Xtr_B = FB.loc[g.genome_id].values
        Xtr_179 = X179_df.loc[g.genome_id].values
        sv_all = g.serovar.values
        mang_all = alB.loc[g.genome_id, ma].values.astype(int)

        # Full fits on 8-serovar cohort -> 10 unseen serovars + 3 control serovars
        mA, eta_hc_A, P_hc_A = fit_static_bo(Xtr_A, g, ab)
        mB, eta_hc_B, P_hc_B = fit_static_bo(Xtr_B, g, ab)
        fH = fit_homgraph_cl(E35_r, E35_s, 0.85, Xtr_179, j_all, kind_all, khang_all, sv_all, K_lv, use_pca_raw=True)
        Xhc_H30 = Xtr_A[fH["ihc_all"]]

        for tap_name, df_sub, out_list in [("moi", M_moi, p1_ext_rows), ("doi_chung", M_dc, p1_ctrl_rows)]:
            for sv, gsv in df_sub[df_sub.antibiotic == ab].groupby("nhom"):
                gids = gsv.genome_id.values
                kind_te = gsv.kind.values.astype(int)
                j_te = np.clip(np.searchsorted(muc, gsv.t.values, side="left"), 0, K_lv - 1)
                j_te = np.where(kind_te == 2, np.minimum(j_te, K_lv - 2), j_te)
                kh_te = gsv.khang.values.astype(int)
                mg_te = alB.loc[gids, ma].values.astype(int)

                Xte_A = FA.loc[gids].values
                Xte_B = FB.loc[gids].values
                Xte_179 = X179_df.loc[gids].values

                # A predictions
                eta_te_A = Xte_A @ mA.beta_
                P_te_A = mA._xac_suat(Xte_A)
                # B predictions
                eta_te_B = Xte_B @ mB.beta_
                P_te_B = mB._xac_suat(Xte_B)
                # ESM2_HomGraph_179 predictions
                _, [Xte_h], _, _ = fH["xform"](Xtr_179, [Xte_179])
                eta_te_H = Xte_h @ fH["beta"]
                P_te_H = HCA.predict_probs_from_eta(eta_te_H, fH["tp"], K_lv)
                mu_p, Vk_p, sd_p = fH["pca_params"]
                Xte_Hpca = ((Xte_h - mu_p) @ Vk_p) / sd_p[None, :]

                model_bundles = [
                    ("HAT_A", P_te_A, eta_te_A, mA.diem1_, mA.diem2_, mA.X_hc_, Xte_A, P_hc_A, eta_hc_A),
                    ("HAT_B", P_te_B, eta_te_B, mB.diem1_, mB.diem2_, mB.X_hc_, Xte_B, P_hc_B, eta_hc_B),
                    ("ESM2_Hom179", P_te_H, eta_te_H, fH["diem1"], fH["diem2"], fH["Xhc_pca"], Xte_Hpca, fH["P_hc"], fH["eta_hc"]),
                ]
                for mname, P_te, eta_te, d1, d2, Xhc_r, Xte_r, P_hc, eta_hc in model_bundles:
                    for sch in schemes:
                        ev = HWC.eval_scheme_batch(
                            P_te, eta_te, muc, log2_S, j_te, kind_te, kh_te, mg_te,
                            d1, d2, Xhc_r, Xte_r, P_hc, eta_hc, scheme=sch, rho_min=0.15, alpha=0.10,
                        )
                        out_list.append(dict(
                            model=mname, scheme=sch, thuoc=ab, serovar=sv, n=len(gsv), n_R=int(kh_te.sum()),
                            n_cx=ev["n_cx"], ll=ev["ll"], ea=ev["ea"],
                            n_chac=ev["n_chac"], n_sot=ev["n_sot"],
                            n_ghep_chac=ev["n_ghep_chac"], n_ghep_sot=ev["n_ghep_sot"],
                            phu_mean=ev["phu_mean"], rong_mean=ev["rong_mean"],
                            kish=ev["kish"], beta=ev["beta"],
                        ))
                        if tap_name == "moi" and mname == "ESM2_Hom179" and sch == "w_prog_ess":
                            hom_moi_calls[("w_prog_ess", ab, sv)] = (gids, kh_te, mg_te, ev["chac"])

                # Also compute ESM2_Hom179 with w30 (for exact G0a match against HAV & HAW5 conjunction)
                ev_w30 = HWC.eval_scheme_batch(
                    P_te_H, eta_te_H, muc, log2_S, j_te, kind_te, kh_te, mg_te,
                    fH["diem1"], fH["diem2"], Xhc_H30, Xte_A, fH["P_hc"], fH["eta_hc"],
                    scheme="w_raw", rho_min=0.15, alpha=0.10,
                )
                out_list.append(dict(
                    model="ESM2_Hom179", scheme="w30_ref", thuoc=ab, serovar=sv, n=len(gsv), n_R=int(kh_te.sum()),
                    n_cx=ev_w30["n_cx"], ll=ev_w30["ll"], ea=ev_w30["ea"],
                    n_chac=ev_w30["n_chac"], n_sot=ev_w30["n_sot"],
                    n_ghep_chac=ev_w30["n_ghep_chac"], n_ghep_sot=ev_w30["n_ghep_sot"],
                    phu_mean=ev_w30["phu_mean"], rong_mean=ev_w30["rong_mean"],
                    kish=ev_w30["kish"], beta=ev_w30["beta"],
                ))
                if tap_name == "moi":
                    hom_moi_calls[("w30", ab, sv)] = (gids, kh_te, mg_te, ev_w30["chac"])

        # Cohort LOSO for w_raw, w_prog, w_prog_ess, w_unweighted on HAT_A, HAT_B, ESM2_Hom179
        for sv in serovars:
            te_m = (sv_all == sv)
            tr_g = g[~te_m].reset_index(drop=True)
            te_g = g[te_m].reset_index(drop=True)
            if len(te_g) < 20 or len(tr_g) < 120:
                continue
            Xtr_A_f, Xte_A_f = FA.loc[tr_g.genome_id].values, FA.loc[te_g.genome_id].values
            Xtr_B_f, Xte_B_f = FB.loc[tr_g.genome_id].values, FB.loc[te_g.genome_id].values
            Xtr_179_f, Xte_179_f = X179_df.loc[tr_g.genome_id].values, X179_df.loc[te_g.genome_id].values
            k_te, kh_te, mg_te = kind_all[te_m], khang_all[te_m], mang_all[te_m]
            j_te = np.clip(np.searchsorted(muc, te_g.t.values, side="left"), 0, K_lv - 1)

            mA_f, eh_A, Ph_A = fit_static_bo(Xtr_A_f, tr_g, ab)
            mB_f, eh_B, Ph_B = fit_static_bo(Xtr_B_f, tr_g, ab)
            fH_f = fit_homgraph_cl(E35_r, E35_s, 0.85, Xtr_179_f, j_all[~te_m], kind_all[~te_m],
                                   khang_all[~te_m], sv_all[~te_m], K_lv, use_pca_raw=True)
            _, [Xte_hf], _, _ = fH_f["xform"](Xtr_179_f, [Xte_179_f])
            eta_te_Hf = Xte_hf @ fH_f["beta"]
            P_te_Hf = HCA.predict_probs_from_eta(eta_te_Hf, fH_f["tp"], K_lv)
            mu_p, Vk_p, sd_p = fH_f["pca_params"]
            Xte_Hpcaf = ((Xte_hf - mu_p) @ Vk_p) / sd_p[None, :]

            for mname, P_te, eta_te, d1, d2, Xhc_r, Xte_r, P_hc, eta_hc in [
                ("HAT_A", mA_f._xac_suat(Xte_A_f), Xte_A_f @ mA_f.beta_, mA_f.diem1_, mA_f.diem2_, mA_f.X_hc_, Xte_A_f, Ph_A, eh_A),
                ("HAT_B", mB_f._xac_suat(Xte_B_f), Xte_B_f @ mB_f.beta_, mB_f.diem1_, mB_f.diem2_, mB_f.X_hc_, Xte_B_f, Ph_B, eh_B),
                ("ESM2_Hom179", P_te_Hf, eta_te_Hf, fH_f["diem1"], fH_f["diem2"], fH_f["Xhc_pca"], Xte_Hpcaf, fH_f["P_hc"], fH_f["eta_hc"]),
            ]:
                for sch in schemes:
                    ev = HWC.eval_scheme_batch(
                        P_te, eta_te, muc, log2_S, j_te, k_te, kh_te, mg_te,
                        d1, d2, Xhc_r, Xte_r, P_hc, eta_hc, scheme=sch, rho_min=0.15, alpha=0.10,
                    )
                    p1_loso_rows.append(dict(
                        model=mname, scheme=sch, thuoc=ab, serovar=sv, n=len(te_g), n_R=int(kh_te.sum()),
                        n_cx=ev["n_cx"], ll=ev["ll"], ea=ev["ea"],
                        n_chac=ev["n_chac"], n_sot=ev["n_sot"],
                        n_ghep_chac=ev["n_ghep_chac"], n_ghep_sot=ev["n_ghep_sot"],
                        phu_mean=ev["phu_mean"], rong_mean=ev["rong_mean"],
                        kish=ev["kish"], beta=ev["beta"],
                    ))
        print(f"  [P1] {ab:28s} ({time.time() - t0:.1f}s)", flush=True)

    pd.DataFrame(p1_ext_rows).to_csv(OUT / "haw_p1_ext10.csv", index=False)
    pd.DataFrame(p1_ctrl_rows).to_csv(OUT / "haw_p1_ctrl3.csv", index=False)
    pd.DataFrame(p1_loso_rows).to_csv(OUT / "haw_p1_loso.csv", index=False)

    # =========================================================================
    # PHAN 1B + PHAN 4: ESM2_ResCrossAttn (CONJUNCTION HAW5 + 3-SEED AUDIT HAW10)
    # =========================================================================
    print("\n=== PHAN 1B & 4: ESM2_ResCrossAttn (Conjunction HAW5 + 3-Seed Audit HAW10) ===", flush=True)
    all_drug_names = smi_df.drug.tolist()
    U_tok_list_7 = HAV_RUN.fit_drug_token_pca(chem_toks_22, all_drug_names, drugs, n_comp=12)

    def make_p1_ds(hold_serovar=None):
        ds_tr, ds_te = [], []
        for ab in drugs:
            g, muc, j, kind, khang = coh_by_drug[ab]
            K_lv = len(muc)
            m_te = np.zeros(len(g), dtype=bool) if hold_serovar is None else (g.serovar.values == hold_serovar)
            m_tr = ~m_te
            X_all = X179_df.loc[g.genome_id.values].values
            ds_tr.append(dict(ab=ab, X_prot=X_all[m_tr], j=j[m_tr], kind=kind[m_tr],
                              w=HAU_RUN.balanced_weights(khang[m_tr]), K_levels=K_lv,
                              gids=g.genome_id.values[m_tr]))
            ds_te.append(dict(ab=ab, X_prot=X_all[m_te], j=j[m_te], kind=kind[m_te],
                              khang=khang[m_te], K_levels=K_lv, gids=g.genome_id.values[m_te]))
        return ds_tr, ds_te

    # Fit 8 LOSO folds for seed=42 to get exact cross-lineage calibration scores for ESM2_ResCrossAttn
    cal_ca = {ab: ([], [], [], []) for ab in drugs}  # sc1, sc2, Xhc_30, ihc_gids
    for sv in serovars:
        t0 = time.time()
        ds_tr, ds_te = make_p1_ds(hold_serovar=sv)
        pres = np.zeros(len(accs), dtype=bool)
        for ds in ds_tr:
            pres |= (ds["X_prot"].sum(axis=0) > 0)
        f_tr_accs = [accs[i] for i in np.flatnonzero(pres)]
        H_real_f = HAV_RUN.fit_residue_pca_proj(esm_res_real, accs, f_tr_accs, n_comp=32)
        mod = HM.MultiDrugResCrossAttnOrdinal(12, 32, 12, 1.0, 42).fit(U_tok_list_7, H_real_f, ds_tr, maxiter=200)
        S_mat = mod.score_pairs(U_tok_list_7, H_real_f)
        for d_i, ab in enumerate(drugs):
            te = ds_te[d_i]
            cx = te["kind"] == 0
            if cx.sum() >= 10:
                P_te = HCA.predict_probs_from_eta(te["X_prot"][cx] @ S_mat[d_i], mod.taus_[d_i], te["K_levels"])
                cal_ca[ab][0].append(O.khoi_duoi(P_te, te["j"][cx]))
                cal_ca[ab][1].append(1.0 - I.khoi_quan_sat(P_te, te["j"][cx], te["kind"][cx]))
                cal_ca[ab][2].append(p1a_df.loc[te["gids"][cx]].values)
                cal_ca[ab][3].append(te["gids"][cx])
        print(f"  [ResCA LOSO s42] hold={sv:14s} ({time.time() - t0:.1f}s)", flush=True)

    # Full-cohort fits for 3 independent seeds: 42, 7, 123 (Part 4 audit + seed=42 conjunction!)
    ds_full, _ = make_p1_ds(hold_serovar=None)
    H_real_full = HAV_RUN.fit_residue_pca_proj(esm_res_real, accs, tr_prots_99_accs, n_comp=32)
    cmy_acc = "WP_000976514.1"
    cmy_idx = accs.index(cmy_acc)
    seq_cmy = seqs[cmy_acc]
    motifs = [(m, seq_cmy.find(m), seq_cmy.find(m) + len(m)) for m in ["SVSK", "YAN", "KTG"] if seq_cmy.find(m) >= 0]
    in_win = np.zeros(len(seq_cmy), dtype=bool)
    for _, ms, me in motifs:
        in_win[max(0, ms - 5):min(len(seq_cmy), me + 5)] = True
    win_frac = float(in_win.mean())

    seed_audit_rows = []
    conj_rows = []
    for sd in [42, 7, 123]:
        t0 = time.time()
        mod = HM.MultiDrugResCrossAttnOrdinal(12, 32, 12, 1.0, sd).fit(U_tok_list_7, H_real_full, ds_full, maxiter=250)
        S = mod.score_pairs(U_tok_list_7, H_real_full)
        # Zero-shot 48 & all-179 AUROC
        y_zs, s_zs, y_hom, s_hom, y_nov, s_nov = [], [], [], [], [], []
        per_d = []
        for d_i, ab in enumerate(drugs):
            ma = HA.MA[ab]
            y_all = np.array([int(ma in meta.iloc[p]["causal_drugs"]) for p in range(len(accs))])
            if y_all.sum() >= 2:
                per_d.append(float(roc_auc_score(y_all, S[d_i])))
            for p_i in idx_unseen48:
                yc = int(ma in meta.iloc[p_i]["causal_drugs"])
                y_zs.append(yc); s_zs.append(S[d_i, p_i])
                if p_i in unseen_hom_idx:
                    y_hom.append(yc); s_hom.append(S[d_i, p_i])
                if p_i in unseen_nov_idx or yc == 0:
                    y_nov.append(yc); s_nov.append(S[d_i, p_i])
        # blaCMY-2 enrichment for amox-clav and cefoxitin
        enr_map, top10_map = {}, {}
        for ab_c in ["amoxicillin/clavulanic acid", "cefoxitin"]:
            d_i = drugs.index(ab_c)
            A_m, _ = mod.attention_map(U_tok_list_7[d_i], H_real_full[cmy_idx])
            marg = A_m.mean(axis=0)
            enr_map[ab_c] = float(marg[in_win].sum() / win_frac)
            top10_map[ab_c] = [int(b) + 1 for b in np.argsort(marg)[::-1][:10]]
        seed_audit_rows.append(dict(
            seed=sd, converged=int(mod.converged_),
            zs_all48=float(roc_auc_score(y_zs, s_zs)),
            zs_homolog=float(roc_auc_score(y_hom, s_hom)),
            zs_novelfold=float(roc_auc_score(y_nov, s_nov)),
            all179_mean_drug_auc=float(np.mean(per_d)),
            cmy_aug_enrich=enr_map["amoxicillin/clavulanic acid"],
            cmy_cef_enrich=enr_map["cefoxitin"],
            cmy_aug_top10=",".join(map(str, top10_map["amoxicillin/clavulanic acid"])),
            cmy_cef_top10=",".join(map(str, top10_map["cefoxitin"])),
        ))
        print(f"  [ResCA FULL seed={sd:3d}] ZS48={seed_audit_rows[-1]['zs_all48']:.4f} "
              f"cmy_aug={enr_map['amoxicillin/clavulanic acid']:.3f}x cmy_cef={enr_map['cefoxitin']:.3f}x ({time.time()-t0:.1f}s)", flush=True)

        # For seed=42, evaluate Ext10 under w30 AND w_prog_ess and compute catalog-free conjunction with ESM2_Hom179!
        if sd == 42:
            for d_i, ab in enumerate(drugs):
                ma = HA.MA[ab]
                muc = drug_grids[ab]
                K_lv = len(muc)
                log2_S = float(np.log2(H.CLSI[ab][0]))
                sc1 = np.concatenate(cal_ca[ab][0])
                sc2 = np.concatenate(cal_ca[ab][1])
                Xhc_30 = np.vstack(cal_ca[ab][2])
                hc_gids = np.concatenate(cal_ca[ab][3])
                eta_hc_ca = X179_df.loc[hc_gids].values @ S[d_i]
                P_hc_ca = HCA.predict_probs_from_eta(eta_hc_ca, mod.taus_[d_i], K_lv)

                for sv, gsv in M_moi[M_moi.antibiotic == ab].groupby("nhom"):
                    gids = gsv.genome_id.values
                    kind_te = gsv.kind.values.astype(int)
                    j_te = np.clip(np.searchsorted(muc, gsv.t.values, side="left"), 0, K_lv - 1)
                    j_te = np.where(kind_te == 2, np.minimum(j_te, K_lv - 2), j_te)
                    kh_te = gsv.khang.values.astype(int)
                    mg_te = alB.loc[gids, ma].values.astype(int)
                    eta_te_ca = X179_df.loc[gids].values @ S[d_i]
                    P_te_ca = HCA.predict_probs_from_eta(eta_te_ca, mod.taus_[d_i], K_lv)

                    for tag_w, sch in [("w30", "w_raw"), ("w_prog_ess", "w_prog_ess")]:
                        ev_ca = HWC.eval_scheme_batch(
                            P_te_ca, eta_te_ca, muc, log2_S, j_te, kind_te, kh_te, mg_te,
                            sc1, sc2, Xhc_30, p1a_df.loc[gids].values, P_hc_ca, eta_hc_ca,
                            scheme=sch, rho_min=0.15, alpha=0.10,
                        )
                        gids_h, kh_h, mg_h, chac_h = hom_moi_calls[(tag_w, ab, sv)]
                        assert np.array_equal(gids_h, gids)
                        conj_ch = (chac_h & ev_ca["chac"]).astype(int)
                        conj_ghep = (conj_ch & (mg_te == 0)).astype(int)
                        conj_rows.append(dict(
                            weight_tag=tag_w, thuoc=ab, serovar=sv, n=len(gsv), n_R=int(kh_te.sum()),
                            n_cx=ev_ca["n_cx"],
                            hom_chac=int(chac_h.sum()), hom_sot=int((chac_h & (kh_te == 1)).sum()),
                            ca_chac=ev_ca["n_chac"], ca_sot=ev_ca["n_sot"],
                            ca_phu=ev_ca["phu_mean"], ca_rong=ev_ca["rong_mean"], ca_kish=ev_ca["kish"],
                            conj_chac=int(conj_ch.sum()), conj_sot=int((conj_ch & (kh_te == 1)).sum()),
                            conj_ghep_sot=int((conj_ghep & (kh_te == 1)).sum()),
                        ))

    pd.DataFrame(seed_audit_rows).to_csv(OUT / "haw_p4_seed_audit.csv", index=False)
    pd.DataFrame(conj_rows).to_csv(OUT / "haw_p1b_conjunction.csv", index=False)

    # =========================================================================
    # PHAN 2: DINH LUAT TY LE ESM-2 (8M -> 35M -> 150M + ShufSeq + tau_null)
    # =========================================================================
    print("\n=== PHAN 2: Dinh luat ty le ESM-2 (8M -> 35M -> 150M) ===", flush=True)
    # 2A. Zero-shot 48 unseen proteins with ESM2_Mean_ChemBERTa across 8M, 35M, 150M (+ ShufSeq)
    U_drug_all22, _, _, _ = HAV_RUN.fit_pca_proj(chem_mean_22, chem_mean_22, n_comp=12)
    study_drug_idx = [all_drug_names.index(ab) for ab in drugs]
    U_drug_7 = U_drug_all22[study_drug_idx]

    p2_zs_rows = []
    for tag, E_mat in [
        ("ESM2_8M_Real", E8_r), ("ESM2_8M_Shuf", E8_s),
        ("ESM2_35M_Real", E35_r), ("ESM2_35M_Shuf", E35_s),
        ("ESM2_150M_Real", E150_r), ("ESM2_150M_Shuf", E150_s),
    ]:
        V_full, _, _, _ = HAV_RUN.fit_pca_proj(E_mat[tr_prots_99_idx], E_mat, n_comp=32)
        mod = HM.MultiDrugBilinearOrdinal(12, 32, 12, 1.0, 42).fit(U_drug_7, V_full, ds_full, maxiter=300)
        S = mod.score_pairs(U_drug_7, V_full)
        y_zs, s_zs, y_hom, s_hom, y_nov, s_nov, per_d = [], [], [], [], [], [], []
        for d_i, ab in enumerate(drugs):
            ma = HA.MA[ab]
            y_all = np.array([int(ma in meta.iloc[p]["causal_drugs"]) for p in range(len(accs))])
            if y_all.sum() >= 2:
                per_d.append(float(roc_auc_score(y_all, S[d_i])))
            for p_i in idx_unseen48:
                yc = int(ma in meta.iloc[p_i]["causal_drugs"])
                y_zs.append(yc); s_zs.append(S[d_i, p_i])
                if p_i in unseen_hom_idx:
                    y_hom.append(yc); s_hom.append(S[d_i, p_i])
                if p_i in unseen_nov_idx or yc == 0:
                    y_nov.append(yc); s_nov.append(S[d_i, p_i])
        p2_zs_rows.append(dict(
            arm=tag, converged=int(mod.converged_),
            zs_all48=float(roc_auc_score(y_zs, s_zs)),
            zs_homolog=float(roc_auc_score(y_hom, s_hom)),
            zs_novelfold=float(roc_auc_score(y_nov, s_nov)),
            all179_mean_drug_auc=float(np.mean(per_d)),
        ))
        print(f"  [P2 ZS] {tag:16s}: ZS48={p2_zs_rows[-1]['zs_all48']:.4f} "
              f"(hom={p2_zs_rows[-1]['zs_homolog']:.4f}, nov={p2_zs_rows[-1]['zs_novelfold']:.4f}) "
              f"all179={p2_zs_rows[-1]['all179_mean_drug_auc']:.4f}", flush=True)
    pd.DataFrame(p2_zs_rows).to_csv(OUT / "haw_p2_zeroshot_scale.csv", index=False)

    # 2B. HomGraph_179 scaling across 8M, 35M, 150M (tau=0.85 & auto tau_null) + ShufSeq controls (w30 & w_prog_ess)
    scale_specs = [
        ("ESM2_8M_t85", E8_r, E8_s, 0.85),
        ("ESM2_8M_tnull", E8_r, E8_s, "auto_null"),
        ("ShufESM2_8M_t85", E8_s, E8_s, 0.85),
        ("ESM2_35M_t85", E35_r, E35_s, 0.85),
        ("ESM2_35M_tnull", E35_r, E35_s, "auto_null"),
        ("ESM2_150M_t85", E150_r, E150_s, 0.85),
        ("ESM2_150M_tnull", E150_r, E150_s, "auto_null"),
        ("ShufESM2_150M_t85", E150_s, E150_s, 0.85),
    ]
    idx_flor179 = accs.index(meta[meta.ky_hieu == "floR"].sort_values("n_train_1677", ascending=False).iloc[0].source_id)
    idx_sul2179 = accs.index(meta[meta.ky_hieu == "sul2"].sort_values("n_train_1677", ascending=False).iloc[0].source_id)

    p2_hom_ext_rows, p2_hom_dil_rows = [], []
    for ab in drugs:
        t0 = time.time()
        ma = HA.MA[ab]
        g, muc, j_all, kind_all, khang_all = coh_by_drug[ab]
        K_lv = len(muc)
        log2_S = float(np.log2(H.CLSI[ab][0]))
        Xtr_179 = X179_df.loc[g.genome_id].values
        Xtr_A = FA.loc[g.genome_id].values
        sv_all = g.serovar.values

        for sname, E_mat, E_sh_null, tau_spec in scale_specs:
            fH = fit_homgraph_cl(E_mat, E_sh_null, tau_spec, Xtr_179, j_all, kind_all, khang_all, sv_all, K_lv, use_pca_raw=False)
            Xhc_30 = Xtr_A[fH["ihc_all"]]
            # Single-gene dilution check for floR & sul2
            if ab in ("chloramphenicol", "sulfisoxazole"):
                pi = idx_flor179 if ab == "chloramphenicol" else idx_sul2179
                x0 = np.zeros((1, 179)); x1 = np.zeros((1, 179)); x1[0, pi] = 1.0
                _, [xh0, xh1], _, _ = fH["xform"](Xtr_179, [x0, x1])
                eff = float((xh1 @ fH["beta"])[0] - (xh0 @ fH["beta"])[0])
                p2_hom_dil_rows.append(dict(
                    arm=sname, thuoc=ab, gene="floR" if ab == "chloramphenicol" else "sul2",
                    tau_used=fH["tau_used"], n_edges=fH["n_edges"], single_gene_eta=eff,
                ))
            for sv, gsv in M_moi[M_moi.antibiotic == ab].groupby("nhom"):
                gids = gsv.genome_id.values
                kind_te = gsv.kind.values.astype(int)
                j_te = np.clip(np.searchsorted(muc, gsv.t.values, side="left"), 0, K_lv - 1)
                j_te = np.where(kind_te == 2, np.minimum(j_te, K_lv - 2), j_te)
                kh_te = gsv.khang.values.astype(int)
                mg_te = alB.loc[gids, ma].values.astype(int)
                _, [Xte_h], _, _ = fH["xform"](Xtr_179, [X179_df.loc[gids].values])
                eta_te = Xte_h @ fH["beta"]
                P_te = HCA.predict_probs_from_eta(eta_te, fH["tp"], K_lv)

                for wtag, sch in [("w30", "w_raw"), ("w_prog_ess", "w_prog_ess")]:
                    ev = HWC.eval_scheme_batch(
                        P_te, eta_te, muc, log2_S, j_te, kind_te, kh_te, mg_te,
                        fH["diem1"], fH["diem2"], Xhc_30, FA.loc[gids].values, fH["P_hc"], fH["eta_hc"],
                        scheme=sch, rho_min=0.15, alpha=0.10,
                    )
                    p2_hom_ext_rows.append(dict(
                        arm=sname, weight_tag=wtag, tau_used=fH["tau_used"], n_edges=fH["n_edges"],
                        thuoc=ab, serovar=sv, n=len(gsv), n_R=int(kh_te.sum()),
                        n_cx=ev["n_cx"], ll=ev["ll"], ea=ev["ea"],
                        n_chac=ev["n_chac"], n_sot=ev["n_sot"],
                        n_ghep_sot=ev["n_ghep_sot"],
                        phu_mean=ev["phu_mean"], rong_mean=ev["rong_mean"], kish=ev["kish"],
                    ))
        print(f"  [P2 HomScale] {ab:28s} ({time.time() - t0:.1f}s)", flush=True)

    pd.DataFrame(p2_hom_ext_rows).to_csv(OUT / "haw_p2_hom_scale_ext10.csv", index=False)
    pd.DataFrame(p2_hom_dil_rows).to_csv(OUT / "haw_p2_hom_scale_dilution.csv", index=False)

    # =========================================================================
    # PHAN 3: LEAVE-ONE-FAMILY-OUT (LOFO) STRICT CROSS-FAMILY TRANSFER (5 FAMILIES)
    # =========================================================================
    print("\n=== PHAN 3: Leave-One-Family-Out (LOFO, 5 ho khang bi an hoan toan) ===", flush=True)
    # Identify all protein indices belonging to each of the 5 held-out families
    lofo_cases = [
        ("cmlA_from_floR", "chloramphenicol",
         meta[meta["product"].fillna("").str.contains("CmlA", case=False)].source_id.tolist(),
         "WP_000095725.1"),
        ("aac3IVa_from_aac3", "gentamicin",
         ["WP_001199192.1"], "WP_001199192.1"),
        ("aac3IId_from_aac3", "gentamicin",
         ["WP_000557454.1"], "WP_000557454.1"),
        ("sul3_from_sul12", "sulfisoxazole",
         ["WP_000034420.1"], "WP_000034420.1"),
        ("blaFOX_from_blaCMY", "cefoxitin",
         ["WP_016809943.1"], "WP_016809943.1"),
    ]
    lofo_models = [
        ("Lin179_Raw", "raw", None, None, None),
        ("Kmer3_HomGraph", "kmer3", None, None, 0.30),
        ("ShufESM2_35M", "esm", E35_s, E35_s, 0.85),
        ("ESM2_8M_t85", "esm", E8_r, E8_s, 0.85),
        ("ESM2_35M_t85", "esm", E35_r, E35_s, 0.85),
        ("ESM2_150M_t85", "esm", E150_r, E150_s, 0.85),
        ("ESM2_150M_tnull", "esm", E150_r, E150_s, "auto_null"),
    ]
    lofo_rows = []
    for cname, ab, hold_accs, probe_acc in lofo_cases:
        g, muc, j_all, kind_all, khang_all = coh_by_drug[ab]
        K_lv = len(muc)
        Xtr = X179_df.loc[g.genome_id].values.copy()
        hold_idx = [accs.index(a) for a in hold_accs if a in accs]
        probe_idx = accs.index(probe_acc)
        # Strictly remove ALL genomes carrying the held-out family from training (AND zero out those columns!)
        has_hold = Xtr[:, hold_idx].sum(axis=1) > 0
        keep = ~has_hold
        X_sub = Xtr[keep].copy()
        X_sub[:, hold_idx] = 0.0
        tr_i = np.flatnonzero(X_sub.sum(axis=0) > 0)
        assert all(hi not in set(tr_i) for hi in hold_idx)
        w_sub = HAU_RUN.balanced_weights(khang_all[keep])
        x0 = np.zeros((1, 179))
        x1 = np.zeros((1, 179)); x1[0, probe_idx] = 1.0

        for mname, mkind, E_mat, E_sh, tau_spec in lofo_models:
            if mkind == "raw":
                Xh_tr = X_sub[:, tr_i]
                Xh_0, Xh_1 = x0[:, tr_i], x1[:, tr_i]
                max_cos = 0.0
            elif mkind == "kmer3":
                A, inv_d, _ = HM.fit_homology_operator_kmer3(seqs_list, tr_i, tau=float(tau_spec))
                Xh_tr = HM.apply_homology_max_pool(X_sub, A, inv_d)
                Xh_0 = HM.apply_homology_max_pool(x0, A, inv_d)
                Xh_1 = HM.apply_homology_max_pool(x1, A, inv_d)
                max_cos = float(A[probe_idx].max())
            else:
                t_u = HWC.auto_null_threshold(E_sh, tr_i, q=0.995) if tau_spec == "auto_null" else float(tau_spec)
                A, inv_d, _ = HM.fit_homology_operator_esm2(E_mat, tr_i, tau=t_u)
                Xh_tr = HM.apply_homology_max_pool(X_sub, A, inv_d)
                Xh_0 = HM.apply_homology_max_pool(x0, A, inv_d)
                Xh_1 = HM.apply_homology_max_pool(x1, A, inv_d)
                max_cos = float(A[probe_idx].max())

            be, tp = HAU_RUN.fit_linear_ordinal(Xh_tr, j_all[keep], kind_all[keep], w_sub, K_lv, lam=1.0)
            eta_delta = float((Xh_1 @ be)[0] - (Xh_0 @ be)[0])
            lofo_rows.append(dict(
                case=cname, thuoc=ab, probe=probe_acc, n_removed_train=int(has_hold.sum()),
                model=mname, max_edge_weight=max_cos, delta_eta=eta_delta,
                transferred=int(eta_delta > 1.0),
            ))
        print(f"  [P3 LOFO] {cname:20s} done", flush=True)
    pd.DataFrame(lofo_rows).to_csv(OUT / "haw_p3_lofo.csv", index=False)

    meta_out = dict(
        g0b_ess=g0b,
        elapsed_sec=round(time.time() - t_all, 1),
    )
    (OUT / "haw_meta_run.json").write_text(json.dumps(meta_out, indent=2), encoding="utf-8")
    print(f"\nHOAN TAT haw_chay.py trong {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
