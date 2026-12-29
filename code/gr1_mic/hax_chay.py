"""Chay toan bo dot HAX: Kiem dinh ngoai mu XUYEN CHI & XUYEN PHONG THI NGHIEM
(Salmonella 8 serovar -> Escherichia coli 600 bo gen & Klebsiella pneumoniae 600 bo gen, 0% huan luyen lai).

Chot truoc tai results/mic_cross_genus_20270227/PREREGISTRATION_HAX.md.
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
import hau_chay as HAU_RUN                               # noqa: E402
import hau_cross_attn as HCA                             # noqa: E402
import hav_chay as HAV_RUN                               # noqa: E402
import hav_models as HM                                  # noqa: E402
import haw_conformal as HWC                              # noqa: E402
import mo_hinh_thu_tu as TT                              # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAV = ROOT / "results/mic_esm2_homgraph_20270225"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
HAL = ROOT / "results/mic_ghep_ngoai_20270222"
OUT = ROOT / "results/mic_cross_genus_20270227"


def build_combined_protein_matrix(sp_sal, sp_cg, sal_gids, cg_gids, all_accs):
    """Ma tran nhi phan (n_genomes, 362) cho ca Salmonella train lan E. coli + K. pneumoniae."""
    acc_idx = {a: i for i, a in enumerate(all_accs)}
    gids_all = sorted(set(sal_gids) | set(cg_gids))
    gid_idx = {g: i for i, g in enumerate(gids_all)}
    M = np.zeros((len(gids_all), len(all_accs)), dtype=np.float64)
    for sp in (sp_sal, sp_cg):
        sub = sp[sp.genome_id.isin(gid_idx) & sp.source_id.isin(acc_idx)]
        r = sub.genome_id.map(gid_idx).values
        c = sub.source_id.map(acc_idx).values
        M[r, c] = 1.0
    return pd.DataFrame(M, index=gids_all, columns=all_accs)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()

    # === 1. NAP DU LIEU HUAN LUYEN SALMONELLA (8 SEROVAR, 1.677 BO GEN) ===
    lab, _ = HC.huan_luyen(None)
    lab["genome_id"] = lab.genome_id.astype(str)
    sal_gids = sorted(lab.genome_id.unique())
    p1a_sal = pd.read_csv(HAG / "hag_dac_trung_P1a.csv", dtype={"genome_id": str}).set_index("genome_id")
    sp_sal = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype={"genome_id": str})
    sal_meta = pd.read_csv(HAU / "ndaro_179_meta.csv")
    sal_seqs = HAU_RUN.read_fasta(HAU / "ndaro_179_proteins.fasta")
    smi_df = pd.read_csv(HAU / "drug_smiles.csv")

    # === 2. NAP DU LIEU KIEM DINH XUYEN CHI (E. COLI + K. PNEUMONIAE, LOAI DISK DIFFUSION!) ===
    M_raw = pd.read_csv(OUT / "hax_mic_sach.csv", dtype={"genome_id": str})
    M_cg = M_raw[M_raw.laboratory_typing_method.fillna("") != "Disk diffusion"].copy().reset_index(drop=True)
    p1a_cg = pd.read_csv(OUT / "hax_dac_trung_P1a.csv", dtype={"genome_id": str}).set_index("genome_id")
    alB_cg = pd.read_csv(OUT / "hax_allele_bo_gen_B.csv", dtype={"genome_id": str}).set_index("genome_id")
    sp_cg = pd.read_csv(OUT / "hax_sp_gene_ndaro.csv", dtype={"genome_id": str})
    new_meta = pd.read_csv(OUT / "hax_new_proteins_meta.csv")
    new_seqs = HAU_RUN.read_fasta(OUT / "hax_new_proteins.fasta")

    # === CONG G0a / G0b: KHONG RO RI & DU LIEU SACH ===
    cg_gids = sorted(M_cg.genome_id.unique())
    assert len(set(sal_gids) & set(cg_gids)) == 0, "Genome overlap between Salmonella and Cross-Genus!"
    sal_accs = sal_meta.source_id.tolist()
    new_accs = new_meta.source_id.tolist()
    assert len(set(sal_accs) & set(new_accs)) == 0, "Protein overlap between 179 and 183!"
    assert (M_cg.evidence == "Laboratory Method").all()
    assert (M_cg.laboratory_typing_method.fillna("") != "Disk diffusion").all()
    assert not M_cg.duplicated(["genome_id", "antibiotic"]).any()
    print(f"[G0a/G0b PASS] sal_gids={len(sal_gids)}, cg_gids={len(cg_gids)} (0 overlap); "
          f"sal_prots={len(sal_accs)}, new_prots={len(new_accs)} (0 overlap); M_cg={len(M_cg)} clean dilution obs", flush=True)

    # Combine protein embeddings: 179 Salmonella + 183 Brand-New Cross-Genus = 362 proteins
    all_accs = sal_accs + new_accs
    all_seqs = [sal_seqs[a] for a in sal_accs] + [new_seqs[a] for a in new_accs]
    E35_r = np.vstack([np.load(HAV / "esm2_mean_real.npy"), np.load(OUT / "hax_new_esm2_35m_real.npy")])
    E35_s = np.vstack([np.load(HAV / "esm2_mean_shuf.npy"), np.load(OUT / "hax_new_esm2_35m_shuf.npy")])
    E150_r = np.vstack([np.load(HAW / "esm2_150m_mean_real.npy"), np.load(OUT / "hax_new_esm2_150m_real.npy")])
    E150_s = np.vstack([np.load(HAW / "esm2_150m_mean_shuf.npy"), np.load(OUT / "hax_new_esm2_150m_shuf.npy")])
    assert E35_r.shape == (len(all_accs), 480) and E150_r.shape == (len(all_accs), 640)

    X362_df = build_combined_protein_matrix(sp_sal, sp_cg, sal_gids, cg_gids, all_accs)
    drugs = list(HD.BAY)
    tr_prots_99_idx = sal_meta.index[sal_meta.n_train_1677 >= 1].values
    tr_prots_99_accs = sal_meta.iloc[tr_prots_99_idx].source_id.tolist()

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
    # PHAN 1: ZERO-SHOT XUYEN CHI TREN 183 PROTEIN HOAN TOAN MOI (1.281 CAP, 64 NHAN QUA)
    # =========================================================================
    print("\n=== PHAN 1: Zero-Shot Xuyen Chi tren 183 protein moi (huan luyen thuan tren Salmonella) ===", flush=True)
    all_drug_names = smi_df.drug.tolist()
    study_drug_idx = [all_drug_names.index(ab) for ab in drugs]
    chem_mean_22 = np.load(HAV / "chemberta_mean.npy")
    chem_toks_22 = np.load(HAV / "chemberta_tok.npz")
    U_drug_all22, _, _, _ = HAV_RUN.fit_pca_proj(chem_mean_22, chem_mean_22, n_comp=12)
    U_drug_7 = U_drug_all22[study_drug_idx]
    U_tok_list_7 = HAV_RUN.fit_drug_token_pca(chem_toks_22, all_drug_names, drugs, n_comp=12)

    ds_sal_full = []
    for ab in drugs:
        g, muc, j, kind, khang = coh_by_drug[ab]
        ds_sal_full.append(dict(
            ab=ab, X_prot=X362_df.loc[g.genome_id.values].values,
            j=j, kind=kind, w=HAU_RUN.balanced_weights(khang), K_levels=len(muc),
        ))

    # Residue PCA fit STRICTLY on Salmonella tr_prots_99_accs (0% cross-genus leakage!)
    sal_res_r = np.load(HAV / "esm2_res_real.npz")
    new_res_r = np.load(OUT / "hax_new_esm2_35m_res_real.npz")
    res_all_r = {a: sal_res_r[a] for a in sal_accs}
    for a in new_accs:
        res_all_r[a] = new_res_r[a]
    H_real_362 = HAV_RUN.fit_residue_pca_proj(res_all_r, all_accs, tr_prots_99_accs, n_comp=32)

    new_meta["causal_drugs"] = [sorted(HAU_RUN.prot_causal_drugs(r["product"], r["ky_hieu"])) for _, r in new_meta.iterrows()]
    idx_new183 = list(range(len(sal_accs), len(all_accs)))

    zs_arms = [
        ("ESM2_35M_Mean_ChemBERTa", "bilin", E35_r),
        ("ESM2_35M_ShufSeq_ChemBERTa", "bilin", E35_s),
        ("ESM2_150M_Mean_ChemBERTa", "bilin", E150_r),
        ("ESM2_150M_ShufSeq_ChemBERTa", "bilin", E150_s),
        ("ESM2_35M_ResCrossAttn", "resca", None),
    ]
    zs_rows, zs_score_rows = [], []
    for an, kind_m, E_m in zs_arms:
        t0 = time.time()
        if kind_m == "bilin":
            V_all, _, _, _ = HAV_RUN.fit_pca_proj(E_m[tr_prots_99_idx], E_m, n_comp=32)
            mod = HM.MultiDrugBilinearOrdinal(12, 32, 12, 1.0, 42).fit(U_drug_7, V_all, ds_sal_full, maxiter=300)
            S = mod.score_pairs(U_drug_7, V_all)
        else:
            mod = HM.MultiDrugResCrossAttnOrdinal(12, 32, 12, 1.0, 42).fit(U_tok_list_7, H_real_362, ds_sal_full, maxiter=250)
            S = mod.score_pairs(U_tok_list_7, H_real_362)

        y_all, s_all = [], []
        per_d = {}
        for d_i, ab in enumerate(drugs):
            ma = HA.MA[ab]
            yd, sd = [], []
            for loc_i, p_i in enumerate(idx_new183):
                yc = int(ma in new_meta.iloc[loc_i]["causal_drugs"])
                sc = float(S[d_i, p_i])
                y_all.append(yc); s_all.append(sc)
                yd.append(yc); sd.append(sc)
                zs_score_rows.append(dict(
                    arm=an, thuoc=ab, ma=ma, source_id=all_accs[p_i],
                    ky_hieu=new_meta.iloc[loc_i].ky_hieu,
                    n_ecoli=int(new_meta.iloc[loc_i].n_ecoli),
                    n_kpneumo=int(new_meta.iloc[loc_i].n_kpneumo),
                    causal=yc, score=sc,
                ))
            if sum(yd) >= 2:
                per_d[ab] = float(roc_auc_score(yd, sd))
        auc_all = float(roc_auc_score(y_all, s_all))
        zs_rows.append(dict(
            arm=an, converged=int(mod.converged_),
            n_pairs=len(y_all), n_pos=int(sum(y_all)),
            zs_new183_auc=auc_all,
            mean_drug_auc=float(np.mean(list(per_d.values()))),
            per_drug_json=json.dumps(per_d),
        ))
        print(f"  [P1 ZS183] {an:28s}: ZS_new183={auc_all:.4f} (mean_drug={np.mean(list(per_d.values())):.4f}) ({time.time()-t0:.1f}s)", flush=True)

    pd.DataFrame(zs_rows).to_csv(OUT / "hax_p1_zeroshot_183.csv", index=False)
    pd.DataFrame(zs_score_rows).to_csv(OUT / "hax_p1_protein_scores_183.csv", index=False)

    # =========================================================================
    # PHAN 2: DU DOAN MIC & CONFORMAL XUYEN CHI (E. COLI + K. PNEUMONIAE, 0% RETRAIN)
    # =========================================================================
    print("\n=== PHAN 2: Kiem dinh ngoai mu Xuyen chi (E. coli 2.944 obs + K. pneumoniae 2.400 obs) ===", flush=True)

    def fit_sal_hom(mode, E_mat, E_shuf, tau_spec, X_tr_362, j_tr, k_tr, kh_tr, sv_tr, K_lv):
        def _xform(Xtr_sub, Xev_list):
            tr_i = np.flatnonzero(Xtr_sub.sum(axis=0) > 0)
            if mode == "raw":
                return Xtr_sub[:, tr_i], [Xe[:, tr_i] for Xe in Xev_list], 0, 0.0
            if mode == "kmer3":
                A, inv_d, ne = HM.fit_homology_operator_kmer3(all_seqs, tr_i, tau=float(tau_spec))
                return HM.apply_homology_max_pool(Xtr_sub, A, inv_d), [
                    HM.apply_homology_max_pool(Xe, A, inv_d) for Xe in Xev_list
                ], ne, float(tau_spec)
            t_u = HWC.auto_null_threshold(E_shuf, tr_i, q=0.995) if tau_spec == "auto_null" else float(tau_spec)
            A, inv_d, ne = HM.fit_homology_operator_esm2(E_mat, tr_i, tau=t_u)
            return HM.apply_homology_max_pool(Xtr_sub, A, inv_d), [
                HM.apply_homology_max_pool(Xe, A, inv_d) for Xe in Xev_list
            ], ne, t_u

        cx = k_tr == 0
        d1_l, d2_l, ihc_l = [], [], []
        for d_sv in sorted(set(sv_tr)):
            ihc = np.flatnonzero((sv_tr == d_sv) & cx)
            ipt = np.flatnonzero(sv_tr != d_sv)
            if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j_tr[ipt])) < 2:
                continue
            Xipt_h, [Xihc_h], _, _ = _xform(X_tr_362[ipt], [X_tr_362[ihc]])
            be, tp = HAU_RUN.fit_linear_ordinal(Xipt_h, j_tr[ipt], k_tr[ipt], HAU_RUN.balanced_weights(kh_tr[ipt]), K_lv, lam=1.0)
            P_hc = HCA.predict_probs_from_eta(Xihc_h @ be, tp, K_lv)
            d1_l.append(O.khoi_duoi(P_hc, j_tr[ihc]))
            d2_l.append(1.0 - I.khoi_quan_sat(P_hc, j_tr[ihc], k_tr[ihc]))
            ihc_l.append(ihc)
        diem1 = np.concatenate(d1_l)
        diem2 = np.concatenate(d2_l)
        ihc_all = np.concatenate(ihc_l)

        Xtr_h, _, ne, t_u = _xform(X_tr_362, [])
        beta, tp = HAU_RUN.fit_linear_ordinal(Xtr_h, j_tr, k_tr, HAU_RUN.balanced_weights(kh_tr), K_lv, lam=1.0)
        eta_hc = Xtr_h[ihc_all] @ beta
        P_hc = HCA.predict_probs_from_eta(eta_hc, tp, K_lv)
        return dict(beta=beta, tp=tp, diem1=diem1, diem2=diem2, ihc_all=ihc_all,
                    eta_hc=eta_hc, P_hc=P_hc, n_edges=ne, tau_used=t_u, xform=_xform)

    model_specs = [
        ("HAT_A", "hat_a", None, None, None, ["w_unweighted", "w_raw", "w_prog_ess"]),
        ("Lin179_Raw", "raw", None, None, None, ["w_prog_ess"]),
        ("ShufESM2_150M", "esm", E150_s, E150_s, 0.85, ["w_prog_ess"]),
        ("Kmer3_HomGraph", "kmer3", None, None, 0.30, ["w_prog_ess"]),
        ("ESM2_35M_t85", "esm", E35_r, E35_s, 0.85, ["w_prog_ess"]),
        ("ESM2_150M_t85", "esm", E150_r, E150_s, 0.85, ["w_unweighted", "w_raw", "w_prog", "w_prog_ess"]),
        ("ESM2_150M_tnull", "esm", E150_r, E150_s, "auto_null", ["w_prog_ess"]),
    ]

    batch_rows = []
    genome_rows = []
    for ab in drugs:
        t0 = time.time()
        ma = HA.MA[ab]
        g, muc, j_all, kind_all, khang_all = coh_by_drug[ab]
        K_lv = len(muc)
        log2_S = float(np.log2(H.CLSI[ab][0]))
        Xtr_30 = p1a_sal.loc[g.genome_id].values
        Xtr_362 = X362_df.loc[g.genome_id].values
        sv_all = g.serovar.values

        # Fit HAT_A on Salmonella
        mA = BD.BoDuDoanMIC(alpha=HC.ALPHA, can_bang=True, cheo_dong=True, trong_so=True)
        mA.fit(Xtr_30, g.t.values, g.sign.values, g.serovar.values, khang=khang_all)
        eta_hc_A = mA.X_hc_ @ mA.beta_
        _, _, P_hc_A = TT.predict_grid(mA.theta_, mA.beta_, mA.X_hc_, mA.muc_)

        # Fit all 362-protein models strictly on Salmonella
        fitted = {}
        for mname, mkind, E_m, E_s, tau_s, _ in model_specs:
            if mkind == "hat_a":
                continue
            fitted[mname] = fit_sal_hom(mkind, E_m, E_s, tau_s, Xtr_362, j_all, kind_all, khang_all, sv_all, K_lv)

        # Evaluate blindly on E. coli and K. pneumoniae
        sub_ab = M_cg[M_cg.antibiotic == ab]
        for sp_tag, gsp in sub_ab.groupby("species_tag"):
            gids = gsp.genome_id.values
            kind_te = gsp.kind.values.astype(int)
            j_te = np.clip(np.searchsorted(muc, gsp.t.values, side="left"), 0, K_lv - 1)
            j_te = np.where(kind_te == 2, np.minimum(j_te, K_lv - 2), j_te)
            kh_te = gsp.khang.values.astype(int)
            mg_te = alB_cg.loc[gids, ma].values.astype(int)
            Xte_30 = p1a_cg.loc[gids].values
            Xte_362 = X362_df.loc[gids].values

            for mname, mkind, _, _, _, sch_list in model_specs:
                if mkind == "hat_a":
                    eta_te = Xte_30 @ mA.beta_
                    P_te = mA._xac_suat(Xte_30)
                    d1, d2, Xhc_r, P_hc, eta_hc = mA.diem1_, mA.diem2_, mA.X_hc_, P_hc_A, eta_hc_A
                    tau_u = np.nan
                else:
                    fo = fitted[mname]
                    _, [Xte_h], _, _ = fo["xform"](Xtr_362, [Xte_362])
                    eta_te = Xte_h @ fo["beta"]
                    P_te = HCA.predict_probs_from_eta(eta_te, fo["tp"], K_lv)
                    d1, d2, Xhc_r, P_hc, eta_hc = fo["diem1"], fo["diem2"], Xtr_30[fo["ihc_all"]], fo["P_hc"], fo["eta_hc"]
                    tau_u = fo["tau_used"]

                for sch in sch_list:
                    ev = HWC.eval_scheme_batch(
                        P_te, eta_te, muc, log2_S, j_te, kind_te, kh_te, mg_te,
                        d1, d2, Xhc_r, Xte_30, P_hc, eta_hc, scheme=sch, rho_min=0.15, alpha=0.10,
                    )
                    batch_rows.append(dict(
                        species=sp_tag, thuoc=ab, model=mname, scheme=sch, tau_used=tau_u,
                        n=len(gsp), n_R=int(kh_te.sum()), n_cx=ev["n_cx"],
                        ll=ev["ll"], ea=ev["ea"],
                        n_chac=ev["n_chac"], n_sot=ev["n_sot"],
                        n_ghep_chac=ev["n_ghep_chac"], n_ghep_sot=ev["n_ghep_sot"],
                        n_rule_chac=int((mg_te == 0).sum()),
                        n_rule_sot=int(((mg_te == 0) & (kh_te == 1)).sum()),
                        phu_mean=ev["phu_mean"], rong_mean=ev["rong_mean"],
                        kish=ev["kish"], beta=ev["beta"],
                    ))
                    if mname in ("ESM2_150M_t85", "HAT_A", "Lin179_Raw") and sch == "w_prog_ess":
                        genome_rows.append(pd.DataFrame(dict(
                            species=sp_tag, thuoc=ab, model=mname, scheme=sch,
                            genome_id=gids,
                            country=gsp.isolation_country.fillna("(missing)").values,
                            standard=gsp.testing_standard.fillna("(missing)").values,
                            method=gsp.laboratory_typing_method.fillna("(missing)").values,
                            platform=gsp.laboratory_typing_platform.fillna("(missing)").values,
                            kind=kind_te, khang=kh_te, mang_allele=mg_te,
                            chac=ev["chac"], ghep=ev["ghep"], phu=ev["phu"], rong=ev["rong"],
                        )))
        print(f"  [P2 Cross-Genus] {ab:28s} ({time.time() - t0:.1f}s)", flush=True)

    pd.DataFrame(batch_rows).to_csv(OUT / "hax_p2_batches.csv", index=False)
    pd.concat(genome_rows, ignore_index=True).to_csv(OUT / "hax_p2_genomes.csv", index=False)

    # Save diagnostic: top ESM-2 150M Salmonella neighbors for key brand-new E. coli / K. pneumo proteins!
    tr_i = tr_prots_99_idx
    mu = E150_r[tr_i].mean(axis=0, keepdims=True)
    Ec = E150_r - mu
    En = Ec / np.maximum(np.linalg.norm(Ec, axis=1, keepdims=True), 1e-12)
    C150 = En @ En[tr_i].T
    diag_prots = []
    for acc in ["WP_001443153.1", "WP_063860228.1", "WP_000557452.1", "WP_000186237.1",
                "WP_001281243.1", "WP_011453054.1", "WP_014386481.1", "WP_001749994.1", "WP_063840321.1"]:
        if acc in all_accs:
            idx = all_accs.index(acc)
            top2 = np.argsort(C150[idx])[::-1][:2]
            nb = [(sal_accs[tr_i[t]], str(sal_meta.iloc[tr_i[t]].ky_hieu), round(float(C150[idx, t]), 4)) for t in top2]
            row_nm = new_meta[new_meta.source_id == acc].iloc[0]
            diag_prots.append(dict(
                source_id=acc, ky_hieu=str(row_nm.ky_hieu),
                n_ecoli=int(row_nm.n_ecoli), n_kpneumo=int(row_nm.n_kpneumo),
                product=str(row_nm["product"]), top_sal_neighbors_150m=nb,
            ))
    (OUT / "hax_new_protein_neighbors.json").write_text(json.dumps(diag_prots, indent=2), encoding="utf-8")

    meta_run = dict(
        g0_clean_obs=int(len(M_cg)),
        g0_ecoli_obs=int((M_cg.species_tag == "E_coli").sum()),
        g0_kpneumo_obs=int((M_cg.species_tag == "K_pneumoniae").sum()),
        elapsed_sec=round(time.time() - t_all, 1),
    )
    (OUT / "hax_meta_run.json").write_text(json.dumps(meta_run, indent=2), encoding="utf-8")
    print(f"\nHOAN TAT hax_chay.py trong {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
