"""Chay toan bo dot HAV (chot truoc tai results/mic_esm2_homgraph_20270225/PREREGISTRATION_HAV.md):
  Phan 1: ESM-2 (35M) + ChemBERTa-77M-MTR (Bilinear & Per-Residue Cross-Attention + ShufSeq controls)
  Phan 2: NodeGate-ResGCN (sua pha loang floR) & nang cap z_prot -> ESM-2 tren N=66 nut
  Phan 3: Do thi tuong dong trinh tu ESM-2 tren TOAN BO 179 protein (khong can danh muc)
          + Conformal co trong so (w30 va w_esm_pca 100% khong danh muc) vs Kmer3 / ShufESM2 / Lin179.

Cong G0a (dao ham giai tich < 1e-6) va G0b (khong ro ri PCA/tam hoa/do thi) duoc bat buoc nghiem ngat.
"""
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))

import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import chay_ho as O                                      # noqa: E402
import conformal_trong_so as W                           # noqa: E402
import hag_chay as HC                                    # noqa: E402
import hah_kha_thi as HH                                 # noqa: E402
import hal_allele as HA                                  # noqa: E402
import hal_dem as HD                                     # noqa: E402
import hau_chay as HAU_RUN                               # noqa: E402
import hau_cross_attn as HCA                             # noqa: E402
import hau_dual_graph as HDG                             # noqa: E402
import hav_models as HM                                  # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
HAL = ROOT / "results/mic_ghep_ngoai_20270222"
OUT = ROOT / "results/mic_esm2_homgraph_20270225"
OUT.mkdir(parents=True, exist_ok=True)


def fit_pca_proj(X_tr, X_all, n_comp):
    """Fit PCA + chuan hoa Z-score THUAN tren X_tr (khong ro ri G0b)."""
    X_tr = np.asarray(X_tr, dtype=np.float64)
    X_all = np.asarray(X_all, dtype=np.float64)
    mu = X_tr.mean(axis=0, keepdims=True)
    Xc_tr = X_tr - mu
    Xc_all = X_all - mu
    _, _, Vt = np.linalg.svd(Xc_tr, full_matrices=False)
    k = min(n_comp, Vt.shape[0])
    V_k = Vt[:k].T                                       # (D, k)
    P_tr = Xc_tr @ V_k
    sd = np.where(P_tr.std(axis=0) > 1e-8, P_tr.std(axis=0), 1.0)
    P_all = (Xc_all @ V_k) / sd[None, :]
    return P_all, mu, V_k, sd


def fit_residue_pca_proj(res_dict, accs, tr_accs, n_comp=32):
    """Fit PCA tung vi tri axit amin THUAN tren tr_accs (khong ro ri 48 protein moi)."""
    tr_mat = np.vstack([res_dict[a].astype(np.float64) for a in tr_accs])
    mu = tr_mat.mean(axis=0, keepdims=True)
    # Covariance in D=480 is tiny (480x480) -> exact eigendecomposition in milliseconds!
    Xc = tr_mat - mu
    cov = (Xc.T @ Xc) / max(len(Xc) - 1, 1)
    eigvals, eigvecs = np.linalg.eigh(cov)
    idx = np.argsort(eigvals)[::-1][:n_comp]
    V_k = eigvecs[:, idx]                                # (480, n_comp)
    sd = np.sqrt(np.maximum(eigvals[idx], 1e-12))
    out_list = []
    for a in accs:
        R = res_dict[a].astype(np.float64)
        out_list.append(((R - mu) @ V_k) / sd[None, :])
    return out_list


def fit_drug_token_pca(tok_dict, all_drugs, study_drugs, n_comp=12):
    """Fit PCA tren token ChemBERTa cua 22 khang sinh PubChem."""
    all_mat = np.vstack([tok_dict[d].astype(np.float64) for d in all_drugs])
    mu = all_mat.mean(axis=0, keepdims=True)
    Xc = all_mat - mu
    cov = (Xc.T @ Xc) / max(len(Xc) - 1, 1)
    eigvals, eigvecs = np.linalg.eigh(cov)
    idx = np.argsort(eigvals)[::-1][:n_comp]
    V_k = eigvecs[:, idx]
    sd = np.sqrt(np.maximum(eigvals[idx], 1e-12))
    return [((tok_dict[d].astype(np.float64) - mu) @ V_k) / sd[None, :] for d in study_drugs]


def eval_conformal_batch(P_te, muc, log2_S, j_te, kind_te, khang_te, mang_te,
                         diem1, diem2, Xhc_w, Xte_w, alpha=0.10):
    """Tinh dung chuan BoDuDoanMIC / HAT:
      - Can tren 1 phia + Kish ESS tren toan bo batch
      - Tap 2 phia (do phu, be rong) tren tap exact (kind == 0)
    """
    K = len(muc)
    wc, wt = W.ti_so_mat_do(Xhc_w, Xte_w)
    kish = float(W.co_hieu_dung(wc) / len(wc)) if len(wc) else np.nan
    q1 = np.array([W.nguong_co_trong_so(diem1, wc, float(wt[i]), alpha) for i in range(len(P_te))])
    U = np.array([O.can_tren(P_te[i:i + 1], q1[i])[0] for i in range(len(P_te))], dtype=int)
    mt = muc[U]
    chac = (mt <= log2_S).astype(int)
    ghep = (chac & (mang_te == 0)).astype(int)

    cx = kind_te == 0
    phu = np.full(len(P_te), np.nan)
    rong = np.full(len(P_te), np.nan)
    if cx.sum():
        wc2, wt2 = W.ti_so_mat_do(Xhc_w, Xte_w[cx])
        q2 = np.array([W.nguong_co_trong_so(diem2, wc2, float(wt2[i]), alpha) for i in range(int(cx.sum()))])
        tap = P_te[cx] >= (1.0 - q2[:, None])
        ii = np.arange(int(cx.sum()))
        phu[cx] = tap[ii, j_te[cx]].astype(float)
        rong[cx] = tap.sum(axis=1).astype(float)

    return dict(
        muc_tren=mt, chac=chac, ghep=ghep, phu=phu, rong=rong, kish=kish,
        ll=HAU_RUN.censored_ll_eval(P_te, j_te, kind_te),
        ea=HAU_RUN.essential_agreement(P_te, j_te, kind_te),
        n_chac=int(chac.sum()), n_sot=int((chac & (khang_te == 1)).sum()),
        n_ghep_chac=int(ghep.sum()), n_ghep_sot=int((ghep & (khang_te == 1)).sum()),
        n_cx=int(cx.sum()),
        phu_mean=float(np.nanmean(phu)) if cx.sum() else np.nan,
        rong_mean=float(np.nanmean(rong)) if cx.sum() else np.nan,
    )


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()

    # === 0. CONG G0a: KIEM DAO HAM GIAI TICH TRUOC KHI CHAY ===
    g0a = HM.check_gradient_g0a_hav()
    print(f"[G0a HAV] PASS: { {k: f'{v:.2e}' for k, v in g0a.items()} }", flush=True)

    # === 1. NAP DU LIEU ===
    meta = pd.read_csv(HAU / "ndaro_179_meta.csv")
    seqs = HAU_RUN.read_fasta(HAU / "ndaro_179_proteins.fasta")
    smi_df = pd.read_csv(HAU / "drug_smiles.csv")
    sp = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype={"genome_id": str})
    p1a_df = pd.read_csv(HAG / "hag_dac_trung_P1a.csv", dtype={"genome_id": str}).set_index("genome_id")
    alB = pd.read_csv(HAL / "hal_allele_bo_gen_B.csv", dtype={"genome_id": str}).set_index("genome_id")
    Z66_ifeat = np.load(HAU / "hau_Z66_real.npy")

    esm_mean_real = np.load(OUT / "esm2_mean_real.npy")       # (179, 480)
    esm_mean_shuf = np.load(OUT / "esm2_mean_shuf.npy")       # (179, 480)
    esm_res_real = np.load(OUT / "esm2_res_real.npz")
    esm_res_shuf = np.load(OUT / "esm2_res_shuf.npz")
    chem_mean_22 = np.load(OUT / "chemberta_mean.npy")        # (22, 384)
    chem_toks_22 = np.load(OUT / "chemberta_tok.npz")
    chem_tok_strs = json.loads((OUT / "chemberta_tok_strs.json").read_text(encoding="utf-8"))

    accs = meta.source_id.tolist()
    seqs_list = [seqs[a] for a in accs]
    meta["causal_drugs"] = [sorted(HAU_RUN.prot_causal_drugs(r["product"], r["ky_hieu"])) for _, r in meta.iterrows()]

    lab, _ = HC.huan_luyen(None)
    lab["genome_id"] = lab.genome_id.astype(str)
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
    nodes_66 = meta[meta.n_train_1677 >= 3].source_id.tolist()
    nodes_66_idx = meta.index[meta.n_train_1677 >= 3].values
    unseen_48 = meta[(meta.n_train_1677 == 0) & (meta.n_unseen10 > 0)].source_id.tolist()
    idx_unseen48 = [i for i, a in enumerate(accs) if a in set(unseen_48)]
    novel_fold_syms = {"armA", "catA1", "catA2", "gyrB"}
    unseen_hom_idx = [i for i in idx_unseen48 if str(meta.iloc[i].ky_hieu) not in novel_fold_syms]
    unseen_nov_idx = [i for i in idx_unseen48 if str(meta.iloc[i].ky_hieu) in novel_fold_syms]

    drug_grids = {}
    coh_by_drug = {}
    for ab in drugs:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        kind = HC.kieu(g.sign.values)
        muc = I.luoi(g.t.values, kind)
        khang = HH.nhan_khang(g.t.values, kind, H.CLSI[ab][1], "kiem_duyet").astype(int)
        j = np.searchsorted(muc, g.t.values)
        drug_grids[ab] = muc
        coh_by_drug[ab] = (g, muc, j, kind, khang)

    # =========================================================================
    # PHAN 1: ESM-2 (35M) + CHEMBERTA-77M-MTR (BILINEAR & PER-RESIDUE CROSS-ATTN)
    # =========================================================================
    print("\n=== PHAN 1: ESM-2 (35M) + ChemBERTa-77M-MTR ===", flush=True)
    # Drug PCA (12 dims) fit on 22 PubChem antibiotics (no MIC labels!)
    all_drug_names = smi_df.drug.tolist()
    study_drug_idx = [all_drug_names.index(ab) for ab in drugs]
    U_drug_all22, _, _, _ = fit_pca_proj(chem_mean_22, chem_mean_22, n_comp=12)
    U_drug_7 = U_drug_all22[study_drug_idx]                   # (7, 12)
    U_tok_list_7 = fit_drug_token_pca(chem_toks_22, all_drug_names, drugs, n_comp=12)

    def make_p1_datasets(hold_serovar=None):
        ds_tr, ds_te = [], []
        for ab in drugs:
            g, muc, j, kind, khang = coh_by_drug[ab]
            K_lv = len(muc)
            if hold_serovar is None:
                m_tr = np.ones(len(g), dtype=bool)
                m_te = np.zeros(len(g), dtype=bool)
            else:
                m_te = (g.serovar.values == hold_serovar)
                m_tr = ~m_te
            X_all = X179_df.loc[g.genome_id.values].values
            ds_tr.append(dict(ab=ab, X_prot=X_all[m_tr], j=j[m_tr], kind=kind[m_tr],
                              w=HAU_RUN.balanced_weights(khang[m_tr]), K_levels=K_lv,
                              gids=g.genome_id.values[m_tr]))
            ds_te.append(dict(ab=ab, X_prot=X_all[m_te], j=j[m_te], kind=kind[m_te],
                              khang=khang[m_te], K_levels=K_lv, gids=g.genome_id.values[m_te]))
        return ds_tr, ds_te

    p1_arms = [
        "ESM2_Mean_ChemBERTa",
        "ESM2_ShufSeq_ChemBERTa",
        "ESM2_ResCrossAttn",
        "ESM2_ResCrossAttn_ShufSeq",
    ]
    p1_loso_rows = []
    cal_p1 = {an: {ab: ([], [], []) for ab in drugs} for an in p1_arms}

    for sv in serovars:
        t0 = time.time()
        ds_tr, ds_te = make_p1_datasets(hold_serovar=sv)
        # Fold-specific training proteins (G0b!)
        pres = np.zeros(len(accs), dtype=bool)
        for ds in ds_tr:
            pres |= (ds["X_prot"].sum(axis=0) > 0)
        f_tr_idx = np.flatnonzero(pres)
        f_tr_accs = [accs[i] for i in f_tr_idx]

        V_real_f, _, _, _ = fit_pca_proj(esm_mean_real[f_tr_idx], esm_mean_real, n_comp=32)
        V_shuf_f, _, _, _ = fit_pca_proj(esm_mean_shuf[f_tr_idx], esm_mean_shuf, n_comp=32)
        H_real_f = fit_residue_pca_proj(esm_res_real, accs, f_tr_accs, n_comp=32)
        H_shuf_f = fit_residue_pca_proj(esm_res_shuf, accs, f_tr_accs, n_comp=32)

        fits = [
            ("ESM2_Mean_ChemBERTa",
             HM.MultiDrugBilinearOrdinal(12, 32, 12, 1.0, 42).fit(U_drug_7, V_real_f, ds_tr, maxiter=300),
             lambda m: m.score_pairs(U_drug_7, V_real_f)),
            ("ESM2_ShufSeq_ChemBERTa",
             HM.MultiDrugBilinearOrdinal(12, 32, 12, 1.0, 42).fit(U_drug_7, V_shuf_f, ds_tr, maxiter=300),
             lambda m: m.score_pairs(U_drug_7, V_shuf_f)),
            ("ESM2_ResCrossAttn",
             HM.MultiDrugResCrossAttnOrdinal(12, 32, 12, 1.0, 42).fit(U_tok_list_7, H_real_f, ds_tr, maxiter=200),
             lambda m: m.score_pairs(U_tok_list_7, H_real_f)),
            ("ESM2_ResCrossAttn_ShufSeq",
             HM.MultiDrugResCrossAttnOrdinal(12, 32, 12, 1.0, 42).fit(U_tok_list_7, H_shuf_f, ds_tr, maxiter=200),
             lambda m: m.score_pairs(U_tok_list_7, H_shuf_f)),
        ]
        for an, mod, s_fn in fits:
            S_mat = s_fn(mod)
            for d_i, ab in enumerate(drugs):
                te = ds_te[d_i]
                if len(te["j"]) == 0:
                    continue
                P_te = HCA.predict_probs_from_eta(te["X_prot"] @ S_mat[d_i], mod.taus_[d_i], te["K_levels"])
                p1_loso_rows.append(dict(
                    arm=an, serovar=sv, thuoc=ab, n=len(te["j"]),
                    ll=HAU_RUN.censored_ll_eval(P_te, te["j"], te["kind"]),
                    ea=HAU_RUN.essential_agreement(P_te, te["j"], te["kind"]),
                    converged=int(mod.converged_),
                ))
                cx = te["kind"] == 0
                if cx.sum() >= 10:
                    jj = te["j"][cx]
                    sc1 = O.khoi_duoi(P_te[cx], jj)
                    sc2 = 1.0 - I.khoi_quan_sat(P_te[cx], jj, te["kind"][cx])
                    cal_p1[an][ab][0].append(sc1)
                    cal_p1[an][ab][1].append(sc2)
                    cal_p1[an][ab][2].append(p1a_df.loc[te["gids"][cx]].values)
        print(f"  [P1 LOSO] hold={sv:14s} ({time.time() - t0:.1f}s)", flush=True)

    pd.DataFrame(p1_loso_rows).to_csv(OUT / "hav_p1_loso.csv", index=False)

    # Full-cohort P1 fit (PCA strictly on tr_prots_99!)
    ds_full, _ = make_p1_datasets(hold_serovar=None)
    V_real_full, _, _, _ = fit_pca_proj(esm_mean_real[tr_prots_99_idx], esm_mean_real, n_comp=32)
    V_shuf_full, _, _, _ = fit_pca_proj(esm_mean_shuf[tr_prots_99_idx], esm_mean_shuf, n_comp=32)
    H_real_full = fit_residue_pca_proj(esm_res_real, accs, tr_prots_99_accs, n_comp=32)
    H_shuf_full = fit_residue_pca_proj(esm_res_shuf, accs, tr_prots_99_accs, n_comp=32)

    p1_full_specs = [
        ("ESM2_Mean_ChemBERTa",
         HM.MultiDrugBilinearOrdinal(12, 32, 12, 1.0, 42).fit(U_drug_7, V_real_full, ds_full, maxiter=300),
         lambda m: m.score_pairs(U_drug_7, V_real_full)),
        ("ESM2_ShufSeq_ChemBERTa",
         HM.MultiDrugBilinearOrdinal(12, 32, 12, 1.0, 42).fit(U_drug_7, V_shuf_full, ds_full, maxiter=300),
         lambda m: m.score_pairs(U_drug_7, V_shuf_full)),
        ("ESM2_ResCrossAttn",
         HM.MultiDrugResCrossAttnOrdinal(12, 32, 12, 1.0, 42).fit(U_tok_list_7, H_real_full, ds_full, maxiter=250),
         lambda m: m.score_pairs(U_tok_list_7, H_real_full)),
        ("ESM2_ResCrossAttn_ShufSeq",
         HM.MultiDrugResCrossAttnOrdinal(12, 32, 12, 1.0, 42).fit(U_tok_list_7, H_shuf_full, ds_full, maxiter=250),
         lambda m: m.score_pairs(U_tok_list_7, H_shuf_full)),
    ]

    p1_zs_summary = {}
    p1_scores_rows = []
    p1_ext_rows = []
    mod_res_real = None
    for an, mod, s_fn in p1_full_specs:
        if an == "ESM2_ResCrossAttn":
            mod_res_real = mod
        S = s_fn(mod)
        for d_i, ab in enumerate(drugs):
            ma = HA.MA[ab]
            for p_i, acc in enumerate(accs):
                y_c = int(ma in meta.iloc[p_i]["causal_drugs"])
                p1_scores_rows.append(dict(
                    arm=an, thuoc=ab, ma=ma, source_id=acc,
                    ky_hieu=meta.iloc[p_i].ky_hieu,
                    n_train=int(meta.iloc[p_i].n_train_1677),
                    n_unseen10=int(meta.iloc[p_i].n_unseen10),
                    causal=y_c, score=float(S[d_i, p_i]),
                ))
        y_zs, s_zs, y_hom, s_hom, y_nov, s_nov = [], [], [], [], [], []
        per_drug_auc = {}
        for d_i, ab in enumerate(drugs):
            ma = HA.MA[ab]
            y_all_d = np.array([int(ma in meta.iloc[p_i]["causal_drugs"]) for p_i in range(len(accs))])
            if y_all_d.sum() >= 2:
                per_drug_auc[ab] = float(roc_auc_score(y_all_d, S[d_i]))
            for p_i in idx_unseen48:
                yc = int(ma in meta.iloc[p_i]["causal_drugs"])
                y_zs.append(yc); s_zs.append(S[d_i, p_i])
                if p_i in unseen_hom_idx:
                    y_hom.append(yc); s_hom.append(S[d_i, p_i])
                if p_i in unseen_nov_idx or yc == 0:
                    y_nov.append(yc); s_nov.append(S[d_i, p_i])
        p1_zs_summary[an] = dict(
            zs_all48_auc=float(roc_auc_score(y_zs, s_zs)),
            zs_all48_pos=int(sum(y_zs)),
            zs_all48_n=len(y_zs),
            zs_homolog_auc=float(roc_auc_score(y_hom, s_hom)),
            zs_novelfold_auc=float(roc_auc_score(y_nov, s_nov)),
            all179_mean_drug_auc=float(np.mean(list(per_drug_auc.values()))),
            per_drug_auc=per_drug_auc,
            converged=bool(mod.converged_),
        )
        # External 10 unseen serovars
        for d_i, ab in enumerate(drugs):
            ma = HA.MA[ab]
            muc = drug_grids[ab]
            K_lv = len(muc)
            log2_S = float(np.log2(H.CLSI[ab][0]))
            sc1 = np.concatenate(cal_p1[an][ab][0])
            sc2 = np.concatenate(cal_p1[an][ab][1])
            Xhc_30 = np.vstack(cal_p1[an][ab][2])
            for sv, gsv in M_moi[M_moi.antibiotic == ab].groupby("nhom"):
                gids = gsv.genome_id.values
                P_te = HCA.predict_probs_from_eta(X179_df.loc[gids].values @ S[d_i], mod.taus_[d_i], K_lv)
                kind_te = gsv.kind.values.astype(int)
                j_te = np.clip(np.searchsorted(muc, gsv.t.values, side="left"), 0, K_lv - 1)
                j_te = np.where(kind_te == 2, np.minimum(j_te, K_lv - 2), j_te)
                ev = eval_conformal_batch(
                    P_te, muc, log2_S, j_te, kind_te,
                    gsv.khang.values.astype(int), alB.loc[gids, ma].values.astype(int),
                    sc1, sc2, Xhc_30, p1a_df.loc[gids].values, alpha=0.10,
                )
                p1_ext_rows.append(dict(
                    arm=an, thuoc=ab, serovar=sv, n=len(gsv), n_R=int(gsv.khang.sum()),
                    n_cx=ev["n_cx"], ll=ev["ll"], ea=ev["ea"],
                    n_chac=ev["n_chac"], n_sot=ev["n_sot"],
                    n_ghep_chac=ev["n_ghep_chac"], n_ghep_sot=ev["n_ghep_sot"],
                    phu_mean=ev["phu_mean"], rong_mean=ev["rong_mean"], kish=ev["kish"],
                ))
        print(f"  [P1 FULL] {an:25s} ZS48={p1_zs_summary[an]['zs_all48_auc']:.4f} "
              f"(hom={p1_zs_summary[an]['zs_homolog_auc']:.4f}, nov={p1_zs_summary[an]['zs_novelfold_auc']:.4f}) "
              f"all179={p1_zs_summary[an]['all179_mean_drug_auc']:.4f}", flush=True)

    pd.DataFrame(p1_scores_rows).to_csv(OUT / "hav_p1_protein_scores.csv", index=False)
    pd.DataFrame(p1_ext_rows).to_csv(OUT / "hav_p1_ext10.csv", index=False)

    # Active-site localization check on blaCMY-2 (SVSK, YAN, KTG ± 5aa) for ESM2_ResCrossAttn
    cmy_acc = "WP_000976514.1"
    cmy_idx = accs.index(cmy_acc)
    seq_cmy = seqs[cmy_acc]
    motifs = []
    for m_str in ["SVSK", "YAN", "KTG"]:
        pos = seq_cmy.find(m_str)
        if pos >= 0:
            motifs.append((m_str, pos, pos + len(m_str)))
    in_win = np.zeros(len(seq_cmy), dtype=bool)
    for _, ms, me in motifs:
        in_win[max(0, ms - 5):min(len(seq_cmy), me + 5)] = True
    win_frac = float(in_win.mean())

    attn_checks = []
    for ab in ["cefoxitin", "amoxicillin/clavulanic acid", "chloramphenicol", "sulfisoxazole", "gentamicin"]:
        d_i = drugs.index(ab)
        A_map, contrib = mod_res_real.attention_map(U_tok_list_7[d_i], H_real_full[cmy_idx])
        marg = A_map.mean(axis=0)                             # (L_p,)
        top_pos = np.argsort(marg)[::-1][:10]
        top_res = [dict(aa_1idx=int(b) + 1, aa=seq_cmy[b], attn=round(float(marg[b]), 5),
                        in_motif_win=bool(in_win[b])) for b in top_pos]
        mass = float(marg[in_win].sum())
        attn_checks.append(dict(
            drug=ab, source_id=cmy_acc, total_score=round(float(contrib.sum()), 4),
            L_p=len(seq_cmy), window_aa_frac=round(win_frac, 4),
            window_attn_mass=round(mass, 4), enrichment=round(mass / win_frac, 4),
            motifs=[{"motif": m, "aa_1idx": f"{ms+1}-{me}"} for m, ms, me in motifs],
            top_residues=top_res,
        ))
    (OUT / "hav_p1_cmy_attention.json").write_text(json.dumps(attn_checks, indent=2), encoding="utf-8")
    for ac in attn_checks[:2]:
        print(f"  [CMY-2 Active Site] {ac['drug']:28s}: mass={ac['window_attn_mass']:.4f} "
              f"vs bg={ac['window_aa_frac']:.4f} -> enrichment={ac['enrichment']:.3f}x", flush=True)

    # =========================================================================
    # PHAN 2: NODE-GATED RESGCN & ESM-2 z_prot ON N = 66 NODES
    # =========================================================================
    print("\n=== PHAN 2: NodeGate-ResGCN & ESM-2 z_prot tren N=66 nut ===", flush=True)
    # Build Z66_ESM2 and Z66_ESM2Shuf fit strictly on tr_prots_99 (unit RMS scaling like HAU)
    Z66_esm2 = V_real_full[nodes_66_idx] / np.sqrt(V_real_full.shape[1])
    Z66_esm2_shuf = V_shuf_full[nodes_66_idx] / np.sqrt(V_shuf_full.shape[1])
    X66_df = X179_df[nodes_66]

    idx_flor66 = nodes_66.index(meta[meta.ky_hieu == "floR"].sort_values("n_train_1677", ascending=False).iloc[0].source_id)
    idx_sul266 = nodes_66.index(meta[meta.ky_hieu == "sul2"].sort_values("n_train_1677", ascending=False).iloc[0].source_id)

    p2_arms = ["NodeGate_ResGCN_iFeat", "DualEmb_NoGraph_ESM2", "DualEmb_NoGraph_ESM2Shuf", "NodeGate_ResGCN_ESM2"]
    p2_loso_rows, p2_ext_rows, p2_dil_rows = [], [], []

    for ab in drugs:
        t0 = time.time()
        ma = HA.MA[ab]
        g, muc, j_all, kind_all, khang_all = coh_by_drug[ab]
        K_lv = len(muc)
        log2_S = float(np.log2(H.CLSI[ab][0]))
        X66_all = X66_df.loc[g.genome_id.values].values
        cal_p2 = {an: ([], [], []) for an in p2_arms}

        for sv in serovars:
            m_te = (g.serovar.values == sv)
            m_tr = ~m_te
            if m_te.sum() < 20 or m_tr.sum() < 120:
                continue
            X_tr, X_te = X66_all[m_tr], X66_all[m_te]
            j_tr, j_te = j_all[m_tr], j_all[m_te]
            k_tr, k_te = kind_all[m_tr], kind_all[m_te]
            w_tr = HAU_RUN.balanced_weights(khang_all[m_tr])
            _, A_off, adj_raw = HDG.build_cooccurrence_graph(X_tr, npmi_min=0.30, min_co=5)

            # Fold-strict PCA for ESM2 (G0b)
            pres_f = (X179_df.loc[g.genome_id.values[m_tr]].values.sum(axis=0) > 0)
            f_tr_idx = np.flatnonzero(pres_f)
            Vf_r, _, _, _ = fit_pca_proj(esm_mean_real[f_tr_idx], esm_mean_real, n_comp=32)
            Vf_s, _, _, _ = fit_pca_proj(esm_mean_shuf[f_tr_idx], esm_mean_shuf, n_comp=32)
            Z_er = Vf_r[nodes_66_idx] / np.sqrt(32.0)
            Z_es = Vf_s[nodes_66_idx] / np.sqrt(32.0)

            m_ng_if = HM.NodeGateDualEmbGraphOrdinal(66, Z66_ifeat.shape[1], 8, 16, 1.0, 0.5, -3.0, 42).fit(
                X_tr, Z66_ifeat, A_off, j_tr, k_tr, w_tr, K_lv, maxiter=250)
            m_no_er = HDG.DualEmbGraphOrdinal(66, 32, 8, 16, "nograph", 1.0, 42).fit(
                X_tr, Z_er, np.eye(66), j_tr, k_tr, w_tr, K_lv, maxiter=250)
            m_no_es = HDG.DualEmbGraphOrdinal(66, 32, 8, 16, "nograph", 1.0, 42).fit(
                X_tr, Z_es, np.eye(66), j_tr, k_tr, w_tr, K_lv, maxiter=250)
            m_ng_er = HM.NodeGateDualEmbGraphOrdinal(66, 32, 8, 16, 1.0, 0.5, -3.0, 42).fit(
                X_tr, Z_er, A_off, j_tr, k_tr, w_tr, K_lv, maxiter=250)

            cx = k_te == 0
            gids_te = g.genome_id.values[m_te]
            for an, mobj, gam in [
                ("NodeGate_ResGCN_iFeat", m_ng_if, m_ng_if.gamma_mean_),
                ("DualEmb_NoGraph_ESM2", m_no_er, 0.0),
                ("DualEmb_NoGraph_ESM2Shuf", m_no_es, 0.0),
                ("NodeGate_ResGCN_ESM2", m_ng_er, m_ng_er.gamma_mean_),
            ]:
                P_te = mobj.predict_probs(X_te)
                p2_loso_rows.append(dict(
                    arm=an, thuoc=ab, serovar=sv, n=len(j_te),
                    ll=HAU_RUN.censored_ll_eval(P_te, j_te, k_te),
                    ea=HAU_RUN.essential_agreement(P_te, j_te, k_te),
                    gamma=gam, converged=int(mobj.converged_),
                ))
                if cx.sum() >= 10:
                    cal_p2[an][0].append(O.khoi_duoi(P_te[cx], j_te[cx]))
                    cal_p2[an][1].append(1.0 - I.khoi_quan_sat(P_te[cx], j_te[cx], k_te[cx]))
                    cal_p2[an][2].append(p1a_df.loc[gids_te[cx]].values)

        # Full cohort fit
        w_full = HAU_RUN.balanced_weights(khang_all)
        _, A_off_f, _ = HDG.build_cooccurrence_graph(X66_all, npmi_min=0.30, min_co=5)
        f_ng_if = HM.NodeGateDualEmbGraphOrdinal(66, Z66_ifeat.shape[1], 8, 16, 1.0, 0.5, -3.0, 42).fit(
            X66_all, Z66_ifeat, A_off_f, j_all, kind_all, w_full, K_lv, maxiter=250)
        f_no_er = HDG.DualEmbGraphOrdinal(66, 32, 8, 16, "nograph", 1.0, 42).fit(
            X66_all, Z66_esm2, np.eye(66), j_all, kind_all, w_full, K_lv, maxiter=250)
        f_no_es = HDG.DualEmbGraphOrdinal(66, 32, 8, 16, "nograph", 1.0, 42).fit(
            X66_all, Z66_esm2_shuf, np.eye(66), j_all, kind_all, w_full, K_lv, maxiter=250)
        f_ng_er = HM.NodeGateDualEmbGraphOrdinal(66, 32, 8, 16, 1.0, 0.5, -3.0, 42).fit(
            X66_all, Z66_esm2, A_off_f, j_all, kind_all, w_full, K_lv, maxiter=250)

        full_p2 = [
            ("NodeGate_ResGCN_iFeat", f_ng_if, f_ng_if.gamma_mean_),
            ("DualEmb_NoGraph_ESM2", f_no_er, 0.0),
            ("DualEmb_NoGraph_ESM2Shuf", f_no_es, 0.0),
            ("NodeGate_ResGCN_ESM2", f_ng_er, f_ng_er.gamma_mean_),
        ]
        if ab in ("chloramphenicol", "sulfisoxazole"):
            gi = idx_flor66 if ab == "chloramphenicol" else idx_sul266
            x0 = np.zeros((1, 66))
            x1 = np.zeros((1, 66)); x1[0, gi] = 1.0
            for an, mobj, _ in full_p2:
                eff = float(mobj.predict_eta(x1)[0] - mobj.predict_eta(x0)[0])
                g_node = float(mobj.gamma_vec_[gi]) if hasattr(mobj, "gamma_vec_") else 0.0
                p2_dil_rows.append(dict(thuoc=ab, gene="floR" if ab == "chloramphenicol" else "sul2",
                                        arm=an, single_gene_eta=eff, node_gamma=g_node))

        for an, mobj, gam in full_p2:
            sc1 = np.concatenate(cal_p2[an][0])
            sc2 = np.concatenate(cal_p2[an][1])
            Xhc_30 = np.vstack(cal_p2[an][2])
            for sv, gsv in M_moi[M_moi.antibiotic == ab].groupby("nhom"):
                gids = gsv.genome_id.values
                P_te = mobj.predict_probs(X66_df.loc[gids].values)
                kind_te = gsv.kind.values.astype(int)
                j_te = np.clip(np.searchsorted(muc, gsv.t.values, side="left"), 0, K_lv - 1)
                j_te = np.where(kind_te == 2, np.minimum(j_te, K_lv - 2), j_te)
                ev = eval_conformal_batch(
                    P_te, muc, log2_S, j_te, kind_te,
                    gsv.khang.values.astype(int), alB.loc[gids, ma].values.astype(int),
                    sc1, sc2, Xhc_30, p1a_df.loc[gids].values, alpha=0.10,
                )
                p2_ext_rows.append(dict(
                    arm=an, thuoc=ab, serovar=sv, n=len(gsv), n_R=int(gsv.khang.sum()),
                    n_cx=ev["n_cx"], ll=ev["ll"], ea=ev["ea"], gamma=gam,
                    n_chac=ev["n_chac"], n_sot=ev["n_sot"],
                    n_ghep_chac=ev["n_ghep_chac"], n_ghep_sot=ev["n_ghep_sot"],
                    phu_mean=ev["phu_mean"], rong_mean=ev["rong_mean"], kish=ev["kish"],
                ))
        print(f"  [P2] {ab:28s} nodegate_gamma_if={f_ng_if.gamma_mean_:.3f} esm2={f_ng_er.gamma_mean_:.3f} "
              f"({time.time() - t0:.1f}s)", flush=True)

    pd.DataFrame(p2_loso_rows).to_csv(OUT / "hav_p2_loso.csv", index=False)
    pd.DataFrame(p2_ext_rows).to_csv(OUT / "hav_p2_ext10.csv", index=False)
    pd.DataFrame(p2_dil_rows).to_csv(OUT / "hav_p2_dilution.csv", index=False)

    # =========================================================================
    # PHAN 3: CATALOG-FREE ALL-179 SEQUENCE-HOMOLOGY GRAPH + WEIGHTED CONFORMAL
    # =========================================================================
    print("\n=== PHAN 3: Do thi tuong dong trinh tu 179 protein (ESM2 / Kmer3 / ShufESM2 / Lin179) ===", flush=True)

    def transform_179(mode, X_tr_179, X_eval_list):
        """Fit toan tu do thi tuong dong THUAN tren tap huan luyen X_tr_179 (G0b) roi bien doi X_tr va X_eval_list."""
        tr_idx = np.flatnonzero(X_tr_179.sum(axis=0) > 0)
        if mode == "Lin179_Raw":
            return X_tr_179[:, tr_idx], [Xe[:, tr_idx] for Xe in X_eval_list], 0, tr_idx
        elif mode == "ESM2_HomGraph_179":
            A, inv_d, ne = HM.fit_homology_operator_esm2(esm_mean_real, tr_idx, tau=0.85)
        elif mode == "Kmer3_HomGraph_179":
            A, inv_d, ne = HM.fit_homology_operator_kmer3(seqs_list, tr_idx, tau=0.30)
        elif mode == "ShufESM2_HomGraph_179":
            A, inv_d, ne = HM.fit_homology_operator_esm2(esm_mean_shuf, tr_idx, tau=0.85)
        else:
            raise ValueError(mode)
        Xtr_h = HM.apply_homology_max_pool(X_tr_179, A, inv_d)
        Xev_h = [HM.apply_homology_max_pool(Xe, A, inv_d) for Xe in X_eval_list]
        return Xtr_h, Xev_h, ne, tr_idx

    def fit_cross_lineage_p3(mode, X_tr_179, X_tr_30, j_tr, k_tr, kh_tr, sv_tr, K_lv, use_pca_w=False):
        """Chuan BoDuDoanMIC: tinh diem hieu chuan cheo dong (toi_thieu_dong=10) va khop full mo hinh.
        Moi fold con deu refit toan tu tuong dong tren ipt (0% ro ri G0b!).
        """
        cx = k_tr == 0
        d1_list, d2_list, ihc_list = [], [], []
        for d_sv in sorted(set(sv_tr)):
            ihc = np.flatnonzero((sv_tr == d_sv) & cx)
            ipt = np.flatnonzero(sv_tr != d_sv)
            if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j_tr[ipt])) < 2:
                continue
            Xipt_h, [Xihc_h], _, _ = transform_179(mode, X_tr_179[ipt], [X_tr_179[ihc]])
            w_ipt = HAU_RUN.balanced_weights(kh_tr[ipt])
            be, tp = HAU_RUN.fit_linear_ordinal(Xipt_h, j_tr[ipt], k_tr[ipt], w_ipt, K_lv, lam=1.0)
            P_hc = HCA.predict_probs_from_eta(Xihc_h @ be, tp, K_lv)
            d1_list.append(O.khoi_duoi(P_hc, j_tr[ihc]))
            d2_list.append(1.0 - I.khoi_quan_sat(P_hc, j_tr[ihc], k_tr[ihc]))
            ihc_list.append(ihc)
        diem1 = np.concatenate(d1_list)
        diem2 = np.concatenate(d2_list)
        ihc_all = np.concatenate(ihc_list)

        # Full model on X_tr_179
        Xtr_h, _, n_edges, tr_idx = transform_179(mode, X_tr_179, [])
        w_tr = HAU_RUN.balanced_weights(kh_tr)
        beta, tp = HAU_RUN.fit_linear_ordinal(Xtr_h, j_tr, k_tr, w_tr, K_lv, lam=1.0)

        # Weighting representation (30-family P1a OR unsupervised PCA-16 of Xtr_h fit ONLY on Xtr_h!)
        pca_params = None
        if use_pca_w:
            Z_tr_pca, mu_p, Vk_p, sd_p = fit_pca_proj(Xtr_h, Xtr_h, n_comp=16)
            Xhc_w = Z_tr_pca[ihc_all]
            pca_params = (mu_p, Vk_p, sd_p)
        else:
            Xhc_w = X_tr_30[ihc_all]
        return dict(beta=beta, tp=tp, diem1=diem1, diem2=diem2, Xhc_w=Xhc_w,
                    pca_params=pca_params, n_edges=n_edges, tr_idx=tr_idx)

    def predict_p3_batch(mode, fit_obj, X_tr_179, X_te_179, X_te_30, muc, log2_S,
                         j_te, kind_te, khang_te, mang_te, K_lv):
        _, [Xte_h], _, _ = transform_179(mode, X_tr_179, [X_te_179])
        P_te = HCA.predict_probs_from_eta(Xte_h @ fit_obj["beta"], fit_obj["tp"], K_lv)
        if fit_obj["pca_params"] is not None:
            mu_p, Vk_p, sd_p = fit_obj["pca_params"]
            Xte_w = ((Xte_h - mu_p) @ Vk_p) / sd_p[None, :]
        else:
            Xte_w = X_te_30
        return eval_conformal_batch(
            P_te, muc, log2_S, j_te, kind_te, khang_te, mang_te,
            fit_obj["diem1"], fit_obj["diem2"], fit_obj["Xhc_w"], Xte_w, alpha=0.10,
        )

    p3_specs = [
        ("Lin179_Raw_w30", "Lin179_Raw", False),
        ("ESM2_HomGraph_w30", "ESM2_HomGraph_179", False),
        ("ESM2_HomGraph_wpca", "ESM2_HomGraph_179", True),
        ("Kmer3_HomGraph_w30", "Kmer3_HomGraph_179", False),
        ("ShufESM2_HomGraph_w30", "ShufESM2_HomGraph_179", False),
    ]

    idx_flor179 = accs.index(meta[meta.ky_hieu == "floR"].sort_values("n_train_1677", ascending=False).iloc[0].source_id)
    idx_sul2179 = accs.index(meta[meta.ky_hieu == "sul2"].sort_values("n_train_1677", ascending=False).iloc[0].source_id)
    idx_flor_rare = accs.index("WP_001747811.1")              # floR isoform with n_train=1, n_unseen10=37!
    idx_sul2_rare = accs.index("WP_001043265.1")              # sul2 isoform with n_train=1, n_unseen10=79!
    idx_cmy_unseen = accs.index("WP_065102238.1")             # blaCMY isoform with n_train=0, n_unseen10=1!

    p3_loso_rows, p3_ext_rows, p3_dc_rows, p3_dil_rows, p3_genome_rows = [], [], [], [], []

    for ab in drugs:
        t0 = time.time()
        ma = HA.MA[ab]
        g, muc, j_all, kind_all, khang_all = coh_by_drug[ab]
        K_lv = len(muc)
        log2_S = float(np.log2(H.CLSI[ab][0]))
        X179_all = X179_df.loc[g.genome_id.values].values
        X30_all = p1a_df.loc[g.genome_id.values].values
        mang_all = alB.loc[g.genome_id.values, ma].values.astype(int)
        sv_all = g.serovar.values

        # 3A. Cohort LOSO (exact same folds as HAT!)
        for sv in serovars:
            m_te = (sv_all == sv)
            m_tr = ~m_te
            if m_te.sum() < 20 or m_tr.sum() < 120:
                continue
            for arm_name, mode, use_pca in p3_specs:
                fobj = fit_cross_lineage_p3(
                    mode, X179_all[m_tr], X30_all[m_tr], j_all[m_tr], kind_all[m_tr],
                    khang_all[m_tr], sv_all[m_tr], K_lv, use_pca_w=use_pca,
                )
                ev = predict_p3_batch(
                    mode, fobj, X179_all[m_tr], X179_all[m_te], X30_all[m_te], muc, log2_S,
                    j_all[m_te], kind_all[m_te], khang_all[m_te], mang_all[m_te], K_lv,
                )
                p3_loso_rows.append(dict(
                    arm=arm_name, thuoc=ab, serovar=sv, n=int(m_te.sum()), n_R=int(khang_all[m_te].sum()),
                    n_cx=ev["n_cx"], ll=ev["ll"], ea=ev["ea"],
                    n_chac=ev["n_chac"], n_sot=ev["n_sot"],
                    n_ghep_chac=ev["n_ghep_chac"], n_ghep_sot=ev["n_ghep_sot"],
                    phu_mean=ev["phu_mean"], rong_mean=ev["rong_mean"], kish=ev["kish"],
                ))

        # 3B. Full cohort fit -> External 10 unseen serovars + 3 control serovars + single-gene / rare-isoform diagnostics
        for arm_name, mode, use_pca in p3_specs:
            fobj = fit_cross_lineage_p3(
                mode, X179_all, X30_all, j_all, kind_all, khang_all, sv_all, K_lv, use_pca_w=use_pca,
            )
            # Single-gene & rare/unseen-isoform transfer diagnostics (no plasmid co-travelers!)
            if not use_pca:
                def single_eta(p_idx):
                    x0 = np.zeros((1, 179))
                    x1 = np.zeros((1, 179)); x1[0, p_idx] = 1.0
                    _, [xh0, xh1], _, _ = transform_179(mode, X179_all, [x0, x1])
                    return float((xh1 @ fobj["beta"])[0] - (xh0 @ fobj["beta"])[0])
                if ab == "chloramphenicol":
                    p3_dil_rows.append(dict(thuoc=ab, gene="floR", arm=arm_name, single_gene_eta=single_eta(idx_flor179)))
                    p3_dil_rows.append(dict(thuoc=ab, gene="floR_rare_WP001747811", arm=arm_name, single_gene_eta=single_eta(idx_flor_rare)))
                elif ab == "sulfisoxazole":
                    p3_dil_rows.append(dict(thuoc=ab, gene="sul2", arm=arm_name, single_gene_eta=single_eta(idx_sul2179)))
                    p3_dil_rows.append(dict(thuoc=ab, gene="sul2_rare_WP001043265", arm=arm_name, single_gene_eta=single_eta(idx_sul2_rare)))
                elif ab == "cefoxitin":
                    p3_dil_rows.append(dict(thuoc=ab, gene="blaCMY_unseen_WP065102238", arm=arm_name, single_gene_eta=single_eta(idx_cmy_unseen)))

            for tap_name, df_sub, out_list in [("moi", M_moi, p3_ext_rows), ("doi_chung", M_dc, p3_dc_rows)]:
                for sv, gsv in df_sub[df_sub.antibiotic == ab].groupby("nhom"):
                    gids = gsv.genome_id.values
                    kind_te = gsv.kind.values.astype(int)
                    j_te = np.clip(np.searchsorted(muc, gsv.t.values, side="left"), 0, K_lv - 1)
                    j_te = np.where(kind_te == 2, np.minimum(j_te, K_lv - 2), j_te)
                    ev = predict_p3_batch(
                        mode, fobj, X179_all, X179_df.loc[gids].values, p1a_df.loc[gids].values,
                        muc, log2_S, j_te, kind_te, gsv.khang.values.astype(int),
                        alB.loc[gids, ma].values.astype(int), K_lv,
                    )
                    out_list.append(dict(
                        arm=arm_name, thuoc=ab, serovar=sv, n=len(gsv), n_R=int(gsv.khang.sum()),
                        n_cx=ev["n_cx"], ll=ev["ll"], ea=ev["ea"], n_edges=fobj["n_edges"],
                        n_chac=ev["n_chac"], n_sot=ev["n_sot"],
                        n_ghep_chac=ev["n_ghep_chac"], n_ghep_sot=ev["n_ghep_sot"],
                        phu_mean=ev["phu_mean"], rong_mean=ev["rong_mean"], kish=ev["kish"],
                    ))
                    # Save per-genome predictions for ESM2_HomGraph_w30 & wpca on moi for deep error dissection
                    if tap_name == "moi" and arm_name in ("ESM2_HomGraph_w30", "ESM2_HomGraph_wpca", "Lin179_Raw_w30"):
                        p3_genome_rows.append(pd.DataFrame(dict(
                            arm=arm_name, thuoc=ab, serovar=sv, genome_id=gids,
                            khang=gsv.khang.values.astype(int),
                            mang_allele=alB.loc[gids, ma].values.astype(int),
                            chac=ev["chac"], ghep=ev["ghep"],
                            muc_tren=ev["muc_tren"], phu=ev["phu"], rong=ev["rong"],
                        )))
        print(f"  [P3] {ab:28s} ({time.time() - t0:.1f}s)", flush=True)

    pd.DataFrame(p3_loso_rows).to_csv(OUT / "hav_p3_loso.csv", index=False)
    pd.DataFrame(p3_ext_rows).to_csv(OUT / "hav_p3_ext10.csv", index=False)
    pd.DataFrame(p3_dc_rows).to_csv(OUT / "hav_p3_ctrl3.csv", index=False)
    pd.DataFrame(p3_dil_rows).to_csv(OUT / "hav_p3_dilution.csv", index=False)
    pd.concat(p3_genome_rows, ignore_index=True).to_csv(OUT / "hav_p3_moi_genomes.csv", index=False)

    meta_run = dict(
        g0a=g0a,
        p1_zeroshot=p1_zs_summary,
        cmy_attention=attn_checks[:2],
        elapsed_sec=round(time.time() - t_all, 1),
    )
    (OUT / "hav_meta_run.json").write_text(json.dumps(meta_run, indent=2), encoding="utf-8")
    print(f"\nHOAN TAT hav_chay.py trong {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
