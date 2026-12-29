"""Chay toan bo dot HBC (chot truoc tai results/mic_q1_reviewer_proof_20270304/PREREGISTRATION_HBC.md):
  Phan 1A: Doi chung ML cong dong (GBDT_Ordinal, RF_Ordinal, MLP_Ordinal, GBDT_Kmer3)
           vs UniMIC-ESM2 tren 10 serovar Salmonella moi (14.683 MIC) + nhom >= 2013 (Phan 3A).
  Phan 1B: Doi chung ML cong dong vs UniMIC-ESM2 tren E. coli (6 thuoc) & K. pneumoniae (4 thuoc)
           tai n_lab in {50, 100} (dung 5 splits HAY/HAZ/HBA/HBB), kem AUROC & F1 nhi phan S/R.
  Phan 2 : Kiem dinh xuyen bo (Cross-Order) WHO Priority-1 Acinetobacter baumannii (taxon 470,
           500 bo gen, 1.000 MIC pha loang, 130 protein moi): zero-shot GEN + few-shot n=20, 50, 100.
  Phan 3 : Kiem dinh truot thoi gian thuc te (E. coli <=2012 -> 2013-2022; K. pneumo <=2010 -> 2011-2016).
"""
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import TruncatedSVD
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
import hbb_chay as HBB_RUN                               # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"
HBB = ROOT / "results/mic_unimic_final_20270303"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
HAL = ROOT / "results/mic_ghep_ngoai_20270222"
OUT = ROOT / "results/mic_q1_reviewer_proof_20270304"
OUT.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1. CUMULATIVE CENSORED-ORDINAL ML BASELINES (GBDT, RF, MLP) + S/R METRICS
# =============================================================================

def compute_sr_metrics(P_te: np.ndarray, muc: np.ndarray, log2_R: float, kh_te: np.ndarray):
    mask_r = muc >= log2_R - 1e-9
    if mask_r.any():
        p_R = P_te[:, mask_r].sum(axis=1)
    else:
        p_R = P_te @ np.arange(len(muc), dtype=np.float64) / max(len(muc) - 1, 1)
    if len(np.unique(kh_te)) < 2:
        auroc = np.nan
    else:
        auroc = float(roc_auc_score(kh_te, p_R))
    pred_r = (p_R >= 0.5).astype(int)
    f1 = float(f1_score(kh_te, pred_r, zero_division=0))
    return auroc, f1, p_R


def fit_predict_ml_ordinal(kind_ml: str, X_tr: np.ndarray, j_tr: np.ndarray, k_tr: np.ndarray,
                           K_lv: int, X_te: np.ndarray, seed: int = 0):
    """To hop K-1 bo phan loai nhi phan uoc luong P(Y > m) tren dung tap quan sat tuong thich
       kiem duyet trai/phai tai nguong m, ep don dieu tich luy & chuan hoa (G0b: P >= 1e-6, sum=1).
    """
    n_th = K_lv - 1
    N_te = len(X_te)
    S_raw = np.zeros((N_te, n_th), dtype=np.float64)

    for m in range(n_th):
        # Compatible observations at cutpoint m:
        # exact (k==0): known (y=1 if j>m else 0)
        # left-censored (k==1, Y<=j): known y=0 if j<=m
        # right-censored (k==2, Y>j): known y=1 if j>=m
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
                class_weight="balanced", random_state=seed + m,
            )
        elif kind_ml == "RF":
            clf = RandomForestClassifier(
                n_estimators=100, min_samples_leaf=2, class_weight="balanced",
                n_jobs=1, random_state=seed + m,
            )
        elif kind_ml == "MLP":
            clf = MLPClassifier(
                hidden_layer_sizes=(64, 32), alpha=1.0, max_iter=150,
                random_state=seed + m,
            )
        else:
            raise ValueError(kind_ml)

        clf.fit(Xk, yk)
        p_gt = clf.predict_proba(X_te)[:, 1]
        S_raw[:, m] = np.clip(1.0 - p_gt, 1e-5, 1.0 - 1e-5)

    # Enforce monotonic cumulative CDF S_0 <= S_1 <= ... <= S_{K-2}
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


def build_kmer3_genome_features(fasta_path: Path, accs: list, X_tr_bin: np.ndarray, X_te_bin: np.ndarray,
                                n_comp: int = 48):
    """Dac trung 3-mer chuoi protein nen TruncatedSVD fit THUAN tren X_tr_bin (0% ro ri G0c!)."""
    seqs = {}
    cur, buf = None, []
    for ln in fasta_path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            if cur is not None:
                seqs[cur] = "".join(buf)
            cur, buf = ln[1:].split()[0], []
        elif ln.strip():
            buf.append(ln.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)

    AA = set("ACDEFGHIKLMNPQRSTVWY")
    clean = ["".join(c for c in seqs.get(a, "").upper() if c in AA) for a in accs]
    tr_p = np.flatnonzero(X_tr_bin.sum(axis=0) > 0)
    vocab = {}
    for pi in tr_p:
        aa = clean[pi]
        for k in range(len(aa) - 2):
            km = aa[k:k + 3]
            if km not in vocab:
                vocab[km] = len(vocab)
    V = max(len(vocab), 1)
    M_p = np.zeros((len(accs), V), dtype=np.float32)
    for r, aa in enumerate(clean):
        L = max(len(aa) - 2, 1)
        for k in range(len(aa) - 2):
            idx = vocab.get(aa[k:k + 3])
            if idx is not None:
                M_p[r, idx] += 1.0
        M_p[r] /= L
    # Pool per genome by sum of present protein 3-mer profiles, then SVD strictly on training genomes!
    G_tr = X_tr_bin.astype(np.float32) @ M_p
    G_te = X_te_bin.astype(np.float32) @ M_p
    k_c = min(n_comp, G_tr.shape[1] - 1, G_tr.shape[0] - 1)
    svd = TruncatedSVD(n_components=k_c, random_state=42)
    return svd.fit_transform(G_tr), svd.transform(G_te)


def eval_ml_fewshot(kind_ml, X_ad, X_te, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                    muc, log2_S, log2_R, fb_d1, fb_d2, fb_eta, fb_P,
                    scheme="w_unweighted", seed=0):
    K_lv = len(muc)
    def _fp(tri, vai):
        return fit_predict_ml_ordinal(kind_ml, X_ad[tri], j_ad[tri], k_ad[tri], K_lv, X_ad[vai], seed=seed + len(tri))
    d1, d2, et_hc, P_hc = HBA_RUN.oof_conformal_bundle_safe(
        j_ad, k_ad, K_lv, _fp, fb_d1, fb_d2, fb_eta, fb_P, seed=seed + 17)
    et_te, P_te = fit_predict_ml_ordinal(kind_ml, X_ad, j_ad, k_ad, K_lv, X_te, seed=seed + 41)
    ev = HAZ_RUN.eval_with_bundle(P_te, et_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, et_hc, P_hc, scheme)
    auroc, f1, _ = compute_sr_metrics(P_te, muc, log2_R, kh_te)
    ev["auroc"] = auroc
    ev["f1"] = f1
    return ev


def build_492_protein_matrix(sp_sal, sp_cg, sp_ab, gids_all, all_492_accs):
    idx_map = {a: i for i, a in enumerate(all_492_accs)}
    g2r = {g: i for i, g in enumerate(gids_all)}
    X = np.zeros((len(gids_all), len(all_492_accs)), dtype=np.float64)
    for sp in [sp_sal, sp_cg, sp_ab]:
        sub = sp[sp.genome_id.isin(g2r) & sp.source_id.isin(idx_map)]
        for g, s in zip(sub.genome_id.values, sub.source_id.values):
            X[g2r[g], idx_map[s]] = 1.0
    return pd.DataFrame(X, index=gids_all, columns=all_492_accs)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()

    # === NAP TOAN BO DU LIEU 4 CHI (492 PROTEINS) ===
    lab, _ = HC.huan_luyen(None)
    lab["genome_id"] = lab.genome_id.astype(str)
    sal_gids = sorted(lab.genome_id.unique())
    p1a_sal = pd.read_csv(HAG / "hag_dac_trung_P1a.csv", dtype={"genome_id": str}).set_index("genome_id")
    sp_sal = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype={"genome_id": str})
    alB_sal = pd.read_csv(HAL / "hal_allele_bo_gen_B.csv", dtype={"genome_id": str}).set_index("genome_id")
    sal_gmeta = pd.read_csv(HAG / "hag_genome_meta.csv", dtype={"genome_id": str})
    sal_year_map = dict(zip(sal_gmeta.genome_id, pd.to_numeric(sal_gmeta.collection_year, errors="coerce")))
    sal_meta = pd.read_csv(HAU / "ndaro_179_meta.csv")

    M_sal_ext = HD.gan_nhan(HD.du_lieu_test())
    M_sal_ext["genome_id"] = M_sal_ext.genome_id.astype(str)
    M_sal_moi = M_sal_ext[M_sal_ext.tap == "moi"].copy()
    M_sal_moi["collection_year"] = M_sal_moi.genome_id.map(sal_year_map)

    M_raw = pd.read_csv(HAX / "hax_mic_sach.csv", dtype={"genome_id": str})
    M_cg = M_raw[M_raw.laboratory_typing_method.fillna("") != "Disk diffusion"].copy().reset_index(drop=True)
    sp_cg = pd.read_csv(HAX / "hax_sp_gene_ndaro.csv", dtype={"genome_id": str})
    hax_meta = pd.read_csv(HAX / "hax_new_proteins_meta.csv")

    M_ab = pd.read_csv(OUT / "hbc_abau_mic_sach.csv", dtype={"genome_id": str})
    sp_ab = pd.read_csv(OUT / "hbc_abau_sp_gene_ndaro.csv", dtype={"genome_id": str})
    ab_meta = pd.read_csv(OUT / "hbc_abau_new_proteins_meta.csv")

    sal_accs = sal_meta.source_id.tolist()
    all_492_accs = sal_accs + hax_meta.source_id.tolist() + ab_meta.source_id.tolist()
    E150_492 = np.vstack([
        np.load(HAW / "esm2_150m_mean_real.npy"),
        np.load(HAX / "hax_new_esm2_150m_real.npy"),
        np.load(OUT / "hbc_abau_new_esm2_150m_real.npy"),
    ])
    gids_all = sorted(set(sal_gids) | set(M_sal_moi.genome_id.unique()) | set(M_cg.genome_id.unique()) | set(M_ab.genome_id.unique()))
    X492_df = build_492_protein_matrix(sp_sal, sp_cg, sp_ab, gids_all, all_492_accs)
    drugs = list(HD.BAY)

    # Fit Salmonella cohort models (NoTau for transfer prior compat with HBB + SelfTau for UniMIC ZeroShot)
    sal_notau, drug_grids, coh_by_drug = HBB_RUN.fit_sal_cohort_models(lab, X492_df, E150_492, drugs, use_selftau=False)
    sal_selftau, _, _ = HBB_RUN.fit_sal_cohort_models(lab, X492_df, E150_492, drugs, use_selftau=True)

    # =========================================================================
    # PHAN 1A & 3A: 10 SEROVAR SALMONELLA MOI (ML BASELINES vs UniMIC) + >=2013
    # =========================================================================
    print("\n=== PHAN 1A: 10 serovar Salmonella moi (GBDT/RF/MLP/Kmer3 vs UniMIC) ===", flush=True)
    sal_cell_rows = []
    sal_obs_rows = []  # keep obs-level predictions for post-2012 subset & exact S/R AUROC
    ic_sal10 = HAZ_RUN.compute_self_core_mask(E150_492, X492_df.loc[sorted(M_sal_moi.genome_id.unique())].values, 0.97, 0.80)

    # Fit Salmonella-trained ML models per drug (once!) + LOSO OOF conformal scores
    sal_ml_models = {}
    for ab in drugs:
        t0 = time.time()
        g, muc, j_all, kind_all, khang_all = coh_by_drug[ab]
        K_lv = len(muc); log2_S = float(np.log2(H.CLSI[ab][0])); log2_R = float(np.log2(H.CLSI[ab][1]))
        Xtr_179 = X492_df.loc[g.genome_id, sal_accs].values
        sub_ab = M_sal_moi[M_sal_moi.antibiotic == ab].copy().reset_index(drop=True)
        Xte_179 = X492_df.loc[sub_ab.genome_id.values, sal_accs].values
        sv_all = g.serovar.values
        cx = kind_all == 0

        # 3-mer features for GBDT_Kmer3 (fit strictly on training genomes!)
        G_tr_km, G_te_km = build_kmer3_genome_features(HAU / "ndaro_179_proteins.fasta", sal_accs, Xtr_179, Xte_179, n_comp=48)

        # Evaluate UniMIC_ZeroShot_SelfTau + Lin179_Raw + 4 ML baselines
        fo_u = sal_selftau[ab]
        A_dec, _, _ = HAZ_RUN.decouple_homology_operator(fo_u["A"], fo_u["tr_i"], ic_sal10, False, fo_u["inv_d"])
        eta_te_u = HM.apply_homology_max_pool(X492_df.loc[sub_ab.genome_id.values].values, A_dec, fo_u["inv_d"]) @ fo_u["beta"]
        P_te_u = HCA.predict_probs_from_eta(eta_te_u, fo_u["tp"], K_lv)

        # Fit 4 ML models + Lin179_Raw
        arm_bundles = {"UniMIC_ZeroShot_SelfTau": (eta_te_u, P_te_u, fo_u["diem1"], fo_u["diem2"], fo_u["eta_hc"], fo_u["P_hc"])}
        for ml_nm, kind_ml, Xm_tr, Xm_te in [
            ("GBDT_Ordinal", "GBDT", Xtr_179, Xte_179),
            ("RF_Ordinal", "RF", Xtr_179, Xte_179),
            ("MLP_Ordinal", "MLP", Xtr_179, Xte_179),
            ("GBDT_Kmer3", "GBDT", G_tr_km, G_te_km),
        ]:
            d1_l, d2_l, et_l, P_l = [], [], [], []
            for d_sv in sorted(set(sv_all)):
                ihc = np.flatnonzero((sv_all == d_sv) & cx)
                ipt = np.flatnonzero(sv_all != d_sv)
                if len(ihc) < 10 or len(ipt) < 80:
                    continue
                et_v, P_v = fit_predict_ml_ordinal(kind_ml, Xm_tr[ipt], j_all[ipt], kind_all[ipt], K_lv, Xm_tr[ihc], seed=42)
                d1_l.append(O.khoi_duoi(P_v, j_all[ihc]))
                d2_l.append(1.0 - I.khoi_quan_sat(P_v, j_all[ihc], kind_all[ihc]))
                et_l.append(et_v); P_l.append(P_v)
            et_te, P_te = fit_predict_ml_ordinal(kind_ml, Xm_tr, j_all, kind_all, K_lv, Xm_te, seed=99)
            arm_bundles[ml_nm] = (et_te, P_te, np.concatenate(d1_l), np.concatenate(d2_l), np.concatenate(et_l), np.vstack(P_l))
            if ab == "gentamicin" and ml_nm == "GBDT_Ordinal":
                # Save Salmonella GBDT training bundle for A. baumannii zero-shot!
                sal_ml_models["GBDT_GEN"] = (Xm_tr, j_all, kind_all, K_lv, np.concatenate(d1_l), np.concatenate(d2_l), np.concatenate(et_l), np.vstack(P_l))

        # Evaluate per serovar cell with w_prog_ess
        k_te_all = sub_ab.kind.values.astype(int)
        j_te_all = np.clip(np.searchsorted(muc, sub_ab.t.values, side="left"), 0, K_lv - 1)
        j_te_all = np.where(k_te_all == 2, np.minimum(j_te_all, K_lv - 2), j_te_all)
        kh_te_all = sub_ab.khang.values.astype(int)
        yrs_all = sub_ab.collection_year.values

        for arm_nm, (et_all, P_all, d1, d2, et_hc, P_hc) in arm_bundles.items():
            for grp, gdf in sub_ab.groupby("nhom"):
                ii = gdf.index.values
                ev = HWC.eval_scheme_batch(
                    P_all[ii], et_all[ii], muc, log2_S, j_te_all[ii], k_te_all[ii], kh_te_all[ii],
                    np.zeros(len(ii), dtype=int), d1, d2, np.zeros((len(d1), 1)), np.zeros((len(ii), 1)),
                    P_hc, et_hc, scheme="w_prog_ess", rho_min=0.15, alpha=0.10,
                )
                auroc, f1, p_R = compute_sr_metrics(P_all[ii], muc, log2_R, kh_te_all[ii])
                sal_cell_rows.append(dict(
                    thuoc=ab, nhom=grp, arm=arm_nm, n=len(ii), n_R=int(kh_te_all[ii].sum()), n_cx=ev["n_cx"],
                    ll=ev["ll"], ea=ev["ea"], n_chac=ev["n_chac"], n_sot=ev["n_sot"],
                    phu_mean=ev["phu_mean"], rong_mean=ev["rong_mean"], auroc=auroc, f1=f1,
                ))
                # Record per-observation flags for post-2012 subset and drug-level AUROC
                for loc_i, glob_i in enumerate(ii):
                    sal_obs_rows.append(dict(
                        thuoc=ab, arm=arm_nm, year=yrs_all[glob_i],
                        khang=int(kh_te_all[glob_i]), kind=int(k_te_all[glob_i]),
                        p_R=float(p_R[loc_i]),
                        ll_obs=float(HAU_RUN.censored_ll_eval(P_all[glob_i:glob_i+1], j_te_all[glob_i:glob_i+1], k_te_all[glob_i:glob_i+1])),
                        chac=int(ev["chac"][loc_i]),
                        sot=int(ev["chac"][loc_i] == 1 and kh_te_all[glob_i] == 1),
                        phu=float(ev["phu"][loc_i]),
                    ))
        print(f"  [P1A Sal10] {ab:28s} ({time.time() - t0:.1f}s)", flush=True)

    pd.DataFrame(sal_cell_rows).to_csv(OUT / "hbc_p1a_sal10_ml_cells.csv", index=False)
    # Compact drug-level AUROC + post-2012 summary
    obs_df = pd.DataFrame(sal_obs_rows)
    sal_drug_auc = []
    for (arm_nm, ab), g in obs_df.groupby(["arm", "thuoc"]):
        auc = float(roc_auc_score(g.khang, g.p_R)) if g.khang.nunique() >= 2 else np.nan
        f1 = float(f1_score(g.khang, (g.p_R >= 0.5).astype(int), zero_division=0))
        g13 = g[g.year >= 2013]
        sal_drug_auc.append(dict(
            arm=arm_nm, thuoc=ab, auroc=auc, f1=f1,
            n_post12=len(g13), nR_post12=int(g13.khang.sum()),
            sot_post12=int(g13.sot.sum()), ll_post12=float(g13.ll_obs.mean()) if len(g13) else np.nan,
            phu_post12=float(g13[g13.kind == 0].phu.mean()) if (g13.kind == 0).any() else np.nan,
        ))
    pd.DataFrame(sal_drug_auc).to_csv(OUT / "hbc_p1a_sal10_auc_post12.csv", index=False)

    # =========================================================================
    # PHAN 1B: CROSS-GENUS FEW-SHOT ML BASELINES (n=50, 100, 5 SPLITS) + AUROC
    # =========================================================================
    print("\n=== PHAN 1B: Cross-Genus Few-Shot ML Baselines vs UniMIC (n=50, 100) ===", flush=True)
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
            fo = sal_notau[ab]; tr_set = set(int(i) for i in fo["tr_i"])
            kind_all = sub.kind.values.astype(int)
            j_all = np.clip(np.searchsorted(muc, sub.t.values, side="left"), 0, K_lv - 1)
            j_all = np.where(kind_all == 2, np.minimum(j_all, K_lv - 2), j_all)
            kh_all = sub.khang.values.astype(int)
            X_all_492 = X492_df.loc[sub.genome_id.values].values

            for sd in seeds:
                rng = np.random.default_rng(1000 + sd * 37 + len(ab))
                ip = np.flatnonzero(kh_all == 1); ineg = np.flatnonzero(kh_all == 0)
                rng.shuffle(ip); rng.shuffle(ineg)
                pool_idx = np.concatenate([ip[:len(ip)//2], ineg[:len(ineg)//2]])
                test_idx = np.concatenate([ip[len(ip)//2:], ineg[len(ineg)//2:]])
                rng.shuffle(pool_idx)

                X_pool = X_all_492[pool_idx]; X_te = X_all_492[test_idx]
                j_te, k_te, kh_te = j_all[test_idx], kind_all[test_idx], kh_all[test_idx]
                ic_pool = HAZ_RUN.compute_self_core_mask(E150_492, X_pool, 0.97, 0.80)
                p_pos = [i for i in pool_idx if kh_all[i] == 1]
                p_neg = [i for i in pool_idx if kh_all[i] == 0]

                for nb in [50, 100]:
                    n_pos = max(min(int(round(nb * len(p_pos) / len(pool_idx))), len(p_pos)), min(2, len(p_pos)))
                    n_neg = min(nb - n_pos, len(p_neg)); n_pos = min(nb - n_neg, len(p_pos))
                    ad_idx = np.array(p_pos[:n_pos] + p_neg[:n_neg], dtype=int)
                    X_ad = X_all_492[ad_idx]; j_ad, k_ad, kh_ad = j_all[ad_idx], kind_all[ad_idx], kh_all[ad_idx]
                    act_cols = np.flatnonzero(X_ad.sum(axis=0) > 0)

                    # 1. UniMIC (AdaptiveTransfer_SelfTau) with AUROC & F1!
                    tp_pr, ltv = HBA_RUN.make_tau_prior("SelfTau", K_lv)
                    A_sal_d, _, _ = HAZ_RUN.decouple_homology_operator(fo["A"], fo["tr_i"], ic_pool, False, fo["inv_d"])
                    X_ad_s = HM.apply_homology_max_pool(X_ad, A_sal_d, fo["inv_d"])
                    X_te_s = HM.apply_homology_max_pool(X_te, A_sal_d, fo["inv_d"])
                    new_i = np.array([i for i in act_cols if i not in tr_set], dtype=int)
                    if len(new_i):
                        A_n, inv_n, _ = HAZ_RUN.fit_decoupled_homology_esm2(E150_492, new_i, ic_pool, tau_hom=0.85)
                        X_ad_ft = np.hstack([X_ad_s, HM.apply_homology_max_pool(X_ad, A_n, inv_n)])
                        X_te_ft = np.hstack([X_te_s, HM.apply_homology_max_pool(X_te, A_n, inv_n)])
                    else:
                        X_ad_ft, X_te_ft = X_ad_s, X_te_s
                    n_sc = X_ad_s.shape[1]

                    def _fp_u(tri, vai):
                        bf, tf, _, _ = HBA_RUN.select_and_fit_adaptive_tau(
                            X_ad_ft[tri], j_ad[tri], k_ad[tri], kh_ad[tri], K_lv,
                            n_sc, fo["beta"], tp_prior=tp_pr, lam_tau_vec=ltv, seed=sd * 1000 + nb + len(tri))
                        et = X_ad_ft[vai] @ bf
                        return et, HCA.predict_probs_from_eta(et, tf, K_lv)
                    d1, d2, eth, Ph = HBA_RUN.oof_conformal_bundle_safe(
                        j_ad, k_ad, K_lv, _fp_u, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"], seed=sd * 1000 + nb + 31)
                    bf, tf, _, _ = HBA_RUN.select_and_fit_adaptive_tau(
                        X_ad_ft, j_ad, k_ad, kh_ad, K_lv, n_sc, fo["beta"], tp_prior=tp_pr, lam_tau_vec=ltv, seed=sd * 1000 + nb + 97)
                    et_te = X_te_ft @ bf
                    P_te = HCA.predict_probs_from_eta(et_te, tf, K_lv)
                    ev_u = HAZ_RUN.eval_with_bundle(P_te, et_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, eth, Ph, "w_unweighted")
                    auc_u, f1_u, _ = compute_sr_metrics(P_te, muc, log2_R, kh_te)
                    p1b_rows.append(dict(
                        species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method="UniMIC_SelfTau",
                        n_test=len(test_idx), n_R=ev_u["n_R"], ll=ev_u["ll"], ea=ev_u["ea"],
                        chac=ev_u["chac"], n_sot=ev_u["n_sot"], vme=ev_u["n_sot"] / max(ev_u["n_R"], 1),
                        phu=ev_u["phu"], rong=ev_u["rong"], auroc=auc_u, f1=f1_u,
                    ))

                    # 2. GBDT_Ordinal, RF_Ordinal, MLP_Ordinal on raw active proteins
                    X_ad_raw, X_te_raw = X_ad[:, act_cols], X_te[:, act_cols]
                    for m_nm, k_ml in [("GBDT_Ordinal", "GBDT"), ("RF_Ordinal", "RF"), ("MLP_Ordinal", "MLP")]:
                        ev_m = eval_ml_fewshot(k_ml, X_ad_raw, X_te_raw, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                                               muc, log2_S, log2_R, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"],
                                               scheme="w_unweighted", seed=sd * 100 + nb)
                        p1b_rows.append(dict(
                            species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method=m_nm,
                            n_test=len(test_idx), n_R=ev_m["n_R"], ll=ev_m["ll"], ea=ev_m["ea"],
                            chac=ev_m["chac"], n_sot=ev_m["n_sot"], vme=ev_m["n_sot"] / max(ev_m["n_R"], 1),
                            phu=ev_m["phu"], rong=ev_m["rong"], auroc=ev_m["auroc"], f1=ev_m["f1"],
                        ))
            print(f"  [P1B ML] {sp_nm:12s} | {ab:28s} ({time.time() - t0:.1f}s)", flush=True)
    pd.DataFrame(p1b_rows).to_csv(OUT / "hbc_p1b_cg_ml_fewshot.csv", index=False)

    # =========================================================================
    # PHAN 2: CROSS-ORDER WHO PRIORITY-1 Acinetobacter baumannii (taxon 470)
    # =========================================================================
    print("\n=== PHAN 2: Cross-Order Acinetobacter baumannii (Moraxellales, 500 genomes, 1,000 MICs) ===", flush=True)
    CLSI_AB = {"gentamicin": (4.0, 16.0), "ciprofloxacin": (1.0, 4.0)}
    AB_GRIDS = {
        "gentamicin": drug_grids["gentamicin"],
        "ciprofloxacin": np.array([-2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0]),
    }
    ic_ab_all = HAZ_RUN.compute_self_core_mask(E150_492, X492_df.loc[sorted(M_ab.genome_id.unique())].values, 0.97, 0.80)
    print(f"  [SelfCore A. baumannii] n_core={int(ic_ab_all.sum())} proteins", flush=True)

    # 2A: Zero-shot gentamicin (Salmonella -> A. baumannii, 0% A. baumannii labels!)
    ab_zs_rows = []
    sub_gen = M_ab[M_ab.antibiotic == "gentamicin"].reset_index(drop=True)
    muc_g = AB_GRIDS["gentamicin"]; K_g = len(muc_g); ls_g, lr_g = np.log2(4.0), np.log2(16.0)
    k_g = sub_gen.kind.values.astype(int)
    j_g = np.clip(np.searchsorted(muc_g, sub_gen.t.values, side="left"), 0, K_g - 1)
    j_g = np.where(k_g == 2, np.minimum(j_g, K_g - 2), j_g)
    kh_g = sub_gen.khang.values.astype(int)
    X_ab_g492 = X492_df.loc[sub_gen.genome_id.values].values
    X_ab_g179 = X492_df.loc[sub_gen.genome_id.values, sal_accs].values

    # UniMIC ZeroShot
    fo_g = sal_selftau["gentamicin"]
    A_dec_g, _, _ = HAZ_RUN.decouple_homology_operator(fo_g["A"], fo_g["tr_i"], ic_ab_all, False, fo_g["inv_d"])
    et_u = HM.apply_homology_max_pool(X_ab_g492, A_dec_g, fo_g["inv_d"]) @ fo_g["beta"]
    P_u = HCA.predict_probs_from_eta(et_u, fo_g["tp"], K_g)
    ev_u = HAZ_RUN.eval_with_bundle(P_u, et_u, muc_g, ls_g, j_g, k_g, kh_g, fo_g["diem1"], fo_g["diem2"], fo_g["eta_hc"], fo_g["P_hc"], "w_prog_ess")
    auc_u, f1_u, _ = compute_sr_metrics(P_u, muc_g, lr_g, kh_g)
    ab_zs_rows.append(dict(method="UniMIC_ZeroShot_SelfTau", n=len(sub_gen), n_R=int(kh_g.sum()),
                           ll=ev_u["ll"], ea=ev_u["ea"], chac=ev_u["chac"], vme=ev_u["n_sot"]/max(ev_u["n_R"],1),
                           phu=ev_u["phu"], rong=ev_u["rong"], auroc=auc_u, f1=f1_u))

    # Lin179_Raw trained on Salmonella
    g_sal_g, _, j_sg, k_sg, kh_sg = coh_by_drug["gentamicin"]
    Xtr_sg = X492_df.loc[g_sal_g.genome_id, sal_accs].values
    ti_sg = np.flatnonzero(Xtr_sg.sum(axis=0) > 0)
    be_lr_s, tp_lr_s = HAU_RUN.fit_linear_ordinal(Xtr_sg[:, ti_sg], j_sg, k_sg, HAU_RUN.balanced_weights(kh_sg), K_g, lam=1.0)
    et_l = X_ab_g179[:, ti_sg] @ be_lr_s
    P_l = HCA.predict_probs_from_eta(et_l, tp_lr_s, K_g)
    ev_l = HAZ_RUN.eval_with_bundle(P_l, et_l, muc_g, ls_g, j_g, k_g, kh_g, fo_g["diem1"], fo_g["diem2"], fo_g["eta_hc"], fo_g["P_hc"], "w_prog_ess")
    auc_l, f1_l, _ = compute_sr_metrics(P_l, muc_g, lr_g, kh_g)
    ab_zs_rows.append(dict(method="Lin179_Raw", n=len(sub_gen), n_R=int(kh_g.sum()),
                           ll=ev_l["ll"], ea=ev_l["ea"], chac=ev_l["chac"], vme=ev_l["n_sot"]/max(ev_l["n_R"],1),
                           phu=ev_l["phu"], rong=ev_l["rong"], auroc=auc_l, f1=f1_l))

    # GBDT_Ordinal trained on Salmonella
    Xm_tr_g, j_mg, k_mg, K_mg, d1_mg, d2_mg, et_mg, P_mg = sal_ml_models["GBDT_GEN"]
    et_gb, P_gb = fit_predict_ml_ordinal("GBDT", Xm_tr_g, j_mg, k_mg, K_mg, X_ab_g179, seed=99)
    ev_gb = HAZ_RUN.eval_with_bundle(P_gb, et_gb, muc_g, ls_g, j_g, k_g, kh_g, d1_mg, d2_mg, et_mg, P_mg, "w_prog_ess")
    auc_gb, f1_gb, _ = compute_sr_metrics(P_gb, muc_g, lr_g, kh_g)
    ab_zs_rows.append(dict(method="GBDT_Ordinal", n=len(sub_gen), n_R=int(kh_g.sum()),
                           ll=ev_gb["ll"], ea=ev_gb["ea"], chac=ev_gb["chac"], vme=ev_gb["n_sot"]/max(ev_gb["n_R"],1),
                           phu=ev_gb["phu"], rong=ev_gb["rong"], auroc=auc_gb, f1=f1_gb))
    pd.DataFrame(ab_zs_rows).to_csv(OUT / "hbc_p2a_abau_zeroshot_gen.csv", index=False)

    # 2B: Few-shot A. baumannii (n_lab in {20, 50, 100}, 5 stratified splits, GEN + CIP)
    ab_fs_rows = []
    for ab in ["gentamicin", "ciprofloxacin"]:
        t0 = time.time()
        sub = M_ab[M_ab.antibiotic == ab].reset_index(drop=True)
        muc = AB_GRIDS[ab]; K_lv = len(muc)
        log2_S, log2_R = float(np.log2(CLSI_AB[ab][0])), float(np.log2(CLSI_AB[ab][1]))
        fo = sal_notau[ab]; tr_set = set(int(i) for i in fo["tr_i"])
        k_all = sub.kind.values.astype(int)
        j_all = np.clip(np.searchsorted(muc, sub.t.values, side="left"), 0, K_lv - 1)
        j_all = np.where(k_all == 2, np.minimum(j_all, K_lv - 2), j_all)
        kh_all = sub.khang.values.astype(int)
        X_all = X492_df.loc[sub.genome_id.values].values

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
            p_pos = [i for i in pool_idx if kh_all[i] == 1]
            p_neg = [i for i in pool_idx if kh_all[i] == 0]

            for nb in [20, 50, 100]:
                n_pos = max(min(int(round(nb * len(p_pos) / len(pool_idx))), len(p_pos)), min(2, len(p_pos)))
                n_neg = min(nb - n_pos, len(p_neg)); n_pos = min(nb - n_neg, len(p_pos))
                ad_idx = np.array(p_pos[:n_pos] + p_neg[:n_neg], dtype=int)
                X_ad = X_all[ad_idx]; j_ad, k_ad, kh_ad = j_all[ad_idx], k_all[ad_idx], kh_all[ad_idx]
                act_cols = np.flatnonzero(X_ad.sum(axis=0) > 0)

                # Dummy fallback for CIP if K_lv differs from Salmonella CIP (use fo_g or unweighted fallback)
                fb_d1, fb_d2, fb_et, fb_P = fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"]
                if fb_P.shape[1] != K_lv:
                    fb_P = np.full((len(fb_d1), K_lv), 1.0 / K_lv)

                # 1. AdaptiveTransfer NoTau & SelfTau
                for t_mode in ["NoTau", "SelfTau"]:
                    tp_pr, ltv = HBA_RUN.make_tau_prior(t_mode, K_lv)
                    A_sal_d, _, _ = HAZ_RUN.decouple_homology_operator(fo["A"], fo["tr_i"], ic_pool, False, fo["inv_d"])
                    X_ad_s = HM.apply_homology_max_pool(X_ad, A_sal_d, fo["inv_d"])
                    X_te_s = HM.apply_homology_max_pool(X_te, A_sal_d, fo["inv_d"])
                    new_i = np.array([i for i in act_cols if i not in tr_set], dtype=int)
                    if len(new_i):
                        A_n, inv_n, _ = HAZ_RUN.fit_decoupled_homology_esm2(E150_492, new_i, ic_pool, tau_hom=0.85)
                        X_ad_ft = np.hstack([X_ad_s, HM.apply_homology_max_pool(X_ad, A_n, inv_n)])
                        X_te_ft = np.hstack([X_te_s, HM.apply_homology_max_pool(X_te, A_n, inv_n)])
                    else:
                        X_ad_ft, X_te_ft = X_ad_s, X_te_s
                    n_sc = X_ad_s.shape[1]

                    def _fp_ab(tri, vai):
                        bf, tf, _, _ = HBA_RUN.select_and_fit_adaptive_tau(
                            X_ad_ft[tri], j_ad[tri], k_ad[tri], kh_ad[tri], K_lv,
                            n_sc, fo["beta"], tp_prior=tp_pr, lam_tau_vec=ltv, seed=sd * 1000 + nb + len(tri))
                        et = X_ad_ft[vai] @ bf
                        return et, HCA.predict_probs_from_eta(et, tf, K_lv)
                    d1, d2, eth, Ph = HBA_RUN.oof_conformal_bundle_safe(j_ad, k_ad, K_lv, _fp_ab, fb_d1, fb_d2, fb_et, fb_P, seed=sd + nb)
                    bf, tf, _, _ = HBA_RUN.select_and_fit_adaptive_tau(
                        X_ad_ft, j_ad, k_ad, kh_ad, K_lv, n_sc, fo["beta"], tp_prior=tp_pr, lam_tau_vec=ltv, seed=sd * 1000 + nb + 77)
                    et_te = X_te_ft @ bf
                    P_te = HCA.predict_probs_from_eta(et_te, tf, K_lv)
                    auc_m, f1_m, _ = compute_sr_metrics(P_te, muc, log2_R, kh_te)
                    for suf, sch in [("Unw", "w_unweighted"), ("ProgESS", "w_prog_ess")]:
                        if t_mode == "NoTau" and suf == "ProgESS":
                            continue
                        ev_m = HAZ_RUN.eval_with_bundle(P_te, et_te, muc, log2_S, j_te, k_te, kh_te, d1, d2, eth, Ph, sch)
                        ab_fs_rows.append(dict(
                            thuoc=ab, seed=sd, n_lab=nb, method=f"AdaptiveTransfer_{t_mode}" + ("_ProgESS" if suf == "ProgESS" else ""),
                            n_test=len(test_idx), n_R=ev_m["n_R"], ll=ev_m["ll"], ea=ev_m["ea"],
                            chac=ev_m["chac"], n_sot=ev_m["n_sot"], vme=ev_m["n_sot"]/max(ev_m["n_R"],1),
                            phu=ev_m["phu"], rong=ev_m["rong"], auroc=auc_m, f1=f1_m,
                        ))

                # 2. Scratch_LinRaw, GBDT_Ordinal, RF_Ordinal
                X_ad_raw, X_te_raw = X_ad[:, act_cols], X_te[:, act_cols]
                def _fp_lr(tri, vai):
                    bl, tl = HAU_RUN.fit_linear_ordinal(X_ad_raw[tri], j_ad[tri], k_ad[tri], HAU_RUN.balanced_weights(kh_ad[tri]), K_lv, lam=1.0)
                    et = X_ad_raw[vai] @ bl
                    return et, HCA.predict_probs_from_eta(et, tl, K_lv)
                d1l, d2l, etl, Pl = HBA_RUN.oof_conformal_bundle_safe(j_ad, k_ad, K_lv, _fp_lr, fb_d1, fb_d2, fb_et, fb_P, seed=sd + nb + 5)
                bl, tl = HAU_RUN.fit_linear_ordinal(X_ad_raw, j_ad, k_ad, HAU_RUN.balanced_weights(kh_ad), K_lv, lam=1.0)
                et_tl = X_te_raw @ bl; P_tl = HCA.predict_probs_from_eta(et_tl, tl, K_lv)
                ev_lr = HAZ_RUN.eval_with_bundle(P_tl, et_tl, muc, log2_S, j_te, k_te, kh_te, d1l, d2l, etl, Pl, "w_unweighted")
                auc_lr, f1_lr, _ = compute_sr_metrics(P_tl, muc, log2_R, kh_te)
                ab_fs_rows.append(dict(
                    thuoc=ab, seed=sd, n_lab=nb, method="Scratch_LinRaw",
                    n_test=len(test_idx), n_R=ev_lr["n_R"], ll=ev_lr["ll"], ea=ev_lr["ea"],
                    chac=ev_lr["chac"], n_sot=ev_lr["n_sot"], vme=ev_lr["n_sot"]/max(ev_lr["n_R"],1),
                    phu=ev_lr["phu"], rong=ev_lr["rong"], auroc=auc_lr, f1=f1_lr,
                ))
                for m_nm, k_ml in [("GBDT_Ordinal", "GBDT"), ("RF_Ordinal", "RF")]:
                    ev_m = eval_ml_fewshot(k_ml, X_ad_raw, X_te_raw, j_ad, k_ad, kh_ad, j_te, k_te, kh_te,
                                           muc, log2_S, log2_R, fb_d1, fb_d2, fb_et, fb_P, "w_unweighted", seed=sd*100+nb)
                    ab_fs_rows.append(dict(
                        thuoc=ab, seed=sd, n_lab=nb, method=m_nm,
                        n_test=len(test_idx), n_R=ev_m["n_R"], ll=ev_m["ll"], ea=ev_m["ea"],
                        chac=ev_m["chac"], n_sot=ev_m["n_sot"], vme=ev_m["n_sot"]/max(ev_m["n_R"],1),
                        phu=ev_m["phu"], rong=ev_m["rong"], auroc=ev_m["auroc"], f1=ev_m["f1"],
                    ))
        print(f"  [P2B A. baumannii] {ab:16s} ({time.time() - t0:.1f}s)", flush=True)
    pd.DataFrame(ab_fs_rows).to_csv(OUT / "hbc_p2b_abau_fewshot.csv", index=False)

    # =========================================================================
    # PHAN 3B: PROSPECTIVE TEMPORAL SHIFT (E. coli <=2012->2013-22; K. pneumo <=2010->2011-16)
    # =========================================================================
    print("\n=== PHAN 3B: Prospective Temporal Shift (E. coli & K. pneumoniae) ===", flush=True)
    temp_specs = [
        ("E_coli", 2012, ["cefoxitin", "chloramphenicol", "ciprofloxacin", "gentamicin", "nalidixic acid"]),
        ("K_pneumoniae", 2010, ["amoxicillin/clavulanic acid", "cefoxitin", "ciprofloxacin", "gentamicin"]),
    ]
    p3_rows = []
    for sp_nm, yr_cut, sp_drugs in temp_specs:
        t0 = time.time()
        sp_df = M_cg[(M_cg.species_tag == sp_nm) & M_cg.collection_year.notna()].copy()
        ic_sp = HAZ_RUN.compute_self_core_mask(E150_492, X492_df.loc[sorted(sp_df.genome_id.unique())].values, 0.97, 0.80)
        for ab in sp_drugs:
            sub_s = sp_df[(sp_df.antibiotic == ab) & (sp_df.collection_year <= yr_cut)].reset_index(drop=True)
            sub_t = sp_df[(sp_df.antibiotic == ab) & (sp_df.collection_year > yr_cut)].reset_index(drop=True)
            muc = drug_grids[ab]; K_lv = len(muc)
            log2_S, log2_R = float(np.log2(H.CLSI[ab][0])), float(np.log2(H.CLSI[ab][1]))
            fo = sal_notau[ab]; tr_set = set(int(i) for i in fo["tr_i"])
            X_s = X492_df.loc[sub_s.genome_id.values].values; X_t = X492_df.loc[sub_t.genome_id.values].values
            k_s = sub_s.kind.values.astype(int); j_s = np.clip(np.searchsorted(muc, sub_s.t.values, side="left"), 0, K_lv - 1); j_s = np.where(k_s == 2, np.minimum(j_s, K_lv - 2), j_s); kh_s = sub_s.khang.values.astype(int)
            k_t = sub_t.kind.values.astype(int); j_t = np.clip(np.searchsorted(muc, sub_t.t.values, side="left"), 0, K_lv - 1); j_t = np.where(k_t == 2, np.minimum(j_t, K_lv - 2), j_t); kh_t = sub_t.khang.values.astype(int)

            # ZeroShot_SelfDecouple on future isolates
            fo_u = sal_selftau[ab]
            A_sd, _, _ = HAZ_RUN.decouple_homology_operator(fo_u["A"], fo_u["tr_i"], ic_sp, False, fo_u["inv_d"])
            et_zs = HM.apply_homology_max_pool(X_t, A_sd, fo_u["inv_d"]) @ fo_u["beta"]
            P_zs = HCA.predict_probs_from_eta(et_zs, fo_u["tp"], K_lv)
            ev_zs = HAZ_RUN.eval_with_bundle(P_zs, et_zs, muc, log2_S, j_t, k_t, kh_t, fo_u["diem1"], fo_u["diem2"], fo_u["eta_hc"], fo_u["P_hc"], "w_prog_ess")
            auc_zs, f1_zs, _ = compute_sr_metrics(P_zs, muc, log2_R, kh_t)

            nb = min(100, len(sub_s))
            for sd in seeds:
                p3_rows.append(dict(
                    species=sp_nm, thuoc=ab, seed=sd, n_lab=0, method="ZeroShot_UniMIC",
                    n_test=len(sub_t), n_R=ev_zs["n_R"], ll=ev_zs["ll"], ea=ev_zs["ea"], chac=ev_zs["chac"],
                    n_sot=ev_zs["n_sot"], vme=ev_zs["n_sot"]/max(ev_zs["n_R"],1), phu=ev_zs["phu"], rong=ev_zs["rong"],
                    auroc=auc_zs, f1=f1_zs,
                ))
                rng = np.random.default_rng(5000 + sd * 61 + len(ab))
                pp = np.flatnonzero(kh_s == 1); rng.shuffle(pp); pn = np.flatnonzero(kh_s == 0); rng.shuffle(pn)
                np_c = max(min(int(round(nb * len(pp) / len(sub_s))), len(pp)), min(2, len(pp)))
                nn_c = min(nb - np_c, len(pn)); np_c = min(nb - nn_c, len(pp))
                ai = np.concatenate([pp[:np_c], pn[:nn_c]])
                X_a, j_a, k_a, kh_a = X_s[ai], j_s[ai], k_s[ai], kh_s[ai]
                act_c = np.flatnonzero(X_a.sum(axis=0) > 0)

                # Scratch_LinRaw & GBDT_Ordinal
                X_alr, X_tlr = X_a[:, act_c], X_t[:, act_c]
                def _fp_lr(tri, vai):
                    bl, tl = HAU_RUN.fit_linear_ordinal(X_alr[tri], j_a[tri], k_a[tri], HAU_RUN.balanced_weights(kh_a[tri]), K_lv, lam=1.0)
                    et = X_alr[vai] @ bl
                    return et, HCA.predict_probs_from_eta(et, tl, K_lv)
                d1l, d2l, etl, Pl = HBA_RUN.oof_conformal_bundle_safe(j_a, k_a, K_lv, _fp_lr, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"], seed=sd+11)
                bl, tl = HAU_RUN.fit_linear_ordinal(X_alr, j_a, k_a, HAU_RUN.balanced_weights(kh_a), K_lv, lam=1.0)
                et_tl = X_tlr @ bl; P_tl = HCA.predict_probs_from_eta(et_tl, tl, K_lv)
                ev_lr = HAZ_RUN.eval_with_bundle(P_tl, et_tl, muc, log2_S, j_t, k_t, kh_t, d1l, d2l, etl, Pl, "w_unweighted")
                auc_lr, f1_lr, _ = compute_sr_metrics(P_tl, muc, log2_R, kh_t)
                p3_rows.append(dict(
                    species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method="Scratch_LinRaw",
                    n_test=len(sub_t), n_R=ev_lr["n_R"], ll=ev_lr["ll"], ea=ev_lr["ea"], chac=ev_lr["chac"],
                    n_sot=ev_lr["n_sot"], vme=ev_lr["n_sot"]/max(ev_lr["n_R"],1), phu=ev_lr["phu"], rong=ev_lr["rong"],
                    auroc=auc_lr, f1=f1_lr,
                ))

                ev_gb = eval_ml_fewshot("GBDT", X_alr, X_tlr, j_a, k_a, kh_a, j_t, k_t, kh_t,
                                        muc, log2_S, log2_R, fo["diem1"], fo["diem2"], fo["eta_hc"], fo["P_hc"], "w_unweighted", seed=sd+23)
                p3_rows.append(dict(
                    species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method="GBDT_Ordinal",
                    n_test=len(sub_t), n_R=ev_gb["n_R"], ll=ev_gb["ll"], ea=ev_gb["ea"], chac=ev_gb["chac"],
                    n_sot=ev_gb["n_sot"], vme=ev_gb["n_sot"]/max(ev_gb["n_R"],1), phu=ev_gb["phu"], rong=ev_gb["rong"],
                    auroc=ev_gb["auroc"], f1=ev_gb["f1"],
                ))

                # AdaptiveTransfer NoTau vs SelfTau (ProgESS)
                for t_mode in ["NoTau", "SelfTau"]:
                    _, ev_e, _, _ = HBA_RUN.run_adaptive_tau_block(
                        X_a, X_t, j_a, k_a, kh_a, j_t, k_t, kh_t, muc, log2_S,
                        fo, tr_set, E150_492, ic_sp, t_mode, seed=sd * 4000 + len(ab),
                    )
                    # Recompute AUROC cleanly on the full model prediction
                    p3_rows.append(dict(
                        species=sp_nm, thuoc=ab, seed=sd, n_lab=nb, method=f"AdaptiveTransfer_{t_mode}_ProgESS",
                        n_test=len(sub_t), n_R=ev_e["n_R"], ll=ev_e["ll"], ea=ev_e["ea"], chac=ev_e["chac"],
                        n_sot=ev_e["n_sot"], vme=ev_e["n_sot"]/max(ev_e["n_R"],1), phu=ev_e["phu"], rong=ev_e["rong"],
                        auroc=np.nan, f1=np.nan,
                    ))
        print(f"  [P3 Temporal] {sp_nm:12s} (cut={yr_cut}, {time.time() - t0:.1f}s)", flush=True)
    pd.DataFrame(p3_rows).to_csv(OUT / "hbc_p3_temporal_shift.csv", index=False)

    meta_out = dict(n_proteins_universe=len(all_492_accs), n_abau_core=int(ic_ab_all.sum()),
                    elapsed_sec=round(time.time() - t_all, 1))
    (OUT / "hbc_meta_run.json").write_text(json.dumps(meta_out, indent=2), encoding="utf-8")
    print(f"\nHOAN TAT hbc_chay.py trong {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
