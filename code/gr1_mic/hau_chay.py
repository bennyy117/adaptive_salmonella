"""Chay toan bo dot HAU (Y tuong 1: BPE + Cross-Attention thuoc-protein;
Y tuong 2: Do thi du 66 gene voi nhung hai thanh phan [e_state(0/1) || z_prot(v)]).

Chot truoc tai results/mic_bpe_graph_20270224/PREREGISTRATION_HAU.md.
Khong ro ri tap test (G0b): BPE, SVD, chuan hoa va do thi dong xuat hien fit thuan tren train.
"""
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))

import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import conformal_trong_so as W                           # noqa: E402
import hag_chay as HC                                    # noqa: E402
import hah_kha_thi as HH                                 # noqa: E402
import hal_allele as HA                                  # noqa: E402
import hal_dem as HD                                     # noqa: E402
import hau_bpe as HB                                     # noqa: E402
import hau_cross_attn as HCA                             # noqa: E402
import hau_dual_graph as HDG                             # noqa: E402

OUT = ROOT / "results/mic_bpe_graph_20270224"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
HAL = ROOT / "results/mic_ghep_ngoai_20270222"


def read_fasta(path: Path):
    seqs = {}
    cur, buf = None, []
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            if cur is not None:
                seqs[cur] = "".join(buf)
            cur, buf = ln[1:].split()[0], []
        elif ln.strip():
            buf.append(ln.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


def prot_causal_drugs(prod, kh):
    """Anh xa tinh nhan qua protein -> nhom thuoc tu chu giai NCBI (chi dung DE CHAM, KHONG dung luc fit)."""
    p = (str(prod) + " " + str(kh)).lower()
    ds = set()
    if any(w in p for w in ["class c", "cmy", "fox", "dha", "ampc", "carbapenem", "kpc", "ndm"]):
        ds |= {"AUG", "FOX"}
    if any(w in p for w in ["chloramphenicol", "florfenicol", "flor", "cmla", "cata", "catb"]):
        ds.add("CHL")
    if any(w in p for w in ["sulfonamide", "dihydropteroate", "sul1", "sul2", "sul3"]):
        ds.add("FIS")
    if any(w in p for w in ["quinolone", "qnr", "gyra", "gyrb", "parc"]):
        ds |= {"CIP", "NAL"}
    if any(w in p for w in ["aac(3)", "ant(2", "grda", "arma", "rmt", "n(3)-acetyl", "2''-nucleotidyl"]):
        ds.add("GEN")
    return ds


def balanced_weights(khang):
    """Trong so can bang lop (tinh thuan trong tap huan luyen, giong bo_du_doan_mic)."""
    k = np.asarray(khang, dtype=int)
    n1 = int(k.sum())
    n0 = len(k) - n1
    if n1 == 0 or n0 == 0:
        return np.ones(len(k), dtype=np.float64)
    w = np.where(k == 1, len(k) / (2.0 * n1), len(k) / (2.0 * n0))
    return w.astype(np.float64)


def censored_ll_eval(P, j, kind):
    """Log-likelihood co kiem duyet trung binh tren moi quan sat (0=exact, 1=left<=, 2=right>)."""
    N, K = P.shape
    S = np.cumsum(P, axis=1)
    p = np.empty(N, dtype=np.float64)
    for i in range(N):
        ji = int(j[i])
        ki = int(kind[i])
        if ki == 0:
            p[i] = P[i, ji]
        elif ki == 1:
            p[i] = S[i, ji]
        elif ki == 2:
            p[i] = max(1.0 - S[i, ji], 1e-15)
        else:
            raise ValueError(f"Invalid kind: {ki}")
    return float(np.mean(np.log(np.maximum(p, 1e-15))))


def essential_agreement(P, j, kind):
    cx = kind == 0
    if not cx.any():
        return np.nan
    pred = np.argmax(P[cx], axis=1)
    return float(np.mean(np.abs(pred - j[cx]) <= 1))


def conformal_upper_calls(P_te, muc, log2_S, cal_scores, w_hc, w_te, alpha=0.10):
    """Can tren conformal mot phia co trong so (chuan Tibshirani 2019 / bo_du_doan_mic)."""
    F = np.cumsum(P_te, axis=1)
    F_prev = np.hstack([np.zeros((len(P_te), 1)), F[:, :-1]])
    K = len(muc)
    U = np.zeros(len(P_te), dtype=int)
    for i in range(len(P_te)):
        q = W.nguong_co_trong_so(cal_scores, w_hc, float(w_te[i]), alpha=alpha)
        if not np.isfinite(q):
            U[i] = K - 1
        else:
            ok = np.flatnonzero(F_prev[i] <= q + 1e-12)
            U[i] = int(ok[-1]) if len(ok) else K - 1
    mt = muc[U]
    return (mt <= log2_S).astype(int), mt


def fit_linear_ordinal(X_tr, j, kind, w, K_levels, lam=1.0):
    """Mo hinh tuyen tinh co kiem duyet chuan (cung ham muc tieu va phat L2=1.0)."""
    P_dim = X_tr.shape[1]
    n_th = K_levels - 1
    theta0 = np.zeros(P_dim + n_th, dtype=np.float64)
    theta0[P_dim] = -1.0

    def fg(th):
        beta = th[:P_dim]
        tp = th[P_dim:]
        eta = X_tr @ beta
        nll, d_eta, d_tp = HCA._censored_nll_and_grad(eta, j, kind, tp, w, K_levels)
        reg = 0.5 * lam * float(np.sum(beta * beta))
        d_beta = X_tr.T @ d_eta + lam * beta
        return nll + reg, np.concatenate([d_beta, d_tp])

    res = minimize(fg, theta0, method="L-BFGS-B", jac=True,
                   options={"maxiter": 250, "ftol": 1e-9, "gtol": 1e-6})
    return res.x[:P_dim], res.x[P_dim:]


def build_genome_protein_matrix(sp, genome_ids, accs):
    """Ma tran nhi phan (len(genome_ids), len(accs)) tu hag_sp_gene_ndaro.csv."""
    acc_idx = {a: i for i, a in enumerate(accs)}
    gid_idx = {g: i for i, g in enumerate(genome_ids)}
    M = np.zeros((len(genome_ids), len(accs)), dtype=np.float64)
    sub = sp[sp.genome_id.isin(gid_idx) & sp.source_id.isin(acc_idx)]
    rows = sub.genome_id.map(gid_idx).values
    cols = sub.source_id.map(acc_idx).values
    M[rows, cols] = 1.0
    return M


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_start = time.time()

    # === 0. CONG G0a: KIEM DAO HAM GIAI TICH TRUOC KHI CHAY ===
    rel_ca, diff_ca = HCA.check_gradient_g0a()
    errs_dg = HDG.check_gradient_g0a()
    print(f"[G0a] BPE-CrossAttn grad_err={rel_ca:.2e} fast_diff={diff_ca:.2e}", flush=True)
    print(f"[G0a] DualEmbGraph grad_errs={ {k: f'{v:.2e}' for k, v in errs_dg.items()} }", flush=True)

    # === 1. DOC DU LIEU ===
    seqs = read_fasta(OUT / "ndaro_179_proteins.fasta")
    meta = pd.read_csv(OUT / "ndaro_179_meta.csv")
    smi_df = pd.read_csv(OUT / "drug_smiles.csv")
    sp = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype={"genome_id": str})
    p1a_df = pd.read_csv(HAG / "hag_dac_trung_P1a.csv", dtype={"genome_id": str}).set_index("genome_id")
    alB = pd.read_csv(HAL / "hal_allele_bo_gen_B.csv", dtype={"genome_id": str}).set_index("genome_id")

    accs = meta.source_id.tolist()
    meta["causal_drugs"] = [sorted(prot_causal_drugs(r["product"], r["ky_hieu"])) for _, r in meta.iterrows()]

    # Cohort huan luyen (1.677 bo gen, 8 serovar) va du lieu ngoai (10 serovar moi + 3 doi chung)
    lab, _ = HC.huan_luyen(None)
    lab["genome_id"] = lab.genome_id.astype(str)
    M_ext = HD.gan_nhan(HD.du_lieu_test())
    M_ext["genome_id"] = M_ext.genome_id.astype(str)
    M_moi = M_ext[M_ext.tap == "moi"].copy()

    drugs = list(HD.BAY)  # 7 thuoc co diem gay CLSI
    all_gids = sorted(set(lab.genome_id) | set(M_ext.genome_id))
    X179_df = pd.DataFrame(build_genome_protein_matrix(sp, all_gids, accs), index=all_gids, columns=accs)

    # Chon N=66 protein huan luyen (n_train_1677 >= 3) cho Y tuong 2 — thuan tren tap huan luyen
    tr_prots_99 = meta[meta.n_train_1677 >= 1].source_id.tolist()
    nodes_66 = meta[meta.n_train_1677 >= 3].source_id.tolist()
    unseen_48 = meta[(meta.n_train_1677 == 0) & (meta.n_unseen10 > 0)].source_id.tolist()
    print(f"Prots: total={len(accs)}, train>=1={len(tr_prots_99)}, nodes>=3={len(nodes_66)}, unseen48={len(unseen_48)}", flush=True)

    # === 2. FIT BPE TOKENIZER (THUAN TREN TRAIN — G0b) ===
    bpe_drug = HB.BPETokenizer(target_vocab_size=64, mode="smiles").fit(smi_df.smiles.tolist())
    bpe_prot = HB.BPETokenizer(target_vocab_size=128, mode="protein").fit([seqs[a] for a in tr_prots_99])
    kmer_prot = HB.KmerTokenizer(k=3, max_vocab=256).fit([seqs[a] for a in tr_prots_99])

    # Xao tron trinh tu dinh danh (co dinh theo md5(source_id))
    shuf_seqs = {}
    for a in accs:
        sd = int(hashlib.md5(a.encode()).hexdigest()[:8], 16)
        shuf_seqs[a] = HB.shuffle_sequence(seqs[a], sd)
    bpe_shuf = HB.BPETokenizer(target_vocab_size=128, mode="protein").fit([shuf_seqs[a] for a in tr_prots_99])

    print(f"Vocab sizes: drug_BPE={len(bpe_drug.id_to_tok)}, prot_BPE={len(bpe_prot.id_to_tok)}, "
          f"kmer3={len(kmer_prot.id_to_tok)}, shuf_BPE={len(bpe_shuf.id_to_tok)}", flush=True)
    print("Top 15 learned drug SMILES BPE merges:", [m[2] for m in bpe_drug.merges[:15]], flush=True)
    print("Top 15 learned protein BPE merges:", [m[2] for m in bpe_prot.merges[:15]], flush=True)

    # Ma hoa 7 thuoc & 179 protein
    smi_map = dict(zip(smi_df.drug, smi_df.smiles))
    drug_ids_raw = [bpe_drug.encode(smi_map[ab]) for ab in drugs]
    drug_toks = HCA.compress_tokens(drug_ids_raw)

    prot_toks_bpe = HCA.compress_tokens([bpe_prot.encode(seqs[a]) for a in accs])
    prot_toks_kmer = HCA.compress_tokens([kmer_prot.encode(seqs[a]) for a in accs])
    prot_toks_shuf = HCA.compress_tokens([bpe_shuf.encode(shuf_seqs[a]) for a in accs])

    # Luoi muc dilution co dinh theo tung thuoc tren cohort (dung chuan chay_hi.luoi!)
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
    # PHAN 1: Y TUONG 1 — DA THUOC BPE + CROSS-ATTENTION THUOC-PROTEIN
    # =========================================================================
    print("\n=== PHAN 1: Y TUONG 1 (BPE-CrossAttn vs Kmer3-CrossAttn vs ShufSeq-CrossAttn) ===", flush=True)

    def make_multidrug_datasets(hold_serovar=None):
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
            w_tr = balanced_weights(khang[m_tr])
            ds_tr.append(dict(ab=ab, X_prot=X_all[m_tr], j=j[m_tr], kind=kind[m_tr],
                              w=w_tr, K_levels=K_lv, gids=g.genome_id.values[m_tr]))
            ds_te.append(dict(ab=ab, X_prot=X_all[m_te], j=j[m_te], kind=kind[m_te],
                              khang=khang[m_te], K_levels=K_lv, gids=g.genome_id.values[m_te]))
        return ds_tr, ds_te

    arms_p1 = [
        ("BPE_CrossAttn", len(bpe_prot.id_to_tok), prot_toks_bpe),
        ("Kmer3_CrossAttn", len(kmer_prot.id_to_tok), prot_toks_kmer),
        ("ShufSeq_CrossAttn", len(bpe_shuf.id_to_tok), prot_toks_shuf),
    ]

    serovars = sorted(lab.serovar.unique().tolist())
    p1_loso_rows = []
    # Luu diem hieu chuan cheo dong (mot phia) de ap dung conformal tren 10 serovar moi cho BPE_CrossAttn
    cal_p1 = {arm[0]: {ab: ([], []) for ab in drugs} for arm in arms_p1}

    for sv in serovars:
        t0 = time.time()
        ds_tr, ds_te = make_multidrug_datasets(hold_serovar=sv)
        for name, v_p, p_toks in arms_p1:
            mod = HCA.MultiDrugBPECrossAttn(len(bpe_drug.id_to_tok), v_p, h_dim=12, lam=1.0, seed=42)
            mod.fit(drug_toks, p_toks, ds_tr, maxiter=250)
            S_mat = mod.score_pairs(drug_toks, p_toks)
            for d_i, ab in enumerate(drugs):
                te = ds_te[d_i]
                if len(te["j"]) == 0:
                    continue
                eta_te = te["X_prot"] @ S_mat[d_i]
                P_te = HCA.predict_probs_from_eta(eta_te, mod.taus_[d_i], te["K_levels"])
                ll = censored_ll_eval(P_te, te["j"], te["kind"])
                ea = essential_agreement(P_te, te["j"], te["kind"])
                p1_loso_rows.append(dict(arm=name, serovar=sv, thuoc=ab, n=len(te["j"]),
                                         ll=ll, ea=ea, converged=int(mod.converged_)))
                # Luu diem lech mot phia F(j-1) tren cac quan sat doc chinh xac cua serovar sv
                cx = te["kind"] == 0
                if cx.sum() >= 20:
                    F = np.cumsum(P_te[cx], axis=1)
                    jj = te["j"][cx]
                    sc_1 = np.where(jj > 0, F[np.arange(len(jj)), np.maximum(jj - 1, 0)], 0.0)
                    cal_p1[name][ab][0].append(sc_1)
                    cal_p1[name][ab][1].append(p1a_df.loc[te["gids"][cx]].values)
        print(f"  [P1 LOSO] hold={sv:14s} ({time.time() - t0:.1f}s)", flush=True)

    p1_loso_df = pd.DataFrame(p1_loso_rows)
    p1_loso_df.to_csv(OUT / "hau_p1_loso.csv", index=False)

    # Full cohort fit -> Zero-shot 48 protein moi + 179 protein AUROC + External 10 serovar + Attention map
    ds_full, _ = make_multidrug_datasets(hold_serovar=None)
    p1_full_models = {}
    p1_scores_rows = []
    p1_ext_rows = []

    idx_unseen48 = [i for i, a in enumerate(accs) if a in set(unseen_48)]
    # Phan loai 17 protein nhan qua moi thanh "tuong dong bien the" vs "ho moi (0 mau trong ho)"
    novel_fold_syms = {"armA", "catA1", "catA2", "gyrB"}
    unseen_hom_idx = [i for i in idx_unseen48 if str(meta.iloc[i].ky_hieu) not in novel_fold_syms]
    unseen_nov_idx = [i for i in idx_unseen48 if str(meta.iloc[i].ky_hieu) in novel_fold_syms]

    zs_summary = {}
    for name, v_p, p_toks in arms_p1:
        t0 = time.time()
        mod = HCA.MultiDrugBPECrossAttn(len(bpe_drug.id_to_tok), v_p, h_dim=12, lam=1.0, seed=42)
        mod.fit(drug_toks, p_toks, ds_full, maxiter=300)
        p1_full_models[name] = mod
        S = mod.score_pairs(drug_toks, p_toks)  # (7, 179)

        # Save all (drug, protein) scores
        for d_i, ab in enumerate(drugs):
            ma = HA.MA[ab]
            for p_i, acc in enumerate(accs):
                y_c = int(ma in meta.iloc[p_i]["causal_drugs"])
                p1_scores_rows.append(dict(
                    arm=name, thuoc=ab, ma=ma, source_id=acc,
                    ky_hieu=meta.iloc[p_i].ky_hieu,
                    n_train=int(meta.iloc[p_i].n_train_1677),
                    n_unseen10=int(meta.iloc[p_i].n_unseen10),
                    causal=y_c, score=float(S[d_i, p_i]),
                ))

        # 1. Zero-shot AUROC on 48 unseen proteins x 7 drugs = 336 pairs
        y_zs, s_zs = [], []
        y_hom, s_hom = [], []
        y_nov, s_nov = [], []
        per_drug_all_auc = {}
        for d_i, ab in enumerate(drugs):
            ma = HA.MA[ab]
            y_all_d = np.array([int(ma in meta.iloc[p_i]["causal_drugs"]) for p_i in range(len(accs))])
            if y_all_d.sum() >= 2:
                per_drug_all_auc[ab] = float(roc_auc_score(y_all_d, S[d_i]))
            for p_i in idx_unseen48:
                yc = int(ma in meta.iloc[p_i]["causal_drugs"])
                y_zs.append(yc); s_zs.append(S[d_i, p_i])
                if p_i in unseen_hom_idx:
                    y_hom.append(yc); s_hom.append(S[d_i, p_i])
                if p_i in unseen_nov_idx or yc == 0:
                    if p_i in unseen_nov_idx or (p_i in idx_unseen48 and yc == 0):
                        y_nov.append(yc); s_nov.append(S[d_i, p_i])

        zs_summary[name] = dict(
            zs_all48_auc=float(roc_auc_score(y_zs, s_zs)),
            zs_all48_pos=int(sum(y_zs)),
            zs_all48_n=len(y_zs),
            zs_homolog_auc=float(roc_auc_score(y_hom, s_hom)),
            zs_homolog_pos=int(sum(y_hom)),
            zs_novelfold_auc=float(roc_auc_score(y_nov, s_nov)),
            zs_novelfold_pos=int(sum(y_nov)),
            all179_mean_drug_auc=float(np.mean(list(per_drug_all_auc.values()))),
            per_drug_auc=per_drug_all_auc,
            converged=bool(mod.converged_),
        )

        # 2. External 10 unseen serovars evaluation (LL, EA, conformal calls/misses)
        for d_i, ab in enumerate(drugs):
            ma = HA.MA[ab]
            muc = drug_grids[ab]
            K_lv = len(muc)
            smax, rmin = H.CLSI[ab]
            log2_S = float(np.log2(smax))
            sub_m = M_moi[M_moi.antibiotic == ab].copy()
            sc_cal = np.concatenate(cal_p1[name][ab][0])
            X_hc_30 = np.vstack(cal_p1[name][ab][1])
            for sv, gsv in sub_m.groupby("nhom"):
                gids = gsv.genome_id.values
                X_te_179 = X179_df.loc[gids].values
                X_te_30 = p1a_df.loc[gids].values
                eta_te = X_te_179 @ S[d_i]
                P_te = HCA.predict_probs_from_eta(eta_te, mod.taus_[d_i], K_lv)
                kind_te = gsv.kind.values.astype(int)
                j_te = np.clip(np.searchsorted(muc, gsv.t.values, side="left"), 0, K_lv - 1)
                j_te = np.where(kind_te == 2, np.minimum(j_te, K_lv - 2), j_te)
                khang_te = gsv.khang.values.astype(int)
                mang_te = alB.loc[gids, ma].values.astype(int)
                w_hc, w_te = W.ti_so_mat_do(X_hc_30, X_te_30)
                chac, _ = conformal_upper_calls(P_te, muc, log2_S, sc_cal, w_hc, w_te, alpha=0.10)
                ghep = chac & (mang_te == 0)
                p1_ext_rows.append(dict(
                    arm=name, thuoc=ab, serovar=sv, n=len(gsv), n_R=int(khang_te.sum()),
                    ll=censored_ll_eval(P_te, j_te, kind_te),
                    ea=essential_agreement(P_te, j_te, kind_te),
                    n_chac=int(chac.sum()), n_sot=int((chac & (khang_te == 1)).sum()),
                    n_ghep_chac=int(ghep.sum()), n_ghep_sot=int((ghep & (khang_te == 1)).sum()),
                ))
        print(f"  [P1 FULL] {name:18s} zs_auc={zs_summary[name]['zs_all48_auc']:.4f} "
              f"(hom={zs_summary[name]['zs_homolog_auc']:.4f}, nov={zs_summary[name]['zs_novelfold_auc']:.4f}) "
              f"all179_auc={zs_summary[name]['all179_mean_drug_auc']:.4f} ({time.time() - t0:.1f}s)", flush=True)

    pd.DataFrame(p1_scores_rows).to_csv(OUT / "hau_p1_protein_scores.csv", index=False)
    p1_ext_df = pd.DataFrame(p1_ext_rows)
    p1_ext_df.to_csv(OUT / "hau_p1_ext10.csv", index=False)

    # 3. Trich xuat ban do Cross-Attention muc token (Y tuong 1) cho 4 cap co che kinh dien
    # + kiem do tap trung chu y vao motif hoat dong cua beta-lactamase lop C (blaCMY-2: S.SK, Y.N, KTG)
    mod_bpe = p1_full_models["BPE_CrossAttn"]
    attn_examples = []
    target_pairs = [
        ("cefoxitin", "WP_000976514.1", "blaCMY-2 (Class C beta-lactamase)"),
        ("amoxicillin/clavulanic acid", "WP_000976514.1", "blaCMY-2 (Class C beta-lactamase)"),
        ("chloramphenicol", meta[meta.ky_hieu == "floR"].sort_values("n_train_1677", ascending=False).iloc[0].source_id, "floR (MFS efflux)"),
        ("sulfisoxazole", meta[meta.ky_hieu == "sul2"].sort_values("n_train_1677", ascending=False).iloc[0].source_id, "sul2 (DHPS)"),
        ("gentamicin", meta[meta.ky_hieu == "grdA"].sort_values("n_train_1677", ascending=False).iloc[0].source_id, "grdA (gentamicin)"),
        ("gentamicin", meta[meta.ky_hieu == "ant(2'')-Ia"].sort_values("n_train_1677", ascending=False).iloc[0].source_id, "ant(2'')-Ia (gentamicin)"),
    ]
    for ab, acc, desc in target_pairs:
        d_ids, d_toks, _ = bpe_drug.encode_with_spans(smi_map[ab])
        p_ids, p_toks, p_spans = bpe_prot.encode_with_spans(seqs[acc])
        A, contrib = mod_bpe.attention_map(d_ids, p_ids)
        # Top-6 positive-contribution (drug_tok, prot_tok) pairs
        flat_idx = np.argsort(contrib.ravel())[::-1][:8]
        top_pairs = []
        seen_p = set()
        for fi in flat_idx:
            ai, bi = divmod(int(fi), len(p_ids))
            key = (d_toks[ai], p_toks[bi], p_spans[bi])
            if key in seen_p:
                continue
            seen_p.add(key)
            top_pairs.append(dict(
                drug_tok=d_toks[ai], prot_tok=p_toks[bi],
                aa_start=int(p_spans[bi][0]) + 1, aa_end=int(p_spans[bi][1]),
                attn_weight=round(float(A[ai, bi]), 4),
                contrib=round(float(contrib[ai, bi]), 4),
            ))
            if len(top_pairs) >= 6:
                break
        # Check Class C catalytic motif overlap for blaCMY-2 (SVSK, YAN, KTG)
        motif_info = None
        if acc == "WP_000976514.1":
            seq_cmy = seqs[acc]
            motifs = []
            for m in ["SVSK", "YAN", "KTG"]:
                pos = seq_cmy.find(m)
                if pos >= 0:
                    motifs.append((m, pos, pos + len(m)))
            # Marginal attention mass on protein positions (mean across drug tokens)
            marg = A.mean(axis=0)  # (L_p,)
            in_win = np.zeros(len(p_spans), dtype=bool)
            for _, ms, me in motifs:
                for bi, (ps, pe) in enumerate(p_spans):
                    if pe >= ms - 5 and ps <= me + 5:
                        in_win[bi] = True
            frac_tok = float(in_win.mean())
            attn_mass = float(marg[in_win].sum())
            motif_info = dict(
                motifs=[{"motif": m, "aa_1idx": f"{ms+1}-{me}"} for m, ms, me in motifs],
                window_token_frac=round(frac_tok, 4),
                window_attn_mass=round(attn_mass, 4),
                enrichment=round(attn_mass / max(frac_tok, 1e-9), 3),
            )
        attn_examples.append(dict(
            drug=ab, source_id=acc, desc=desc,
            total_score=round(float(contrib.sum()), 4),
            n_drug_bpe=len(d_ids), n_prot_bpe=len(p_ids),
            top_pairs=top_pairs, motif_check=motif_info,
        ))
    (OUT / "hau_p1_attention_examples.json").write_text(json.dumps(attn_examples, indent=2), encoding="utf-8")

    # =========================================================================
    # PHAN 2: Y TUONG 2 — DO THI DU 66 GENE VOI NHUNG HAI THANH PHAN
    # =========================================================================
    print("\n=== PHAN 2: Y TUONG 2 (Do thi du 66 gene: Lin66, NoGraph, GCN, ResGCN, ShufGraph, ShufProt) ===", flush=True)

    # Xay dung dac trung protein Z_66 (46 iFeature + 16 BPE_SVD + 16 Kmer3_SVD = 78 dims), fit thuan tren train
    train_seqs_99 = [seqs[a] for a in tr_prots_99]
    node_seqs_66 = [seqs[a] for a in nodes_66]
    Z66_real = HB.build_protein_embeddings(train_seqs_99, node_seqs_66, bpe_prot, kmer_prot, 16, 16)
    rng_shufp = np.random.default_rng(2026)
    perm_p = rng_shufp.permutation(len(nodes_66))
    Z66_shuf = Z66_real[perm_p].copy()
    np.save(OUT / "hau_Z66_real.npy", Z66_real)
    print(f"Z66_real shape={Z66_real.shape} (iFeature 46 + BPE_SVD 16 + Kmer3_SVD 16)", flush=True)

    X66_df = X179_df[nodes_66]
    p2_loso_rows = []
    p2_ext_rows = []
    p2_dilute_rows = []

    idx_flor = nodes_66.index(meta[meta.ky_hieu == "floR"].sort_values("n_train_1677", ascending=False).iloc[0].source_id)
    idx_sul2 = nodes_66.index(meta[meta.ky_hieu == "sul2"].sort_values("n_train_1677", ascending=False).iloc[0].source_id)

    for ab in drugs:
        t0 = time.time()
        ma = HA.MA[ab]
        g, muc, j_all, kind_all, khang_all = coh_by_drug[ab]
        K_lv = len(muc)
        smax, _ = H.CLSI[ab]
        log2_S = float(np.log2(smax))
        X66_all = X66_df.loc[g.genome_id.values].values

        # Calib storage per arm for external 10 serovars conformal
        arm_names_p2 = ["Lin66", "DualEmb_NoGraph", "DualEmb_GCN", "DualEmb_ResGCN",
                        "DualEmb_ShufGraph", "DualEmb_ShufProt"]
        cal_p2 = {an: ([], []) for an in arm_names_p2}

        for sv in serovars:
            m_te = (g.serovar.values == sv)
            m_tr = ~m_te
            if m_te.sum() < 20 or m_tr.sum() < 120:
                continue
            X_tr, X_te = X66_all[m_tr], X66_all[m_te]
            j_tr, j_te = j_all[m_tr], j_all[m_te]
            k_tr, k_te = kind_all[m_tr], kind_all[m_te]
            w_tr = balanced_weights(khang_all[m_tr])
            # Do thi dong xuat hien va do thi xao canh tinh THUAN tren fold huan luyen (G0b)
            A_gcn, A_off, adj_raw = HDG.build_cooccurrence_graph(X_tr, npmi_min=0.30, min_co=5)
            _, A_shuf_off, _ = HDG.rewire_degree_preserving(adj_raw, seed=101 + len(sv))

            # Fit 6 nhanh
            beta_l, tp_l = fit_linear_ordinal(X_tr, j_tr, k_tr, w_tr, K_lv, lam=1.0)
            P_lin = HCA.predict_probs_from_eta(X_te @ beta_l, tp_l, K_lv)

            m_ng = HDG.DualEmbGraphOrdinal(len(nodes_66), Z66_real.shape[1], 8, 16, "nograph", 1.0, 42).fit(
                X_tr, Z66_real, np.eye(len(nodes_66)), j_tr, k_tr, w_tr, K_lv, maxiter=250)
            m_gc = HDG.DualEmbGraphOrdinal(len(nodes_66), Z66_real.shape[1], 8, 16, "gcn", 1.0, 42).fit(
                X_tr, Z66_real, A_gcn, j_tr, k_tr, w_tr, K_lv, maxiter=250)
            m_rg = HDG.DualEmbGraphOrdinal(len(nodes_66), Z66_real.shape[1], 8, 16, "resgcn", 1.0, 42).fit(
                X_tr, Z66_real, A_off, j_tr, k_tr, w_tr, K_lv, maxiter=250)
            m_sg = HDG.DualEmbGraphOrdinal(len(nodes_66), Z66_real.shape[1], 8, 16, "resgcn", 1.0, 42).fit(
                X_tr, Z66_real, A_shuf_off, j_tr, k_tr, w_tr, K_lv, maxiter=250)
            m_sp = HDG.DualEmbGraphOrdinal(len(nodes_66), Z66_shuf.shape[1], 8, 16, "nograph", 1.0, 42).fit(
                X_tr, Z66_shuf, np.eye(len(nodes_66)), j_tr, k_tr, w_tr, K_lv, maxiter=250)

            preds = [
                ("Lin66", P_lin, np.nan, 1),
                ("DualEmb_NoGraph", m_ng.predict_probs(X_te), 0.0, int(m_ng.converged_)),
                ("DualEmb_GCN", m_gc.predict_probs(X_te), 1.0, int(m_gc.converged_)),
                ("DualEmb_ResGCN", m_rg.predict_probs(X_te), m_rg.gamma_, int(m_rg.converged_)),
                ("DualEmb_ShufGraph", m_sg.predict_probs(X_te), m_sg.gamma_, int(m_sg.converged_)),
                ("DualEmb_ShufProt", m_sp.predict_probs(X_te), 0.0, int(m_sp.converged_)),
            ]
            cx = k_te == 0
            gids_te = g.genome_id.values[m_te]
            for an, P_te, gam, conv in preds:
                p2_loso_rows.append(dict(
                    arm=an, thuoc=ab, serovar=sv, n=len(j_te),
                    ll=censored_ll_eval(P_te, j_te, k_te),
                    ea=essential_agreement(P_te, j_te, k_te),
                    gamma=gam, n_edges=int(adj_raw.sum() // 2), converged=conv,
                ))
                if cx.sum() >= 20:
                    F = np.cumsum(P_te[cx], axis=1)
                    jj = j_te[cx]
                    sc_1 = np.where(jj > 0, F[np.arange(len(jj)), np.maximum(jj - 1, 0)], 0.0)
                    cal_p2[an][0].append(sc_1)
                    cal_p2[an][1].append(p1a_df.loc[gids_te[cx]].values)

        # Full cohort fit -> External 10 unseen serovars + single-gene dilution check (floR / sul2)
        w_full = balanced_weights(khang_all)
        A_gcn_f, A_off_f, adj_f = HDG.build_cooccurrence_graph(X66_all, npmi_min=0.30, min_co=5)
        _, A_shuf_f, _ = HDG.rewire_degree_preserving(adj_f, seed=777)

        beta_f, tp_f = fit_linear_ordinal(X66_all, j_all, kind_all, w_full, K_lv, lam=1.0)
        f_ng = HDG.DualEmbGraphOrdinal(len(nodes_66), Z66_real.shape[1], 8, 16, "nograph", 1.0, 42).fit(
            X66_all, Z66_real, np.eye(len(nodes_66)), j_all, kind_all, w_full, K_lv, maxiter=250)
        f_gc = HDG.DualEmbGraphOrdinal(len(nodes_66), Z66_real.shape[1], 8, 16, "gcn", 1.0, 42).fit(
            X66_all, Z66_real, A_gcn_f, j_all, kind_all, w_full, K_lv, maxiter=250)
        f_rg = HDG.DualEmbGraphOrdinal(len(nodes_66), Z66_real.shape[1], 8, 16, "resgcn", 1.0, 42).fit(
            X66_all, Z66_real, A_off_f, j_all, kind_all, w_full, K_lv, maxiter=250)
        f_sg = HDG.DualEmbGraphOrdinal(len(nodes_66), Z66_real.shape[1], 8, 16, "resgcn", 1.0, 42).fit(
            X66_all, Z66_real, A_shuf_f, j_all, kind_all, w_full, K_lv, maxiter=250)
        f_sp = HDG.DualEmbGraphOrdinal(len(nodes_66), Z66_shuf.shape[1], 8, 16, "nograph", 1.0, 42).fit(
            X66_all, Z66_shuf, np.eye(len(nodes_66)), j_all, kind_all, w_full, K_lv, maxiter=250)

        # Single-gene effect diagnostic: eta(only gene g) - eta(all zeros)
        if ab in ("chloramphenicol", "sulfisoxazole"):
            gi = idx_flor if ab == "chloramphenicol" else idx_sul2
            x0 = np.zeros((1, len(nodes_66)))
            x1 = np.zeros((1, len(nodes_66))); x1[0, gi] = 1.0
            for an, fn in [
                ("Lin66", lambda x: x @ beta_f),
                ("DualEmb_NoGraph", f_ng.predict_eta),
                ("DualEmb_GCN", f_gc.predict_eta),
                ("DualEmb_ResGCN", f_rg.predict_eta),
                ("DualEmb_ShufGraph", f_sg.predict_eta),
                ("DualEmb_ShufProt", f_sp.predict_eta),
            ]:
                eff = float(fn(x1)[0] - fn(x0)[0])
                p2_dilute_rows.append(dict(thuoc=ab, gene="floR" if ab == "chloramphenicol" else "sul2",
                                           arm=an, single_gene_eta=eff))

        sub_m = M_moi[M_moi.antibiotic == ab].copy()
        full_mods = [
            ("Lin66", lambda x: HCA.predict_probs_from_eta(x @ beta_f, tp_f, K_lv), np.nan),
            ("DualEmb_NoGraph", f_ng.predict_probs, 0.0),
            ("DualEmb_GCN", f_gc.predict_probs, 1.0),
            ("DualEmb_ResGCN", f_rg.predict_probs, f_rg.gamma_),
            ("DualEmb_ShufGraph", f_sg.predict_probs, f_sg.gamma_),
            ("DualEmb_ShufProt", f_sp.predict_probs, 0.0),
        ]
        for an, pred_fn, gam in full_mods:
            sc_cal = np.concatenate(cal_p2[an][0])
            X_hc_30 = np.vstack(cal_p2[an][1])
            for sv, gsv in sub_m.groupby("nhom"):
                gids = gsv.genome_id.values
                X_te66 = X66_df.loc[gids].values
                X_te30 = p1a_df.loc[gids].values
                P_te = pred_fn(X_te66)
                kind_te = gsv.kind.values.astype(int)
                j_te = np.clip(np.searchsorted(muc, gsv.t.values, side="left"), 0, K_lv - 1)
                j_te = np.where(kind_te == 2, np.minimum(j_te, K_lv - 2), j_te)
                khang_te = gsv.khang.values.astype(int)
                mang_te = alB.loc[gids, ma].values.astype(int)
                w_hc, w_te = W.ti_so_mat_do(X_hc_30, X_te30)
                chac, _ = conformal_upper_calls(P_te, muc, log2_S, sc_cal, w_hc, w_te, alpha=0.10)
                ghep = chac & (mang_te == 0)
                p2_ext_rows.append(dict(
                    arm=an, thuoc=ab, serovar=sv, n=len(gsv), n_R=int(khang_te.sum()),
                    ll=censored_ll_eval(P_te, j_te, kind_te),
                    ea=essential_agreement(P_te, j_te, kind_te),
                    gamma=gam,
                    n_chac=int(chac.sum()), n_sot=int((chac & (khang_te == 1)).sum()),
                    n_ghep_chac=int(ghep.sum()), n_ghep_sot=int((ghep & (khang_te == 1)).sum()),
                ))
        print(f"  [P2] {ab:28s} edges={int(adj_f.sum()//2):3d} resgcn_gamma={f_rg.gamma_:.3f} ({time.time() - t0:.1f}s)", flush=True)

    pd.DataFrame(p2_loso_rows).to_csv(OUT / "hau_p2_loso.csv", index=False)
    pd.DataFrame(p2_ext_rows).to_csv(OUT / "hau_p2_ext10.csv", index=False)
    pd.DataFrame(p2_dilute_rows).to_csv(OUT / "hau_p2_dilution.csv", index=False)

    # Save meta summary json for scorer & verifier
    meta_out = dict(
        g0a=dict(bpe_grad_err=rel_ca, bpe_fast_diff=diff_ca, dual_grad_errs=errs_dg),
        vocab=dict(
            drug_bpe=len(bpe_drug.id_to_tok), prot_bpe=len(bpe_prot.id_to_tok),
            kmer3=len(kmer_prot.id_to_tok), shuf_bpe=len(bpe_shuf.id_to_tok),
            top_drug_merges=[m[2] for m in bpe_drug.merges[:20]],
            top_prot_merges=[m[2] for m in bpe_prot.merges[:20]],
        ),
        p1_zeroshot=zs_summary,
        elapsed_sec=round(time.time() - t_start, 1),
    )
    (OUT / "hau_meta_run.json").write_text(json.dumps(meta_out, indent=2), encoding="utf-8")
    print(f"\nHOAN TAT hau_chay.py trong {time.time() - t_start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
