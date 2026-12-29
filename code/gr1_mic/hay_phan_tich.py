"""Giai phau sinh hoc sau cho ket qua dot HAY:
  1. Danh sach protein bi EvoCoreMask che o E. coli (11) va K. pneumoniae (59).
  2. Giai phau 22 ca sot cefoxitin & 13 ca sot amox-clav o E. coli sau EvoCoreMask.
  3. Bang chi tiet theo tung thuoc cua Phan 2 (LL, EA, VME, width).
  4. Top trong so protein moi hoc duoc trong Transfer_FineTune @ n_lab=200 tren K. pneumoniae & E. coli.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))

import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import hag_chay as HC                                    # noqa: E402
import hah_kha_thi as HH                                 # noqa: E402
import hau_chay as HAU_RUN                               # noqa: E402
import hau_cross_attn as HCA                             # noqa: E402
import hav_models as HM                                  # noqa: E402
import hax_chay as HAX_RUN                               # noqa: E402
import hay_chay as HAY_RUN                               # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
OUT = ROOT / "results/mic_coremask_fewshot_20270228"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 220)

    meta = json.loads((OUT / "hay_meta_run.json").read_text(encoding="utf-8"))
    sal_meta = pd.read_csv(HAU / "ndaro_179_meta.csv")
    new_meta = pd.read_csv(HAX / "hax_new_proteins_meta.csv")
    all_meta = pd.concat([
        sal_meta[["source_id", "ky_hieu", "product"]].assign(src="sal"),
        new_meta[["source_id", "ky_hieu", "product"]].assign(src="new"),
    ], ignore_index=True).set_index("source_id")

    print("=== 1. PROTEIN BI EVOCOREMASK CHE O E. COLI (11) ===")
    for acc in meta["mask_report"]["E_coli"]["masked_accs_150"]:
        r = all_meta.loc[acc]
        print(f"  {acc:18s} | {str(r['ky_hieu']):15s} | {str(r['product'])[:72]}")

    print("\n=== 2. PROTEIN BI EVOCOREMASK CHE O K. PNEUMONIAE (59) — THEO SAN PHAM ===")
    kp_accs = meta["mask_report"]["K_pneumoniae"]["masked_accs_150"]
    print(all_meta.loc[kp_accs, "product"].value_counts().head(15).to_string())

    print("\n=== 3. CHI TIET THEO TUNG THUOC O PHAN 2 ===")
    p2 = pd.read_csv(OUT / "hay_p2_fewshot.csv")
    cols = ["Recalib_Only", "Thresh_Shift", "Transfer_FineTune", "Scratch_ESM2_HomGraph", "Scratch_LinRaw"]
    for sp in ["E_coli", "K_pneumoniae"]:
        print(f"\n--- {sp} @ n_lab=20 (LL) ---")
        print(p2[(p2.species == sp) & (p2.n_lab == 20)].groupby(["thuoc", "method"]).ll.mean().unstack()[cols].round(3).to_string())
        print(f"\n--- {sp} @ n_lab=50 (LL) ---")
        print(p2[(p2.species == sp) & (p2.n_lab == 50)].groupby(["thuoc", "method"]).ll.mean().unstack()[cols].round(3).to_string())
        print(f"\n--- {sp} @ n_lab=100 (EA) ---")
        print(p2[(p2.species == sp) & (p2.n_lab == 100)].groupby(["thuoc", "method"]).ea.mean().unstack()[cols].round(3).to_string())
        print(f"\n--- {sp} @ n_lab=200 (VME) ---")
        v200 = p2[(p2.species == sp) & (p2.n_lab == 200)].groupby(["thuoc", "method"]).apply(
            lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).unstack()
        print(v200[cols].round(4).to_string())
        print(f"\n--- {sp} @ n_lab=200 (Width) ---")
        print(p2[(p2.species == sp) & (p2.n_lab == 200)].groupby(["thuoc", "method"]).rong.mean().unstack()[cols].round(3).to_string())

    # === 4. GIAI PHAU CA SOT E. COLI FOX/AUG & TRONG SO MOI HOC DUOC O K. PNEUMONIAE ===
    lab, _ = HC.huan_luyen(None)
    lab["genome_id"] = lab.genome_id.astype(str)
    sal_gids = sorted(lab.genome_id.unique())
    sp_sal = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype={"genome_id": str})
    sp_cg = pd.read_csv(HAX / "hax_sp_gene_ndaro.csv", dtype={"genome_id": str})
    M_raw = pd.read_csv(HAX / "hax_mic_sach.csv", dtype={"genome_id": str})
    M_cg = M_raw[M_raw.laboratory_typing_method.fillna("") != "Disk diffusion"].copy().reset_index(drop=True)
    all_accs = sal_meta.source_id.tolist() + new_meta.source_id.tolist()
    E150_r = np.vstack([np.load(HAW / "esm2_150m_mean_real.npy"), np.load(HAX / "hax_new_esm2_150m_real.npy")])
    X362_df = HAX_RUN.build_combined_protein_matrix(sp_sal, sp_cg, sal_gids, sorted(M_cg.genome_id.unique()), all_accs)
    tr_prots_99_idx = sal_meta.index[sal_meta.n_train_1677 >= 1].values

    print("\n=== 4. TRONG SO MOI (beta_new) HOC DUOC TRONG TRANSFER_FINETUNE (K. pneumoniae, n=300 pool) ===")
    kp_df = M_cg[M_cg.species_tag == "K_pneumoniae"]
    kp_mask, _ = HAY_RUN.compute_evocore_mask(E150_r, tr_prots_99_idx, X362_df.loc[sorted(kp_df.genome_id.unique())].values, 0.85, 0.985, 0.80)
    for ab in ["cefoxitin", "amoxicillin/clavulanic acid", "ciprofloxacin", "gentamicin"]:
        g_sal = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        k_s = HC.kieu(g_sal.sign.values)
        muc = I.luoi(g_sal.t.values, k_s)
        K_lv = len(muc)
        j_s = np.searchsorted(muc, g_sal.t.values)
        kh_s = HH.nhan_khang(g_sal.t.values, k_s, H.CLSI[ab][1], "kiem_duyet").astype(int)
        Xtr_s = X362_df.loc[g_sal.genome_id].values
        tr_i = np.flatnonzero(Xtr_s.sum(axis=0) > 0)
        tr_set = set(int(i) for i in tr_i)
        A_s, inv_s, _ = HM.fit_homology_operator_esm2(E150_r, tr_i, tau=0.85)
        be_s, _ = HAU_RUN.fit_linear_ordinal(HM.apply_homology_max_pool(Xtr_s, A_s, inv_s), j_s, k_s, HAU_RUN.balanced_weights(kh_s), K_lv, lam=1.0)

        sub = kp_df[kp_df.antibiotic == ab].reset_index(drop=True)
        X_kp = X362_df.loc[sub.genome_id.values].values
        k_k = sub.kind.values.astype(int)
        j_k = np.clip(np.searchsorted(muc, sub.t.values, side="left"), 0, K_lv - 1)
        j_k = np.where(k_k == 2, np.minimum(j_k, K_lv - 2), j_k)
        kh_k = sub.khang.values.astype(int)

        X_salh = HAY_RUN.apply_masked_homology(X_kp, A_s, inv_s, kp_mask)
        new_i = np.array([i for i in np.flatnonzero(X_kp.sum(axis=0) > 0) if i not in tr_set], dtype=int)
        A_n, inv_n, _ = HM.fit_homology_operator_esm2(E150_r, new_i, tau=0.85)
        X_ft = np.hstack([X_salh, HM.apply_homology_max_pool(X_kp, A_n, inv_n)])
        bp = np.r_[be_s, np.zeros(len(new_i))]
        lv = np.r_[np.full(len(be_s), 2.0), np.full(len(new_i), 1.0)]
        be_ft, _ = HAY_RUN.fit_prior_anchored_ordinal(X_ft, j_k, k_k, HAU_RUN.balanced_weights(kh_k), K_lv, bp, lv)
        be_new = be_ft[len(be_s):]
        top_idx = np.argsort(be_new)[::-1][:6]
        print(f"\n  [{ab}] Top +beta_new (co che khang moi o K. pneumoniae):")
        for ii in top_idx:
            acc = all_accs[new_i[ii]]
            r = all_meta.loc[acc]
            cnt = int(X_kp[:, new_i[ii]].sum())
            print(f"    +{be_new[ii]:.2f} | n={cnt:3d} | {acc:16s} | {str(r['ky_hieu']):12s} | {str(r['product'])[:55]}")

    # === 5. KIEM TRA E. COLI FOX-R BI SOT SAU EVOCOREMASK ===
    print("\n=== 5. E. COLI FOX-R: SO SANH PROTEIN GIUA CHUNG CO blaCMY/DHA vs KHONG CO ===")
    ec_fox = M_cg[(M_cg.species_tag == "E_coli") & (M_cg.antibiotic == "cefoxitin") & (M_cg.khang == 1)]
    sp_ec_fox = sp_cg[sp_cg.genome_id.isin(ec_fox.genome_id)]
    has_cmy = set(sp_ec_fox[sp_ec_fox["product"].fillna("").str.contains("CMY|DHA|FOX|AmpC|KPC|NDM|OXA", case=False)].genome_id)
    has_cmy_non_ec = set(sp_ec_fox[sp_ec_fox["gene"].fillna("").str.contains("CMY|DHA|FOX|KPC|NDM|OXA|CTX", case=False)].genome_id)
    print(f"  E. coli FOX-R tong: {len(ec_fox)} chung; co gene CMY/DHA/FOX/KPC/NDM/OXA/CTX: {len(has_cmy_non_ec)} chung")
    no_acq = ec_fox[~ec_fox.genome_id.isin(has_cmy_non_ec)]
    print(f"  E. coli FOX-R KHONG co plasmid beta-lactamase tren (nghi dot bien promoter blaEC/porin): {len(no_acq)} chung")
    if len(no_acq):
        sp_na = sp_cg[sp_cg.genome_id.isin(no_acq.genome_id)]
        print("  Top beta-lactamase/product trong nhom khong co CMY/CTX/KPC:")
        print(sp_na["product"].value_counts().head(12).to_string())


if __name__ == "__main__":
    main()
