"""Cham 8 du doan chot truoc cua dot HAU va xuat bang tong hop + ledger_rows.csv."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_bpe_graph_20270224"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    meta = json.loads((OUT / "hau_meta_run.json").read_text(encoding="utf-8"))
    p1_loso = pd.read_csv(OUT / "hau_p1_loso.csv")
    p1_ext = pd.read_csv(OUT / "hau_p1_ext10.csv")
    p2_loso = pd.read_csv(OUT / "hau_p2_loso.csv")
    p2_ext = pd.read_csv(OUT / "hau_p2_ext10.csv")
    dil = pd.read_csv(OUT / "hau_p2_dilution.csv")
    attn = json.loads((OUT / "hau_p1_attention_examples.json").read_text(encoding="utf-8"))

    print("=== CONG G0a (DAO HAM GIAI TICH) ===")
    print(" ", meta["g0a"])

    # --- PHAN 1: BPE + CROSS-ATTENTION ---
    print("\n=== 1. Y TUONG 1: ZERO-SHOT 48 PROTEIN MOI & DINH VI 179 PROTEIN ===")
    zs = meta["p1_zeroshot"]
    for an in ["BPE_CrossAttn", "Kmer3_CrossAttn", "ShufSeq_CrossAttn"]:
        z = zs[an]
        print(f"  {an:18s}: ZS_all48={z['zs_all48_auc']:.4f} (hom={z['zs_homolog_auc']:.4f}, "
              f"nov={z['zs_novelfold_auc']:.4f}) | all179_mean_drug_AUC={z['all179_mean_drug_auc']:.4f}")

    def agg_loso(df):
        rows = []
        for an, g in df.groupby("arm", sort=False):
            # weighted by n across cells and unweighted per-drug mean
            drug_ll = g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False)
            w_ll = float(np.average(g.ll, weights=g.n))
            m_ea = float(np.nanmean(g.ea))
            gam = float(g.gamma.mean()) if "gamma" in g.columns and g.gamma.notna().any() else np.nan
            rows.append(dict(arm=an, loso_ll_drug_mean=float(drug_ll.mean()),
                             loso_ll_obs=w_ll, loso_ea=m_ea, gamma_mean=gam))
        return pd.DataFrame(rows).set_index("arm")

    def agg_ext(df):
        rows = []
        for an, g in df.groupby("arm", sort=False):
            n_tot = int(g.n.sum())
            n_r = int(g.n_R.sum())
            n_ch = int(g.n_chac.sum())
            n_st = int(g.n_sot.sum())
            n_gch = int(g.n_ghep_chac.sum())
            n_gst = int(g.n_ghep_sot.sum())
            w_ll = float(np.average(g.ll, weights=g.n))
            drug_ll = g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False)
            rows.append(dict(arm=an, ext_ll_drug=float(drug_ll.mean()), ext_ll_obs=w_ll,
                             chac=n_ch / n_tot, sot=n_st, vme=n_st / n_r,
                             ghep_chac=n_gch / n_tot, ghep_sot=n_gst, ghep_vme=n_gst / n_r))
        return pd.DataFrame(rows).set_index("arm")

    t1_loso = agg_loso(p1_loso)
    t1_ext = agg_ext(p1_ext)
    t2_loso = agg_loso(p2_loso)
    t2_ext = agg_ext(p2_ext)

    print("\n=== 2. Y TUONG 1: HIEU NANG MIC (LOSO 8 SEROVAR & 10 SEROVAR MOI) ===")
    p1_tab = t1_loso[["loso_ll_drug_mean", "loso_ll_obs", "loso_ea"]].join(
        t1_ext[["ext_ll_drug", "chac", "sot", "vme", "ghep_sot"]])
    print(p1_tab.to_string(float_format=lambda x: f"{x:.4f}"))

    print("\n=== 3. Y TUONG 2: DO THI 66 GENE (LOSO 8 SEROVAR & 10 SEROVAR MOI) ===")
    p2_tab = t2_loso[["loso_ll_drug_mean", "loso_ll_obs", "loso_ea", "gamma_mean"]].join(
        t2_ext[["ext_ll_drug", "ext_ll_obs", "chac", "sot", "vme", "ghep_sot"]])
    print(p2_tab.to_string(float_format=lambda x: f"{x:.4f}"))

    print("\n=== 4. KIEM PHA LOANG HIEU UNG DON GENE (floR & sul2) ===")
    print(dil.pivot(index="arm", columns="gene", values="single_gene_eta").to_string(
        float_format=lambda x: f"{x:.4f}"))

    print("\n=== 5. BAN DO CROSS-ATTENTION MUC TOKEN (Y TUONG 1) ===")
    for ex in attn:
        print(f"  {ex['drug']} x {ex['desc']} ({ex['source_id']}): score={ex['total_score']}, "
              f"L_d={ex['n_drug_bpe']}, L_p={ex['n_prot_bpe']}")
        for tp in ex["top_pairs"][:4]:
            print(f"    drug_BPE='{tp['drug_tok']}' -> prot_BPE='{tp['prot_tok']}' "
                  f"(aa {tp['aa_start']}-{tp['aa_end']}) attn={tp['attn_weight']} contrib={tp['contrib']}")
        if ex["motif_check"]:
            print(f"    motif check (SVSK/YAN/KTG ±5aa): {ex['motif_check']}")

    # === CHAM 8 DU DOAN CHOT TRUOC ===
    bpe_zs = zs["BPE_CrossAttn"]["zs_all48_auc"]
    km_zs = zs["Kmer3_CrossAttn"]["zs_all48_auc"]
    sh_zs = zs["ShufSeq_CrossAttn"]["zs_all48_auc"]
    bpe_179 = zs["BPE_CrossAttn"]["all179_mean_drug_auc"]
    sh_179 = zs["ShufSeq_CrossAttn"]["all179_mean_drug_auc"]

    sot_bpe = int(t1_ext.loc["BPE_CrossAttn", "sot"])
    ll_bpe = float(t1_loso.loc["BPE_CrossAttn", "loso_ll_drug_mean"])
    ll_lin66 = float(t2_loso.loc["Lin66", "loso_ll_drug_mean"])
    ll_ng = float(t2_loso.loc["DualEmb_NoGraph", "loso_ll_drug_mean"])
    ll_gcn = float(t2_loso.loc["DualEmb_GCN", "loso_ll_drug_mean"])
    ll_rgcn = float(t2_loso.loc["DualEmb_ResGCN", "loso_ll_drug_mean"])
    ll_sgcn = float(t2_loso.loc["DualEmb_ShufGraph", "loso_ll_drug_mean"])
    ext_ng = float(t2_ext.loc["DualEmb_NoGraph", "ext_ll_drug"])
    ext_sp = float(t2_ext.loc["DualEmb_ShufProt", "ext_ll_drug"])

    preds = [
        ("HAU1", 75, (bpe_zs >= 0.70) and (bpe_zs - sh_zs >= 0.10),
         f"ZS_all48 BPE={bpe_zs:.4f} vs Shuf={sh_zs:.4f} (gap={bpe_zs-sh_zs:+.4f}, hom={zs['BPE_CrossAttn']['zs_homolog_auc']:.4f})"),
        ("HAU2", 55, bpe_zs > km_zs,
         f"ZS_all48 BPE={bpe_zs:.4f} vs Kmer3={km_zs:.4f} (gap={bpe_zs-km_zs:+.4f})"),
        ("HAU3", 70, (bpe_179 >= 0.75) and (bpe_179 > sh_179),
         f"all179 mean drug AUC BPE={bpe_179:.4f} vs Shuf={sh_179:.4f}"),
        ("HAU4", 65, (sot_bpe > 41) and (ll_bpe < ll_lin66),
         f"ext10 sot_BPE={sot_bpe} (vs 41 A+qt); LOSO LL BPE={ll_bpe:.4f} vs Lin66={ll_lin66:.4f}"),
        ("HAU5", 70, ll_gcn < ll_ng,
         f"LOSO LL DualEmb_GCN={ll_gcn:.4f} vs DualEmb_NoGraph={ll_ng:.4f}"),
        ("HAU6", 65, ll_rgcn > ll_gcn,
         f"LOSO LL DualEmb_ResGCN={ll_rgcn:.4f} vs DualEmb_GCN={ll_gcn:.4f}"),
        ("HAU7", 60, (ll_rgcn - ll_sgcn) <= 0.01,
         f"LOSO LL ResGCN={ll_rgcn:.4f} vs ShufGraph={ll_sgcn:.4f} (gap={ll_rgcn-ll_sgcn:+.4f})"),
        ("HAU8", 60, ext_ng > ext_sp,
         f"ext10 LL DualEmb_NoGraph={ext_ng:.4f} vs DualEmb_ShufProt={ext_sp:.4f} (gap={ext_ng-ext_sp:+.4f})"),
    ]

    print("\n=== CHAM 8 DU DOAN HAU ===")
    n_dat = 0
    lrows = []
    for pid, conf, ok, note in preds:
        st = "dat" if ok else "truot"
        n_dat += int(ok)
        print(f"  {pid} (tin {conf}): {st.upper():5s} | {note}")
        lrows.append(dict(
            round="HAU", pred_id=pid, night=93, confidence=conf, outcome=st,
            prereg_file="results/mic_bpe_graph_20270224/PREREGISTRATION_HAU.md",
            outcome_source="results/mic_bpe_graph_20270224/cham_hau.txt",
            note=note,
        ))
    print(f"\nTONG KET HAU: {len(preds)} phep thu that, {n_dat} dat, {len(preds)-n_dat} truot (du bao truot 2.80)")

    pd.DataFrame(lrows).to_csv(OUT / "ledger_rows.csv", index=False)
    rep = dict(
        meta=meta,
        p1_tab=p1_tab.reset_index().to_dict(orient="records"),
        p2_tab=p2_tab.reset_index().to_dict(orient="records"),
        dilution=dil.to_dict(orient="records"),
        preds=[dict(pred_id=p, confidence=c, outcome=("dat" if o else "truot"), note=n) for p, c, o, n in preds],
    )
    (OUT / "hau_so_bao_cao.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
