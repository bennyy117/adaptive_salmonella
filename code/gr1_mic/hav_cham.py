"""Cham 10 du doan chot truoc cua dot HAV theo dung PREREGISTRATION_HAV.md va xuat bang tong hop + ledger_rows.csv."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_esm2_homgraph_20270225"
HAU = ROOT / "results/mic_bpe_graph_20270224"
HAT = ROOT / "results/mic_dac_trung_mo_rong_20270223"


def agg_loso(df):
    rows = []
    for an, g in df.groupby("arm", sort=False):
        dll = g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False)
        w_ll = float(np.average(g.ll, weights=g.n))
        m_ea = float(np.nanmean(g.ea))
        r = dict(arm=an, loso_ll_drug=float(dll.mean()), loso_ll_obs=w_ll, loso_ea=m_ea)
        if "gamma" in g.columns and g.gamma.notna().any():
            r["gamma_mean"] = float(g.gamma.mean())
        if "n_chac" in g.columns:
            nt, nr = int(g.n.sum()), int(g.n_R.sum())
            c20 = g[g.n_cx >= 20]
            r.update(
                loso_chac=float(g.n_chac.sum() / nt),
                loso_sot=int(g.n_sot.sum()),
                loso_vme=float(g.n_sot.sum() / nr),
                loso_ghep_sot=int(g.n_ghep_sot.sum()),
                loso_phu=float(c20.phu_mean.mean()) if len(c20) else np.nan,
                loso_rong=float(c20.rong_mean.mean()) if len(c20) else np.nan,
                loso_ncell=int(len(c20)),
            )
        rows.append(r)
    return pd.DataFrame(rows).set_index("arm")


def agg_ext(df):
    rows = []
    for an, g in df.groupby("arm", sort=False):
        nt = int(g.n.sum())
        nr = int(g.n_R.sum())
        dll = g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False)
        c20 = g[g.n_cx >= 20]
        nt_sub = g[g.serovar != "Typhimurium"]
        rows.append(dict(
            arm=an,
            ext_ll_drug=float(dll.mean()),
            ext_ll_obs=float(np.average(g.ll, weights=g.n)),
            ext_ea=float(np.nanmean(g.ea)),
            chac=float(g.n_chac.sum() / nt),
            n_chac=int(g.n_chac.sum()),
            sot=int(g.n_sot.sum()),
            vme=float(g.n_sot.sum() / nr),
            ghep_chac=float(g.n_ghep_chac.sum() / nt),
            ghep_sot=int(g.n_ghep_sot.sum()),
            ghep_vme=float(g.n_ghep_sot.sum() / nr),
            non_typh_sot=int(nt_sub.n_sot.sum()),
            non_typh_ghep_sot=int(nt_sub.n_ghep_sot.sum()),
            phu_cell=float(c20.phu_mean.mean()) if len(c20) else np.nan,
            rong_cell=float(c20.rong_mean.mean()) if len(c20) else np.nan,
            n_cell=int(len(c20)),
            kish_med=float(g.kish.median()),
        ))
    return pd.DataFrame(rows).set_index("arm")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 260)

    meta = json.loads((OUT / "hav_meta_run.json").read_text(encoding="utf-8"))
    hau_rep = json.loads((HAU / "hau_so_bao_cao.json").read_text(encoding="utf-8"))
    hat_rep = json.loads((HAT / "hat_so_bao_cao.json").read_text(encoding="utf-8"))

    p1_loso = pd.read_csv(OUT / "hav_p1_loso.csv")
    p1_ext = pd.read_csv(OUT / "hav_p1_ext10.csv")
    p2_loso = pd.read_csv(OUT / "hav_p2_loso.csv")
    p2_ext = pd.read_csv(OUT / "hav_p2_ext10.csv")
    p2_dil = pd.read_csv(OUT / "hav_p2_dilution.csv")
    p3_loso = pd.read_csv(OUT / "hav_p3_loso.csv")
    p3_ext = pd.read_csv(OUT / "hav_p3_ext10.csv")
    p3_ctrl = pd.read_csv(OUT / "hav_p3_ctrl3.csv")
    p3_dil = pd.read_csv(OUT / "hav_p3_dilution.csv")
    cmy_attn = json.loads((OUT / "hav_p1_cmy_attention.json").read_text(encoding="utf-8"))

    print("=== CONG G0a (DAO HAM GIAI TICH HAV) ===")
    print(" ", meta["g0a"])

    # --- PHAN 1 ---
    print("\n=== 1. PHAN 1: ESM-2 (35M) + CHEMBERTA-77M ZERO-SHOT 48 PROTEIN MOI & DINH VI 179 PROTEIN ===")
    zs = meta["p1_zeroshot"]
    for an in ["ESM2_Mean_ChemBERTa", "ESM2_ShufSeq_ChemBERTa", "ESM2_ResCrossAttn", "ESM2_ResCrossAttn_ShufSeq"]:
        z = zs[an]
        print(f"  {an:26s}: ZS_all48={z['zs_all48_auc']:.4f} (hom={z['zs_homolog_auc']:.4f}, "
              f"nov={z['zs_novelfold_auc']:.4f}) | all179_mean_drug_AUC={z['all179_mean_drug_auc']:.4f}")
    hau_zs = hau_rep["meta"]["p1_zeroshot"]
    print(f"  [Ref HAU] BPE_CrossAttn   : ZS_all48={hau_zs['BPE_CrossAttn']['zs_all48_auc']:.4f} | all179={hau_zs['BPE_CrossAttn']['all179_mean_drug_auc']:.4f}")
    print(f"  [Ref HAU] Kmer3_CrossAttn : ZS_all48={hau_zs['Kmer3_CrossAttn']['zs_all48_auc']:.4f} | all179={hau_zs['Kmer3_CrossAttn']['all179_mean_drug_auc']:.4f}")

    cmy_map = {x["drug"]: x for x in cmy_attn}
    e_cef = float(cmy_map["cefoxitin"]["enrichment"])
    e_aug = float(cmy_map["amoxicillin/clavulanic acid"]["enrichment"])
    e_cmy_mean = 0.5 * (e_cef + e_aug)
    print(f"\n  [blaCMY-2 Active Site SVSK/YAN/KTG ±5aa] cefoxitin={e_cef:.4f}x, amox-clav={e_aug:.4f}x, mean={e_cmy_mean:.4f}x")

    t1_loso = agg_loso(p1_loso)
    t1_ext = agg_ext(p1_ext)
    p1_tab = t1_loso[["loso_ll_drug", "loso_ea"]].join(
        t1_ext[["ext_ll_drug", "chac", "sot", "vme", "ghep_sot", "phu_cell", "rong_cell", "n_cell"]])
    print("\n=== 1B. PHAN 1 HIEU NANG MIC (LOSO & EXT10) ===")
    print(p1_tab.to_string(float_format=lambda x: f"{x:.4f}"))

    # --- PHAN 2 ---
    t2_loso = agg_loso(p2_loso)
    t2_ext = agg_ext(p2_ext)
    p2_tab = t2_loso[["loso_ll_drug", "loso_ea", "gamma_mean"]].join(
        t2_ext[["ext_ll_drug", "chac", "sot", "vme", "ghep_sot", "phu_cell", "rong_cell"]])
    print("\n=== 2. PHAN 2: NODE-GATE RESGCN & ESM-2 z_prot TREN N=66 NUT ===")
    print(p2_tab.to_string(float_format=lambda x: f"{x:.4f}"))
    print("\n=== 2B. PHAN 2 PHA LOANG DON GENE (floR & sul2) ===")
    print(p2_dil.pivot(index="arm", columns="gene", values="single_gene_eta").to_string(float_format=lambda x: f"{x:.4f}"))

    # --- PHAN 3 ---
    t3_loso = agg_loso(p3_loso)
    t3_ext = agg_ext(p3_ext)
    t3_ctrl = agg_ext(p3_ctrl)
    p3_tab = t3_loso[["loso_ll_drug", "loso_ea", "loso_chac", "loso_sot", "loso_ghep_sot", "loso_phu"]].join(
        t3_ext[["ext_ll_drug", "ext_ea", "chac", "sot", "vme", "non_typh_sot", "ghep_sot",
                "phu_cell", "rong_cell", "n_cell", "kish_med"]])
    print("\n=== 3. PHAN 3: DO THI TUONG DONG TRINH TU 179 PROTEIN (LOSO & EXT10) ===")
    print(p3_tab.to_string(float_format=lambda x: f"{x:.4f}"))

    print("\n=== 3B. PHAN 3 DOI CHUNG 3 SEROVAR COHORT (6.001 QUAN SAT, 502 R) ===")
    print(t3_ctrl[["ext_ll_drug", "chac", "sot", "vme", "ghep_sot", "phu_cell", "rong_cell", "kish_med"]].to_string(
        float_format=lambda x: f"{x:.4f}"))

    print("\n=== 3C. PHAN 3 HIEU UNG DON GENE & DONG DANG HIEM/CHUA THAY ===")
    print(p3_dil.pivot(index="arm", columns="gene", values="single_gene_eta").to_string(float_format=lambda x: f"{x:.4f}"))

    # Per-drug breakdown for ESM2_HomGraph_w30, ESM2_HomGraph_wpca, Lin179_Raw_w30, Kmer3_HomGraph_w30
    print("\n=== 3D. PHAN 3 EXT10 THEO THUOC (BO SOT / n_R) ===")
    td = p3_ext.pivot_table(index="thuoc", columns="arm", values="n_sot", aggfunc="sum")
    td["n_R"] = p3_ext[p3_ext.arm == "ESM2_HomGraph_w30"].groupby("thuoc").n_R.sum()
    print(td[["n_R", "Lin179_Raw_w30", "ShufESM2_HomGraph_w30", "Kmer3_HomGraph_w30",
              "ESM2_HomGraph_w30", "ESM2_HomGraph_wpca"]].to_string())

    # === CHAM 10 DU DOAN CHOT TRUOC HAV1..HAV10 ===
    hau_p2 = {r["arm"]: r for r in hau_rep["p2_tab"]}
    hau_bpe_zs = float(hau_zs["BPE_CrossAttn"]["zs_all48_auc"])
    hau_km_zs = float(hau_zs["Kmer3_CrossAttn"]["zs_all48_auc"])
    hau_rgcn_loso = float(hau_p2["DualEmb_ResGCN"]["loso_ll_drug_mean"])
    hau_ng_ext = float(hau_p2["DualEmb_NoGraph"]["ext_ll_drug"])
    hau_lin66_sot = int(hau_p2["Lin66"]["sot"])

    zs_mean = float(zs["ESM2_Mean_ChemBERTa"]["zs_all48_auc"])
    zs_shuf = float(zs["ESM2_ShufSeq_ChemBERTa"]["zs_all48_auc"])
    zs_res = float(zs["ESM2_ResCrossAttn"]["zs_all48_auc"])

    p2_dil_piv = p2_dil.pivot(index="arm", columns="gene", values="single_gene_eta")
    flor_ng = float(p2_dil_piv.loc["NodeGate_ResGCN_iFeat", "floR"])
    loso_ng = float(t2_loso.loc["NodeGate_ResGCN_iFeat", "loso_ll_drug"])

    ext_no_esm2 = float(t2_ext.loc["DualEmb_NoGraph_ESM2", "ext_ll_drug"])
    ext_no_shuf = float(t2_ext.loc["DualEmb_NoGraph_ESM2Shuf", "ext_ll_drug"])

    sot_esm_w30 = int(t3_ext.loc["ESM2_HomGraph_w30", "sot"])
    ghep_esm_w30 = int(t3_ext.loc["ESM2_HomGraph_w30", "ghep_sot"])
    phu_esm_w30 = float(t3_ext.loc["ESM2_HomGraph_w30", "phu_cell"])
    ll_esm_w30 = float(t3_ext.loc["ESM2_HomGraph_w30", "ext_ll_drug"])

    sot_lin179 = int(t3_ext.loc["Lin179_Raw_w30", "sot"])
    sot_shuf_hom = int(t3_ext.loc["ShufESM2_HomGraph_w30", "sot"])
    ll_kmer_hom = float(t3_ext.loc["Kmer3_HomGraph_w30", "ext_ll_drug"])
    sot_kmer_hom = int(t3_ext.loc["Kmer3_HomGraph_w30", "sot"])

    sot_esm_pca = int(t3_ext.loc["ESM2_HomGraph_wpca", "sot"])
    phu_esm_pca = float(t3_ext.loc["ESM2_HomGraph_wpca", "phu_cell"])
    chac_esm_pca = float(t3_ext.loc["ESM2_HomGraph_wpca", "chac"])
    kish_esm_pca = float(t3_ext.loc["ESM2_HomGraph_wpca", "kish_med"])

    p3_dil_piv = p3_dil.pivot(index="arm", columns="gene", values="single_gene_eta")
    flor_hom = float(p3_dil_piv.loc["ESM2_HomGraph_w30", "floR"])
    sul2_hom = float(p3_dil_piv.loc["ESM2_HomGraph_w30", "sul2"])

    preds = [
        ("HAV1", 75,
         (zs_mean >= 0.80) and (zs_mean - hau_bpe_zs >= 0.10) and (zs_mean - zs_shuf >= 0.10),
         f"ZS48 ESM2_Mean={zs_mean:.4f} vs BPE={hau_bpe_zs:.4f} ({zs_mean-hau_bpe_zs:+.4f}) & ShufESM2={zs_shuf:.4f} ({zs_mean-zs_shuf:+.4f})"),
        ("HAV2", 60,
         max(zs_mean, zs_res) > hau_km_zs,
         f"max(ESM2_Mean={zs_mean:.4f}, ESM2_ResCA={zs_res:.4f})={max(zs_mean,zs_res):.4f} vs HAU Kmer3={hau_km_zs:.4f}"),
        ("HAV3", 65,
         e_cmy_mean < 2.0,
         f"blaCMY-2 catalytic enrichment: cef={e_cef:.3f}x, aug={e_aug:.3f}x, mean={e_cmy_mean:.3f}x (<2.0)"),
        ("HAV4", 70,
         (flor_ng > 2.0) and (loso_ng > hau_rgcn_loso),
         f"NodeGate_iFeat: floR={flor_ng:+.4f} (>2.0, HAU -1.1947); LOSO LL={loso_ng:.4f} vs HAU ResGCN={hau_rgcn_loso:.4f}"),
        ("HAV5", 65,
         (ext_no_esm2 > ext_no_shuf) and (ext_no_esm2 > hau_ng_ext),
         f"NoGraph_ESM2 Ext LL={ext_no_esm2:.4f} vs Shuf={ext_no_shuf:.4f} & HAU iFeat={hau_ng_ext:.4f}"),
        ("HAV6", 80,
         (sot_esm_w30 < sot_lin179) and (sot_esm_w30 < sot_shuf_hom) and (sot_esm_w30 <= 82),
         f"Ext10 sot: ESM2_Hom={sot_esm_w30} vs Lin179={sot_lin179}, ShufESM2={sot_shuf_hom}, HAU Lin66={hau_lin66_sot} (<=82)"),
        ("HAV7", 70,
         (sot_esm_w30 <= 60) and (phu_esm_w30 >= 0.90),
         f"Ext10 ESM2_Hom(w30): sot={sot_esm_w30} (<=60 vs A=70), cov62={phu_esm_w30:.4f} (>=0.90)"),
        ("HAV8", 65,
         (kish_esm_pca >= 0.12) and (phu_esm_pca >= 0.90) and (chac_esm_pca >= 0.60) and (sot_esm_pca < 70),
         f"Ext10 ESM2_Hom(wpca): Kish={kish_esm_pca:.4f} (>=0.12), cov62={phu_esm_pca:.4f}, chac={chac_esm_pca:.4f}, sot={sot_esm_pca} (<70)"),
        ("HAV9", 55,
         (ll_esm_w30 > ll_kmer_hom) and (flor_hom > 3.0) and (sul2_hom > 2.5),
         f"Ext10 LL ESM2_Hom={ll_esm_w30:.4f} (sot={sot_esm_w30}) vs Kmer3_Hom={ll_kmer_hom:.4f} (sot={sot_kmer_hom}); floR={flor_hom:+.2f}, sul2={sul2_hom:+.2f}"),
        ("HAV10", 65,
         (sot_esm_w30 >= 41) and (38 <= ghep_esm_w30 <= 44),
         f"ESM2_Hom(w30): alone sot={sot_esm_w30} (>=41), +rule sot={ghep_esm_w30} (in [38,44], A+qt=41)"),
    ]

    print("\n=== CHAM 10 DU DOAN HAV ===")
    n_dat = 0
    lrows = []
    for pid, conf, ok, note in preds:
        st = "dat" if ok else "truot"
        n_dat += int(ok)
        print(f"  {pid:5s} (tin {conf}): {st.upper():5s} | {note}")
        lrows.append(dict(
            round="HAV", pred_id=pid, night=94, confidence=conf, outcome=st,
            prereg_file="results/mic_esm2_homgraph_20270225/PREREGISTRATION_HAV.md",
            outcome_source="results/mic_esm2_homgraph_20270225/cham_hav.txt",
            note=note,
        ))
    print(f"\nTONG KET HAV: {len(preds)} phep thu that, {n_dat} dat, {len(preds)-n_dat} truot (du bao truot 3.30)")

    pd.DataFrame(lrows).to_csv(OUT / "ledger_rows.csv", index=False)
    rep = dict(
        meta=meta,
        p1_tab=p1_tab.reset_index().to_dict(orient="records"),
        p2_tab=p2_tab.reset_index().to_dict(orient="records"),
        p2_dilution=p2_dil.to_dict(orient="records"),
        p3_tab=p3_tab.reset_index().to_dict(orient="records"),
        p3_ctrl=t3_ctrl.reset_index().to_dict(orient="records"),
        p3_dilution=p3_dil.to_dict(orient="records"),
        cmy_enrichment=dict(cefoxitin=e_cef, amox_clav=e_aug, mean=e_cmy_mean),
        preds=[dict(pred_id=p, confidence=c, outcome=("dat" if o else "truot"), note=n) for p, c, o, n in preds],
    )
    (OUT / "hav_so_bao_cao.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
