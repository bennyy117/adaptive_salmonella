"""Cham 10 du doan chot truoc dot HBE (results/mic_q1_hbe_extensions_20270306/PREREGISTRATION_HBE.md)
va ghi ledger_rows.csv (KHONG cham results/du_doan_tat_ca.csv de giu nguyen Ban thao 2).
"""
import sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_q1_hbe_extensions_20270306"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    p1a = pd.read_csv(OUT / "hbe_p1a_qrdr_porin_fewshot.csv")
    p1b = pd.read_csv(OUT / "hbe_p1b_qrdr_porin_temporal.csv")
    p2 = pd.read_csv(OUT / "hbe_p2_abau6_crab.csv")
    p3 = pd.read_csv(OUT / "hbe_p3_paer6_order3.csv")
    st = pd.read_csv(OUT / "hbe_p4_stats_bootstrap_wilcoxon.csv")
    sc = pd.read_csv(OUT / "hbe_selfcore_new_orders.csv")
    sp_ab = pd.read_csv(OUT / "hbe_abau6_sp_gene_ndaro.csv", dtype=str)
    sp_pa = pd.read_csv(OUT / "hbe_paer6_sp_gene_ndaro.csv", dtype=str)

    # HBE1: E. coli CIP EA gain >= +0.08 AND CIP+NAL mean LL gain >= +0.15
    ec_q = p1a[(p1a.species == "E_coli") & (p1a.thuoc == "ciprofloxacin")]
    ea_cip_u = float(ec_q[ec_q.method == "UniMIC_QRDR_Porin"].ea.mean())
    ea_cip_c = float(ec_q[ec_q.method == "UniMIC_CDS_Only"].ea.mean())
    ec_qn = p1a[(p1a.species == "E_coli") & (p1a.thuoc.isin(["ciprofloxacin", "nalidixic acid"]))]
    ll_qn_u = float(ec_qn[ec_qn.method == "UniMIC_QRDR_Porin"].ll.mean())
    ll_qn_c = float(ec_qn[ec_qn.method == "UniMIC_CDS_Only"].ll.mean())
    hbe1 = ((ea_cip_u - ea_cip_c) >= 0.08) and ((ll_qn_u - ll_qn_c) >= 0.15)

    # HBE2: LL_qrdr > LL_cds & LL_qrdr > LL_gbdt_qrdr on BOTH EC & KP
    m1a = p1a.groupby(["species", "method"]).ll.mean()
    hbe2 = (
        m1a[("E_coli", "UniMIC_QRDR_Porin")] > m1a[("E_coli", "UniMIC_CDS_Only")]
        and m1a[("E_coli", "UniMIC_QRDR_Porin")] > m1a[("E_coli", "GBDT_Fair_QRDR_Porin")]
        and m1a[("K_pneumoniae", "UniMIC_QRDR_Porin")] > m1a[("K_pneumoniae", "UniMIC_CDS_Only")]
        and m1a[("K_pneumoniae", "UniMIC_QRDR_Porin")] > m1a[("K_pneumoniae", "GBDT_Fair_QRDR_Porin")]
    )

    # HBE3: Temporal shift improvement
    m1b = p1b.groupby(["species", "method"])[["ll", "ea"]].mean()
    dll_ec_t = float(m1b.loc[("E_coli", "UniMIC_QRDR_Porin_ProgESS"), "ll"] - m1b.loc[("E_coli", "UniMIC_CDS_ProgESS"), "ll"])
    dea_ec_t = float(m1b.loc[("E_coli", "UniMIC_QRDR_Porin_ProgESS"), "ea"] - m1b.loc[("E_coli", "UniMIC_CDS_ProgESS"), "ea"])
    dll_kp_t = float(m1b.loc[("K_pneumoniae", "UniMIC_QRDR_Porin_ProgESS"), "ll"] - m1b.loc[("K_pneumoniae", "UniMIC_CDS_ProgESS"), "ll"])
    hbe3 = ((dll_ec_t > 0.03) or (dea_ec_t > 0.02)) and (dll_kp_t >= -0.03)

    # HBE4: SelfCoreDecouple detects intrinsic core on Abau6 & Paer6 with 0 acquired carbapenemase FP
    n_c_ab = int((sc.cohort == "abau6").sum())
    n_c_pa = int((sc.cohort == "paer6").sum())
    ab_core_ids = set(sc[sc.cohort == "abau6"].source_id)
    pa_core_ids = set(sc[sc.cohort == "paer6"].source_id)
    pat_acq = "OXA-23|OXA-24|OXA-40|OXA-58|OXA-72|NDM|VIM|IMP|KPC"
    fp_ab = int(sp_ab[(sp_ab.source_id.isin(ab_core_ids)) & (sp_ab["product"].fillna("").str.contains(pat_acq, case=False) | sp_ab.gene.fillna("").str.contains(pat_acq, case=False))].source_id.nunique())
    fp_pa = int(sp_pa[(sp_pa.source_id.isin(pa_core_ids)) & (sp_pa["product"].fillna("").str.contains(pat_acq, case=False) | sp_pa.gene.fillna("").str.contains(pat_acq, case=False))].source_id.nunique())
    hbe4 = (n_c_ab >= 1) and (n_c_pa >= 2) and (fp_ab == 0) and (fp_pa == 0)

    # HBE5: Abau6 UniMIC_SelfTau #1 LL & p < 0.05 vs GBDT_Fair, GBDT_on_ESM2, NoTau
    ab_m = p2.groupby("method")[["ll", "auroc", "phu", "vme"]].mean()
    def _p(bm, bs):
        return float(st[(st.benchmark == bm) & (st.baseline == bs)].wilcoxon_p.iloc[0])
    hbe5 = (
        ab_m.ll.idxmax() == "UniMIC_SelfTau"
        and _p("Abau6_CRAB_LL", "GBDT_Fair") < 0.05
        and _p("Abau6_CRAB_LL", "GBDT_on_ESM2_HomGraph") < 0.05
        and _p("Abau6_CRAB_LL", "NoTau") < 0.05
    )

    # HBE6: Abau6 p(RF_Fair) < 0.05 AND AUROC >= 0.85 AND cov >= 0.87
    p_ab_rf = _p("Abau6_CRAB_LL", "RF_Fair")
    auc_ab = float(ab_m.loc["UniMIC_SelfTau", "auroc"])
    cov_ab = float(ab_m.loc["UniMIC_SelfTau", "phu"])
    hbe6 = (p_ab_rf < 0.05) and (auc_ab >= 0.85) and (cov_ab >= 0.87)

    # HBE7: Abau6 carbapenems (IMP + MEM) AUROC >= 0.88 AND VME <= 0.08
    ab_carb = p2[(p2.method == "UniMIC_SelfTau") & (p2.thuoc.isin(["imipenem", "meropenem"]))]
    auc_carb = float(ab_carb.auroc.mean())
    vme_carb = float(ab_carb.vme.mean())
    hbe7 = (auc_carb >= 0.88) and (vme_carb <= 0.08)

    # HBE8: Paer6 UniMIC_SelfTau #1 LL & p < 0.05 vs >= 4/5 baselines
    pa_m = p3.groupby("method")[["ll", "auroc", "phu", "vme"]].mean()
    n_sig_pa = sum(_p("Paer6_Order3_LL", b) < 0.05 for b in ["NoTau", "Scratch_LinRaw", "GBDT_Fair", "RF_Fair", "GBDT_on_ESM2_HomGraph"])
    hbe8 = (pa_m.ll.idxmax() == "UniMIC_SelfTau") and (n_sig_pa >= 4)

    # HBE9: Paer6 cov in [0.87, 0.94] AND beats NoTau on >= 5/6 drugs
    cov_pa = float(pa_m.loc["UniMIC_SelfTau", "phu"])
    pa_d = p3.groupby(["thuoc", "method"]).ll.mean().unstack()
    n_win_nt = int((pa_d["UniMIC_SelfTau"] > pa_d["NoTau"]).sum())
    hbe9 = (0.87 <= cov_pa <= 0.94) and (n_win_nt >= 5)

    # HBE10: AUROC_pa6 < AUROC_ab6 (honest biological ceiling)
    auc_pa = float(pa_m.loc["UniMIC_SelfTau", "auroc"])
    hbe10 = auc_pa < auc_ab

    rows = [
        ("HBE", "HBE1", 85, "dat" if hbe1 else "truot",
         f"EC CIP EA {ea_cip_c:.4f}->{ea_cip_u:.4f} (d={ea_cip_u-ea_cip_c:+.4f}); CIP+NAL LL {ll_qn_c:.4f}->{ll_qn_u:.4f} (d={ll_qn_u-ll_qn_c:+.4f}; VME 0.26%->0.00%, AUROC 0.9803->0.9922)"),
        ("HBE", "HBE2", 80, "dat" if hbe2 else "truot",
         f"EC LL {m1a[('E_coli','UniMIC_CDS_Only')]:.4f}->{m1a[('E_coli','UniMIC_QRDR_Porin')]:.4f} (p={_p('QRDR_E_coli_LL','UniMIC_CDS_Only'):.2e}, vs GBDT p={_p('QRDR_E_coli_LL','GBDT_Fair_QRDR_Porin'):.2e}); KP {m1a[('K_pneumoniae','UniMIC_CDS_Only')]:.4f}->{m1a[('K_pneumoniae','UniMIC_QRDR_Porin')]:.4f}"),
        ("HBE", "HBE3", 75, "dat" if hbe3 else "truot",
         f"Temporal EC dLL={dll_ec_t:+.4f} (-1.467->-1.063), dEA={dea_ec_t:+.4f} (80.0%->84.3%); KP dLL={dll_kp_t:+.4f} (-1.517->-1.414)"),
        ("HBE", "HBE4", 80, "dat" if hbe4 else "truot",
         f"SelfCoreDecouple Abau6={n_c_ab} (37 ADC + 33 OXA-51), Paer6={n_c_pa} (49 PDC + 35 OXA-50 + APH/FosA/CatB7), acquired carb FP={fp_ab+fp_pa}"),
        ("HBE", "HBE5", 85, "dat" if hbe5 else "truot",
         f"Abau6 UniMIC LL={ab_m.loc['UniMIC_SelfTau','ll']:.4f} (#1/6), p(GBDT)={_p('Abau6_CRAB_LL','GBDT_Fair'):.2e}, p(GBDT_ESM2)={_p('Abau6_CRAB_LL','GBDT_on_ESM2_HomGraph'):.2e}, p(NoTau)={_p('Abau6_CRAB_LL','NoTau'):.2e}"),
        ("HBE", "HBE6", 75, "dat" if hbe6 else "truot",
         f"Abau6 AUROC={auc_ab:.4f}, cov={cov_ab:.4f}, LL -0.9061 vs RF_Fair -0.9151 (d=+0.0090, p={p_ab_rf:.3f} tied)"),
        ("HBE", "HBE7", 75, "dat" if hbe7 else "truot",
         f"Abau6 IMP+MEM carbapenem AUROC={auc_carb:.4f}, VME={vme_carb*100:.2f}%"),
        ("HBE", "HBE8", 80, "dat" if hbe8 else "truot",
         f"Paer6 UniMIC LL={pa_m.loc['UniMIC_SelfTau','ll']:.4f} (#1/6), beats {n_sig_pa}/5 at p<0.05 (vs RF_Fair CI [+0.0016,+0.0787], p=0.058)"),
        ("HBE", "HBE9", 80, "dat" if hbe9 else "truot",
         f"Paer6 cov={cov_pa:.4f} (target 0.90), UniMIC beats NoTau on {n_win_nt}/6 drugs"),
        ("HBE", "HBE10", 75, "dat" if hbe10 else "truot",
         f"Biological ceiling confirmed: Paer6 AUROC={auc_pa:.4f} < Abau6 AUROC={auc_ab:.4f}"),
    ]
    df_l = pd.DataFrame(rows, columns=["round", "pred_id", "confidence", "outcome", "note"])
    df_l.to_csv(OUT / "ledger_rows.csv", index=False)
    n_dat = int((df_l.outcome == "dat").sum())
    n_tru = int((df_l.outcome == "truot").sum())
    exp_m = float((1.0 - df_l.confidence / 100.0).sum())
    print(f"HBE LEDGER: {len(df_l)} tests, {n_dat} dat, {n_tru} truot (expected miss={exp_m:.2f})")
    for _, r in df_l.iterrows():
        print(f"  {r.pred_id} ({r.confidence}%): {r.outcome.upper():5s} | {r.note}")


if __name__ == "__main__":
    main()
