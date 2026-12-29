"""Cham 10 du doan chot truoc cua dot HBC + tinh khoang tin cay 95% Bootstrap & kiem dinh Wilcoxon hai phia."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[2]
HBB = ROOT / "results/mic_unimic_final_20270303"
OUT = ROOT / "results/mic_q1_reviewer_proof_20270304"


def boot_ci_diff(a: np.ndarray, b: np.ndarray, B: int = 2000, seed: int = 2026):
    diff = np.asarray(a, dtype=np.float64) - np.asarray(b, dtype=np.float64)
    diff = diff[np.isfinite(diff)]
    n = len(diff)
    if n < 2:
        return float(np.mean(diff)) if n == 1 else np.nan, np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(B, n))
    means = diff[idx].mean(axis=1)
    lo, hi = np.percentile(means, [2.5, 97.5])
    if np.allclose(diff, 0.0):
        pval = 1.0
    else:
        pval = float(wilcoxon(diff, alternative="two-sided").pvalue)
    return float(diff.mean()), float(lo), float(hi), pval


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 260)

    hbb_rep = json.loads((HBB / "hbb_so_bao_cao.json").read_text(encoding="utf-8"))
    sal_c = pd.read_csv(OUT / "hbc_p1a_sal10_ml_cells.csv")
    sal_a = pd.read_csv(OUT / "hbc_p1a_sal10_auc_post12.csv")
    cg_ml = pd.read_csv(OUT / "hbc_p1b_cg_ml_fewshot.csv")
    ab_zs = pd.read_csv(OUT / "hbc_p2a_abau_zeroshot_gen.csv")
    ab_fs = pd.read_csv(OUT / "hbc_p2b_abau_fewshot.csv")
    temp = pd.read_csv(OUT / "hbc_p3_temporal_shift.csv")

    # === 1A. SALMONELLA 10 UNSEEN SEROVARS: ML BASELINES vs UniMIC ===
    s_rows = []
    for arm, g in sal_c.groupby("arm", sort=False):
        nt, nr = int(g.n.sum()), int(g.n_R.sum())
        c20 = g[g.n_cx >= 20]
        dll = float(g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False).mean())
        ga = sal_a[sal_a.arm == arm]
        n13 = int(ga.n_post12.sum()); nr13 = int(ga.nR_post12.sum()); sot13 = int(ga.sot_post12.sum())
        s_rows.append(dict(
            arm=arm, chac=float(g.n_chac.sum() / nt), sot=int(g.n_sot.sum()), vme=float(g.n_sot.sum() / nr),
            cov62=float(c20.phu_mean.mean()), width=float(c20.rong_mean.mean()), ll=dll,
            sr_auroc=float(ga.auroc.mean()), sr_f1=float(ga.f1.mean()),
            post12_ll=float(np.average(ga.ll_post12.dropna(), weights=ga.loc[ga.ll_post12.notna(), "n_post12"])),
            post12_vme=float(sot13 / max(nr13, 1)), post12_cov=float(ga.phu_post12.mean()),
        ))
    T1A = pd.DataFrame(s_rows)
    hbb_sal = [r for r in hbb_rep["p1_summary"] if r["species"] == "Salmonella_10" and r["arm"] == "UniMIC_ZeroShot_SelfTau"][0]
    u_sal = T1A[T1A.arm == "UniMIC_ZeroShot_SelfTau"].iloc[0]
    g0a_sal = abs(float(u_sal.ll) - float(hbb_sal["ll"]))
    print(f"=== CONG G0a (Sal10 UniMIC LL diff vs HBB): {g0a_sal:.2e} (sot={int(u_sal.sot)} vs {int(hbb_sal['sot'])}) ===")

    print("\n=== 1A. SALMONELLA 10 SEROVAR MOI (14.683 MIC) + POST-2012 SUBSET ===")
    print(T1A.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    # Paired Wilcoxon across all 70 serovar x drug cells on Salmonella 10!
    piv_sal_ll = sal_c.pivot(index=["thuoc", "nhom"], columns="arm", values="ll")
    stat_rows = []
    for base in ["GBDT_Ordinal", "RF_Ordinal", "MLP_Ordinal", "GBDT_Kmer3"]:
        dm, lo, hi, pv = boot_ci_diff(piv_sal_ll["UniMIC_ZeroShot_SelfTau"].values, piv_sal_ll[base].values)
        stat_rows.append(dict(benchmark="Sal10_cells70_LL", baseline=base, diff_mean=dm, ci95_lo=lo, ci95_hi=hi, wilcoxon_p=pv))

    # === 1B. CROSS-GENUS FEW-SHOT ML BASELINES (n=50, 100) ===
    t1b_rows = []
    for (sp, nl, m), g in cg_ml.groupby(["species", "n_lab", "method"], sort=False):
        t1b_rows.append(dict(
            species=sp, n_lab=int(nl), method=m,
            ll=float(g.groupby("seed").ll.mean().mean()),
            ea=float(g.groupby("seed").ea.mean().mean()),
            vme=float(g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).mean()),
            phu=float(g.groupby("seed").phu.mean().mean()),
            auroc=float(g.groupby("seed").auroc.mean().mean()),
            f1=float(g.groupby("seed").f1.mean().mean()),
        ))
    T1B = pd.DataFrame(t1b_rows)
    print("\n=== 1B. CROSS-GENUS FEW-SHOT ML BASELINES vs UniMIC (n=50, 100, TB 5 SPLITS) ===")
    print(T1B.sort_values(["species", "n_lab", "method"]).to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    for base in ["GBDT_Ordinal", "RF_Ordinal", "MLP_Ordinal"]:
        piv = cg_ml.pivot(index=["species", "thuoc", "seed", "n_lab"], columns="method", values="ll")
        dm, lo, hi, pv = boot_ci_diff(piv["UniMIC_SelfTau"].values, piv[base].values)
        stat_rows.append(dict(benchmark="CG_fewshot_n50_100_LL", baseline=base, diff_mean=dm, ci95_lo=lo, ci95_hi=hi, wilcoxon_p=pv))

    # === 2. CROSS-ORDER Acinetobacter baumannii ===
    print("\n=== 2A. CROSS-ORDER ZERO-SHOT: Salmonella -> A. baumannii gentamicin (n=500, 0% labels) ===")
    print(ab_zs.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    t2b_rows = []
    for (nl, m), g in ab_fs.groupby(["n_lab", "method"], sort=False):
        t2b_rows.append(dict(
            n_lab=int(nl), method=m,
            ll=float(g.groupby("seed").ll.mean().mean()),
            ea=float(g.groupby("seed").ea.mean().mean()),
            vme=float(g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).mean()),
            phu=float(g.groupby("seed").phu.mean().mean()),
            auroc=float(g.groupby("seed").auroc.mean().mean()),
            auroc_gen=float(g[g.thuoc == "gentamicin"].auroc.mean()),
            auroc_cip=float(g[g.thuoc == "ciprofloxacin"].auroc.mean()),
        ))
    T2B = pd.DataFrame(t2b_rows)
    print("\n=== 2B. CROSS-ORDER FEW-SHOT A. baumannii (GEN + CIP, 91% censored, TB 5 SPLITS) ===")
    print(T2B.sort_values(["n_lab", "method"]).to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    for base in ["Scratch_LinRaw", "GBDT_Ordinal", "RF_Ordinal", "AdaptiveTransfer_NoTau"]:
        piv = ab_fs[ab_fs.n_lab.isin([50, 100])].pivot(index=["thuoc", "seed", "n_lab"], columns="method", values="ll")
        dm, lo, hi, pv = boot_ci_diff(piv["AdaptiveTransfer_SelfTau"].values, piv[base].values)
        stat_rows.append(dict(benchmark="Abau_n50_100_LL", baseline=base, diff_mean=dm, ci95_lo=lo, ci95_hi=hi, wilcoxon_p=pv))

    # === 3. PROSPECTIVE TEMPORAL SHIFT ===
    t3_rows = []
    for (sp, m), g in temp.groupby(["species", "method"], sort=False):
        t3_rows.append(dict(
            species=sp, method=m,
            ll=float(g.groupby("seed").ll.mean().mean()),
            ea=float(g.groupby("seed").ea.mean().mean()),
            vme=float(g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).mean()),
            phu=float(g.groupby("seed").phu.mean().mean()),
            rong=float(g.groupby("seed").rong.mean().mean()),
        ))
    T3 = pd.DataFrame(t3_rows)
    print("\n=== 3. PROSPECTIVE TEMPORAL SHIFT (E. coli <=2012->2013-22; K. pneumo <=2010->2011-16) ===")
    print(T3.sort_values(["species", "method"]).to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    STATS = pd.DataFrame(stat_rows)
    STATS.to_csv(OUT / "hbc_p4_stats_bootstrap_wilcoxon.csv", index=False)
    print("\n=== 4. STATISTICAL TESTS (95% BOOTSTRAP CI + TWO-SIDED PAIRED WILCOXON) ===")
    print(STATS.to_string(index=False, float_format=lambda x: f"{x:.4e}" if abs(x) < 1e-3 and x != 0 else f"{x:.4f}"))

    # === CHAM 10 DU DOAN HBC1..HBC10 ===
    def _s1(arm): return T1A[T1A.arm == arm].iloc[0]
    def _s1b(sp, nl, m): return T1B[(T1B.species == sp) & (T1B.n_lab == nl) & (T1B.method == m)].iloc[0]
    def _s2a(m): return ab_zs[ab_zs.method == m].iloc[0]
    def _s2b(nl, m): return T2B[(T2B.n_lab == nl) & (T2B.method == m)].iloc[0]
    def _s3(sp, m): return T3[(T3.species == sp) & (T3.method == m)].iloc[0]
    def _pv(bm, b): return float(STATS[(STATS.benchmark == bm) & (STATS.baseline == b)].wilcoxon_p.iloc[0])

    u1, g1, r1, m1, k1 = _s1("UniMIC_ZeroShot_SelfTau"), _s1("GBDT_Ordinal"), _s1("RF_Ordinal"), _s1("MLP_Ordinal"), _s1("GBDT_Kmer3")

    hbc3_wins = all(
        _s1b(sp, nl, "UniMIC_SelfTau").ll > _s1b(sp, nl, base).ll
        for sp in ["E_coli", "K_pneumoniae"] for nl in [50, 100] for base in ["GBDT_Ordinal", "RF_Ordinal", "MLP_Ordinal"]
    )
    hbc6_wins = all(
        _s2b(nl, "AdaptiveTransfer_SelfTau").ll > _s2b(nl, base).ll
        for nl in [50, 100] for base in ["Scratch_LinRaw", "GBDT_Ordinal", "RF_Ordinal", "AdaptiveTransfer_NoTau"]
    )

    preds = [
        ("HBC1", 85,
         all(u1.sot < b.sot and u1.ll > b.ll for b in [g1, r1, m1, k1])
         and (u1.sr_auroc > g1.sr_auroc) and (u1.sr_auroc > r1.sr_auroc),
         f"Sal10 UniMIC sot={int(u1.sot)} LL={u1.ll:.4f} AUC={u1.sr_auroc:.4f} vs GBDT({int(g1.sot)}/{g1.ll:.3f}/{g1.sr_auroc:.3f}), RF({int(r1.sot)}/{r1.ll:.3f}/{r1.sr_auroc:.3f}), MLP({int(m1.sot)}/{m1.ll:.3f}), Kmer3({int(k1.sot)}/{k1.ll:.3f})"),
        ("HBC2", 80,
         all(_pv("Sal10_cells70_LL", b) < 0.01 for b in ["GBDT_Ordinal", "RF_Ordinal", "MLP_Ordinal"]),
         f"Sal10 Wilcoxon p vs GBDT={_pv('Sal10_cells70_LL','GBDT_Ordinal'):.2e}, RF={_pv('Sal10_cells70_LL','RF_Ordinal'):.2e}, MLP={_pv('Sal10_cells70_LL','MLP_Ordinal'):.2e}"),
        ("HBC3", 80,
         hbc3_wins and (_pv("CG_fewshot_n50_100_LL", "GBDT_Ordinal") < 0.01) and (_pv("CG_fewshot_n50_100_LL", "RF_Ordinal") < 0.01),
         f"CG@50/100 12/12 LL wins={hbc3_wins}; Wilcoxon p vs GBDT={_pv('CG_fewshot_n50_100_LL','GBDT_Ordinal'):.2e}, RF={_pv('CG_fewshot_n50_100_LL','RF_Ordinal'):.2e}"),
        ("HBC4", 75,
         (_s1b("E_coli", 100, "UniMIC_SelfTau").auroc > _s1b("E_coli", 100, "GBDT_Ordinal").auroc)
         and (_s1b("E_coli", 100, "UniMIC_SelfTau").auroc > _s1b("E_coli", 100, "RF_Ordinal").auroc)
         and (_s1b("K_pneumoniae", 100, "UniMIC_SelfTau").auroc > _s1b("K_pneumoniae", 100, "GBDT_Ordinal").auroc)
         and (_s1b("K_pneumoniae", 100, "UniMIC_SelfTau").auroc > _s1b("K_pneumoniae", 100, "RF_Ordinal").auroc),
         f"S/R AUROC@100: EC UniMIC={_s1b('E_coli',100,'UniMIC_SelfTau').auroc:.4f} vs GBDT={_s1b('E_coli',100,'GBDT_Ordinal').auroc:.4f}/RF={_s1b('E_coli',100,'RF_Ordinal').auroc:.4f}; KP UniMIC={_s1b('K_pneumoniae',100,'UniMIC_SelfTau').auroc:.4f} vs GBDT={_s1b('K_pneumoniae',100,'GBDT_Ordinal').auroc:.4f}/RF={_s1b('K_pneumoniae',100,'RF_Ordinal').auroc:.4f}"),
        ("HBC5", 75,
         (_s2a("UniMIC_ZeroShot_SelfTau").auroc >= 0.72)
         and (_s2a("UniMIC_ZeroShot_SelfTau").ll > _s2a("Lin179_Raw").ll)
         and (_s2a("UniMIC_ZeroShot_SelfTau").ll > _s2a("GBDT_Ordinal").ll)
         and (_s2a("UniMIC_ZeroShot_SelfTau").auroc > _s2a("Lin179_Raw").auroc)
         and (_s2a("UniMIC_ZeroShot_SelfTau").auroc > _s2a("GBDT_Ordinal").auroc),
         f"A. baumannii ZeroShot GEN: UniMIC AUC={_s2a('UniMIC_ZeroShot_SelfTau').auroc:.4f} LL={_s2a('UniMIC_ZeroShot_SelfTau').ll:.4f} vs Lin179({ _s2a('Lin179_Raw').auroc:.4f}/{_s2a('Lin179_Raw').ll:.4f}) & GBDT({_s2a('GBDT_Ordinal').auroc:.4f}/{_s2a('GBDT_Ordinal').ll:.4f})"),
        ("HBC6", 80,
         hbc6_wins and (_s2b(100, "AdaptiveTransfer_SelfTau").vme <= 0.05),
         f"A. baumannii n=50/100 all-beats={hbc6_wins}; @100 UniMIC LL={_s2b(100,'AdaptiveTransfer_SelfTau').ll:.4f} VME={_s2b(100,'AdaptiveTransfer_SelfTau').vme:.4f} vs NoTau({_s2b(100,'AdaptiveTransfer_NoTau').ll:.4f}) GBDT({_s2b(100,'GBDT_Ordinal').ll:.4f}) RF({_s2b(100,'RF_Ordinal').ll:.4f})"),
        ("HBC7", 75,
         (_s2b(100, "AdaptiveTransfer_SelfTau").auroc_gen >= 0.85)
         and (_s2b(100, "AdaptiveTransfer_SelfTau").auroc >= 0.80)
         and (_s2b(100, "AdaptiveTransfer_SelfTau").ll > _s2b(100, "AdaptiveTransfer_NoTau").ll),
         f"A. baumannii@100 UniMIC: AUC_GEN={_s2b(100,'AdaptiveTransfer_SelfTau').auroc_gen:.4f}, AUC_avg={_s2b(100,'AdaptiveTransfer_SelfTau').auroc:.4f}, LL={_s2b(100,'AdaptiveTransfer_SelfTau').ll:.4f} vs NoTau {_s2b(100,'AdaptiveTransfer_NoTau').ll:.4f}"),
        ("HBC8", 80,
         all(_s3("E_coli", "AdaptiveTransfer_SelfTau_ProgESS").ll > _s3("E_coli", b).ll
             for b in ["ZeroShot_UniMIC", "Scratch_LinRaw", "GBDT_Ordinal", "AdaptiveTransfer_NoTau_ProgESS"])
         and (_s3("E_coli", "AdaptiveTransfer_SelfTau_ProgESS").phu >= 0.88)
         and (_s3("E_coli", "AdaptiveTransfer_SelfTau_ProgESS").vme <= 0.08),
         f"E. coli Temporal(2013-22): UniMIC LL={_s3('E_coli','AdaptiveTransfer_SelfTau_ProgESS').ll:.4f} cov={_s3('E_coli','AdaptiveTransfer_SelfTau_ProgESS').phu:.4f} VME={_s3('E_coli','AdaptiveTransfer_SelfTau_ProgESS').vme:.4f} vs NoTau({_s3('E_coli','AdaptiveTransfer_NoTau_ProgESS').ll:.4f}) GBDT({_s3('E_coli','GBDT_Ordinal').ll:.4f})"),
        ("HBC9", 80,
         all(_s3("K_pneumoniae", "AdaptiveTransfer_SelfTau_ProgESS").ll > _s3("K_pneumoniae", b).ll
             for b in ["ZeroShot_UniMIC", "Scratch_LinRaw", "GBDT_Ordinal", "AdaptiveTransfer_NoTau_ProgESS"])
         and (_s3("K_pneumoniae", "AdaptiveTransfer_SelfTau_ProgESS").phu >= 0.88)
         and (_s3("K_pneumoniae", "AdaptiveTransfer_SelfTau_ProgESS").vme <= 0.05),
         f"K. pneumo Temporal(2011-16): UniMIC LL={_s3('K_pneumoniae','AdaptiveTransfer_SelfTau_ProgESS').ll:.4f} cov={_s3('K_pneumoniae','AdaptiveTransfer_SelfTau_ProgESS').phu:.4f} VME={_s3('K_pneumoniae','AdaptiveTransfer_SelfTau_ProgESS').vme:.4f} vs NoTau({_s3('K_pneumoniae','AdaptiveTransfer_NoTau_ProgESS').ll:.4f}) GBDT({_s3('K_pneumoniae','GBDT_Ordinal').ll:.4f})"),
        ("HBC10", 85,
         (u1.post12_vme <= 0.03) and (u1.post12_cov >= 0.90)
         and (u1.post12_ll > g1.post12_ll) and (u1.post12_ll > r1.post12_ll)
         and (u1.post12_vme < g1.post12_vme) and (u1.post12_vme < r1.post12_vme),
         f"Sal10 >=2013: UniMIC VME={u1.post12_vme:.4f} cov={u1.post12_cov:.4f} LL={u1.post12_ll:.4f} vs GBDT(VME {g1.post12_vme:.4f}, LL {g1.post12_ll:.4f}) & RF(VME {r1.post12_vme:.4f}, LL {r1.post12_ll:.4f})"),
    ]

    print("\n=== CHAM 10 DU DOAN HBC ===")
    n_dat = 0
    lrows = []
    for pid, conf, ok, note in preds:
        st = "dat" if ok else "truot"
        n_dat += int(ok)
        print(f"  {pid:5s} (tin {conf}): {st.upper():5s} | {note}")
        lrows.append(dict(
            round="HBC", pred_id=pid, night=101, confidence=conf, outcome=st,
            prereg_file="results/mic_q1_reviewer_proof_20270304/PREREGISTRATION_HBC.md",
            outcome_source="results/mic_q1_reviewer_proof_20270304/cham_hbc.txt",
            note=note,
        ))
    print(f"\nTONG KET HBC: {len(preds)} phep thu that, {n_dat} dat, {len(preds)-n_dat} truot (du bao truot 2.05)")

    pd.DataFrame(lrows).to_csv(OUT / "ledger_rows.csv", index=False)
    rep = dict(
        g0a_sal_ll_diff=g0a_sal,
        t1a_sal10=T1A.to_dict(orient="records"),
        t1b_cg_ml=T1B.to_dict(orient="records"),
        t2a_abau_zs=ab_zs.to_dict(orient="records"),
        t2b_abau_fs=T2B.to_dict(orient="records"),
        t3_temporal=T3.to_dict(orient="records"),
        stats=STATS.to_dict(orient="records"),
        preds=[dict(pred_id=p, confidence=c, outcome=("dat" if o else "truot"), note=n) for p, c, o, n in preds],
    )
    (OUT / "hbc_so_bao_cao.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
