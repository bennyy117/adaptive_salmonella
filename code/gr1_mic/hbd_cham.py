"""Cham 8 du doan chot truoc dot HBD (Fair ML baselines + Hyperparameter Sensitivity Plateaus)."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[2]
HBA = ROOT / "results/mic_tauprior_panel_20270302"
HBB = ROOT / "results/mic_unimic_final_20270303"
HBC = ROOT / "results/mic_q1_reviewer_proof_20270304"
OUT = ROOT / "results/mic_q1_fair_sensitivity_20270305"


def boot_ci_diff(a, b, B=2000, seed=2026):
    diff = np.asarray(a, dtype=np.float64) - np.asarray(b, dtype=np.float64)
    diff = diff[np.isfinite(diff)]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(diff), size=(B, len(diff)))
    means = diff[idx].mean(axis=1)
    lo, hi = np.percentile(means, [2.5, 97.5])
    pv = 1.0 if np.allclose(diff, 0.0) else float(wilcoxon(diff, alternative="two-sided").pvalue)
    return float(diff.mean()), float(lo), float(hi), pv


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 260)

    sal_c = pd.read_csv(OUT / "hbd_p1a_sal10_fair_cells.csv")
    sal_a = pd.read_csv(OUT / "hbd_p1a_sal10_fair_auc.csv")
    cg_f = pd.read_csv(OUT / "hbd_p1b_cg_fair_ml.csv")
    ab_zsf = pd.read_csv(OUT / "hbd_p1c_abau_zs_fair.csv")
    ab_fsf = pd.read_csv(OUT / "hbd_p1c_abau_fs100_fair.csv")
    s_core = pd.read_csv(OUT / "hbd_p2a_sens_selfcore.csv")
    s_cc_l = pd.read_csv(OUT / "hbd_p2b_sens_cc_lam.csv")
    s_fs20 = pd.read_csv(OUT / "hbd_p2b_sens_fs20_lam.csv")
    s_sal_r = pd.read_csv(OUT / "hbd_p2c_sens_sal_rho.csv")
    s_cc_r = pd.read_csv(OUT / "hbd_p2c_sens_cc_rho.csv")

    hbc_cg = pd.read_csv(HBC / "hbc_p1b_cg_ml_fewshot.csv")
    hbc_ab_zs = pd.read_csv(HBC / "hbc_p2a_abau_zeroshot_gen.csv")
    hbc_ab_fs = pd.read_csv(HBC / "hbc_p2b_abau_fewshot.csv")

    # === 1A. SALMONELLA 10 SV FAIR ML ===
    rows_1a = []
    for arm, g in sal_c.groupby("arm", sort=False):
        nt, nr = int(g.n.sum()), int(g.n_R.sum())
        c20 = g[g.n_cx >= 20]
        dll = float(g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False).mean())
        ga = sal_a[sal_a.arm == arm]
        rows_1a.append(dict(
            arm=arm, chac=float(g.n_chac.sum() / nt), sot=int(g.n_sot.sum()), vme=float(g.n_sot.sum() / nr),
            cov62=float(c20.phu_mean.mean()), width=float(c20.rong_mean.mean()), ll=dll,
            sr_auroc=float(ga.auroc.mean()), sr_f1=float(ga.f1.mean()),
        ))
    T1A = pd.DataFrame(rows_1a)
    print("=== 1A. SALMONELLA 10 SV — FAIR UNWEIGHTED ML + GBDT_on_ESM2_HomGraph ===")
    print(T1A.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    # === 1B. CROSS-GENUS FEW-SHOT FAIR ML ===
    uni_cg = hbc_cg[hbc_cg.method == "UniMIC_SelfTau"][["species", "thuoc", "seed", "n_lab", "method", "n_test", "n_R", "ll", "ea", "vme", "phu", "rong", "auroc", "f1"]]
    cg_comb = pd.concat([uni_cg, cg_f], ignore_index=True)
    rows_1b = []
    for (sp, nl, m), g in cg_comb.groupby(["species", "n_lab", "method"], sort=False):
        rows_1b.append(dict(
            species=sp, n_lab=int(nl), method=m,
            ll=float(g.groupby("seed").ll.mean().mean()),
            ea=float(g.groupby("seed").ea.mean().mean()),
            vme=float(g.groupby("seed").vme.mean().mean()),
            phu=float(g.groupby("seed").phu.mean().mean()),
            auroc=float(g.groupby("seed").auroc.mean().mean()),
            f1=float(g.groupby("seed").f1.mean().mean()),
        ))
    T1B = pd.DataFrame(rows_1b)
    print("\n=== 1B. CROSS-GENUS FEW-SHOT FAIR ML vs UniMIC (n=50, 100) ===")
    print(T1B.sort_values(["species", "n_lab", "method"]).to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    # === 1C. A. BAUMANNII FAIR ML ===
    ab_zs_c = pd.concat([hbc_ab_zs[hbc_ab_zs.method == "UniMIC_ZeroShot_SelfTau"][["method", "ll", "ea", "vme", "phu", "auroc", "f1"]], ab_zsf], ignore_index=True)
    print("\n=== 1C. A. BAUMANNII ZERO-SHOT GEN (FAIR) ===")
    print(ab_zs_c.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    uni_ab = hbc_ab_fs[(hbc_ab_fs.n_lab == 100) & (hbc_ab_fs.method == "AdaptiveTransfer_SelfTau")][["thuoc", "seed", "n_lab", "method", "n_R", "ll", "ea", "vme", "phu", "auroc"]]
    ab_comb = pd.concat([uni_ab, ab_fsf], ignore_index=True)
    T1C = ab_comb.groupby("method", sort=False).agg(ll=("ll", "mean"), ea=("ea", "mean"), vme=("vme", "mean"), phu=("phu", "mean"), auroc=("auroc", "mean")).reset_index()
    print("\n=== 1C. A. BAUMANNII @100 (GEN+CIP, FAIR) ===")
    print(T1C.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    # === STATISTICAL TESTS (FAIR) ===
    stat_rows = []
    piv_sal = sal_c.pivot(index=["thuoc", "nhom"], columns="arm", values="ll")
    for b in ["GBDT_Fair", "RF_Fair", "MLP_Fair", "GBDT_Kmer3_Fair", "GBDT_on_ESM2_HomGraph"]:
        dm, lo, hi, pv = boot_ci_diff(piv_sal["UniMIC_ZeroShot_SelfTau"], piv_sal[b])
        stat_rows.append(dict(benchmark="Sal10_Fair_LL", baseline=b, diff_mean=dm, ci95_lo=lo, ci95_hi=hi, wilcoxon_p=pv))

    piv_cg = cg_comb.pivot(index=["species", "thuoc", "seed", "n_lab"], columns="method", values="ll")
    for b in ["GBDT_Fair", "RF_Fair", "MLP_Fair", "GBDT_on_ESM2_HomGraph"]:
        dm, lo, hi, pv = boot_ci_diff(piv_cg["UniMIC_SelfTau"], piv_cg[b])
        stat_rows.append(dict(benchmark="CG_n50_100_Fair_LL", baseline=b, diff_mean=dm, ci95_lo=lo, ci95_hi=hi, wilcoxon_p=pv))

    piv_ab = ab_comb.pivot(index=["thuoc", "seed"], columns="method", values="ll")
    for b in ["GBDT_Fair", "RF_Fair", "GBDT_on_ESM2_HomGraph"]:
        dm, lo, hi, pv = boot_ci_diff(piv_ab["AdaptiveTransfer_SelfTau"], piv_ab[b])
        stat_rows.append(dict(benchmark="Abau_n100_Fair_LL", baseline=b, diff_mean=dm, ci95_lo=lo, ci95_hi=hi, wilcoxon_p=pv))

    STATS = pd.DataFrame(stat_rows)
    STATS.to_csv(OUT / "hbd_fair_stats_bootstrap_wilcoxon.csv", index=False)
    print("\n=== FAIR BOOTSTRAP 95% CI & WILCOXON TESTS ===")
    print(STATS.to_string(index=False, float_format=lambda x: f"{x:.4e}" if abs(x) < 1e-3 and x != 0 else f"{x:.4f}"))

    # === 2. HYPERPARAMETER SENSITIVITY PLATEAUS ===
    print("\n=== 2A. SENSITIVITY: SelfCoreDecouple (tau_tight, p_core) ===")
    print(s_core.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    # Aggregate 4-continent lam_delta
    cc_l_dir = s_cc_l.groupby(["species", "direction", "lam_delta"]).apply(
        lambda x: pd.Series(dict(
            ll=x.groupby("seed").ll.mean().mean(), ea=x.groupby("seed").ea.mean().mean(),
            phu=x.groupby("seed").phu.mean().mean(),
            vme=x.groupby("seed").apply(lambda z: z.n_sot.sum() / z.n_R.sum(), include_groups=False).mean(),
        )), include_groups=False
    ).reset_index()
    T_cc_lam = cc_l_dir.groupby("lam_delta").agg(ll=("ll", "mean"), ea=("ea", "mean"), phu=("phu", "mean"), vme=("vme", "mean")).reset_index()
    print("\n=== 2B. SENSITIVITY: SelfTau lam_delta (4-Continent Mean) ===")
    print(T_cc_lam.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    T_fs20 = s_fs20.groupby(["species", "lam_delta"]).apply(
        lambda x: pd.Series(dict(ll=x.groupby("seed").ll.mean().mean(), ea=x.groupby("seed").ea.mean().mean())),
        include_groups=False,
    ).reset_index()
    print("\n=== 2B. SENSITIVITY: SelfTau lam_delta (Few-Shot n=20) ===")
    print(T_fs20.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    cc_r_dir = s_cc_r.groupby(["species", "direction", "rho_min"]).apply(
        lambda x: pd.Series(dict(
            phu=x.groupby("seed").phu.mean().mean(), rong=x.groupby("seed").rong.mean().mean(),
            vme=x.groupby("seed").apply(lambda z: z.n_sot.sum() / z.n_R.sum(), include_groups=False).mean(),
        )), include_groups=False
    ).reset_index()
    T_rho = cc_r_dir.groupby("rho_min").agg(cc_phu=("phu", "mean"), cc_vme=("vme", "mean"), cc_rong=("rong", "mean")).reset_index().merge(s_sal_r, on="rho_min")
    print("\n=== 2C. SENSITIVITY: w_prog_ess rho_min (4-Continent + Salmonella 10 sv) ===")
    print(T_rho.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    # === CHAM 8 DU DOAN HBD1..HBD8 ===
    def _a1(arm): return T1A[T1A.arm == arm].iloc[0]
    def _b1(sp, nl, m): return T1B[(T1B.species == sp) & (T1B.n_lab == nl) & (T1B.method == m)].iloc[0]
    def _pv(bm, b): return float(STATS[(STATS.benchmark == bm) & (STATS.baseline == b)].wilcoxon_p.iloc[0])

    u1, gf, rf, mf, kf, ge = _a1("UniMIC_ZeroShot_SelfTau"), _a1("GBDT_Fair"), _a1("RF_Fair"), _a1("MLP_Fair"), _a1("GBDT_Kmer3_Fair"), _a1("GBDT_on_ESM2_HomGraph")
    hbd3_raw = all(_b1(sp, nl, "UniMIC_SelfTau").ll > _b1(sp, nl, b).ll for sp in ["E_coli", "K_pneumoniae"] for nl in [50, 100] for b in ["GBDT_Fair", "RF_Fair", "MLP_Fair"])
    hbd3_esm = all(_b1(sp, nl, "UniMIC_SelfTau").ll > _b1(sp, nl, "GBDT_on_ESM2_HomGraph").ll for sp in ["E_coli", "K_pneumoniae"] for nl in [50, 100])

    u_abz = ab_zs_c[ab_zs_c.method == "UniMIC_ZeroShot_SelfTau"].iloc[0]
    g_abz = ab_zs_c[ab_zs_c.method == "GBDT_Fair"].iloc[0]
    u_ab1 = T1C[T1C.method == "AdaptiveTransfer_SelfTau"].iloc[0]

    nz_cc = T_cc_lam[T_cc_lam.lam_delta > 0]
    nt_cc_ll = float(T_cc_lam[T_cc_lam.lam_delta == 0].ll.iloc[0])
    ec_nt20 = float(T_fs20[(T_fs20.species == "E_coli") & (T_fs20.lam_delta == 0)].ll.iloc[0])
    kp_nt20 = float(T_fs20[(T_fs20.species == "K_pneumoniae") & (T_fs20.lam_delta == 0)].ll.iloc[0])
    ec_nz20 = T_fs20[(T_fs20.species == "E_coli") & (T_fs20.lam_delta > 0)]
    kp_nz20 = T_fs20[(T_fs20.species == "K_pneumoniae") & (T_fs20.lam_delta > 0)]
    r_sub = T_rho[T_rho.rho_min >= 0.10]

    preds = [
        ("HBD1", 85,
         all(u1.sot < b.sot and u1.ll > b.ll and u1.sr_auroc > b.sr_auroc for b in [gf, rf, mf, kf]),
         f"Sal10 Fair: UniMIC sot={int(u1.sot)} LL={u1.ll:.4f} AUC={u1.sr_auroc:.4f} vs GBDT({int(gf.sot)}/{gf.ll:.3f}/{gf.sr_auroc:.3f}), RF({int(rf.sot)}/{rf.ll:.3f}/{rf.sr_auroc:.3f}), MLP({int(mf.sot)}/{mf.ll:.3f}/{mf.sr_auroc:.3f}), Kmer3({int(kf.sot)}/{kf.ll:.3f}/{kf.sr_auroc:.3f})"),
        ("HBD2", 75,
         (ge.ll > gf.ll) and (ge.sot < gf.sot) and (u1.ll > ge.ll) and (u1.sot < ge.sot),
         f"Sal10 Decomp: GBDT_Raw({int(gf.sot)}/{gf.ll:.3f}) -> GBDT_on_ESM2({int(ge.sot)}/{ge.ll:.3f}) -> UniMIC({int(u1.sot)}/{u1.ll:.3f})"),
        ("HBD3", 80,
         hbd3_raw and hbd3_esm and all(_pv("CG_n50_100_Fair_LL", b) < 1e-6 for b in ["GBDT_Fair", "RF_Fair", "MLP_Fair", "GBDT_on_ESM2_HomGraph"]),
         f"CG Fair LL: raw 12/12={hbd3_raw}, vs GBDT_ESM2 4/4={hbd3_esm}; max p={max(_pv('CG_n50_100_Fair_LL', b) for b in ['GBDT_Fair','RF_Fair','MLP_Fair','GBDT_on_ESM2_HomGraph']):.2e}"),
        ("HBD4", 75,
         (u_abz.auroc > g_abz.auroc) and (u_abz.ll > g_abz.ll)
         and all(u_ab1.ll > float(T1C[T1C.method == b].ll.iloc[0]) and _pv("Abau_n100_Fair_LL", b) < 0.01
                 for b in ["GBDT_Fair", "RF_Fair", "GBDT_on_ESM2_HomGraph"]),
         f"A. baumannii Fair: ZS AUC {u_abz.auroc:.4f}/{g_abz.auroc:.4f} LL {u_abz.ll:.3f}/{g_abz.ll:.3f}; @100 UniMIC {u_ab1.ll:.4f} vs GBDT/RF/GBDT_ESM2 (max p={max(_pv('Abau_n100_Fair_LL', b) for b in ['GBDT_Fair','RF_Fair','GBDT_on_ESM2_HomGraph']):.2e})"),
        ("HBD5", 85,
         bool((s_core.sal10_sot <= 47).all() and (s_core.ec_fox_chac >= 0.70).all() and (s_core.ec_ll > -1.70).all()),
         f"SelfCore 5-grid: Sal sot max={int(s_core.sal10_sot.max())}, EC FOX min={s_core.ec_fox_chac.min():.4f}, EC LL min={s_core.ec_ll.min():.4f}"),
        ("HBD6", 85,
         bool((nz_cc.ll >= nt_cc_ll + 0.75).all() and (nz_cc.phu >= 0.88).all()),
         f"4-Cont lam_delta [0.5..8.0]: LL min={nz_cc.ll.min():.4f} max={nz_cc.ll.max():.4f} (NoTau {nt_cc_ll:.4f}); cov min={nz_cc.phu.min():.4f}"),
        ("HBD7", 85,
         bool((ec_nz20.ll >= ec_nt20 + 0.60).all() and (kp_nz20.ll >= kp_nt20 + 1.20).all()),
         f"n=20 lam_delta [0.5..8.0]: EC min={ec_nz20.ll.min():.4f} (NoTau {ec_nt20:.4f}); KP min={kp_nz20.ll.min():.4f} (NoTau {kp_nt20:.4f})"),
        ("HBD8", 80,
         bool((r_sub.cc_phu >= 0.87).all() and (r_sub.cc_phu <= 0.94).all() and (r_sub.cc_vme <= 0.08).all()
              and (r_sub.sal10_cov62 >= 0.91).all() and (r_sub.sal10_sot <= 47).all()),
         f"rho_min [0.10..0.35]: 4-Cont cov [{r_sub.cc_phu.min():.4f}, {r_sub.cc_phu.max():.4f}] VME max={r_sub.cc_vme.max():.4f}; Sal cov min={r_sub.sal10_cov62.min():.4f} sot max={int(r_sub.sal10_sot.max())}"),
    ]

    print("\n=== CHAM 8 DU DOAN HBD ===")
    n_dat, lrows = 0, []
    for pid, conf, ok, note in preds:
        st = "dat" if ok else "truot"
        n_dat += int(ok)
        print(f"  {pid:5s} (tin {conf}): {st.upper():5s} | {note}")
        lrows.append(dict(
            round="HBD", pred_id=pid, night=102, confidence=conf, outcome=st,
            prereg_file="results/mic_q1_fair_sensitivity_20270305/PREREGISTRATION_HBD.md",
            outcome_source="results/mic_q1_fair_sensitivity_20270305/cham_hbd.txt",
            note=note,
        ))
    print(f"\nTONG KET HBD: {len(preds)} phep thu that, {n_dat} dat, {len(preds)-n_dat} truot (du bao truot 1.50)")

    pd.DataFrame(lrows).to_csv(OUT / "ledger_rows.csv", index=False)
    rep = dict(
        t1a=T1A.to_dict(orient="records"), t1b=T1B.to_dict(orient="records"),
        t1c_zs=ab_zs_c.to_dict(orient="records"), t1c_fs=T1C.to_dict(orient="records"),
        stats=STATS.to_dict(orient="records"),
        sens_core=s_core.to_dict(orient="records"), sens_cc_lam=T_cc_lam.to_dict(orient="records"),
        sens_fs20_lam=T_fs20.to_dict(orient="records"), sens_rho=T_rho.to_dict(orient="records"),
        preds=[dict(pred_id=p, confidence=c, outcome=("dat" if o else "truot"), note=n) for p, c, o, n in preds],
    )
    (OUT / "hbd_so_bao_cao.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
