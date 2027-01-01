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

ok_n, fail_n = 0, 0


# kiểm tra một điều kiện đối chiếu và cập nhật bộ đếm kết quả
def check(name, cond, detail=""):
    global ok_n, fail_n
    if cond:
        ok_n += 1
    else:
        fail_n += 1
        print(f"LECH {name}: {detail}")


# chạy quy trình chính của kịch bản
def main():
    sys.stdout.reconfigure(encoding="utf-8")
    hba_rep = json.loads((HBA / "hba_so_bao_cao.json").read_text(encoding="utf-8"))
    hbb_rep = json.loads((HBB / "hbb_so_bao_cao.json").read_text(encoding="utf-8"))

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

    check("No NaN in sal_c/cg_f/s_cc_l", not (sal_c.ll.isna().any() or cg_f.ll.isna().any() or s_cc_l.ll.isna().any()), "")

    # thực hiện xử lý cho hàm a1
    def _a1(arm):
        g = sal_c[sal_c.arm == arm]; ga = sal_a[sal_a.arm == arm]
        dll = float(g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False).mean())
        return dict(sot=int(g.n_sot.sum()), ll=dll, auroc=float(ga.auroc.mean()))

    hbb_sal = [r for r in hbb_rep["p1_summary"] if r["species"] == "Salmonella_10" and r["arm"] == "UniMIC_ZeroShot_SelfTau"][0]
    u1, gf, rf, mf, kf, ge = (_a1(x) for x in ["UniMIC_ZeroShot_SelfTau", "GBDT_Fair", "RF_Fair", "MLP_Fair", "GBDT_Kmer3_Fair", "GBDT_on_ESM2_HomGraph"])
    check("G0a Sal10 sot == 46", u1["sot"] == int(hbb_sal["sot"]), u1["sot"])
    check("G0a Sal10 LL == -0.9606", abs(u1["ll"] - float(hbb_sal["ll"])) < 1e-5, u1["ll"])

    cc_l_d = s_cc_l.groupby(["species", "direction", "lam_delta"]).apply(
        lambda x: pd.Series(dict(ll=x.groupby("seed").ll.mean().mean(), phu=x.groupby("seed").phu.mean().mean())), include_groups=False
    ).reset_index()
    T_cc_l = cc_l_d.groupby("lam_delta").agg(ll=("ll", "mean"), phu=("phu", "mean")).reset_index()
    hba_self = [r for r in hba_rep["p1_all"] if r["method"] == "AdaptiveTransfer_SelfTau_ProgESS"][0]
    check("G0a 4-Cont lam=2.0 LL matches HBA (-1.3551)", abs(float(T_cc_l[T_cc_l.lam_delta == 2.0].ll.iloc[0]) - float(hba_self["ll"])) < 1e-3,
          float(T_cc_l[T_cc_l.lam_delta == 2.0].ll.iloc[0]))

    uni_cg = hbc_cg[hbc_cg.method == "UniMIC_SelfTau"][["species", "thuoc", "seed", "n_lab", "method", "ll"]]
    cg_c = pd.concat([uni_cg, cg_f[["species", "thuoc", "seed", "n_lab", "method", "ll"]]], ignore_index=True)
    piv_cg = cg_c.pivot(index=["species", "thuoc", "seed", "n_lab"], columns="method", values="ll")

    # thực hiện xử lý cho hàm b1
    def _b1(sp, nl, m):
        g = cg_c[(cg_c.species == sp) & (cg_c.n_lab == nl) & (cg_c.method == m)]
        return float(g.groupby("seed").ll.mean().mean())

    uni_ab = hbc_ab_fs[(hbc_ab_fs.n_lab == 100) & (hbc_ab_fs.method == "AdaptiveTransfer_SelfTau")][["thuoc", "seed", "method", "ll"]]
    ab_c = pd.concat([uni_ab, ab_fsf[["thuoc", "seed", "method", "ll"]]], ignore_index=True)
    piv_ab = ab_c.pivot(index=["thuoc", "seed"], columns="method", values="ll")
    u_abz = hbc_ab_zs[hbc_ab_zs.method == "UniMIC_ZeroShot_SelfTau"].iloc[0]
    g_abz = ab_zsf.iloc[0]

    T_fs20 = s_fs20.groupby(["species", "lam_delta"]).apply(lambda x: x.groupby("seed").ll.mean().mean(), include_groups=False).reset_index(name="ll")
    cc_r_d = s_cc_r.groupby(["species", "direction", "rho_min"]).apply(
        lambda x: pd.Series(dict(phu=x.groupby("seed").phu.mean().mean(),
                                 vme=x.groupby("seed").apply(lambda z: z.n_sot.sum() / z.n_R.sum(), include_groups=False).mean())),
        include_groups=False,
    ).reset_index()
    T_r = cc_r_d.groupby("rho_min").agg(cc_phu=("phu", "mean"), cc_vme=("vme", "mean")).reset_index().merge(s_sal_r, on="rho_min")
    r_sub = T_r[T_r.rho_min >= 0.10]

    nz_cc = T_cc_l[T_cc_l.lam_delta > 0]
    nt_cc_ll = float(T_cc_l[T_cc_l.lam_delta == 0].ll.iloc[0])
    ec_nt20 = float(T_fs20[(T_fs20.species == "E_coli") & (T_fs20.lam_delta == 0)].ll.iloc[0])
    kp_nt20 = float(T_fs20[(T_fs20.species == "K_pneumoniae") & (T_fs20.lam_delta == 0)].ll.iloc[0])

    expected = {
        "HBD1": all(u1["sot"] < b["sot"] and u1["ll"] > b["ll"] and u1["auroc"] > b["auroc"] for b in [gf, rf, mf, kf]),
        "HBD2": (ge["ll"] > gf["ll"]) and (ge["sot"] < gf["sot"]) and (u1["ll"] > ge["ll"]) and (u1["sot"] < ge["sot"]),
        "HBD3": all(_b1(sp, nl, "UniMIC_SelfTau") > _b1(sp, nl, b) for sp in ["E_coli", "K_pneumoniae"] for nl in [50, 100]
                    for b in ["GBDT_Fair", "RF_Fair", "MLP_Fair", "GBDT_on_ESM2_HomGraph"])
                and all(float(wilcoxon(piv_cg["UniMIC_SelfTau"] - piv_cg[b]).pvalue) < 1e-6
                        for b in ["GBDT_Fair", "RF_Fair", "MLP_Fair", "GBDT_on_ESM2_HomGraph"]),
        "HBD4": (float(u_abz.auroc) > float(g_abz.auroc)) and (float(u_abz.ll) > float(g_abz.ll))
                and all((piv_ab["AdaptiveTransfer_SelfTau"].mean() > piv_ab[b].mean())
                        and (float(wilcoxon(piv_ab["AdaptiveTransfer_SelfTau"] - piv_ab[b]).pvalue) < 0.01)
                        for b in ["GBDT_Fair", "RF_Fair", "GBDT_on_ESM2_HomGraph"]),
        "HBD5": bool((s_core.sal10_sot <= 47).all() and (s_core.ec_fox_chac >= 0.70).all() and (s_core.ec_ll > -1.70).all()),
        "HBD6": bool((nz_cc.ll >= nt_cc_ll + 0.75).all() and (nz_cc.phu >= 0.88).all()),
        "HBD7": bool((T_fs20[(T_fs20.species == "E_coli") & (T_fs20.lam_delta > 0)].ll >= ec_nt20 + 0.60).all()
                     and (T_fs20[(T_fs20.species == "K_pneumoniae") & (T_fs20.lam_delta > 0)].ll >= kp_nt20 + 1.20).all()),
        "HBD8": bool((r_sub.cc_phu >= 0.87).all() and (r_sub.cc_phu <= 0.94).all() and (r_sub.cc_vme <= 0.08).all()
                     and (r_sub.sal10_cov62 >= 0.91).all() and (r_sub.sal10_sot <= 47).all()),
    }

    lr = pd.read_csv(OUT / "ledger_rows.csv")
    check("ledger_rows has 8 rows", len(lr) == 8, len(lr))
    for _, row in lr.iterrows():
        pid = row["pred_id"]
        exp_st = "dat" if expected[pid] else "truot"
        check(f"Prediction {pid} matches independent recomputation",
              row["outcome"] == exp_st, f"got {row['outcome']} expected {exp_st}")

    print(f"so phep kiem HBD: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
