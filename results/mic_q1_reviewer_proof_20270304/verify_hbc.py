import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[2]
HBB = ROOT / "results/mic_unimic_final_20270303"
OUT = ROOT / "results/mic_q1_reviewer_proof_20270304"

ok_n = 0
fail_n = 0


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
    rep = json.loads((OUT / "hbc_so_bao_cao.json").read_text(encoding="utf-8"))
    hbb_rep = json.loads((HBB / "hbb_so_bao_cao.json").read_text(encoding="utf-8"))

    sal_c = pd.read_csv(OUT / "hbc_p1a_sal10_ml_cells.csv")
    sal_a = pd.read_csv(OUT / "hbc_p1a_sal10_auc_post12.csv")
    cg_ml = pd.read_csv(OUT / "hbc_p1b_cg_ml_fewshot.csv")
    ab_zs = pd.read_csv(OUT / "hbc_p2a_abau_zeroshot_gen.csv")
    ab_fs = pd.read_csv(OUT / "hbc_p2b_abau_fewshot.csv")
    temp = pd.read_csv(OUT / "hbc_p3_temporal_shift.csv")

    check("No NaN in sal_c ll", not sal_c.ll.isna().any(), "")
    check("No NaN in cg_ml ll/auroc", not (cg_ml.ll.isna().any() or cg_ml.auroc.isna().any()), "")
    check("No NaN in ab_fs ll", not ab_fs.ll.isna().any(), "")
    check("No NaN in temp ll/phu", not (temp.ll.isna().any() or temp.phu.isna().any()), "")

    # thực hiện xử lý cho hàm s1
    def _s1(arm):
        g = sal_c[sal_c.arm == arm]
        ga = sal_a[sal_a.arm == arm]
        dll = float(g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False).mean())
        return dict(
            sot=int(g.n_sot.sum()), ll=dll, auroc=float(ga.auroc.mean()),
            p12_vme=float(ga.sot_post12.sum() / max(ga.nR_post12.sum(), 1)),
            p12_cov=float(ga.phu_post12.mean()),
            p12_ll=float(np.average(ga.ll_post12.dropna(), weights=ga.loc[ga.ll_post12.notna(), "n_post12"])),
        )

    hbb_sal = [r for r in hbb_rep["p1_summary"] if r["species"] == "Salmonella_10" and r["arm"] == "UniMIC_ZeroShot_SelfTau"][0]
    u1, g1, r1, m1, k1 = _s1("UniMIC_ZeroShot_SelfTau"), _s1("GBDT_Ordinal"), _s1("RF_Ordinal"), _s1("MLP_Ordinal"), _s1("GBDT_Kmer3")
    check("G0a Sal10 UniMIC sot == HBB (46)", u1["sot"] == int(hbb_sal["sot"]), u1["sot"])
    check("G0a Sal10 UniMIC LL == HBB (-0.9606)", abs(u1["ll"] - float(hbb_sal["ll"])) < 1e-5, u1["ll"])

    piv_sal = sal_c.pivot(index=["thuoc", "nhom"], columns="arm", values="ll")
    p_sal = {b: float(wilcoxon(piv_sal["UniMIC_ZeroShot_SelfTau"] - piv_sal[b]).pvalue) for b in ["GBDT_Ordinal", "RF_Ordinal", "MLP_Ordinal"]}
    piv_cg = cg_ml.pivot(index=["species", "thuoc", "seed", "n_lab"], columns="method", values="ll")
    p_cg = {b: float(wilcoxon(piv_cg["UniMIC_SelfTau"] - piv_cg[b]).pvalue) for b in ["GBDT_Ordinal", "RF_Ordinal"]}

    # thực hiện xử lý cho hàm c1b
    def _c1b(sp, nl, m):
        g = cg_ml[(cg_ml.species == sp) & (cg_ml.n_lab == nl) & (cg_ml.method == m)]
        return dict(ll=float(g.groupby("seed").ll.mean().mean()), auroc=float(g.groupby("seed").auroc.mean().mean()))

    # thực hiện xử lý cho hàm c2a
    def _c2a(m):
        r = ab_zs[ab_zs.method == m].iloc[0]
        return dict(ll=float(r.ll), auroc=float(r.auroc))

    # thực hiện xử lý cho hàm c2b
    def _c2b(nl, m):
        g = ab_fs[(ab_fs.n_lab == nl) & (ab_fs.method == m)]
        return dict(
            ll=float(g.groupby("seed").ll.mean().mean()),
            vme=float(g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).mean()),
            auroc=float(g.groupby("seed").auroc.mean().mean()),
            auroc_gen=float(g[g.thuoc == "gentamicin"].auroc.mean()),
        )

    # thực hiện xử lý cho hàm c3
    def _c3(sp, m):
        g = temp[(temp.species == sp) & (temp.method == m)]
        return dict(
            ll=float(g.groupby("seed").ll.mean().mean()),
            phu=float(g.groupby("seed").phu.mean().mean()),
            vme=float(g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).mean()),
        )

    expected = {
        "HBC1": all(u1["sot"] < b["sot"] and u1["ll"] > b["ll"] for b in [g1, r1, m1, k1])
                and (u1["auroc"] > g1["auroc"]) and (u1["auroc"] > r1["auroc"]),
        "HBC2": all(p_sal[b] < 0.01 for b in ["GBDT_Ordinal", "RF_Ordinal", "MLP_Ordinal"]),
        "HBC3": all(_c1b(sp, nl, "UniMIC_SelfTau")["ll"] > _c1b(sp, nl, b)["ll"]
                    for sp in ["E_coli", "K_pneumoniae"] for nl in [50, 100] for b in ["GBDT_Ordinal", "RF_Ordinal", "MLP_Ordinal"])
                and (p_cg["GBDT_Ordinal"] < 0.01) and (p_cg["RF_Ordinal"] < 0.01),
        "HBC4": (_c1b("E_coli", 100, "UniMIC_SelfTau")["auroc"] > _c1b("E_coli", 100, "GBDT_Ordinal")["auroc"])
                and (_c1b("E_coli", 100, "UniMIC_SelfTau")["auroc"] > _c1b("E_coli", 100, "RF_Ordinal")["auroc"])
                and (_c1b("K_pneumoniae", 100, "UniMIC_SelfTau")["auroc"] > _c1b("K_pneumoniae", 100, "GBDT_Ordinal")["auroc"])
                and (_c1b("K_pneumoniae", 100, "UniMIC_SelfTau")["auroc"] > _c1b("K_pneumoniae", 100, "RF_Ordinal")["auroc"]),
        "HBC5": (_c2a("UniMIC_ZeroShot_SelfTau")["auroc"] >= 0.72)
                and (_c2a("UniMIC_ZeroShot_SelfTau")["ll"] > _c2a("Lin179_Raw")["ll"])
                and (_c2a("UniMIC_ZeroShot_SelfTau")["ll"] > _c2a("GBDT_Ordinal")["ll"])
                and (_c2a("UniMIC_ZeroShot_SelfTau")["auroc"] > _c2a("Lin179_Raw")["auroc"])
                and (_c2a("UniMIC_ZeroShot_SelfTau")["auroc"] > _c2a("GBDT_Ordinal")["auroc"]),
        "HBC6": all(_c2b(nl, "AdaptiveTransfer_SelfTau")["ll"] > _c2b(nl, b)["ll"]
                    for nl in [50, 100] for b in ["Scratch_LinRaw", "GBDT_Ordinal", "RF_Ordinal", "AdaptiveTransfer_NoTau"])
                and (_c2b(100, "AdaptiveTransfer_SelfTau")["vme"] <= 0.05),
        "HBC7": (_c2b(100, "AdaptiveTransfer_SelfTau")["auroc_gen"] >= 0.85)
                and (_c2b(100, "AdaptiveTransfer_SelfTau")["auroc"] >= 0.80)
                and (_c2b(100, "AdaptiveTransfer_SelfTau")["ll"] > _c2b(100, "AdaptiveTransfer_NoTau")["ll"]),
        "HBC8": all(_c3("E_coli", "AdaptiveTransfer_SelfTau_ProgESS")["ll"] > _c3("E_coli", b)["ll"]
                    for b in ["ZeroShot_UniMIC", "Scratch_LinRaw", "GBDT_Ordinal", "AdaptiveTransfer_NoTau_ProgESS"])
                and (_c3("E_coli", "AdaptiveTransfer_SelfTau_ProgESS")["phu"] >= 0.88)
                and (_c3("E_coli", "AdaptiveTransfer_SelfTau_ProgESS")["vme"] <= 0.08),
        "HBC9": all(_c3("K_pneumoniae", "AdaptiveTransfer_SelfTau_ProgESS")["ll"] > _c3("K_pneumoniae", b)["ll"]
                    for b in ["ZeroShot_UniMIC", "Scratch_LinRaw", "GBDT_Ordinal", "AdaptiveTransfer_NoTau_ProgESS"])
                and (_c3("K_pneumoniae", "AdaptiveTransfer_SelfTau_ProgESS")["phu"] >= 0.88)
                and (_c3("K_pneumoniae", "AdaptiveTransfer_SelfTau_ProgESS")["vme"] <= 0.05),
        "HBC10": (u1["p12_vme"] <= 0.03) and (u1["p12_cov"] >= 0.90)
                 and (u1["p12_ll"] > g1["p12_ll"]) and (u1["p12_ll"] > r1["p12_ll"])
                 and (u1["p12_vme"] < g1["p12_vme"]) and (u1["p12_vme"] < r1["p12_vme"]),
    }

    lr = pd.read_csv(OUT / "ledger_rows.csv")
    check("ledger_rows has 10 rows", len(lr) == 10, len(lr))
    for _, row in lr.iterrows():
        pid = row["pred_id"]
        exp_st = "dat" if expected[pid] else "truot"
        check(f"Prediction {pid} matches independent recomputation",
              row["outcome"] == exp_st, f"got {row['outcome']} expected {exp_st}")

    print(f"so phep kiem HBC: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
