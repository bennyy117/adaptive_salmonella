"""Kiem chung doc lap toan bo ket qua dot HAV tu tep CSV tho va cong G0a/G0b."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hav_models as HM

OUT = ROOT / "results/mic_esm2_homgraph_20270225"
HAU = ROOT / "results/mic_bpe_graph_20270224"

ok_n = 0
fail_n = 0


def check(name, cond, detail=""):
    global ok_n, fail_n
    if cond:
        ok_n += 1
    else:
        fail_n += 1
        print(f"LECH {name}: {detail}")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    # 1. Independently re-verify G0a analytical gradients for all 3 new HAV models
    errs = HM.check_gradient_g0a_hav()
    for k, v in errs.items():
        check(f"G0a HAV {k} grad < 1e-6", v < 1e-6, v)

    # 2. Load raw files
    rep = json.loads((OUT / "hav_so_bao_cao.json").read_text(encoding="utf-8"))
    hau_rep = json.loads((HAU / "hau_so_bao_cao.json").read_text(encoding="utf-8"))
    meta_p = pd.read_csv(HAU / "ndaro_179_meta.csv")
    scores = pd.read_csv(OUT / "hav_p1_protein_scores.csv")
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

    # Basic integrity checks
    for nm, df in [("p1_loso", p1_loso), ("p1_ext", p1_ext), ("p2_loso", p2_loso),
                   ("p2_ext", p2_ext), ("p3_loso", p3_loso), ("p3_ext", p3_ext), ("p3_ctrl", p3_ctrl)]:
        check(f"No NaN ll in {nm}", not df["ll"].isna().any(), nm)

    for nm, df in [("p1_ext", p1_ext), ("p2_ext", p2_ext), ("p3_ext", p3_ext)]:
        check(f"{nm}: 14683 obs & 2172 R per arm",
              all(int(g.n.sum()) == 14683 and int(g.n_R.sum()) == 2172 for _, g in df.groupby("arm")), nm)
        check(f"{nm}: exactly 62 coverage cells (n_cx >= 20) per arm",
              all(int((g.n_cx >= 20).sum()) == 62 for _, g in df.groupby("arm")), nm)

    check("p3_ctrl: 6001 obs & 502 R per arm",
          all(int(g.n.sum()) == 6001 and int(g.n_R.sum()) == 502 for _, g in p3_ctrl.groupby("arm")), "ctrl3")

    # 3. Independently recompute zero-shot 48 unseen proteins AUROC & all-179 drug-mean AUROC
    unseen_ids = set(meta_p[(meta_p.n_train_1677 == 0) & (meta_p.n_unseen10 > 0)].source_id)
    zs_re = {}
    for an, g in scores.groupby("arm"):
        u = g[g.source_id.isin(unseen_ids)]
        check(f"{an}: 336 unseen pairs", len(u) == 336, len(u))
        auc_u = float(roc_auc_score(u.causal, u.score))
        zs_re[an] = auc_u
        check(f"{an}: ZS_all48 matches JSON",
              abs(auc_u - rep["meta"]["p1_zeroshot"][an]["zs_all48_auc"]) < 1e-12, auc_u)

    # 4. Independently recompute P2 & P3 summary metrics and verify JSON
    def recomp_loso_ll(df):
        return {an: float(g.groupby("thuoc").apply(
            lambda x: np.average(x.ll, weights=x.n), include_groups=False).mean())
                for an, g in df.groupby("arm")}

    def recomp_ext_all(df):
        out = {}
        for an, g in df.groupby("arm"):
            dll = float(g.groupby("thuoc").apply(
                lambda x: np.average(x.ll, weights=x.n), include_groups=False).mean())
            c20 = g[g.n_cx >= 20]
            out[an] = dict(
                ll=dll,
                sot=int(g.n_sot.sum()),
                ghep_sot=int(g.n_ghep_sot.sum()),
                chac=float(g.n_chac.sum() / g.n.sum()),
                phu=float(c20.phu_mean.mean()),
                kish=float(g.kish.median()),
            )
        return out

    l2 = recomp_loso_ll(p2_loso)
    e2 = recomp_ext_all(p2_ext)
    e3 = recomp_ext_all(p3_ext)

    for r in rep["p2_tab"]:
        an = r["arm"]
        check(f"p2_tab {an} loso_ll", abs(r["loso_ll_drug"] - l2[an]) < 1e-12, "")
        check(f"p2_tab {an} ext_ll", abs(r["ext_ll_drug"] - e2[an]["ll"]) < 1e-12, "")
        check(f"p2_tab {an} ext_sot", int(r["sot"]) == e2[an]["sot"], "")

    for r in rep["p3_tab"]:
        an = r["arm"]
        check(f"p3_tab {an} ext_ll", abs(r["ext_ll_drug"] - e3[an]["ll"]) < 1e-12, "")
        check(f"p3_tab {an} ext_sot", int(r["sot"]) == e3[an]["sot"], "")
        check(f"p3_tab {an} ext_ghep_sot", int(r["ghep_sot"]) == e3[an]["ghep_sot"], "")
        check(f"p3_tab {an} ext_phu", abs(r["phu_cell"] - e3[an]["phu"]) < 1e-12, "")
        check(f"p3_tab {an} ext_chac", abs(r["chac"] - e3[an]["chac"]) < 1e-12, "")
        check(f"p3_tab {an} ext_kish", abs(r["kish_med"] - e3[an]["kish"]) < 1e-12, "")

    # 5. Independently verify all 10 preregistered predictions HAV1..HAV10
    hau_zs = hau_rep["meta"]["p1_zeroshot"]
    hau_p2 = {r["arm"]: r for r in hau_rep["p2_tab"]}
    cmy_map = {x["drug"]: x for x in cmy_attn}
    e_cmy_mean = 0.5 * (float(cmy_map["cefoxitin"]["enrichment"]) + float(cmy_map["amoxicillin/clavulanic acid"]["enrichment"]))
    p2_dp = p2_dil.pivot(index="arm", columns="gene", values="single_gene_eta")
    p3_dp = p3_dil.pivot(index="arm", columns="gene", values="single_gene_eta")

    expected = {
        "HAV1": (zs_re["ESM2_Mean_ChemBERTa"] >= 0.80)
                and (zs_re["ESM2_Mean_ChemBERTa"] - hau_zs["BPE_CrossAttn"]["zs_all48_auc"] >= 0.10)
                and (zs_re["ESM2_Mean_ChemBERTa"] - zs_re["ESM2_ShufSeq_ChemBERTa"] >= 0.10),
        "HAV2": max(zs_re["ESM2_Mean_ChemBERTa"], zs_re["ESM2_ResCrossAttn"]) > hau_zs["Kmer3_CrossAttn"]["zs_all48_auc"],
        "HAV3": e_cmy_mean < 2.0,
        "HAV4": (float(p2_dp.loc["NodeGate_ResGCN_iFeat", "floR"]) > 2.0)
                and (l2["NodeGate_ResGCN_iFeat"] > float(hau_p2["DualEmb_ResGCN"]["loso_ll_drug_mean"])),
        "HAV5": (e2["DualEmb_NoGraph_ESM2"]["ll"] > e2["DualEmb_NoGraph_ESM2Shuf"]["ll"])
                and (e2["DualEmb_NoGraph_ESM2"]["ll"] > float(hau_p2["DualEmb_NoGraph"]["ext_ll_drug"])),
        "HAV6": (e3["ESM2_HomGraph_w30"]["sot"] < e3["Lin179_Raw_w30"]["sot"])
                and (e3["ESM2_HomGraph_w30"]["sot"] < e3["ShufESM2_HomGraph_w30"]["sot"])
                and (e3["ESM2_HomGraph_w30"]["sot"] <= 82),
        "HAV7": (e3["ESM2_HomGraph_w30"]["sot"] <= 60) and (e3["ESM2_HomGraph_w30"]["phu"] >= 0.90),
        "HAV8": (e3["ESM2_HomGraph_wpca"]["kish"] >= 0.12)
                and (e3["ESM2_HomGraph_wpca"]["phu"] >= 0.90)
                and (e3["ESM2_HomGraph_wpca"]["chac"] >= 0.60)
                and (e3["ESM2_HomGraph_wpca"]["sot"] < 70),
        "HAV9": (e3["ESM2_HomGraph_w30"]["ll"] > e3["Kmer3_HomGraph_w30"]["ll"])
                and (float(p3_dp.loc["ESM2_HomGraph_w30", "floR"]) > 3.0)
                and (float(p3_dp.loc["ESM2_HomGraph_w30", "sul2"]) > 2.5),
        "HAV10": (e3["ESM2_HomGraph_w30"]["sot"] >= 41)
                 and (38 <= e3["ESM2_HomGraph_w30"]["ghep_sot"] <= 44),
    }

    lr = pd.read_csv(OUT / "ledger_rows.csv")
    check("ledger_rows has 10 rows", len(lr) == 10, len(lr))
    for _, row in lr.iterrows():
        pid = row["pred_id"]
        exp_st = "dat" if expected[pid] else "truot"
        check(f"Prediction {pid} outcome matches independent recomputation",
              row["outcome"] == exp_st, f"got {row['outcome']} expected {exp_st}")

    print(f"so phep kiem HAV: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
