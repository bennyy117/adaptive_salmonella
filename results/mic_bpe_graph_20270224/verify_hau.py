"""Kiem chung doc lap toan bo ket qua dot HAU tu tep CSV tho va cong G0a/G0b."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hau_cross_attn as HCA
import hau_dual_graph as HDG

OUT = ROOT / "results/mic_bpe_graph_20270224"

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
    # 1. Independently re-verify G0a analytical gradients
    rel_ca, diff_ca = HCA.check_gradient_g0a()
    errs_dg = HDG.check_gradient_g0a()
    check("G0a BPE-CrossAttn grad < 1e-6", rel_ca < 1e-6, rel_ca)
    check("G0a BPE-CrossAttn fast==full < 1e-13", diff_ca < 1e-13, diff_ca)
    for m, e in errs_dg.items():
        check(f"G0a DualEmb {m} grad < 1e-6", e < 1e-6, e)

    # 2. Load raw CSVs & report JSON
    rep = json.loads((OUT / "hau_so_bao_cao.json").read_text(encoding="utf-8"))
    meta_p = pd.read_csv(OUT / "ndaro_179_meta.csv")
    scores = pd.read_csv(OUT / "hau_p1_protein_scores.csv")
    p1_loso = pd.read_csv(OUT / "hau_p1_loso.csv")
    p1_ext = pd.read_csv(OUT / "hau_p1_ext10.csv")
    p2_loso = pd.read_csv(OUT / "hau_p2_loso.csv")
    p2_ext = pd.read_csv(OUT / "hau_p2_ext10.csv")
    dil = pd.read_csv(OUT / "hau_p2_dilution.csv")

    check("179 proteins fetched completely", len(meta_p) == 179 and (meta_p.aa_len > 0).all(), len(meta_p))
    check("No NaN in p1_loso/p1_ext/p2_loso/p2_ext",
          all(not df["ll"].isna().any() for df in [p1_loso, p1_ext, p2_loso, p2_ext]), "NaN in ll")
    check("All p1_ext rows sum to 14683 obs, 2172 R per arm",
          all(int(g.n.sum()) == 14683 and int(g.n_R.sum()) == 2172 for _, g in p1_ext.groupby("arm")),
          "obs/R mismatch p1")
    check("All p2_ext rows sum to 14683 obs, 2172 R per arm",
          all(int(g.n.sum()) == 14683 and int(g.n_R.sum()) == 2172 for _, g in p2_ext.groupby("arm")),
          "obs/R mismatch p2")

    # 3. Independently recompute zero-shot 48 unseen proteins AUROC and all-179 per-drug AUROC
    unseen_ids = set(meta_p[(meta_p.n_train_1677 == 0) & (meta_p.n_unseen10 > 0)].source_id)
    check("48 unseen proteins count", len(unseen_ids) == 48, len(unseen_ids))

    zs_re = {}
    all179_re = {}
    for an, g in scores.groupby("arm"):
        u = g[g.source_id.isin(unseen_ids)]
        check(f"{an}: 336 unseen pairs", len(u) == 336, len(u))
        auc_u = float(roc_auc_score(u.causal, u.score))
        zs_re[an] = auc_u
        check(f"{an}: ZS_all48_auc matches JSON",
              abs(auc_u - rep["meta"]["p1_zeroshot"][an]["zs_all48_auc"]) < 1e-12,
              f"{auc_u} vs {rep['meta']['p1_zeroshot'][an]['zs_all48_auc']}")
        d_aucs = []
        for ab, gd in g.groupby("thuoc"):
            if gd.causal.sum() >= 2:
                d_aucs.append(float(roc_auc_score(gd.causal, gd.score)))
        all179_re[an] = float(np.mean(d_aucs))
        check(f"{an}: all179_mean_drug_auc matches JSON",
              abs(all179_re[an] - rep["meta"]["p1_zeroshot"][an]["all179_mean_drug_auc"]) < 1e-12,
              f"{all179_re[an]} vs {rep['meta']['p1_zeroshot'][an]['all179_mean_drug_auc']}")

    # 4. Independently recompute LOSO & EXT summary tables and verify every cell against JSON
    def recomp_loso(df):
        out = {}
        for an, g in df.groupby("arm"):
            dll = g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False)
            out[an] = float(dll.mean())
        return out

    def recomp_ext(df):
        out = {}
        for an, g in df.groupby("arm"):
            dll = g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False)
            out[an] = (float(dll.mean()), int(g.n_sot.sum()), float(g.n_chac.sum() / g.n.sum()))
        return out

    l1 = recomp_loso(p1_loso)
    e1 = recomp_ext(p1_ext)
    l2 = recomp_loso(p2_loso)
    e2 = recomp_ext(p2_ext)

    for r in rep["p1_tab"]:
        an = r["arm"]
        check(f"p1_tab {an} loso_ll", abs(r["loso_ll_drug_mean"] - l1[an]) < 1e-12, "")
        check(f"p1_tab {an} ext_ll", abs(r["ext_ll_drug"] - e1[an][0]) < 1e-12, "")
        check(f"p1_tab {an} ext_sot", int(r["sot"]) == e1[an][1], "")
        check(f"p1_tab {an} ext_chac", abs(r["chac"] - e1[an][2]) < 1e-12, "")

    for r in rep["p2_tab"]:
        an = r["arm"]
        check(f"p2_tab {an} loso_ll", abs(r["loso_ll_drug_mean"] - l2[an]) < 1e-12, "")
        check(f"p2_tab {an} ext_ll", abs(r["ext_ll_drug"] - e2[an][0]) < 1e-12, "")
        check(f"p2_tab {an} ext_sot", int(r["sot"]) == e2[an][1], "")
        check(f"p2_tab {an} ext_chac", abs(r["chac"] - e2[an][2]) < 1e-12, "")

    # 5. Independently verify all 8 preregistered predictions HAU1..HAU8
    expected = {
        "HAU1": (zs_re["BPE_CrossAttn"] >= 0.70) and (zs_re["BPE_CrossAttn"] - zs_re["ShufSeq_CrossAttn"] >= 0.10),
        "HAU2": zs_re["BPE_CrossAttn"] > zs_re["Kmer3_CrossAttn"],
        "HAU3": (all179_re["BPE_CrossAttn"] >= 0.75) and (all179_re["BPE_CrossAttn"] > all179_re["ShufSeq_CrossAttn"]),
        "HAU4": (e1["BPE_CrossAttn"][1] > 41) and (l1["BPE_CrossAttn"] < l2["Lin66"]),
        "HAU5": l2["DualEmb_GCN"] < l2["DualEmb_NoGraph"],
        "HAU6": l2["DualEmb_ResGCN"] > l2["DualEmb_GCN"],
        "HAU7": (l2["DualEmb_ResGCN"] - l2["DualEmb_ShufGraph"]) <= 0.01,
        "HAU8": e2["DualEmb_NoGraph"][0] > e2["DualEmb_ShufProt"][0],
    }
    lr = pd.read_csv(OUT / "ledger_rows.csv")
    check("ledger_rows has 8 rows", len(lr) == 8, len(lr))
    for _, row in lr.iterrows():
        pid = row["pred_id"]
        exp_st = "dat" if expected[pid] else "truot"
        check(f"Prediction {pid} outcome matches independent recomputation",
              row["outcome"] == exp_st, f"got {row['outcome']} expected {exp_st}")

    print(f"so phep kiem HAU: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
