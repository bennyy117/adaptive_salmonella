"""Kiem chung doc lap toan bo ket qua dot HAX (xuyen chi E. coli & K. pneumoniae) tu tep CSV tho."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_cross_genus_20270227"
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
    M_raw = pd.read_csv(OUT / "hax_mic_sach.csv", dtype={"genome_id": str})
    M_cg = M_raw[M_raw.laboratory_typing_method.fillna("") != "Disk diffusion"].copy()
    sal_meta = pd.read_csv(HAU / "ndaro_179_meta.csv")
    new_meta = pd.read_csv(OUT / "hax_new_proteins_meta.csv")
    zs = pd.read_csv(OUT / "hax_p1_zeroshot_183.csv")
    scores = pd.read_csv(OUT / "hax_p1_protein_scores_183.csv")
    bat = pd.read_csv(OUT / "hax_p2_batches.csv")
    gen = pd.read_csv(OUT / "hax_p2_genomes.csv", dtype={"genome_id": str})

    # 1. G0 integrity
    check("G0a: 0 protein overlap 179 vs 183", len(set(sal_meta.source_id) & set(new_meta.source_id)) == 0, "")
    check("G0b: all Lab Method & no Disk diffusion",
          (M_cg.evidence == "Laboratory Method").all() and (M_cg.laboratory_typing_method.fillna("") != "Disk diffusion").all(), "")
    check("G0b: clean obs == 5344 (E. coli 2944, K. pneumo 2400)",
          len(M_cg) == 5344 and int((M_cg.species_tag == "E_coli").sum()) == 2944
          and int((M_cg.species_tag == "K_pneumoniae").sum()) == 2400, len(M_cg))
    check("G0c: all w_prog_ess batches respect Kish >= 0.15",
          (bat[bat.scheme == "w_prog_ess"].kish >= 0.15 - 1e-6).all(),
          float(bat[bat.scheme == "w_prog_ess"].kish.min()))

    # 2. Independently recompute 183-protein cross-genus zero-shot AUROCs
    zs_re = {}
    for an, g in scores.groupby("arm"):
        check(f"{an}: 1281 unseen pairs, 64 causal", len(g) == 1281 and int(g.causal.sum()) == 64, len(g))
        auc = float(roc_auc_score(g.causal, g.score))
        zs_re[an] = auc
        rep_val = float(zs[zs.arm == an].zs_new183_auc.iloc[0])
        check(f"{an}: ZS183 AUROC matches", abs(auc - rep_val) < 1e-12, f"{auc} vs {rep_val}")

    # 3. Independently verify batch totals match M_cg
    for (sp, mod, sch), g in bat.groupby(["species", "model", "scheme"]):
        exp_n = 2944 if sp == "E_coli" else 2400
        exp_r = 901 if sp == "E_coli" else 1580
        check(f"Totals ({sp}, {mod}, {sch})", int(g.n.sum()) == exp_n and int(g.n_R.sum()) == exp_r, "")

    # 4. Independently recompute all 10 preregistered predictions HAX1..HAX10
    def _agg(sp, mod, sch):
        g = bat[(bat.species == sp) & (bat.model == mod) & (bat.scheme == sch)]
        c20 = g[g.n_cx >= 20]
        return dict(sot=int(g.n_sot.sum()), ghep_sot=int(g.n_ghep_sot.sum()),
                    phu=float(c20.phu_mean.mean()), chac=float(g.n_chac.sum() / g.n.sum()))

    def _c(sp, ab, mod, sch):
        return bat[(bat.species == sp) & (bat.thuoc == ab) & (bat.model == mod) & (bat.scheme == sch)].iloc[0]

    ec150 = _agg("E_coli", "ESM2_150M_t85", "w_prog_ess")
    eclin = _agg("E_coli", "Lin179_Raw", "w_prog_ess")
    ecsh = _agg("E_coli", "ShufESM2_150M", "w_prog_ess")
    eckm = _agg("E_coli", "Kmer3_HomGraph", "w_prog_ess")
    eca = _agg("E_coli", "HAT_A", "w_prog_ess")
    kp150 = _agg("K_pneumoniae", "ESM2_150M_t85", "w_prog_ess")
    kplin = _agg("K_pneumoniae", "Lin179_Raw", "w_prog_ess")
    kpkm = _agg("K_pneumoniae", "Kmer3_HomGraph", "w_prog_ess")
    kpa = _agg("K_pneumoniae", "HAT_A", "w_prog_ess")

    ec_g_150 = _c("E_coli", "gentamicin", "ESM2_150M_t85", "w_prog_ess")
    ec_g_lin = _c("E_coli", "gentamicin", "Lin179_Raw", "w_prog_ess")
    ec_f_150 = _c("E_coli", "cefoxitin", "ESM2_150M_t85", "w_prog_ess")
    ec_f_lin = _c("E_coli", "cefoxitin", "Lin179_Raw", "w_prog_ess")
    kp_g_150 = _c("K_pneumoniae", "gentamicin", "ESM2_150M_t85", "w_prog_ess")

    b_pe = bat[(bat.model == "ESM2_150M_t85") & (bat.scheme == "w_prog_ess")]
    b_un = bat[(bat.model == "ESM2_150M_t85") & (bat.scheme == "w_unweighted")]
    cov10_pe = float(b_pe[b_pe.n_cx >= 20].phu_mean.mean())
    cov10_un = float(b_un[b_un.n_cx >= 20].phu_mean.mean())
    kish12 = float(b_pe.kish.median())

    g_ec = gen[(gen.species == "E_coli") & (gen.model == "ESM2_150M_t85") & (gen.scheme == "w_prog_ess")]
    us = g_ec[g_ec.country == "USA"]
    nus = g_ec[g_ec.country != "USA"]
    v_us = float(((us.chac == 1) & (us.khang == 1)).sum() / us.khang.sum())
    v_nus = float(((nus.chac == 1) & (nus.khang == 1)).sum() / nus.khang.sum())

    expected = {
        "HAX1": (zs_re["ESM2_35M_ResCrossAttn"] >= 0.75) and (zs_re["ESM2_35M_Mean_ChemBERTa"] >= 0.75)
                and ((zs_re["ESM2_35M_Mean_ChemBERTa"] - zs_re["ESM2_35M_ShufSeq_ChemBERTa"]) >= 0.10),
        "HAX2": ((eclin["sot"] - ec150["sot"]) >= 100) and (ec150["sot"] < ecsh["sot"]),
        "HAX3": (int(ec_g_150.n_sot) <= 0.5 * int(ec_g_lin.n_sot)) and (float(ec_g_150.n_sot / ec_g_150.n_R) < 0.15),
        "HAX4": (float(ec_f_150.n_chac / ec_f_150.n) < 0.35)
                and ((float(ec_f_lin.n_chac / ec_f_lin.n) - float(ec_f_150.n_chac / ec_f_150.n)) >= 0.25),
        "HAX5": (ec150["phu"] > kp150["phu"]) and (kp150["phu"] < 0.90),
        "HAX6": (cov10_pe > cov10_un) and (kish12 >= 0.15),
        "HAX7": (ec150["sot"] + kp150["sot"]) < (eckm["sot"] + kpkm["sot"]),
        "HAX8": (kp150["sot"] < kplin["sot"]) and (float(kp_g_150.n_sot / kp_g_150.n_R) < 0.25),
        "HAX9": abs(v_nus - v_us) <= 0.10,
        "HAX10": (ec150["ghep_sot"] < ec150["sot"]) and (ec150["ghep_sot"] < eca["sot"])
                 and (kp150["ghep_sot"] < kp150["sot"]) and (kp150["ghep_sot"] < kpa["sot"]),
    }

    lr = pd.read_csv(OUT / "ledger_rows.csv")
    check("ledger_rows has 10 rows", len(lr) == 10, len(lr))
    for _, row in lr.iterrows():
        pid = row["pred_id"]
        exp_st = "dat" if expected[pid] else "truot"
        check(f"Prediction {pid} matches independent recomputation",
              row["outcome"] == exp_st, f"got {row['outcome']} expected {exp_st}")

    print(f"so phep kiem HAX: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
