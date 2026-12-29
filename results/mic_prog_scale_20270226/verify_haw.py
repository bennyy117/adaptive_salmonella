"""Kiem chung doc lap toan bo ket qua dot HAW tu tep CSV tho va cong G0a/G0b."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import haw_conformal as HWC

OUT = ROOT / "results/mic_prog_scale_20270226"
HAT = ROOT / "results/mic_dac_trung_mo_rong_20270223"
HAV = ROOT / "results/mic_esm2_homgraph_20270225"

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
    # 1. Independently re-verify G0b ESS bisection accuracy
    g0b = HWC.check_g0b_ess()
    check("G0b ESS bisection < 1e-6", g0b["err"] < 1e-6, g0b["err"])
    check("G0b ESS ratio invariance < 1e-9", g0b["ratio_err"] < 1e-9, g0b["ratio_err"])

    rep = json.loads((OUT / "haw_so_bao_cao.json").read_text(encoding="utf-8"))
    hat_rep = json.loads((HAT / "hat_so_bao_cao.json").read_text(encoding="utf-8"))
    hav_rep = json.loads((HAV / "hav_so_bao_cao.json").read_text(encoding="utf-8"))

    p1_ext = pd.read_csv(OUT / "haw_p1_ext10.csv")
    p1_ctrl = pd.read_csv(OUT / "haw_p1_ctrl3.csv")
    p1_loso = pd.read_csv(OUT / "haw_p1_loso.csv")
    conj = pd.read_csv(OUT / "haw_p1b_conjunction.csv")
    p2_zs = pd.read_csv(OUT / "haw_p2_zeroshot_scale.csv")
    p2_hom = pd.read_csv(OUT / "haw_p2_hom_scale_ext10.csv")
    p2_dil = pd.read_csv(OUT / "haw_p2_hom_scale_dilution.csv")
    p3_lofo = pd.read_csv(OUT / "haw_p3_lofo.csv")
    p4_sd = pd.read_csv(OUT / "haw_p4_seed_audit.csv")

    # 2. Row & total count integrity
    check("p1_ext: 14683 obs, 2172 R, 62 cells per (model, scheme)",
          all(int(g.n.sum()) == 14683 and int(g.n_R.sum()) == 2172 and int((g.n_cx >= 20).sum()) == 62
              for _, g in p1_ext.groupby(["model", "scheme"])), "p1_ext")
    check("p1_ctrl: 6001 obs, 502 R per (model, scheme)",
          all(int(g.n.sum()) == 6001 and int(g.n_R.sum()) == 502 for _, g in p1_ctrl.groupby(["model", "scheme"])), "p1_ctrl")
    check("p2_hom: 14683 obs, 2172 R, 62 cells per (arm, weight_tag)",
          all(int(g.n.sum()) == 14683 and int(g.n_R.sum()) == 2172 and int((g.n_cx >= 20).sum()) == 62
              for _, g in p2_hom.groupby(["arm", "weight_tag"])), "p2_hom")
    check("conj: 14683 obs, 2172 R per weight_tag",
          all(int(g.n.sum()) == 14683 and int(g.n_R.sum()) == 2172 for _, g in conj.groupby("weight_tag")), "conj")
    check("p4_sd: 3 seeds converged", len(p4_sd) == 3 and (p4_sd.converged == 1).all(), len(p4_sd))
    check("p3_lofo: 5 cases x 7 models = 35 rows", len(p3_lofo) == 35, len(p3_lofo))

    # 3. G0a exact reproduction against HAT & HAV saved reports
    hat_m = {r["nhanh"]: r for r in hat_rep["moi"]}
    hav_p3 = {r["arm"]: r for r in hav_rep["p3_tab"]}

    def _agg_g(df, keys):
        out = {}
        for k, g in df.groupby(keys):
            c20 = g[g.n_cx >= 20]
            ty = g[g.serovar == "Typhimurium"]
            ty20 = ty[ty.n_cx >= 20]
            dll = float(g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False).mean())
            out[k] = dict(
                ll=dll, chac=float(g.n_chac.sum() / g.n.sum()), sot=int(g.n_sot.sum()),
                phu=float(c20.phu_mean.mean()), kish=float(g.kish.median()),
                typh_chac=float(ty.n_chac.sum() / ty.n.sum()) if len(ty) else np.nan,
                typh_phu=float(ty20.phu_mean.mean()) if len(ty20) else np.nan,
            )
        return out

    e1 = _agg_g(p1_ext, ["model", "scheme"])
    e2 = _agg_g(p2_hom, ["arm", "weight_tag"])

    check("G0a HAT_A w_raw sot == 70", e1[("HAT_A", "w_raw")]["sot"] == int(hat_m["A"]["bo_sot"]), e1[("HAT_A", "w_raw")]["sot"])
    check("G0a HAT_A w_raw phu == HAT", abs(e1[("HAT_A", "w_raw")]["phu"] - float(hat_m["A"]["phu_cell"])) < 1e-12, "")
    check("G0a HAT_B w_raw sot == 43", e1[("HAT_B", "w_raw")]["sot"] == int(hat_m["B"]["bo_sot"]), e1[("HAT_B", "w_raw")]["sot"])
    check("G0a HAT_B w_raw phu == HAT", abs(e1[("HAT_B", "w_raw")]["phu"] - float(hat_m["B"]["phu_cell"])) < 1e-12, "")
    check("G0a ESM2_Hom179 w30_ref sot == 48", e1[("ESM2_Hom179", "w30_ref")]["sot"] == int(hav_p3["ESM2_HomGraph_w30"]["sot"]), "")
    check("G0a ESM2_Hom179 w30_ref phu == HAV", abs(e1[("ESM2_Hom179", "w30_ref")]["phu"] - float(hav_p3["ESM2_HomGraph_w30"]["phu_cell"])) < 1e-12, "")

    # 4. Verify all ESS-floor arms respect Kish >= 0.15 (within 1e-6)
    for (m, s), g in p1_ext.groupby(["model", "scheme"]):
        if s.endswith("_ess"):
            check(f"ESS floor respected for ({m}, {s})", (g.kish >= 0.15 - 1e-6).all(), float(g.kish.min()))

    # 5. Independently recompute all 10 preregistered predictions HAW1..HAW10
    h_pe = e1[("ESM2_Hom179", "w_prog_ess")]
    h_un = e1[("ESM2_Hom179", "w_unweighted")]
    a_raw = e1[("HAT_A", "w_raw")]
    a_pe = e1[("HAT_A", "w_prog_ess")]
    b_raw = e1[("HAT_B", "w_raw")]
    b_re = e1[("HAT_B", "w_raw_ess")]
    b_pe = e1[("HAT_B", "w_prog_ess")]

    cw = conj[conj.weight_tag == "w30"]
    c_sot = int(cw.conj_sot.sum())
    c_drop = float(cw.hom_chac.sum() - cw.conj_chac.sum()) / float(cw.n.sum())

    h8 = e2[("ESM2_8M_t85", "w30")]
    h150 = e2[("ESM2_150M_t85", "w30")]
    sh150 = e2[("ShufESM2_150M_t85", "w30")]
    h150n = e2[("ESM2_150M_tnull", "w30")]
    dil_p = p2_dil.pivot(index="arm", columns="gene", values="single_gene_eta")
    zs_m = p2_zs.set_index("arm")["zs_all48"].to_dict()
    lcnt = p3_lofo.groupby("model").transferred.sum()

    expected = {
        "HAW1": (h_pe["kish"] >= 0.15) and (h_pe["phu"] >= 0.90) and (h_pe["chac"] >= 0.65) and (h_pe["sot"] <= 60),
        "HAW2": (a_pe["typh_chac"] - a_raw["typh_chac"] >= 0.10) and (a_pe["typh_phu"] >= 0.90) and (a_pe["phu"] >= 0.90),
        "HAW3": (b_re["chac"] - b_raw["chac"] >= 0.15) and (b_pe["chac"] - b_raw["chac"] >= 0.15)
                and (b_re["kish"] >= 0.15) and (b_pe["kish"] >= 0.15)
                and (b_re["phu"] >= 0.90) and (b_pe["phu"] >= 0.90),
        "HAW4": (h_pe["typh_phu"] > h_un["typh_phu"]) and (h_pe["phu"] >= 0.90),
        "HAW5": (c_sot <= 45) and (c_drop <= 0.08),
        "HAW6": (h150["ll"] > h8["ll"]) and (h150["sot"] <= 55) and ((sh150["sot"] - h150["sot"]) >= 80),
        "HAW7": (h150n["sot"] <= 55) and (h150n["phu"] >= 0.90)
                and (float(dil_p.loc["ESM2_150M_tnull", "floR"]) > 3.0)
                and (float(dil_p.loc["ESM2_150M_tnull", "sul2"]) > 2.5),
        "HAW8": (zs_m["ESM2_150M_Real"] >= 0.88) and (zs_m["ESM2_150M_Real"] > zs_m["ESM2_8M_Real"])
                and ((zs_m["ESM2_150M_Real"] - zs_m["ESM2_150M_Shuf"]) >= 0.10),
        "HAW9": (int(lcnt["ESM2_35M_t85"]) >= 3)
                and (int(lcnt["ESM2_35M_t85"]) > int(lcnt["Kmer3_HomGraph"]))
                and (int(lcnt["ESM2_35M_t85"]) > int(lcnt["ShufESM2_35M"])),
        "HAW10": (float(p4_sd.zs_all48.min()) >= 0.90) and (float(p4_sd.cmy_aug_enrich.min()) < 2.0),
    }

    lr = pd.read_csv(OUT / "ledger_rows.csv")
    check("ledger_rows has 10 rows", len(lr) == 10, len(lr))
    for _, row in lr.iterrows():
        pid = row["pred_id"]
        exp_st = "dat" if expected[pid] else "truot"
        check(f"Prediction {pid} matches independent recomputation",
              row["outcome"] == exp_st, f"got {row['outcome']} expected {exp_st}")

    print(f"so phep kiem HAW: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
