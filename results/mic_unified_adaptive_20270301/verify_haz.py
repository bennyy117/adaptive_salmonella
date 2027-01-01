import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr2_mic"))
import haz_chay as HAZ_RUN

HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"
HAY = ROOT / "results/mic_coremask_fewshot_20270228"
OUT = ROOT / "results/mic_unified_adaptive_20270301"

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
    g0b = HAZ_RUN.check_g0b_gradients_haz()
    for k, v in g0b.items():
        check(f"G0b HAZ {k} grad < 1e-6", v < 1e-6, v)

    rep = json.loads((OUT / "haz_so_bao_cao.json").read_text(encoding="utf-8"))
    haw_rep = json.loads((HAW / "haw_so_bao_cao.json").read_text(encoding="utf-8"))
    hax_rep = json.loads((HAX / "hax_so_bao_cao.json").read_text(encoding="utf-8"))
    p1 = pd.read_csv(OUT / "haz_p1_zeroshot.csv")
    p23 = pd.read_csv(OUT / "haz_p23_fewshot_active.csv")
    hay_p2 = pd.read_csv(HAY / "hay_p2_fewshot.csv")
    sel = pd.read_csv(OUT / "haz_adaptive_selected_lambda.csv")
    p4 = pd.read_csv(OUT / "haz_p4_cross_continent.csv")

    check("No NaN in p1 ll", not p1.ll.isna().any(), "")
    check("No NaN in p23 ll/phu/rong", not (p23.ll.isna().any() or p23.phu.isna().any() or p23.rong.isna().any()), "")
    check("No NaN in p4 ll/phu/rong", not (p4.ll.isna().any() or p4.phu.isna().any() or p4.rong.isna().any()), "")

    # thực hiện xử lý cho hàm agg1
    def _agg1(sp, arm):
        g = p1[(p1.species == sp) & (p1.arm == arm)]
        c20 = g[g.n_cx >= 20]
        dll = float(g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False).mean())
        return dict(sot=int(g.n_sot.sum()), chac=float(g.n_chac.sum() / g.n.sum()),
                    vme=float(g.n_sot.sum() / g.n_R.sum()), phu=float(c20.phu_mean.mean()), ll=dll)

    haw_150 = [r for r in haw_rep["p2_hom"] if r["arm"] == "ESM2_150M_t85" and r["weight_tag"] == "w_prog_ess"][0]
    hax_ec = [r for r in hax_rep["p2_species"] if r["species"] == "E_coli" and r["model"] == "ESM2_150M_t85" and r["scheme"] == "w_prog_ess"][0]
    hax_kp = [r for r in hax_rep["p2_species"] if r["species"] == "K_pneumoniae" and r["model"] == "ESM2_150M_t85" and r["scheme"] == "w_prog_ess"][0]

    s_raw, s_sd = _agg1("Salmonella_10", "ESM2_150M_Raw"), _agg1("Salmonella_10", "ESM2_150M_SelfDecouple")
    ec_raw, ec_sd = _agg1("E_coli", "ESM2_150M_Raw"), _agg1("E_coli", "ESM2_150M_SelfDecouple")
    kp_raw = _agg1("K_pneumoniae", "ESM2_150M_Raw")

    check("G0a Sal10 sot == HAW (46)", s_raw["sot"] == int(haw_150["sot"]), s_raw["sot"])
    check("G0a E_coli sot == HAX (23)", ec_raw["sot"] == int(hax_ec["sot"]), ec_raw["sot"])
    check("G0a K_pneumo sot == HAX (634)", kp_raw["sot"] == int(hax_kp["sot"]), kp_raw["sot"])

    comb = pd.concat([
        hay_p2[hay_p2.method.isin(["Transfer_FineTune", "Scratch_ESM2_HomGraph", "Scratch_LinRaw"])],
        p23,
    ], ignore_index=True)

    # thực hiện xử lý cho hàm agg2
    def _agg2(sp, nl, meth):
        g = comb[(comb.species == sp) & (comb.n_lab == nl) & (comb.method == meth)]
        return dict(
            ll=float(g.groupby("seed").ll.mean().mean()),
            ea=float(g.groupby("seed").ea.mean().mean()),
            phu=float(g.groupby("seed").phu.mean().mean()),
            vme=float(g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).mean()),
        )

    ec_fox_sd = p1[(p1.species == "E_coli") & (p1.thuoc == "cefoxitin") & (p1.arm == "ESM2_150M_SelfDecouple")].iloc[0]
    ec_aug_sd = p1[(p1.species == "E_coli") & (p1.thuoc == "amoxicillin/clavulanic acid") & (p1.arm == "ESM2_150M_SelfDecouple")].iloc[0]

    ec100 = comb[(comb.species == "E_coli") & (comb.n_lab == 100)].groupby(["thuoc", "method"]).ea.mean().unstack()
    sel50100 = sel[sel.n_lab.isin([50, 100])]
    ec_eff = float(sel50100[sel50100.species == "E_coli"].eff_lam.mean())
    kp_ng = float(sel50100[(sel50100.species == "K_pneumoniae") & (sel50100.thuoc != "gentamicin")].eff_lam.mean())
    kp_g = float(sel50100[(sel50100.species == "K_pneumoniae") & (sel50100.thuoc == "gentamicin")].eff_lam.mean())

    # thực hiện xử lý cho hàm agg4
    def _agg4(meth):
        g = p4[p4.method == meth]
        dr = g.groupby(["species", "direction"]).apply(
            lambda x: pd.Series(dict(
                ll=x.groupby("seed").ll.mean().mean(),
                ea=x.groupby("seed").ea.mean().mean(),
                phu=x.groupby("seed").phu.mean().mean(),
                vme=x.groupby("seed").apply(lambda z: z.n_sot.sum() / z.n_R.sum(), include_groups=False).mean(),
            )), include_groups=False
        )
        return dict(ll=float(dr.ll.mean()), ea=float(dr.ea.mean()), phu=float(dr.phu.mean()),
                    min_phu=float(dr.phu.min()), vme=float(dr.vme.mean()))

    t4_zs, t4_lr, t4_un, t4_es = _agg4("ZeroShot_SelfDecouple"), _agg4("Scratch_LinRaw"), _agg4("AdaptiveTransfer_Unw"), _agg4("AdaptiveTransfer_ProgESS")

    expected = {
        "HAZ1": (rep["core_report"]["Salmonella_10"]["sum_sal_edges_cut"] == 0)
                and (s_sd["sot"] == 46) and (abs(s_sd["chac"] - s_raw["chac"]) < 1e-12)
                and (abs(s_sd["phu"] - s_raw["phu"]) < 1e-12)
                and (float(ec_fox_sd.n_chac / ec_fox_sd.n) >= 0.70)
                and (float(ec_aug_sd.n_chac / ec_aug_sd.n) >= 0.45)
                and (ec_sd["ll"] > -1.70) and (ec_sd["phu"] >= 0.77) and (ec_sd["vme"] <= 0.08),
        "HAZ2": (float(ec100.loc["amoxicillin/clavulanic acid", "Scratch_ESM2_Decoupled"] - ec100.loc["amoxicillin/clavulanic acid", "Scratch_ESM2_HomGraph"]) >= 0.20)
                and (float(ec100.loc["cefoxitin", "Scratch_ESM2_Decoupled"] - ec100.loc["cefoxitin", "Scratch_ESM2_HomGraph"]) >= 0.15),
        "HAZ3": (_agg2("E_coli", 50, "Scratch_ESM2_Decoupled")["ll"] > _agg2("E_coli", 50, "Scratch_LinRaw")["ll"])
                and (_agg2("K_pneumoniae", 50, "Scratch_ESM2_Decoupled")["ll"] > _agg2("K_pneumoniae", 50, "Scratch_LinRaw")["ll"]),
        "HAZ4": (ec_eff > kp_ng) and (kp_g > kp_ng),
        "HAZ5": (np.mean([_agg2("K_pneumoniae", nb, "AdaptiveTransfer")["ll"] for nb in (50, 100, 200)])
                 > np.mean([_agg2("K_pneumoniae", nb, "Transfer_FineTune")["ll"] for nb in (50, 100, 200)]))
                and (_agg2("K_pneumoniae", 100, "AdaptiveTransfer")["ll"] >= _agg2("K_pneumoniae", 100, "Scratch_ESM2_Decoupled")["ll"] - 0.015)
                and (_agg2("K_pneumoniae", 200, "AdaptiveTransfer")["ll"] >= _agg2("K_pneumoniae", 200, "Scratch_ESM2_Decoupled")["ll"] - 0.015)
                and (_agg2("K_pneumoniae", 100, "AdaptiveTransfer")["vme"] <= 0.03)
                and (_agg2("K_pneumoniae", 200, "AdaptiveTransfer")["vme"] <= 0.03)
                and (_agg2("K_pneumoniae", 100, "AdaptiveTransfer")["phu"] >= 0.90)
                and (_agg2("K_pneumoniae", 200, "AdaptiveTransfer")["phu"] >= 0.90),
        "HAZ6": (_agg2("E_coli", 20, "AdaptiveTransfer")["ll"] > _agg2("E_coli", 20, "Scratch_ESM2_Decoupled")["ll"])
                and (_agg2("E_coli", 20, "AdaptiveTransfer")["ll"] > _agg2("E_coli", 20, "Scratch_LinRaw")["ll"])
                and (_agg2("E_coli", 20, "AdaptiveTransfer")["ea"] > _agg2("E_coli", 20, "Scratch_ESM2_Decoupled")["ea"])
                and (_agg2("E_coli", 20, "AdaptiveTransfer")["ea"] > _agg2("E_coli", 20, "Scratch_LinRaw")["ea"])
                and (_agg2("E_coli", 100, "AdaptiveTransfer")["ll"] > _agg2("E_coli", 100, "Scratch_ESM2_Decoupled")["ll"])
                and (_agg2("E_coli", 100, "AdaptiveTransfer")["ll"] > _agg2("E_coli", 100, "Scratch_LinRaw")["ll"])
                and (_agg2("E_coli", 100, "AdaptiveTransfer")["ea"] > _agg2("E_coli", 100, "Scratch_ESM2_Decoupled")["ea"])
                and (_agg2("E_coli", 100, "AdaptiveTransfer")["ea"] > _agg2("E_coli", 100, "Scratch_LinRaw")["ea"])
                and (_agg2("E_coli", 100, "AdaptiveTransfer")["ea"] >= 0.88)
                and (_agg2("E_coli", 100, "AdaptiveTransfer")["vme"] <= 0.05),
        "HAZ7": (_agg2("E_coli", 20, "Active_Unweighted")["ll"] > _agg2("E_coli", 20, "AdaptiveTransfer")["ll"])
                and (_agg2("K_pneumoniae", 20, "Active_Unweighted")["ll"] > _agg2("K_pneumoniae", 20, "AdaptiveTransfer")["ll"]),
        "HAZ8": (((_agg2("E_coli", 50, "Active_ProgESS")["ll"] > _agg2("E_coli", 50, "AdaptiveTransfer")["ll"])
                  and (_agg2("K_pneumoniae", 50, "Active_ProgESS")["ll"] >= _agg2("K_pneumoniae", 50, "AdaptiveTransfer")["ll"] - 0.05))
                 or ((_agg2("K_pneumoniae", 50, "Active_ProgESS")["ll"] > _agg2("K_pneumoniae", 50, "AdaptiveTransfer")["ll"])
                     and (_agg2("E_coli", 50, "Active_ProgESS")["ll"] >= _agg2("E_coli", 50, "AdaptiveTransfer")["ll"] - 0.05)))
                and (_agg2("E_coli", 50, "Active_ProgESS")["phu"] >= 0.88)
                and (_agg2("K_pneumoniae", 50, "Active_ProgESS")["phu"] >= 0.88),
        "HAZ9": (t4_es["ll"] >= t4_zs["ll"] + 0.50) and (t4_es["ll"] > t4_lr["ll"])
                and (t4_es["ea"] > t4_lr["ea"]) and (t4_es["vme"] <= 0.08),
        "HAZ10": (t4_es["min_phu"] >= t4_un["min_phu"]) and (t4_es["phu"] >= 0.88) and (t4_es["vme"] <= 0.08),
    }

    lr = pd.read_csv(OUT / "ledger_rows.csv")
    check("ledger_rows has 10 rows", len(lr) == 10, len(lr))
    for _, row in lr.iterrows():
        pid = row["pred_id"]
        exp_st = "dat" if expected[pid] else "truot"
        check(f"Prediction {pid} matches independent recomputation",
              row["outcome"] == exp_st, f"got {row['outcome']} expected {exp_st}")

    print(f"so phep kiem HAZ: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
