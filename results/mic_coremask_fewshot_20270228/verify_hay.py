"""Kiem chung doc lap toan bo ket qua dot HAY tu tep CSV tho va cong G0a/G0b."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hay_chay as HAY_RUN

OUT = ROOT / "results/mic_coremask_fewshot_20270228"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"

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
    # 1. Independently re-verify G0b analytical gradients
    g0b = HAY_RUN.check_g0b_gradients_hay()
    for k, v in g0b.items():
        check(f"G0b HAY {k} grad < 1e-6", v < 1e-6, v)

    rep = json.loads((OUT / "hay_so_bao_cao.json").read_text(encoding="utf-8"))
    haw_rep = json.loads((HAW / "haw_so_bao_cao.json").read_text(encoding="utf-8"))
    hax_rep = json.loads((HAX / "hax_so_bao_cao.json").read_text(encoding="utf-8"))
    p1 = pd.read_csv(OUT / "hay_p1_coremask.csv")
    p2 = pd.read_csv(OUT / "hay_p2_fewshot.csv")

    check("No NaN in p1 ll", not p1.ll.isna().any(), "")
    check("No NaN in p2 ll/phu/rong", not (p2.ll.isna().any() or p2.phu.isna().any() or p2.rong.isna().any()), "")

    # 2. Independently verify G0a reproduction of HAW & HAX
    def _agg1(sp, arm):
        g = p1[(p1.species == sp) & (p1.arm == arm)]
        c20 = g[g.n_cx >= 20]
        dll = float(g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False).mean())
        return dict(sot=int(g.n_sot.sum()), chac=float(g.n_chac.sum() / g.n.sum()),
                    vme=float(g.n_sot.sum() / g.n_R.sum()), phu=float(c20.phu_mean.mean()), ll=dll)

    haw_150 = [r for r in haw_rep["p2_hom"] if r["arm"] == "ESM2_150M_t85" and r["weight_tag"] == "w_prog_ess"][0]
    hax_ec = [r for r in hax_rep["p2_species"] if r["species"] == "E_coli" and r["model"] == "ESM2_150M_t85" and r["scheme"] == "w_prog_ess"][0]
    hax_kp = [r for r in hax_rep["p2_species"] if r["species"] == "K_pneumoniae" and r["model"] == "ESM2_150M_t85" and r["scheme"] == "w_prog_ess"][0]

    s_raw, s_cm = _agg1("Salmonella_10", "ESM2_150M_Raw"), _agg1("Salmonella_10", "ESM2_150M_CoreMask")
    ec_raw, ec_cm = _agg1("E_coli", "ESM2_150M_Raw"), _agg1("E_coli", "ESM2_150M_CoreMask")
    kp_raw = _agg1("K_pneumoniae", "ESM2_150M_Raw")

    check("G0a Sal10 sot == HAW (46)", s_raw["sot"] == int(haw_150["sot"]), s_raw["sot"])
    check("G0a E_coli sot == HAX (23)", ec_raw["sot"] == int(hax_ec["sot"]), ec_raw["sot"])
    check("G0a K_pneumo sot == HAX (634)", kp_raw["sot"] == int(hax_kp["sot"]), kp_raw["sot"])

    # 3. Independently verify all 10 predictions HAY1..HAY10
    def _d1(ab, arm):
        return p1[(p1.species == "E_coli") & (p1.thuoc == ab) & (p1.arm == arm)].iloc[0]

    def _agg2(sp, nl, meth):
        g = p2[(p2.species == sp) & (p2.n_lab == nl) & (p2.method == meth)]
        return dict(
            ll=float(g.groupby("seed").ll.mean().mean()),
            phu=float(g.groupby("seed").phu.mean().mean()),
            rong=float(g.groupby("seed").rong.mean().mean()),
            vme=float(g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).mean()),
        )

    fox_cm = _d1("cefoxitin", "ESM2_150M_CoreMask")
    aug_cm = _d1("amoxicillin/clavulanic acid", "ESM2_150M_CoreMask")
    gen_cm = _d1("gentamicin", "ESM2_150M_CoreMask")

    ec_rec50 = _agg2("E_coli", 50, "Recalib_Only")
    kp_rec50 = _agg2("K_pneumoniae", 50, "Recalib_Only")
    kp_th50 = _agg2("K_pneumoniae", 50, "Thresh_Shift")
    kp_rec100 = _agg2("K_pneumoniae", 100, "Recalib_Only")
    kp_ft100 = _agg2("K_pneumoniae", 100, "Transfer_FineTune")
    ec_ft20, ec_sc20, ec_lr20 = _agg2("E_coli", 20, "Transfer_FineTune"), _agg2("E_coli", 20, "Scratch_ESM2_HomGraph"), _agg2("E_coli", 20, "Scratch_LinRaw")
    kp_ft20, kp_sc20, kp_lr20 = _agg2("K_pneumoniae", 20, "Transfer_FineTune"), _agg2("K_pneumoniae", 20, "Scratch_ESM2_HomGraph"), _agg2("K_pneumoniae", 20, "Scratch_LinRaw")
    kp_ft200, kp_sc200 = _agg2("K_pneumoniae", 200, "Transfer_FineTune"), _agg2("K_pneumoniae", 200, "Scratch_ESM2_HomGraph")
    ec_sc50, ec_lr50 = _agg2("E_coli", 50, "Scratch_ESM2_HomGraph"), _agg2("E_coli", 50, "Scratch_LinRaw")
    kp_sc50, kp_lr50 = _agg2("K_pneumoniae", 50, "Scratch_ESM2_HomGraph"), _agg2("K_pneumoniae", 50, "Scratch_LinRaw")

    expected = {
        "HAY1": (rep["mask_report"]["Salmonella_10"]["n_masked_150"] == 0)
                and (s_cm["sot"] == 46) and (abs(s_cm["chac"] - s_raw["chac"]) < 1e-12)
                and (abs(s_cm["phu"] - s_raw["phu"]) < 1e-12),
        "HAY2": (float(fox_cm.n_chac / fox_cm.n) >= 0.60) and (float(fox_cm.phu_mean) >= 0.80)
                and (float(aug_cm.n_chac / aug_cm.n) >= 0.35) and (float(aug_cm.phu_mean) >= 0.70),
        "HAY3": (ec_cm["phu"] >= 0.85) and (ec_cm["chac"] >= 0.55)
                and (ec_cm["ll"] > ec_raw["ll"]) and (ec_cm["vme"] <= 0.08)
                and (float(gen_cm.n_sot / gen_cm.n_R) < 0.05),
        "HAY4": (ec_rec50["phu"] >= 0.88) and (kp_rec50["phu"] >= 0.88),
        "HAY5": (kp_ft100["vme"] < kp_rec100["vme"]) and (kp_ft100["rong"] < kp_rec100["rong"])
                and (kp_ft100["ll"] > kp_rec100["ll"]),
        "HAY6": (ec_ft20["ll"] > ec_sc20["ll"]) and (ec_ft20["ll"] > ec_lr20["ll"])
                and (ec_ft20["vme"] < ec_lr20["vme"]),
        "HAY7": (kp_ft20["ll"] > kp_sc20["ll"]) and (kp_ft20["ll"] > kp_lr20["ll"]),
        "HAY8": ((kp_ft200["ll"] - kp_sc200["ll"]) < (kp_ft20["ll"] - kp_sc20["ll"]))
                and (kp_ft200["vme"] <= 0.15) and (kp_ft200["phu"] >= 0.88),
        "HAY9": (kp_th50["ll"] > kp_rec50["ll"]) and (kp_th50["rong"] < kp_rec50["rong"])
                and (kp_th50["phu"] >= 0.88),
        "HAY10": (ec_sc50["ll"] > ec_lr50["ll"]) and (kp_sc50["ll"] > kp_lr50["ll"]),
    }

    lr = pd.read_csv(OUT / "ledger_rows.csv")
    check("ledger_rows has 10 rows", len(lr) == 10, len(lr))
    for _, row in lr.iterrows():
        pid = row["pred_id"]
        exp_st = "dat" if expected[pid] else "truot"
        check(f"Prediction {pid} matches independent recomputation",
              row["outcome"] == exp_st, f"got {row['outcome']} expected {exp_st}")

    print(f"so phep kiem HAY: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
