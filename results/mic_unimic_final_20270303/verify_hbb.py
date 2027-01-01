import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hba_chay as HBA_RUN

HAW = ROOT / "results/mic_prog_scale_20270226"
HAY = ROOT / "results/mic_coremask_fewshot_20270228"
HAZ = ROOT / "results/mic_unified_adaptive_20270301"
HBA = ROOT / "results/mic_tauprior_panel_20270302"
OUT = ROOT / "results/mic_unimic_final_20270303"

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
    g0b = HBA_RUN.check_g0b_gradients_hba()
    for k, v in g0b.items():
        check(f"G0b HBB {k} grad < 1e-6", v < 1e-6, v)

    rep = json.loads((OUT / "hbb_so_bao_cao.json").read_text(encoding="utf-8"))
    haw_rep = json.loads((HAW / "haw_so_bao_cao.json").read_text(encoding="utf-8"))
    hba_rep = json.loads((HBA / "hba_so_bao_cao.json").read_text(encoding="utf-8"))
    check("G0a HBB hba_diff < 1e-10", rep["g0a_hba_diff"] < 1e-10, rep["g0a_hba_diff"])

    p1 = pd.read_csv(OUT / "hbb_p1_zeroshot.csv")
    p2_new = pd.read_csv(OUT / "hbb_p2_unimic_curves.csv")
    hay_p2 = pd.read_csv(HAY / "hay_p2_fewshot.csv")
    haz_p23 = pd.read_csv(HAZ / "haz_p23_fewshot_active.csv")
    hba_p23 = pd.read_csv(HBA / "hba_p23_fewshot_active.csv")

    check("No NaN in p1", not p1.ll.isna().any(), "")
    check("No NaN in p2_new", not (p2_new.ll.isna().any() or p2_new.phu.isna().any()), "")

    # thực hiện xử lý cho hàm agg1
    def _agg1(sp, arm):
        g = p1[(p1.species == sp) & (p1.arm == arm)]
        c20 = g[g.n_cx >= 20]
        dll = float(g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False).mean())
        return dict(sot=int(g.n_sot.sum()), chac=float(g.n_chac.sum() / g.n.sum()),
                    phu=float(c20.phu_mean.mean()), ll=dll)

    haw_150 = [r for r in haw_rep["p2_hom"] if r["arm"] == "ESM2_150M_t85" and r["weight_tag"] == "w_prog_ess"][0]
    s_nt = _agg1("Salmonella_10", "ZeroShot_SelfDecouple_NoTau")
    s_st = _agg1("Salmonella_10", "UniMIC_ZeroShot_SelfTau")
    check("G0a Sal10 sot == HAW (46)", s_nt["sot"] == int(haw_150["sot"]), s_nt["sot"])

    haz_r = haz_p23[haz_p23.method.isin(["AdaptiveTransfer", "Scratch_ESM2_Decoupled"])].copy()
    haz_r["method"] = haz_r["method"].replace({"AdaptiveTransfer": "AdaptiveTransfer_NoTau", "Scratch_ESM2_Decoupled": "Scratch_ESM2_Decoupled_NoTau"})
    comb = pd.concat([
        hay_p2[hay_p2.method.isin(["ZeroShot_CoreMask", "Scratch_LinRaw"])],
        haz_r,
        hba_p23[hba_p23.method.isin(["AdaptiveTransfer_SalTau", "Scratch_ESM2_Decoupled_SelfTau"])],
        p2_new,
    ], ignore_index=True)

    # thực hiện xử lý cho hàm f
    def _f(sp, nl, m):
        g = comb[(comb.species == sp) & (comb.n_lab == nl) & (comb.method == m)]
        return dict(
            ll=float(g.groupby("seed").ll.mean().mean()),
            ea=float(g.groupby("seed").ea.mean().mean()),
            phu=float(g.groupby("seed").phu.mean().mean()),
            rong=float(g.groupby("seed").rong.mean().mean()),
            vme=float(g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).mean()),
        )

    hba_cc_self = [r for r in hba_rep["p1_all"] if r["method"] == "AdaptiveTransfer_SelfTau_ProgESS"][0]

    expected = {
        "HBB1": (s_st["sot"] <= 47) and (s_st["phu"] >= 0.915) and (s_st["chac"] >= 0.70) and (s_st["ll"] >= -0.985),
        "HBB2": (_f("E_coli", 20, "AdaptiveTransfer_SelfTau")["ll"] > _f("E_coli", 20, "AdaptiveTransfer_NoTau")["ll"])
                and (_f("E_coli", 20, "AdaptiveTransfer_SelfTau")["ll"] > _f("E_coli", 20, "AdaptiveTransfer_SalTau")["ll"])
                and (_f("E_coli", 20, "AdaptiveTransfer_SelfTau")["ll"] > _f("E_coli", 0, "ZeroShot_CoreMask")["ll"])
                and (_f("E_coli", 50, "AdaptiveTransfer_SelfTau")["ll"] > _f("E_coli", 50, "AdaptiveTransfer_NoTau")["ll"])
                and (_f("E_coli", 50, "AdaptiveTransfer_SelfTau")["ll"] > _f("E_coli", 50, "AdaptiveTransfer_SalTau")["ll"]),
        "HBB3": (_f("E_coli", 100, "AdaptiveTransfer_SelfTau")["ea"] >= 0.885)
                and (_f("E_coli", 100, "AdaptiveTransfer_SelfTau")["ll"] > _f("E_coli", 100, "AdaptiveTransfer_NoTau")["ll"])
                and (_f("E_coli", 100, "AdaptiveTransfer_SelfTau")["ll"] > _f("E_coli", 100, "AdaptiveTransfer_SalTau")["ll"])
                and (_f("E_coli", 100, "AdaptiveTransfer_SelfTau")["ll"] > _f("E_coli", 100, "Scratch_ESM2_Decoupled_SelfTau")["ll"])
                and (_f("E_coli", 100, "AdaptiveTransfer_SelfTau")["vme"] <= 0.05)
                and (_f("E_coli", 100, "AdaptiveTransfer_SelfTau")["phu"] >= 0.91),
        "HBB4": (_f("K_pneumoniae", 20, "AdaptiveTransfer_SelfTau")["ll"] > _f("K_pneumoniae", 20, "AdaptiveTransfer_NoTau")["ll"])
                and (_f("K_pneumoniae", 50, "AdaptiveTransfer_SelfTau")["ll"] > _f("K_pneumoniae", 50, "AdaptiveTransfer_NoTau")["ll"])
                and (_f("K_pneumoniae", 100, "AdaptiveTransfer_SelfTau")["ll"] > _f("K_pneumoniae", 100, "AdaptiveTransfer_NoTau")["ll"])
                and (_f("K_pneumoniae", 20, "AdaptiveTransfer_SelfTau")["ll"] > _f("K_pneumoniae", 20, "AdaptiveTransfer_SalTau")["ll"])
                and (_f("K_pneumoniae", 50, "AdaptiveTransfer_SelfTau")["ll"] > _f("K_pneumoniae", 50, "AdaptiveTransfer_SalTau")["ll"])
                and (_f("K_pneumoniae", 100, "AdaptiveTransfer_SelfTau")["vme"] <= 0.025)
                and (_f("K_pneumoniae", 100, "AdaptiveTransfer_SelfTau")["phu"] >= 0.91)
                and (_f("K_pneumoniae", 100, "AdaptiveTransfer_SelfTau")["rong"] < 4.70),
        "HBB5": (_f("E_coli", 200, "AdaptiveTransfer_SelfTau")["ll"] > _f("E_coli", 200, "Scratch_LinRaw")["ll"])
                and (_f("E_coli", 200, "AdaptiveTransfer_SelfTau")["ea"] > _f("E_coli", 200, "Scratch_LinRaw")["ea"])
                and (_f("K_pneumoniae", 200, "AdaptiveTransfer_SelfTau")["ll"] > _f("K_pneumoniae", 200, "Scratch_LinRaw")["ll"])
                and (_f("K_pneumoniae", 200, "AdaptiveTransfer_SelfTau")["ea"] > _f("K_pneumoniae", 200, "Scratch_LinRaw")["ea"])
                and (_f("E_coli", 200, "AdaptiveTransfer_SelfTau")["ll"] >= _f("E_coli", 200, "AdaptiveTransfer_NoTau")["ll"] - 0.01)
                and (_f("K_pneumoniae", 200, "AdaptiveTransfer_SelfTau")["ll"] >= _f("K_pneumoniae", 200, "AdaptiveTransfer_NoTau")["ll"] - 0.01)
                and (_f("E_coli", 200, "AdaptiveTransfer_SelfTau")["vme"] <= 0.04)
                and (_f("K_pneumoniae", 200, "AdaptiveTransfer_SelfTau")["vme"] <= 0.02)
                and (_f("E_coli", 200, "AdaptiveTransfer_SelfTau")["phu"] >= 0.89)
                and (_f("K_pneumoniae", 200, "AdaptiveTransfer_SelfTau")["phu"] >= 0.89),
        "HBB6": (_f("E_coli", 20, "AdaptiveTransfer_SelfTau")["ll"] > _f("E_coli", 20, "Scratch_ESM2_Decoupled_SelfTau")["ll"])
                and (_f("E_coli", 20, "AdaptiveTransfer_SelfTau")["ea"] > _f("E_coli", 20, "Scratch_ESM2_Decoupled_SelfTau")["ea"])
                and (_f("E_coli", 20, "AdaptiveTransfer_SelfTau")["vme"] < _f("E_coli", 20, "Scratch_ESM2_Decoupled_SelfTau")["vme"]),
        "HBB7": (_f("E_coli", 0, "ZeroShot_CoreMask")["ll"] < _f("E_coli", 20, "AdaptiveTransfer_SelfTau")["ll"]
                 < _f("E_coli", 50, "AdaptiveTransfer_SelfTau")["ll"] < _f("E_coli", 100, "AdaptiveTransfer_SelfTau")["ll"])
                and (_f("K_pneumoniae", 0, "ZeroShot_CoreMask")["ll"] < _f("K_pneumoniae", 20, "AdaptiveTransfer_SelfTau")["ll"]
                     < _f("K_pneumoniae", 50, "AdaptiveTransfer_SelfTau")["ll"] < _f("K_pneumoniae", 100, "AdaptiveTransfer_SelfTau")["ll"]
                     < _f("K_pneumoniae", 200, "AdaptiveTransfer_SelfTau")["ll"]),
        "HBB8": (s_st["phu"] >= 0.915)
                and (_f("E_coli", 50, "AdaptiveTransfer_SelfTau_ProgESS")["phu"] >= 0.90)
                and (_f("E_coli", 100, "AdaptiveTransfer_SelfTau_ProgESS")["phu"] >= 0.90)
                and (_f("K_pneumoniae", 50, "AdaptiveTransfer_SelfTau_ProgESS")["phu"] >= 0.90)
                and (_f("K_pneumoniae", 100, "AdaptiveTransfer_SelfTau_ProgESS")["phu"] >= 0.90)
                and (float(hba_cc_self["phu"]) >= 0.90),
    }

    lr = pd.read_csv(OUT / "ledger_rows.csv")
    check("ledger_rows has 8 rows", len(lr) == 8, len(lr))
    for _, row in lr.iterrows():
        pid = row["pred_id"]
        exp_st = "dat" if expected[pid] else "truot"
        check(f"Prediction {pid} matches independent recomputation",
              row["outcome"] == exp_st, f"got {row['outcome']} expected {exp_st}")

    print(f"so phep kiem HBB: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
