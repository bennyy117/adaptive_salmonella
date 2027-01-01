import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hba_chay as HBA_RUN

HAY = ROOT / "results/mic_coremask_fewshot_20270228"
HAZ = ROOT / "results/mic_unified_adaptive_20270301"
OUT = ROOT / "results/mic_tauprior_panel_20270302"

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
        check(f"G0b HBA {k} grad < 1e-6", v < 1e-6, v)

    rep = json.loads((OUT / "hba_so_bao_cao.json").read_text(encoding="utf-8"))
    for k, v in rep["g0a"].items():
        check(f"G0a HBA {k} < 1e-10", v < 1e-10, v)

    p1_new = pd.read_csv(OUT / "hba_p1_cross_continent.csv")
    p23_new = pd.read_csv(OUT / "hba_p23_fewshot_active.csv")
    p4_nar = pd.read_csv(OUT / "hba_p4_causal_narrow.csv")
    haz_p4 = pd.read_csv(HAZ / "haz_p4_cross_continent.csv")
    haz_p23 = pd.read_csv(HAZ / "haz_p23_fewshot_active.csv")
    hay_p2 = pd.read_csv(HAY / "hay_p2_fewshot.csv")

    check("No NaN in p1_new", not (p1_new.ll.isna().any() or p1_new.phu.isna().any()), "")
    check("No NaN in p23_new", not (p23_new.ll.isna().any() or p23_new.phu.isna().any()), "")
    check("No NaN in p4_nar", not (p4_nar.ll.isna().any() or p4_nar.phu.isna().any()), "")

    haz_p4["method"] = haz_p4["method"].replace({
        "AdaptiveTransfer_Unw": "AdaptiveTransfer_NoTau_Unw",
        "AdaptiveTransfer_ProgESS": "AdaptiveTransfer_NoTau_ProgESS",
    })
    p1_c = pd.concat([haz_p4, p1_new], ignore_index=True)

    haz_p23["method"] = haz_p23["method"].replace({
        "AdaptiveTransfer": "AdaptiveTransfer_NoTau",
        "Scratch_ESM2_Decoupled": "Scratch_ESM2_Decoupled_NoTau",
        "Active_Unweighted": "Active_NoTau_Unw",
        "Active_ProgESS": "Active_NoTau_ProgESS",
    })
    p23_c = pd.concat([hay_p2[hay_p2.method == "ZeroShot_CoreMask"], haz_p23, p23_new], ignore_index=True)

    # thực hiện xử lý cho hàm d1
    def _d1(sp, dr, m):
        g = p1_c[(p1_c.species == sp) & (p1_c.direction == dr) & (p1_c.method == m)]
        return dict(ll=float(g.groupby("seed").ll.mean().mean()), ea=float(g.groupby("seed").ea.mean().mean()))

    # thực hiện xử lý cho hàm a1
    def _a1(m):
        g = p1_c[p1_c.method == m]
        dr = g.groupby(["species", "direction"]).apply(
            lambda x: pd.Series(dict(
                ll=x.groupby("seed").ll.mean().mean(),
                ea=x.groupby("seed").ea.mean().mean(),
                phu=x.groupby("seed").phu.mean().mean(),
                vme=x.groupby("seed").apply(lambda z: z.n_sot.sum() / z.n_R.sum(), include_groups=False).mean(),
            )), include_groups=False
        )
        return dict(ll=float(dr.ll.mean()), ea=float(dr.ea.mean()), phu=float(dr.phu.mean()), vme=float(dr.vme.mean()))

    # thực hiện xử lý cho hàm f2
    def _f2(sp, nl, m):
        g = p23_c[(p23_c.species == sp) & (p23_c.n_lab == nl) & (p23_c.method == m)]
        return dict(
            ll=float(g.groupby("seed").ll.mean().mean()),
            ea=float(g.groupby("seed").ea.mean().mean()),
            phu=float(g.groupby("seed").phu.mean().mean()),
            vme=float(g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).mean()),
        )

    # thực hiện xử lý cho hàm a4
    def _a4(m):
        g = p4_nar[p4_nar.method == m]
        return dict(ll=float(g.groupby("seed").ll.mean().mean()), ea=float(g.groupby("seed").ea.mean().mean()))

    nal_nt = float(p1_c[(p1_c.species == "E_coli") & (p1_c.direction == "EU->NA") & (p1_c.thuoc == "nalidixic acid") & (p1_c.method == "AdaptiveTransfer_NoTau_ProgESS")].ll.mean())
    nal_st = float(p1_c[(p1_c.species == "E_coli") & (p1_c.direction == "EU->NA") & (p1_c.thuoc == "nalidixic acid") & (p1_c.method == "AdaptiveTransfer_SalTau_ProgESS")].ll.mean())

    all_zs, all_nt, all_sf, all_st = _a1("ZeroShot_SelfDecouple"), _a1("AdaptiveTransfer_NoTau_ProgESS"), _a1("AdaptiveTransfer_SelfTau_ProgESS"), _a1("AdaptiveTransfer_SalTau_ProgESS")
    sea_nt, sea_st, sea_zs = _d1("K_pneumoniae", "SEA->EUAm", "AdaptiveTransfer_NoTau_ProgESS"), _d1("K_pneumoniae", "SEA->EUAm", "AdaptiveTransfer_SalTau_ProgESS"), _d1("K_pneumoniae", "SEA->EUAm", "ZeroShot_SelfDecouple")
    n_nt, n_sf, n_st = _a4("NarrowCard_NoTau_ProgESS"), _a4("NarrowCard_SelfTau_ProgESS"), _a4("NarrowCard_SalTau_ProgESS")

    expected = {
        "HBA1": (nal_st >= nal_nt + 8.0) and (nal_st >= -3.0),
        "HBA2": (sea_st["ll"] >= sea_nt["ll"] + 0.80) and (sea_st["ll"] > sea_zs["ll"]) and (sea_st["ea"] > sea_nt["ea"]),
        "HBA3": (all_st["ll"] >= all_zs["ll"] + 0.50) and (all_st["ll"] > all_nt["ll"]) and (all_st["ea"] > all_nt["ea"])
                and (all_st["phu"] >= 0.88) and (all_st["vme"] <= 0.08),
        "HBA4": (all_sf["ll"] >= all_nt["ll"] + 0.40) and (all_st["ll"] > all_sf["ll"]),
        "HBA5": (_f2("E_coli", 20, "AdaptiveTransfer_SalTau")["ll"] >= _f2("E_coli", 20, "AdaptiveTransfer_NoTau")["ll"] + 0.30)
                and (_f2("K_pneumoniae", 20, "AdaptiveTransfer_SalTau")["ll"] >= _f2("K_pneumoniae", 20, "AdaptiveTransfer_NoTau")["ll"] + 0.40)
                and (_f2("E_coli", 20, "AdaptiveTransfer_SalTau")["ll"] > _f2("E_coli", 0, "ZeroShot_CoreMask")["ll"]),
        "HBA6": (_f2("E_coli", 50, "AdaptiveTransfer_SalTau")["ll"] > _f2("E_coli", 50, "AdaptiveTransfer_NoTau")["ll"])
                and (_f2("K_pneumoniae", 50, "AdaptiveTransfer_SalTau")["ll"] > _f2("K_pneumoniae", 50, "AdaptiveTransfer_NoTau")["ll"])
                and (_f2("E_coli", 100, "AdaptiveTransfer_SalTau")["ll"] >= _f2("E_coli", 100, "AdaptiveTransfer_NoTau")["ll"] - 0.02)
                and (_f2("K_pneumoniae", 100, "AdaptiveTransfer_SalTau")["ll"] >= _f2("K_pneumoniae", 100, "AdaptiveTransfer_NoTau")["ll"] - 0.02)
                and (_f2("E_coli", 100, "AdaptiveTransfer_SalTau")["ea"] >= 0.88)
                and (_f2("K_pneumoniae", 100, "AdaptiveTransfer_SalTau")["vme"] <= 0.03),
        "HBA7": (_f2("E_coli", 20, "Scratch_ESM2_Decoupled_SelfTau")["ll"] > _f2("E_coli", 20, "Scratch_ESM2_Decoupled_NoTau")["ll"])
                and (_f2("K_pneumoniae", 20, "Scratch_ESM2_Decoupled_SelfTau")["ll"] > _f2("K_pneumoniae", 20, "Scratch_ESM2_Decoupled_NoTau")["ll"])
                and (_f2("E_coli", 50, "Scratch_ESM2_Decoupled_SelfTau")["ll"] > _f2("E_coli", 50, "Scratch_ESM2_Decoupled_NoTau")["ll"])
                and (_f2("K_pneumoniae", 50, "Scratch_ESM2_Decoupled_SelfTau")["ll"] > _f2("K_pneumoniae", 50, "Scratch_ESM2_Decoupled_NoTau")["ll"]),
        "HBA8": (_f2("E_coli", 20, "Active_SalTau_Unw")["ll"] >= _f2("E_coli", 20, "Active_NoTau_Unw")["ll"] + 0.50)
                and (_f2("K_pneumoniae", 20, "Active_SalTau_Unw")["ll"] >= _f2("K_pneumoniae", 20, "Active_NoTau_Unw")["ll"] + 0.40),
        "HBA9": (_f2("E_coli", 50, "Active_SalTau_ProgESS")["ea"] > _f2("E_coli", 50, "AdaptiveTransfer_SalTau")["ea"])
                and (_f2("K_pneumoniae", 50, "Active_SalTau_ProgESS")["ea"] > _f2("K_pneumoniae", 50, "AdaptiveTransfer_SalTau")["ea"])
                and ((_f2("E_coli", 50, "Active_SalTau_ProgESS")["ll"] > _f2("E_coli", 50, "AdaptiveTransfer_SalTau")["ll"])
                     or (_f2("K_pneumoniae", 50, "Active_SalTau_ProgESS")["ll"] > _f2("K_pneumoniae", 50, "AdaptiveTransfer_SalTau")["ll"]))
                and (_f2("E_coli", 50, "Active_SalTau_ProgESS")["phu"] >= 0.88)
                and (_f2("K_pneumoniae", 50, "Active_SalTau_ProgESS")["phu"] >= 0.88),
        "HBA10": (n_st["ll"] >= n_nt["ll"] + 0.50) and (n_st["ea"] > n_nt["ea"]) and (n_sf["ll"] > n_nt["ll"]),
    }

    lr = pd.read_csv(OUT / "ledger_rows.csv")
    check("ledger_rows has 10 rows", len(lr) == 10, len(lr))
    for _, row in lr.iterrows():
        pid = row["pred_id"]
        exp_st = "dat" if expected[pid] else "truot"
        check(f"Prediction {pid} matches independent recomputation",
              row["outcome"] == exp_st, f"got {row['outcome']} expected {exp_st}")

    print(f"so phep kiem HBA: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
