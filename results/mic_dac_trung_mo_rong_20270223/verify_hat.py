"""Kiem chung doc lap cho dot HAT (mo rong dac trung sang muc allele va danh muc trong mo hinh).

KHONG nhap hat_cham.py. Tinh lai toan bo bang moi, doi_chung, LOSO, Kish, cong G0, cac ket qua
du doan, va khop lai tu dau 1 lo ngoai (gentamicin Senftenberg, nhanh B) de chac khong loi chay.
"""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_dac_trung_mo_rong_20270223"
HAL = ROOT / "results/mic_ghep_ngoai_20270222"

ok_n = 0
fail_n = 0


def check(name, a, b, tol=1e-9):
    global ok_n, fail_n
    if isinstance(a, (bool, np.bool_)) or isinstance(b, (bool, np.bool_)):
        good = bool(a) == bool(b)
    elif isinstance(a, str) or isinstance(b, str):
        good = str(a) == str(b)
    else:
        a_f, b_f = float(a), float(b)
        good = (np.isnan(a_f) and np.isnan(b_f)) or (abs(a_f - b_f) <= tol)
    if good:
        ok_n += 1
    else:
        fail_n += 1
        print(f"LECH {name}: tinh lai={a} | da bao={b}")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    bao = json.loads((OUT / "hat_so_bao_cao.json").read_text(encoding="utf-8"))
    EXT = pd.read_csv(OUT / "hat_ngoai_theo_bo_gen.csv", dtype={"genome_id": str})
    LOSO = pd.read_csv(OUT / "hat_loso_theo_bo_gen.csv", dtype={"genome_id": str})
    KISH = pd.read_csv(OUT / "hat_kish.csv")
    H = pd.read_csv(HAL / "hal_theo_bo_gen.csv", dtype={"genome_id": str})
    L = pd.read_csv(OUT / "ledger_rows.csv").set_index("pred_id")

    # 1. G0 vs HAL
    k = ["tap", "nhom", "thuoc", "genome_id"]
    J = EXT.merge(H[k + ["muc_tren_R", "chac_R", "chac_ghep", "phu_R"]], on=k, how="left")
    check("G0 rows", len(J), 20684, 0)
    check("G0 mt", int((np.abs(J.muc_tren_A - J.muc_tren_R) > 1e-12).sum()), 0, 0)
    check("G0 chac", int((J.chac_A != J.chac_R).sum()), 0, 0)
    check("G0 ghep", int((J.ghep_A != J.chac_ghep).sum()), 0, 0)
    mp = J.phu_R.notna()
    check("G0 phu", int((np.abs(J.loc[mp, "phu_A"] - J.loc[mp, "phu_R"]) > 1e-12).sum()), 0, 0)

    # 2. Verify all 3 summary tables independently
    for label, df, cell_col in [("moi", EXT[EXT.tap == "moi"], "nhom"),
                                ("doi_chung", EXT[EXT.tap == "doi_chung"], "nhom"),
                                ("loso", LOSO, "cham")]:
        rep = {r["nhanh"]: r for r in bao[label]}
        n = len(df)
        nr = int(df.khang.sum())
        qt = (df.mang_allele == 0).values
        check(f"{label} qt chac", qt.mean(), rep["quy_tac"]["chac"], 1e-10)
        check(f"{label} qt sot", int((qt & (df.khang == 1).values).sum()), rep["quy_tac"]["bo_sot"], 0)
        for nm in ["A", "B", "B_w30", "C"]:
            for mode, col in [(nm, f"chac_{nm}"), (f"{nm}+qt", f"ghep_{nm}")]:
                ch = df[col].values.astype(bool)
                sot = int((ch & (df.khang == 1).values).sum())
                check(f"{label} {mode} chac", ch.mean(), rep[mode]["chac"], 1e-10)
                check(f"{label} {mode} sot", sot, rep[mode]["bo_sot"], 0)
                if mode == nm:
                    ps = [float(sub[f"phu_{nm}"].mean())
                          for _, sub in df[df.kind == 0].groupby([cell_col, "thuoc"])
                          if len(sub) >= 20]
                    check(f"{label} {mode} n_cell", len(ps), rep[mode]["n_cell"], 0)
                    check(f"{label} {mode} phu_cell", float(np.mean(ps)), rep[mode]["phu_cell"], 1e-10)

    # 3. Kish medians
    km = KISH[KISH.tap == "moi"]
    for nm in ["A", "B", "B_w30", "C"]:
        check(f"Kish {nm}", float(km[km.nhanh == nm].kish_ratio.median()), bao["kish_med"][nm], 1e-10)

    # 4. Ledger verification
    MOI = EXT[EXT.tap == "moi"]
    gen_B = int(((MOI.thuoc == "gentamicin") & (MOI.chac_B == 1) & (MOI.khang == 1)).sum())
    sot_B = int(((MOI.chac_B == 1) & (MOI.khang == 1)).sum())
    sot_C = int(((MOI.chac_C == 1) & (MOI.khang == 1)).sum())
    sot_Bqt = int(((MOI.ghep_B == 1) & (MOI.khang == 1)).sum())
    sot_Cqt = int(((MOI.ghep_C == 1) & (MOI.khang == 1)).sum())
    chac_A = float(MOI.chac_A.mean())
    chac_B = float(MOI.chac_B.mean())
    rep_m = {r["nhanh"]: r for r in bao["moi"]}
    rep_l = {r["nhanh"]: r for r in bao["loso"]}

    check("L HAT1", L.loc["HAT1", "outcome"], "dat" if gen_B <= 12 else "truot")
    check("L HAT2", L.loc["HAT2", "outcome"], "dat" if sot_B < 70 else "truot")
    check("L HAT3", L.loc["HAT3", "outcome"],
          "dat" if (chac_B < chac_A and bao["kish_med"]["B"] < bao["kish_med"]["A"]) else "truot")
    check("L HAT4", L.loc["HAT4", "outcome"], "dat" if sot_C <= 55 else "truot")
    check("L HAT5", L.loc["HAT5", "outcome"], "dat" if sot_C > 41 else "truot")
    check("L HAT6", L.loc["HAT6", "outcome"],
          "dat" if (sot_Bqt < sot_B and sot_Cqt <= sot_C and 38 <= sot_Bqt <= 44) else "truot")
    check("L HAT7", L.loc["HAT7", "outcome"],
          "dat" if (rep_m["A"]["phu_cell"] >= 0.90 and rep_m["B"]["phu_cell"] >= 0.90
                    and rep_m["C"]["phu_cell"] >= 0.90) else "truot")
    check("L HAT8", L.loc["HAT8", "outcome"],
          "dat" if (rep_l["B"]["bo_sot"] <= rep_l["A"]["bo_sot"]
                    and rep_l["B"]["chac"] <= rep_l["A"]["chac"] - 0.01) else "truot")

    print(f"so phep kiem: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
