"""Cham tam du doan cua dot HAT theo dung PREREGISTRATION_HAT.md va kiem cong G0 voi HAL."""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_dac_trung_mo_rong_20270223"
HAL = ROOT / "results/mic_ghep_ngoai_20270222"
NHANH = ["A", "B", "B_w30", "C"]


def tom_tat(D, cell_col):
    rows = []
    n = len(D)
    nr = int(D.khang.sum())
    qt_chac = (D.mang_allele == 0).values
    qt_sot = int((qt_chac & (D.khang.values == 1)).sum())
    rows.append(dict(nhanh="quy_tac", n=n, n_R=nr, chac=float(qt_chac.mean()),
                     n_chac=int(qt_chac.sum()), bo_sot=qt_sot, vme=qt_sot / nr,
                     phu_cell=np.nan, rong_cell=np.nan, n_cell=0))
    for nm in NHANH:
        for mode, col in [(nm, f"chac_{nm}"), (f"{nm}+qt", f"ghep_{nm}")]:
            ch = D[col].values.astype(bool)
            sot = int((ch & (D.khang.values == 1)).sum())
            # 2-sided coverage over cells with >= 20 exact readings
            p_cells, w_cells = [], []
            if mode == nm:
                for _, sub in D[D.kind == 0].groupby([cell_col, "thuoc"]):
                    if len(sub) >= 20:
                        p_cells.append(float(sub[f"phu_{nm}"].mean()))
                        w_cells.append(float(sub[f"rong_{nm}"].mean()))
            rows.append(dict(
                nhanh=mode, n=n, n_R=nr, chac=float(ch.mean()), n_chac=int(ch.sum()),
                bo_sot=sot, vme=sot / nr,
                phu_cell=float(np.mean(p_cells)) if p_cells else np.nan,
                rong_cell=float(np.mean(w_cells)) if w_cells else np.nan,
                n_cell=len(p_cells)))
    return pd.DataFrame(rows).set_index("nhanh")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 240)
    EXT = pd.read_csv(OUT / "hat_ngoai_theo_bo_gen.csv", dtype={"genome_id": str})
    LOSO = pd.read_csv(OUT / "hat_loso_theo_bo_gen.csv", dtype={"genome_id": str})
    KISH = pd.read_csv(OUT / "hat_kish.csv")
    H = pd.read_csv(HAL / "hal_theo_bo_gen.csv", dtype={"genome_id": str})

    # --- Cong G0: nhanh A phai trung HAL o ca 20.684 dong ---
    k = ["tap", "nhom", "thuoc", "genome_id"]
    J = EXT.merge(H[k + ["muc_tren_R", "chac_R", "chac_ghep", "phu_R"]], on=k, how="left")
    g0_mt = int((np.abs(J.muc_tren_A - J.muc_tren_R) > 1e-12).sum())
    g0_ch = int((J.chac_A != J.chac_R).sum())
    g0_gh = int((J.ghep_A != J.chac_ghep).sum())
    m_p = J.phu_R.notna()
    g0_ph = int((np.abs(J.loc[m_p, "phu_A"] - J.loc[m_p, "phu_R"]) > 1e-12).sum())
    print("=== CONG G0 (nhanh A so voi HAL, 20.684 dong) ===")
    print(f"  khac muc_tren={g0_mt}, chac={g0_ch}, ghep={g0_gh}, phu={g0_ph} -> "
          f"{'QUA' if (g0_mt == 0 and g0_ch == 0 and g0_gh == 0 and g0_ph == 0) else 'TRUOT'}")

    # --- Bang chinh ---
    MOI = EXT[EXT.tap == "moi"]
    DC = EXT[EXT.tap == "doi_chung"]
    B_moi = tom_tat(MOI, "nhom")
    B_dc = tom_tat(DC, "nhom")
    B_loso = tom_tat(LOSO, "cham")
    B_moi.to_csv(OUT / "hat_bang_moi.csv")
    B_dc.to_csv(OUT / "hat_bang_doichung.csv")
    B_loso.to_csv(OUT / "hat_bang_loso.csv")

    print("\n=== 1. MUOI SEROVAR MOI (14.683 quan sat, 2.172 khang) ===")
    print(B_moi.round(4).to_string())
    print("\n=== 2. DOI CHUNG BA SEROVAR COHORT (6.001 quan sat, 502 khang) ===")
    print(B_dc.round(4).to_string())
    print("\n=== 3. COHORT LOSO (11.563 quan sat, 868 khang) ===")
    print(B_loso.round(4).to_string())

    # Theo thuoc (moi)
    td = []
    for ab, d in MOI.groupby("thuoc"):
        r = dict(thuoc=ab, n=len(d), n_R=int(d.khang.sum()),
                 sot_qt=int(((d.mang_allele == 0) & (d.khang == 1)).sum()))
        for nm in NHANH:
            r[f"sot_{nm}"] = int(((d[f"chac_{nm}"] == 1) & (d.khang == 1)).sum())
            r[f"ghep_{nm}"] = int(((d[f"ghep_{nm}"] == 1) & (d.khang == 1)).sum())
            r[f"chac_{nm}"] = float(d[f"chac_{nm}"].mean())
        td.append(r)
    TD = pd.DataFrame(td).set_index("thuoc")
    TD.to_csv(OUT / "hat_moi_theo_thuoc.csv")
    print("\n=== 4. MUOI SEROVAR MOI THEO THUOC ===")
    print(TD[["n_R", "sot_qt", "sot_A", "sot_B", "sot_B_w30", "sot_C",
              "ghep_A", "ghep_B", "ghep_C", "chac_A", "chac_B", "chac_B_w30", "chac_C"]].round(4).to_string())

    # Theo serovar (moi)
    ts = []
    for sv, d in MOI.groupby("nhom"):
        r = dict(serovar=sv, n=len(d), n_R=int(d.khang.sum()))
        for nm in NHANH:
            r[f"sot_{nm}"] = int(((d[f"chac_{nm}"] == 1) & (d.khang == 1)).sum())
            r[f"chac_{nm}"] = float(d[f"chac_{nm}"].mean())
        ts.append(r)
    TS = pd.DataFrame(ts).set_index("serovar")
    TS.to_csv(OUT / "hat_moi_theo_serovar.csv")
    print("\n=== 5. MUOI SEROVAR MOI THEO SEROVAR ===")
    print(TS.round(4).to_string())

    # Kish ESS ratio on moi (70 batches)
    km = KISH[KISH.tap == "moi"]
    kish_med = {nm: float(km[km.nhanh == nm].kish_ratio.median()) for nm in NHANH}
    print("\n=== 6. KISH ESS / n_hc TRUNG VI (70 lo serovar moi) ===")
    for nm, v in kish_med.items():
        print(f"  {nm:6s}: {v:.4f}")

    # Ngoai Typhimurium
    NT = MOI[MOI.nhom != "Typhimurium"]
    nt_sot = {nm: int(((NT[f"chac_{nm}"] == 1) & (NT.khang == 1)).sum()) for nm in NHANH}
    nt_gh = {nm: int(((NT[f"ghep_{nm}"] == 1) & (NT.khang == 1)).sum()) for nm in NHANH}
    print(f"\n  Ngoai Typhimurium (n_R={int(NT.khang.sum())}): sot={nt_sot} | ghep={nt_gh}")

    # --- Cham 8 du doan ---
    print("\n=== CHAM 8 DU DOAN HAT ===")
    res = []

    def add(pid, conf, ok, empty, note):
        out = "khong_phai_phep_thu" if empty else ("dat" if ok else "truot")
        res.append(dict(round="HAT", pred_id=pid, night=92, confidence=conf, outcome=out,
                        prereg_file="results/mic_dac_trung_mo_rong_20270223/PREREGISTRATION_HAT.md",
                        outcome_source="results/mic_dac_trung_mo_rong_20270223/cham_hat.txt",
                        note=note))
        print(f"  {pid} (tin {conf}): {out.upper()} | {note}")

    gen_B = int(TD.loc["gentamicin", "sot_B"])
    gen_A = int(TD.loc["gentamicin", "sot_A"])
    sot_A = int(B_moi.loc["A", "bo_sot"])
    sot_B = int(B_moi.loc["B", "bo_sot"])
    sot_C = int(B_moi.loc["C", "bo_sot"])
    sot_Bqt = int(B_moi.loc["B+qt", "bo_sot"])
    sot_Cqt = int(B_moi.loc["C+qt", "bo_sot"])
    chac_A = float(B_moi.loc["A", "chac"])
    chac_B = float(B_moi.loc["B", "chac"])
    phu_A = float(B_moi.loc["A", "phu_cell"])
    phu_B = float(B_moi.loc["B", "phu_cell"])
    phu_C = float(B_moi.loc["C", "phu_cell"])
    n_cell_moi = int(B_moi.loc["A", "n_cell"])
    loso_sot_A = int(B_loso.loc["A", "bo_sot"])
    loso_sot_B = int(B_loso.loc["B", "bo_sot"])
    loso_chac_A = float(B_loso.loc["A", "chac"])
    loso_chac_B = float(B_loso.loc["B", "chac"])

    add("HAT1", 75, gen_B <= 12, False,
        f"gentamicin moi: B bo sot {gen_B} vs A {gen_A} (vach <=12)")
    add("HAT2", 70, sot_B < 70, False,
        f"tong moi: B bo sot {sot_B} vs A {sot_A} (vach <70)")
    add("HAT3", 65, (chac_B < chac_A) and (kish_med["B"] < kish_med["A"]), False,
        f"chac B={chac_B:.4f} vs A={chac_A:.4f}; Kish B={kish_med['B']:.4f} vs A={kish_med['A']:.4f}")
    add("HAT4", 75, sot_C <= 55, False,
        f"tong moi: C bo sot {sot_C} vs A {sot_A} (vach <=55)")
    add("HAT5", 65, sot_C > 41, False,
        f"C mot minh bo sot {sot_C} vs A+qt 41 (vach >41)")
    add("HAT6", 70, (sot_Bqt < sot_B) and (sot_Cqt <= sot_C) and (38 <= sot_Bqt <= 44), False,
        f"B+qt={sot_Bqt} (<{sot_B}), C+qt={sot_Cqt} (<={sot_C}), B+qt trong [38,44]")
    add("HAT7", 70, (phu_A >= 0.90) and (phu_B >= 0.90) and (phu_C >= 0.90), n_cell_moi < 50,
        f"do phu {n_cell_moi} o: A={phu_A:.4f}, B={phu_B:.4f}, C={phu_C:.4f}")
    add("HAT8", 60, (loso_sot_B <= loso_sot_A) and (loso_chac_B <= loso_chac_A - 0.01), False,
        f"LOSO: sot B={loso_sot_B} vs A={loso_sot_A}; chac B={loso_chac_B:.4f} vs A={loso_chac_A:.4f}")

    L = pd.DataFrame(res)
    L.to_csv(OUT / "ledger_rows.csv", index=False)
    that = L[L.outcome.isin(["dat", "truot"])]
    sai = int((that.outcome == "truot").sum())
    du_bao = float((100 - that.confidence).sum() / 100)
    print(f"\nTONG KET HAT: {len(that)} phep thu that, {int((that.outcome=='dat').sum())} dat, "
          f"{sai} truot (du bao {du_bao:.2f})")

    bao = dict(
        g0=dict(mt=g0_mt, ch=g0_ch, gh=g0_gh, ph=g0_ph),
        kish_med=kish_med,
        nt_sot=nt_sot, nt_gh=nt_gh,
        moi=B_moi.reset_index().to_dict(orient="records"),
        doi_chung=B_dc.reset_index().to_dict(orient="records"),
        loso=B_loso.reset_index().to_dict(orient="records"),
    )
    (OUT / "hat_so_bao_cao.json").write_text(json.dumps(bao, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
