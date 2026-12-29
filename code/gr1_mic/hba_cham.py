"""Cham 10 du doan chot truoc cua dot HBA theo dung PREREGISTRATION_HBA.md + kiem cong G0a/G0b."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
HAY = ROOT / "results/mic_coremask_fewshot_20270228"
HAZ = ROOT / "results/mic_unified_adaptive_20270301"
OUT = ROOT / "results/mic_tauprior_panel_20270302"


def agg_cross_cont(df):
    rows = []
    for (sp, dr, meth), g in df.groupby(["species", "direction", "method"], sort=False):
        rows.append(dict(
            species=sp, direction=dr, method=meth,
            ll=float(g.groupby("seed").ll.mean().mean()),
            ea=float(g.groupby("seed").ea.mean().mean()),
            chac=float(g.groupby("seed").chac.mean().mean()),
            vme=float(g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).mean()),
            phu=float(g.groupby("seed").phu.mean().mean()),
            rong=float(g.groupby("seed").rong.mean().mean()),
        ))
    T_dir = pd.DataFrame(rows)
    T_all = T_dir.groupby("method", sort=False).agg(
        ll=("ll", "mean"), ea=("ea", "mean"), chac=("chac", "mean"),
        vme=("vme", "mean"), phu=("phu", "mean"), min_phu=("phu", "min"), rong=("rong", "mean"),
    ).reset_index()
    return T_dir, T_all


def agg_fewshot(df):
    rows = []
    for (sp, nl, meth), g in df.groupby(["species", "n_lab", "method"], sort=False):
        rows.append(dict(
            species=sp, n_lab=int(nl), method=meth,
            ll=float(g.groupby("seed").ll.mean().mean()),
            ea=float(g.groupby("seed").ea.mean().mean()),
            chac=float(g.groupby("seed").chac.mean().mean()),
            vme=float(g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).mean()),
            phu=float(g.groupby("seed").phu.mean().mean()),
            rong=float(g.groupby("seed").rong.mean().mean()),
        ))
    return pd.DataFrame(rows)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 260)

    meta = json.loads((OUT / "hba_meta_run.json").read_text(encoding="utf-8"))
    p1_new = pd.read_csv(OUT / "hba_p1_cross_continent.csv")
    p23_new = pd.read_csv(OUT / "hba_p23_fewshot_active.csv")
    p4_nar = pd.read_csv(OUT / "hba_p4_causal_narrow.csv")

    haz_p4 = pd.read_csv(HAZ / "haz_p4_cross_continent.csv")
    haz_p23 = pd.read_csv(HAZ / "haz_p23_fewshot_active.csv")
    hay_p2 = pd.read_csv(HAY / "hay_p2_fewshot.csv")

    print("=== CONG G0a (TAI LAP HAZ) & G0b (DAO HAM) ===")
    print("  G0a:", meta["g0a"], "| G0b:", meta["g0b"])

    # --- PHAN 1: CROSS-CONTINENT ---
    haz_p4_ren = haz_p4.copy()
    haz_p4_ren["method"] = haz_p4_ren["method"].replace({
        "AdaptiveTransfer_Unw": "AdaptiveTransfer_NoTau_Unw",
        "AdaptiveTransfer_ProgESS": "AdaptiveTransfer_NoTau_ProgESS",
    })
    p1_comb = pd.concat([haz_p4_ren, p1_new], ignore_index=True)
    T1_dir, T1_all = agg_cross_cont(p1_comb)

    print("\n=== 1. PHAN 1: CHUYEN GIAO XUYEN LUC DIA (4 HUONG, TB 5 SEEDS) ===")
    show_m = ["ZeroShot_SelfDecouple", "Scratch_LinRaw",
              "AdaptiveTransfer_NoTau_ProgESS", "AdaptiveTransfer_SelfTau_ProgESS", "AdaptiveTransfer_SalTau_ProgESS",
              "AdaptiveTransfer_SalTau_Unw"]
    print(T1_dir[T1_dir.method.isin(show_m)].sort_values(["species", "direction", "method"]).to_string(
        index=False, float_format=lambda x: f"{x:.4f}"))
    print("\n--- Trung binh 4 huong xuyen luc dia ---")
    print(T1_all[T1_all.method.isin(show_m)].to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    eu_na_nal = p1_comb[(p1_comb.species == "E_coli") & (p1_comb.direction == "EU->NA") & (p1_comb.thuoc == "nalidixic acid")]
    nal_by_m = eu_na_nal.groupby("method")[["ll", "ea", "phu"]].mean()
    print("\n--- E. coli EU->NA nalidixic acid ---")
    print(nal_by_m.loc[[m for m in show_m if m in nal_by_m.index]].round(4).to_string())

    # --- PHAN 2 & 3: FEW-SHOT & ACTIVE ---
    haz_p23_ren = haz_p23.copy()
    haz_p23_ren["method"] = haz_p23_ren["method"].replace({
        "AdaptiveTransfer": "AdaptiveTransfer_NoTau",
        "Scratch_ESM2_Decoupled": "Scratch_ESM2_Decoupled_NoTau",
        "Active_Unweighted": "Active_NoTau_Unw",
        "Active_ProgESS": "Active_NoTau_ProgESS",
    })
    zs_hay = hay_p2[hay_p2.method == "ZeroShot_CoreMask"]
    p23_comb = pd.concat([zs_hay, haz_p23_ren, p23_new], ignore_index=True)
    T23 = agg_fewshot(p23_comb[p23_comb.n_lab.isin([0, 20, 50, 100])])

    print("\n=== 2 & 3. PHAN 2 & 3: FEW-SHOT (0, 20, 50, 100) + ACTIVE (20, 50) ===")
    for sp in ["E_coli", "K_pneumoniae"]:
        print(f"\n--- {sp} ---")
        print(T23[T23.species == sp].sort_values(["n_lab", "method"]).to_string(
            index=False, float_format=lambda x: f"{x:.4f}"))

    # --- PHAN 4: CAUSAL PANEL NARROWING ---
    p4_rows = []
    for meth, g in p4_nar.groupby("method", sort=False):
        p4_rows.append(dict(
            method=meth,
            ll=float(g.groupby("seed").ll.mean().mean()),
            ea=float(g.groupby("seed").ea.mean().mean()),
            chac=float(g.groupby("seed").chac.mean().mean()),
            vme=float(g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False).mean()),
            phu=float(g.groupby("seed").phu.mean().mean()),
            rong=float(g.groupby("seed").rong.mean().mean()),
        ))
    T4_nar = pd.DataFrame(p4_rows)
    print("\n=== 4. PHAN 4: CAT BO NHAN QUA THU HEP PANEL (NA VITEK-NARROW -> EU FULL, 6 THUOC E. COLI) ===")
    print(T4_nar.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print("\n--- Theo tung thuoc (LL) ---")
    print(p4_nar.groupby(["thuoc", "method"]).ll.mean().unstack()[
        ["NarrowCard_NoTau_ProgESS", "NarrowCard_SelfTau_ProgESS", "NarrowCard_SalTau_ProgESS"]].round(4).to_string())

    # === CHAM 10 DU DOAN HBA1..HBA10 ===
    def _d1(sp, dr, m):
        return T1_dir[(T1_dir.species == sp) & (T1_dir.direction == dr) & (T1_dir.method == m)].iloc[0]

    def _a1(m):
        return T1_all[T1_all.method == m].iloc[0]

    def _f2(sp, nl, m):
        return T23[(T23.species == sp) & (T23.n_lab == nl) & (T23.method == m)].iloc[0]

    def _a4(m):
        return T4_nar[T4_nar.method == m].iloc[0]

    nal_nt = float(nal_by_m.loc["AdaptiveTransfer_NoTau_ProgESS", "ll"])
    nal_st = float(nal_by_m.loc["AdaptiveTransfer_SalTau_ProgESS", "ll"])

    sea_nt = _d1("K_pneumoniae", "SEA->EUAm", "AdaptiveTransfer_NoTau_ProgESS")
    sea_st = _d1("K_pneumoniae", "SEA->EUAm", "AdaptiveTransfer_SalTau_ProgESS")
    sea_zs = _d1("K_pneumoniae", "SEA->EUAm", "ZeroShot_SelfDecouple")

    all_zs = _a1("ZeroShot_SelfDecouple")
    all_nt = _a1("AdaptiveTransfer_NoTau_ProgESS")
    all_sf = _a1("AdaptiveTransfer_SelfTau_ProgESS")
    all_st = _a1("AdaptiveTransfer_SalTau_ProgESS")

    ec_zs0 = _f2("E_coli", 0, "ZeroShot_CoreMask")
    ec_nt20, ec_st20 = _f2("E_coli", 20, "AdaptiveTransfer_NoTau"), _f2("E_coli", 20, "AdaptiveTransfer_SalTau")
    kp_nt20, kp_st20 = _f2("K_pneumoniae", 20, "AdaptiveTransfer_NoTau"), _f2("K_pneumoniae", 20, "AdaptiveTransfer_SalTau")

    ec_nt50, ec_st50 = _f2("E_coli", 50, "AdaptiveTransfer_NoTau"), _f2("E_coli", 50, "AdaptiveTransfer_SalTau")
    kp_nt50, kp_st50 = _f2("K_pneumoniae", 50, "AdaptiveTransfer_NoTau"), _f2("K_pneumoniae", 50, "AdaptiveTransfer_SalTau")
    ec_nt100, ec_st100 = _f2("E_coli", 100, "AdaptiveTransfer_NoTau"), _f2("E_coli", 100, "AdaptiveTransfer_SalTau")
    kp_nt100, kp_st100 = _f2("K_pneumoniae", 100, "AdaptiveTransfer_NoTau"), _f2("K_pneumoniae", 100, "AdaptiveTransfer_SalTau")

    ec_sc_nt20, ec_sc_sf20 = _f2("E_coli", 20, "Scratch_ESM2_Decoupled_NoTau"), _f2("E_coli", 20, "Scratch_ESM2_Decoupled_SelfTau")
    kp_sc_nt20, kp_sc_sf20 = _f2("K_pneumoniae", 20, "Scratch_ESM2_Decoupled_NoTau"), _f2("K_pneumoniae", 20, "Scratch_ESM2_Decoupled_SelfTau")
    ec_sc_nt50, ec_sc_sf50 = _f2("E_coli", 50, "Scratch_ESM2_Decoupled_NoTau"), _f2("E_coli", 50, "Scratch_ESM2_Decoupled_SelfTau")
    kp_sc_nt50, kp_sc_sf50 = _f2("K_pneumoniae", 50, "Scratch_ESM2_Decoupled_NoTau"), _f2("K_pneumoniae", 50, "Scratch_ESM2_Decoupled_SelfTau")

    ec_ac_nt20, ec_ac_st20 = _f2("E_coli", 20, "Active_NoTau_Unw"), _f2("E_coli", 20, "Active_SalTau_Unw")
    kp_ac_nt20, kp_ac_st20 = _f2("K_pneumoniae", 20, "Active_NoTau_Unw"), _f2("K_pneumoniae", 20, "Active_SalTau_Unw")
    ec_ac_st50, kp_ac_st50 = _f2("E_coli", 50, "Active_SalTau_ProgESS"), _f2("K_pneumoniae", 50, "Active_SalTau_ProgESS")

    n_nt, n_sf, n_st = _a4("NarrowCard_NoTau_ProgESS"), _a4("NarrowCard_SelfTau_ProgESS"), _a4("NarrowCard_SalTau_ProgESS")

    preds = [
        ("HBA1", 90,
         (nal_st >= nal_nt + 8.0) and (nal_st >= -3.0),
         f"E. coli EU->NA NAL LL: SalTau={nal_st:.4f} vs NoTau={nal_nt:.4f} ({nal_st-nal_nt:+.4f})"),
        ("HBA2", 85,
         (sea_st.ll >= sea_nt.ll + 0.80) and (sea_st.ll > sea_zs.ll) and (sea_st.ea > sea_nt.ea),
         f"K. pneumo SEA->EUAm: SalTau LL={sea_st.ll:.4f} vs NoTau={sea_nt.ll:.4f} & ZS={sea_zs.ll:.4f}; EA {sea_st.ea:.4f} vs {sea_nt.ea:.4f}"),
        ("HBA3", 80,
         (all_st.ll >= all_zs.ll + 0.50) and (all_st.ll > all_nt.ll) and (all_st.ea > all_nt.ea)
         and (all_st.phu >= 0.88) and (all_st.vme <= 0.08),
         f"4-dir CrossCont SalTau_ProgESS: LL={all_st.ll:.4f} (ZS {all_zs.ll:.4f}, NoTau {all_nt.ll:.4f}), EA={all_st.ea:.4f} (NoTau {all_nt.ea:.4f}), cov={all_st.phu:.4f}, VME={all_st.vme:.4f}"),
        ("HBA4", 75,
         (all_sf.ll >= all_nt.ll + 0.40) and (all_st.ll > all_sf.ll),
         f"4-dir CrossCont LL: NoTau={all_nt.ll:.4f} -> SelfTau={all_sf.ll:.4f} ({all_sf.ll-all_nt.ll:+.4f}) -> SalTau={all_st.ll:.4f}"),
        ("HBA5", 85,
         (ec_st20.ll >= ec_nt20.ll + 0.30) and (kp_st20.ll >= kp_nt20.ll + 0.40) and (ec_st20.ll > ec_zs0.ll),
         f"@20 LL SalTau vs NoTau: E. coli {ec_st20.ll:.4f} vs {ec_nt20.ll:.4f} (ZS0 {ec_zs0.ll:.4f}); K. pneumo {kp_st20.ll:.4f} vs {kp_nt20.ll:.4f}"),
        ("HBA6", 80,
         (ec_st50.ll > ec_nt50.ll) and (kp_st50.ll > kp_nt50.ll)
         and (ec_st100.ll >= ec_nt100.ll - 0.02) and (kp_st100.ll >= kp_nt100.ll - 0.02)
         and (ec_st100.ea >= 0.88) and (kp_st100.vme <= 0.03),
         f"@50 SalTau vs NoTau LL: E. coli {ec_st50.ll:.4f}/{ec_nt50.ll:.4f}, K. pneumo {kp_st50.ll:.4f}/{kp_nt50.ll:.4f}; @100 E. coli {ec_st100.ll:.4f}/{ec_nt100.ll:.4f} (EA {ec_st100.ea:.4f}), K. pneumo {kp_st100.ll:.4f}/{kp_nt100.ll:.4f} (VME {kp_st100.vme:.4f})"),
        ("HBA7", 75,
         (ec_sc_sf20.ll > ec_sc_nt20.ll) and (kp_sc_sf20.ll > kp_sc_nt20.ll)
         and (ec_sc_sf50.ll > ec_sc_nt50.ll) and (kp_sc_sf50.ll > kp_sc_nt50.ll),
         f"Scratch SelfTau vs NoTau LL: @20 EC {ec_sc_sf20.ll:.4f}/{ec_sc_nt20.ll:.4f}, KP {kp_sc_sf20.ll:.4f}/{kp_sc_nt20.ll:.4f}; @50 EC {ec_sc_sf50.ll:.4f}/{ec_sc_nt50.ll:.4f}, KP {kp_sc_sf50.ll:.4f}/{kp_sc_nt50.ll:.4f}"),
        ("HBA8", 80,
         (ec_ac_st20.ll >= ec_ac_nt20.ll + 0.50) and (kp_ac_st20.ll >= kp_ac_nt20.ll + 0.40),
         f"Active@20 LL SalTau vs NoTau: E. coli {ec_ac_st20.ll:.4f} vs {ec_ac_nt20.ll:.4f} ({ec_ac_st20.ll-ec_ac_nt20.ll:+.4f}); K. pneumo {kp_ac_st20.ll:.4f} vs {kp_ac_nt20.ll:.4f} ({kp_ac_st20.ll-kp_ac_nt20.ll:+.4f})"),
        ("HBA9", 60,
         (ec_ac_st50.ea > ec_st50.ea) and (kp_ac_st50.ea > kp_st50.ea)
         and ((ec_ac_st50.ll > ec_st50.ll) or (kp_ac_st50.ll > kp_st50.ll))
         and (ec_ac_st50.phu >= 0.88) and (kp_ac_st50.phu >= 0.88),
         f"Active_SalTau_ProgESS@50 vs Rand: EC EA {ec_ac_st50.ea:.4f}/{ec_st50.ea:.4f} LL {ec_ac_st50.ll:.4f}/{ec_st50.ll:.4f} cov {ec_ac_st50.phu:.4f}; KP EA {kp_ac_st50.ea:.4f}/{kp_st50.ea:.4f} LL {kp_ac_st50.ll:.4f}/{kp_st50.ll:.4f} cov {kp_ac_st50.phu:.4f}"),
        ("HBA10", 85,
         (n_st.ll >= n_nt.ll + 0.50) and (n_st.ea > n_nt.ea) and (n_sf.ll > n_nt.ll),
         f"Causal NarrowCard (6 EC drugs): NoTau LL={n_nt.ll:.4f} EA={n_nt.ea:.4f}; SelfTau LL={n_sf.ll:.4f} EA={n_sf.ea:.4f}; SalTau LL={n_st.ll:.4f} EA={n_st.ea:.4f}"),
    ]

    print("\n=== CHAM 10 DU DOAN HBA ===")
    n_dat = 0
    lrows = []
    for pid, conf, ok, note in preds:
        st = "dat" if ok else "truot"
        n_dat += int(ok)
        print(f"  {pid:5s} (tin {conf}): {st.upper():5s} | {note}")
        lrows.append(dict(
            round="HBA", pred_id=pid, night=99, confidence=conf, outcome=st,
            prereg_file="results/mic_tauprior_panel_20270302/PREREGISTRATION_HBA.md",
            outcome_source="results/mic_tauprior_panel_20270302/cham_hba.txt",
            note=note,
        ))
    print(f"\nTONG KET HBA: {len(preds)} phep thu that, {n_dat} dat, {len(preds)-n_dat} truot (du bao truot 2.05)")

    pd.DataFrame(lrows).to_csv(OUT / "ledger_rows.csv", index=False)
    rep = dict(
        g0a=meta["g0a"], g0b=meta["g0b"],
        p1_dir=T1_dir.to_dict(orient="records"),
        p1_all=T1_all.to_dict(orient="records"),
        p23_summary=T23.to_dict(orient="records"),
        p4_narrow=T4_nar.to_dict(orient="records"),
        preds=[dict(pred_id=p, confidence=c, outcome=("dat" if o else "truot"), note=n) for p, c, o, n in preds],
    )
    (OUT / "hba_so_bao_cao.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
