"""Cham 8 du doan chot truoc cua dot HBB (UniMIC-ESM2) + bang tong hop cat bo toan he thong."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
HAW = ROOT / "results/mic_prog_scale_20270226"
HAY = ROOT / "results/mic_coremask_fewshot_20270228"
HAZ = ROOT / "results/mic_unified_adaptive_20270301"
HBA = ROOT / "results/mic_tauprior_panel_20270302"
OUT = ROOT / "results/mic_unimic_final_20270303"


def agg_p1(df):
    rows = []
    for (sp, arm), g in df.groupby(["species", "arm"], sort=False):
        nt, nr = int(g.n.sum()), int(g.n_R.sum())
        c20 = g[g.n_cx >= 20]
        dll = g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False)
        rows.append(dict(
            species=sp, arm=arm, n=nt, n_R=nr,
            ll=float(dll.mean()), ea=float(np.nanmean(g.ea)),
            chac=float(g.n_chac.sum() / nt), sot=int(g.n_sot.sum()), vme=float(g.n_sot.sum() / nr),
            phu_cell=float(c20.phu_mean.mean()) if len(c20) else np.nan,
            rong_cell=float(c20.rong_mean.mean()) if len(c20) else np.nan,
        ))
    return pd.DataFrame(rows)


def agg_fs(df):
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

    meta = json.loads((OUT / "hbb_meta_run.json").read_text(encoding="utf-8"))
    haw_rep = json.loads((HAW / "haw_so_bao_cao.json").read_text(encoding="utf-8"))
    hba_rep = json.loads((HBA / "hba_so_bao_cao.json").read_text(encoding="utf-8"))

    p1 = pd.read_csv(OUT / "hbb_p1_zeroshot.csv")
    p2_new = pd.read_csv(OUT / "hbb_p2_unimic_curves.csv")
    hay_p2 = pd.read_csv(HAY / "hay_p2_fewshot.csv")
    haz_p23 = pd.read_csv(HAZ / "haz_p23_fewshot_active.csv")
    hba_p23 = pd.read_csv(HBA / "hba_p23_fewshot_active.csv")

    t1 = agg_p1(p1)
    haw_150 = [r for r in haw_rep["p2_hom"] if r["arm"] == "ESM2_150M_t85" and r["weight_tag"] == "w_prog_ess"][0]
    sal_nt = t1[(t1.species == "Salmonella_10") & (t1.arm == "ZeroShot_SelfDecouple_NoTau")].iloc[0]
    sal_st = t1[(t1.species == "Salmonella_10") & (t1.arm == "UniMIC_ZeroShot_SelfTau")].iloc[0]
    g0a_sal_diff = int(sal_nt.sot) - int(haw_150["sot"])

    print("=== CONG G0a & G0b ===")
    print(f"  G0a sal_sot_diff={g0a_sal_diff}, hba_diff={meta['g0a_hba_diff']:.2e} | G0b={meta['g0b']}")

    print("\n=== 1. PHAN 1: ZERO-SHOT UniMIC (n_lab = 0, w_prog_ess) ===")
    print(t1[["species", "arm", "chac", "sot", "vme", "phu_cell", "rong_cell", "ll"]].to_string(
        index=False, float_format=lambda x: f"{x:.4f}"))

    # Combine complete few-shot curves across HAY + HAZ + HBA + HBB (IDENTICAL 5 splits!)
    haz_r = haz_p23[haz_p23.method.isin(["AdaptiveTransfer", "Scratch_ESM2_Decoupled"])].copy()
    haz_r["method"] = haz_r["method"].replace({
        "AdaptiveTransfer": "AdaptiveTransfer_NoTau",
        "Scratch_ESM2_Decoupled": "Scratch_ESM2_Decoupled_NoTau",
    })
    hba_r = hba_p23[hba_p23.method.isin(["AdaptiveTransfer_SalTau", "Scratch_ESM2_Decoupled_SelfTau"])].copy()
    hay_r = hay_p2[hay_p2.method.isin(["ZeroShot_CoreMask", "Scratch_LinRaw"])].copy()

    comb = pd.concat([hay_r, haz_r, hba_r, p2_new], ignore_index=True)
    T2 = agg_fs(comb)

    print("\n=== 2. PHAN 2: DUONG CONG DAY DU UniMIC (AdaptiveTransfer_SelfTau) vs CAC DOI CHUNG ===")
    for sp in ["E_coli", "K_pneumoniae"]:
        print(f"\n--- {sp} ---")
        print(T2[T2.species == sp].sort_values(["n_lab", "method"]).to_string(
            index=False, float_format=lambda x: f"{x:.4f}"))

    # === CHAM 8 DU DOAN HBB1..HBB8 ===
    def _f(sp, nl, m):
        return T2[(T2.species == sp) & (T2.n_lab == nl) & (T2.method == m)].iloc[0]

    hba_cc_self = [r for r in hba_rep["p1_all"] if r["method"] == "AdaptiveTransfer_SelfTau_ProgESS"][0]

    ec_zs0 = _f("E_coli", 0, "ZeroShot_CoreMask")
    kp_zs0 = _f("K_pneumoniae", 0, "ZeroShot_CoreMask")

    ec_u20, ec_nt20, ec_st20, ec_ss20 = _f("E_coli", 20, "AdaptiveTransfer_SelfTau"), _f("E_coli", 20, "AdaptiveTransfer_NoTau"), _f("E_coli", 20, "AdaptiveTransfer_SalTau"), _f("E_coli", 20, "Scratch_ESM2_Decoupled_SelfTau")
    ec_u50, ec_nt50, ec_st50 = _f("E_coli", 50, "AdaptiveTransfer_SelfTau"), _f("E_coli", 50, "AdaptiveTransfer_NoTau"), _f("E_coli", 50, "AdaptiveTransfer_SalTau")
    ec_u100, ec_nt100, ec_st100, ec_ss100 = _f("E_coli", 100, "AdaptiveTransfer_SelfTau"), _f("E_coli", 100, "AdaptiveTransfer_NoTau"), _f("E_coli", 100, "AdaptiveTransfer_SalTau"), _f("E_coli", 100, "Scratch_ESM2_Decoupled_SelfTau")
    ec_u200, ec_nt200, ec_lr200 = _f("E_coli", 200, "AdaptiveTransfer_SelfTau"), _f("E_coli", 200, "AdaptiveTransfer_NoTau"), _f("E_coli", 200, "Scratch_LinRaw")

    kp_u20, kp_nt20, kp_st20 = _f("K_pneumoniae", 20, "AdaptiveTransfer_SelfTau"), _f("K_pneumoniae", 20, "AdaptiveTransfer_NoTau"), _f("K_pneumoniae", 20, "AdaptiveTransfer_SalTau")
    kp_u50, kp_nt50, kp_st50 = _f("K_pneumoniae", 50, "AdaptiveTransfer_SelfTau"), _f("K_pneumoniae", 50, "AdaptiveTransfer_NoTau"), _f("K_pneumoniae", 50, "AdaptiveTransfer_SalTau")
    kp_u100, kp_nt100 = _f("K_pneumoniae", 100, "AdaptiveTransfer_SelfTau"), _f("K_pneumoniae", 100, "AdaptiveTransfer_NoTau")
    kp_u200, kp_nt200, kp_lr200 = _f("K_pneumoniae", 200, "AdaptiveTransfer_SelfTau"), _f("K_pneumoniae", 200, "AdaptiveTransfer_NoTau"), _f("K_pneumoniae", 200, "Scratch_LinRaw")

    ec_up50, ec_up100 = _f("E_coli", 50, "AdaptiveTransfer_SelfTau_ProgESS"), _f("E_coli", 100, "AdaptiveTransfer_SelfTau_ProgESS")
    kp_up50, kp_up100 = _f("K_pneumoniae", 50, "AdaptiveTransfer_SelfTau_ProgESS"), _f("K_pneumoniae", 100, "AdaptiveTransfer_SelfTau_ProgESS")

    preds = [
        ("HBB1", 85,
         (int(sal_st.sot) <= 47) and (sal_st.phu_cell >= 0.915) and (sal_st.chac >= 0.70) and (sal_st.ll >= -0.985),
         f"Sal10 UniMIC_ZeroShot: sot={int(sal_st.sot)}, cov62={sal_st.phu_cell:.4f}, chac={sal_st.chac:.4f}, LL={sal_st.ll:.4f}"),
        ("HBB2", 85,
         (ec_u20.ll > ec_nt20.ll) and (ec_u20.ll > ec_st20.ll) and (ec_u20.ll > ec_zs0.ll)
         and (ec_u50.ll > ec_nt50.ll) and (ec_u50.ll > ec_st50.ll),
         f"E. coli UniMIC LL vs NoTau/SalTau: @20 {ec_u20.ll:.4f} vs {ec_nt20.ll:.4f}/{ec_st20.ll:.4f} (ZS0 {ec_zs0.ll:.4f}); @50 {ec_u50.ll:.4f} vs {ec_nt50.ll:.4f}/{ec_st50.ll:.4f}"),
        ("HBB3", 85,
         (ec_u100.ea >= 0.885) and (ec_u100.ll > ec_nt100.ll) and (ec_u100.ll > ec_st100.ll)
         and (ec_u100.ll > ec_ss100.ll) and (ec_u100.vme <= 0.05) and (ec_u100.phu >= 0.91),
         f"E. coli@100 UniMIC: EA={ec_u100.ea:.4f} (SalTau {ec_st100.ea:.4f}), LL={ec_u100.ll:.4f} vs NoTau {ec_nt100.ll:.4f}/SalTau {ec_st100.ll:.4f}/ScrSelf {ec_ss100.ll:.4f}, VME={ec_u100.vme:.4f}, cov={ec_u100.phu:.4f}"),
        ("HBB4", 80,
         (kp_u20.ll > kp_nt20.ll) and (kp_u50.ll > kp_nt50.ll) and (kp_u100.ll > kp_nt100.ll)
         and (kp_u20.ll > kp_st20.ll) and (kp_u50.ll > kp_st50.ll)
         and (kp_u100.vme <= 0.025) and (kp_u100.phu >= 0.91) and (kp_u100.rong < 4.70),
         f"K. pneumo UniMIC LL: @20 {kp_u20.ll:.4f} (NT {kp_nt20.ll:.4f}/ST {kp_st20.ll:.4f}), @50 {kp_u50.ll:.4f} (NT {kp_nt50.ll:.4f}/ST {kp_st50.ll:.4f}), @100 {kp_u100.ll:.4f} (NT {kp_nt100.ll:.4f}, VME {kp_u100.vme:.4f}, cov {kp_u100.phu:.4f}, width {kp_u100.rong:.3f})"),
        ("HBB5", 80,
         (ec_u200.ll > ec_lr200.ll) and (ec_u200.ea > ec_lr200.ea)
         and (kp_u200.ll > kp_lr200.ll) and (kp_u200.ea > kp_lr200.ea)
         and (ec_u200.ll >= ec_nt200.ll - 0.01) and (kp_u200.ll >= kp_nt200.ll - 0.01)
         and (ec_u200.vme <= 0.04) and (kp_u200.vme <= 0.02)
         and (ec_u200.phu >= 0.89) and (kp_u200.phu >= 0.89),
         f"@200 UniMIC vs LinRaw/NoTau: EC LL {ec_u200.ll:.4f}/{ec_lr200.ll:.4f}/{ec_nt200.ll:.4f} EA {ec_u200.ea:.4f}/{ec_lr200.ea:.4f} VME {ec_u200.vme:.4f} cov {ec_u200.phu:.4f}; KP LL {kp_u200.ll:.4f}/{kp_lr200.ll:.4f}/{kp_nt200.ll:.4f} EA {kp_u200.ea:.4f}/{kp_lr200.ea:.4f} VME {kp_u200.vme:.4f} cov {kp_u200.phu:.4f}"),
        ("HBB6", 80,
         (ec_u20.ll > ec_ss20.ll) and (ec_u20.ea > ec_ss20.ea) and (ec_u20.vme < ec_ss20.vme),
         f"E. coli@20 UniMIC vs ScrSelf: LL {ec_u20.ll:.4f} vs {ec_ss20.ll:.4f}, EA {ec_u20.ea:.4f} vs {ec_ss20.ea:.4f}, VME {ec_u20.vme:.4f} vs {ec_ss20.vme:.4f}"),
        ("HBB7", 75,
         (ec_zs0.ll < ec_u20.ll < ec_u50.ll < ec_u100.ll)
         and (kp_zs0.ll < kp_u20.ll < kp_u50.ll < kp_u100.ll < kp_u200.ll),
         f"Monotonic LL: EC {ec_zs0.ll:.3f}->{ec_u20.ll:.3f}->{ec_u50.ll:.3f}->{ec_u100.ll:.3f}; KP {kp_zs0.ll:.3f}->{kp_u20.ll:.3f}->{kp_u50.ll:.3f}->{kp_u100.ll:.3f}->{kp_u200.ll:.3f}"),
        ("HBB8", 75,
         (sal_st.phu_cell >= 0.915) and (ec_up50.phu >= 0.90) and (ec_up100.phu >= 0.90)
         and (kp_up50.phu >= 0.90) and (kp_up100.phu >= 0.90) and (float(hba_cc_self["phu"]) >= 0.90),
         f"UniMIC+ProgESS cov across 6 regimes: Sal10={sal_st.phu_cell:.4f}, EC@50={ec_up50.phu:.4f}, EC@100={ec_up100.phu:.4f}, KP@50={kp_up50.phu:.4f}, KP@100={kp_up100.phu:.4f}, 4-Cont={hba_cc_self['phu']:.4f}"),
    ]

    print("\n=== CHAM 8 DU DOAN HBB ===")
    n_dat = 0
    lrows = []
    for pid, conf, ok, note in preds:
        st = "dat" if ok else "truot"
        n_dat += int(ok)
        print(f"  {pid:5s} (tin {conf}): {st.upper():5s} | {note}")
        lrows.append(dict(
            round="HBB", pred_id=pid, night=100, confidence=conf, outcome=st,
            prereg_file="results/mic_unimic_final_20270303/PREREGISTRATION_HBB.md",
            outcome_source="results/mic_unimic_final_20270303/cham_hbb.txt",
            note=note,
        ))
    print(f"\nTONG KET HBB: {len(preds)} phep thu that, {n_dat} dat, {len(preds)-n_dat} truot (du bao truot 1.55)")

    pd.DataFrame(lrows).to_csv(OUT / "ledger_rows.csv", index=False)
    rep = dict(
        g0a_sal_diff=g0a_sal_diff, g0a_hba_diff=meta["g0a_hba_diff"], g0b=meta["g0b"],
        p1_summary=t1.to_dict(orient="records"),
        p2_curves=T2.to_dict(orient="records"),
        preds=[dict(pred_id=p, confidence=c, outcome=("dat" if o else "truot"), note=n) for p, c, o, n in preds],
    )
    (OUT / "hbb_so_bao_cao.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
