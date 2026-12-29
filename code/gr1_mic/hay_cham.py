"""Cham 10 du doan chot truoc cua dot HAY theo dung PREREGISTRATION_HAY.md + kiem cong G0a."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_coremask_fewshot_20270228"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"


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
            ghep_sot=int(g.n_ghep_sot.sum()),
            phu_cell=float(c20.phu_mean.mean()) if len(c20) else np.nan,
            rong_cell=float(c20.rong_mean.mean()) if len(c20) else np.nan,
            n_cell=int(len(c20)), kish_med=float(g.kish.median()),
        ))
    return pd.DataFrame(rows)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 260)

    meta = json.loads((OUT / "hay_meta_run.json").read_text(encoding="utf-8"))
    haw_rep = json.loads((HAW / "haw_so_bao_cao.json").read_text(encoding="utf-8"))
    hax_rep = json.loads((HAX / "hax_so_bao_cao.json").read_text(encoding="utf-8"))
    p1 = pd.read_csv(OUT / "hay_p1_coremask.csv")
    p2 = pd.read_csv(OUT / "hay_p2_fewshot.csv")

    t1 = agg_p1(p1)
    # === CONG G0a: TAI LAP CHINH XAC HAW & HAX ===
    haw_150 = [r for r in haw_rep["p2_hom"] if r["arm"] == "ESM2_150M_t85" and r["weight_tag"] == "w_prog_ess"][0]
    hax_ec = [r for r in hax_rep["p2_species"] if r["species"] == "E_coli" and r["model"] == "ESM2_150M_t85" and r["scheme"] == "w_prog_ess"][0]
    hax_kp = [r for r in hax_rep["p2_species"] if r["species"] == "K_pneumoniae" and r["model"] == "ESM2_150M_t85" and r["scheme"] == "w_prog_ess"][0]

    def _r1(sp, arm):
        return t1[(t1.species == sp) & (t1.arm == arm)].iloc[0]

    sal_raw, sal_cm = _r1("Salmonella_10", "ESM2_150M_Raw"), _r1("Salmonella_10", "ESM2_150M_CoreMask")
    ec_raw, ec_cm = _r1("E_coli", "ESM2_150M_Raw"), _r1("E_coli", "ESM2_150M_CoreMask")
    kp_raw, kp_cm = _r1("K_pneumoniae", "ESM2_150M_Raw"), _r1("K_pneumoniae", "ESM2_150M_CoreMask")

    g0a = dict(
        sal_sot_diff=int(sal_raw.sot) - int(haw_150["sot"]),
        ec_sot_diff=int(ec_raw.sot) - int(hax_ec["sot"]),
        kp_sot_diff=int(kp_raw.sot) - int(hax_kp["sot"]),
    )
    print("=== CONG G0a (TAI LAP HAW & HAX) & G0b (DAO HAM) ===")
    print("  G0a:", g0a, "| G0b:", meta["g0b"])
    print("  EvoCoreMask counts:", {k: v["n_masked_150"] for k, v in meta["mask_report"].items()})

    print("\n=== 1. PHAN 1: EVOCOREMASK KHONG GIAM SAT (n_lab = 0, w_prog_ess) ===")
    print(t1[["species", "arm", "chac", "sot", "vme", "phu_cell", "rong_cell", "n_cell", "ll"]].to_string(
        index=False, float_format=lambda x: f"{x:.4f}"))

    print("\n=== 1B. E. COLI THEO TUNG THUOC: ESM2_150M_Raw vs ESM2_150M_CoreMask ===")
    ec_sub = p1[(p1.species == "E_coli") & (p1.arm.isin(["ESM2_150M_Raw", "ESM2_150M_CoreMask"]))].copy()
    ec_sub["chac"] = ec_sub.n_chac / ec_sub.n
    ec_sub["vme"] = ec_sub.n_sot / ec_sub.n_R
    for col_nm in ["chac", "phu_mean", "n_sot", "vme", "ll"]:
        piv = ec_sub.pivot(index="thuoc", columns="arm", values=col_nm)
        print(f"  -- {col_nm} --")
        print(piv[["ESM2_150M_Raw", "ESM2_150M_CoreMask"]].round(4).to_string())

    # === 2. PHAN 2: FEW-SHOT LEARNING CURVES (MEAN OVER 5 SEEDS & DRUGS) ===
    # Aggregate per (species, n_lab, method): pooled VME per (seed) then mean over seeds, and drug-mean LL/phu/rong/chac
    p2_agg = []
    for (sp, nl, meth), g in p2.groupby(["species", "n_lab", "method"], sort=False):
        # First aggregate across drugs within each seed, then average across 5 seeds
        sd_ll = g.groupby("seed").ll.mean()
        sd_phu = g.groupby("seed").phu.mean()
        sd_rong = g.groupby("seed").rong.mean()
        sd_chac = g.groupby("seed").chac.mean()
        sd_vme = g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False)
        sd_ea = g.groupby("seed").ea.mean()
        p2_agg.append(dict(
            species=sp, n_lab=int(nl), method=meth,
            ll=float(sd_ll.mean()), ea=float(sd_ea.mean()),
            chac=float(sd_chac.mean()), vme=float(sd_vme.mean()),
            phu=float(sd_phu.mean()), rong=float(sd_rong.mean()),
        ))
    T2 = pd.DataFrame(p2_agg)
    print("\n=== 2. PHAN 2: DUONG CONG THICH NGHI IT NHAN (TB 5 SPLITS, 300 TEST GENOMES) ===")
    for sp_nm in ["E_coli", "K_pneumoniae"]:
        print(f"\n--- {sp_nm} ---")
        print(T2[T2.species == sp_nm].sort_values(["n_lab", "method"]).to_string(
            index=False, float_format=lambda x: f"{x:.4f}"))

    # === CHAM 10 DU DOAN HAY1..HAY10 ===
    def _ec_d(ab, arm):
        return p1[(p1.species == "E_coli") & (p1.thuoc == ab) & (p1.arm == arm)].iloc[0]

    fox_cm = _ec_d("cefoxitin", "ESM2_150M_CoreMask")
    aug_cm = _ec_d("amoxicillin/clavulanic acid", "ESM2_150M_CoreMask")
    gen_cm = _ec_d("gentamicin", "ESM2_150M_CoreMask")
    fox_chac = float(fox_cm.n_chac / fox_cm.n)
    aug_chac = float(aug_cm.n_chac / aug_cm.n)
    gen_vme = float(gen_cm.n_sot / gen_cm.n_R)

    def _f2(sp, nl, meth):
        return T2[(T2.species == sp) & (T2.n_lab == nl) & (T2.method == meth)].iloc[0]

    ec_rec50 = _f2("E_coli", 50, "Recalib_Only")
    kp_rec50 = _f2("K_pneumoniae", 50, "Recalib_Only")
    kp_th50 = _f2("K_pneumoniae", 50, "Thresh_Shift")
    kp_rec100 = _f2("K_pneumoniae", 100, "Recalib_Only")
    kp_ft100 = _f2("K_pneumoniae", 100, "Transfer_FineTune")

    ec_ft20 = _f2("E_coli", 20, "Transfer_FineTune")
    ec_sc20 = _f2("E_coli", 20, "Scratch_ESM2_HomGraph")
    ec_lr20 = _f2("E_coli", 20, "Scratch_LinRaw")

    kp_ft20 = _f2("K_pneumoniae", 20, "Transfer_FineTune")
    kp_sc20 = _f2("K_pneumoniae", 20, "Scratch_ESM2_HomGraph")
    kp_lr20 = _f2("K_pneumoniae", 20, "Scratch_LinRaw")

    kp_ft200 = _f2("K_pneumoniae", 200, "Transfer_FineTune")
    kp_sc200 = _f2("K_pneumoniae", 200, "Scratch_ESM2_HomGraph")

    ec_sc50 = _f2("E_coli", 50, "Scratch_ESM2_HomGraph")
    ec_lr50 = _f2("E_coli", 50, "Scratch_LinRaw")
    kp_sc50 = _f2("K_pneumoniae", 50, "Scratch_ESM2_HomGraph")
    kp_lr50 = _f2("K_pneumoniae", 50, "Scratch_LinRaw")

    preds = [
        ("HAY1", 85,
         (meta["mask_report"]["Salmonella_10"]["n_masked_150"] == 0)
         and (int(sal_cm.sot) == 46) and (abs(float(sal_cm.chac) - float(sal_raw.chac)) < 1e-12)
         and (abs(float(sal_cm.phu_cell) - float(sal_raw.phu_cell)) < 1e-12),
         f"Sal10 masked={meta['mask_report']['Salmonella_10']['n_masked_150']}, sot={int(sal_cm.sot)}, chac={sal_cm.chac:.4f}, cov62={sal_cm.phu_cell:.4f}"),
        ("HAY2", 85,
         (fox_chac >= 0.60) and (float(fox_cm.phu_mean) >= 0.80)
         and (aug_chac >= 0.35) and (float(aug_cm.phu_mean) >= 0.70),
         f"E. coli CoreMask: FOX chac={fox_chac:.4f} cov={fox_cm.phu_mean:.4f}; AUG chac={aug_chac:.4f} cov={aug_cm.phu_mean:.4f}"),
        ("HAY3", 80,
         (ec_cm.phu_cell >= 0.85) and (ec_cm.chac >= 0.55)
         and (ec_cm.ll > ec_raw.ll) and (ec_cm.vme <= 0.08) and (gen_vme < 0.05),
         f"E. coli CoreMask overall: cov6={ec_cm.phu_cell:.4f} (raw {ec_raw.phu_cell:.4f}), chac={ec_cm.chac:.4f}, LL={ec_cm.ll:.4f} (raw {ec_raw.ll:.4f}), VME={ec_cm.vme:.4f}, GEN_VME={gen_vme:.4f}"),
        ("HAY4", 75,
         (ec_rec50.phu >= 0.88) and (kp_rec50.phu >= 0.88),
         f"Recalib_Only@50 cov: E. coli={ec_rec50.phu:.4f}, K. pneumo={kp_rec50.phu:.4f} (>=0.88)"),
        ("HAY5", 75,
         (kp_ft100.vme < kp_rec100.vme) and (kp_ft100.rong < kp_rec100.rong) and (kp_ft100.ll > kp_rec100.ll),
         f"K. pneumo@100 FT vs Recalib: VME {kp_ft100.vme:.4f} vs {kp_rec100.vme:.4f}, width {kp_ft100.rong:.3f} vs {kp_rec100.rong:.3f}, LL {kp_ft100.ll:.4f} vs {kp_rec100.ll:.4f}"),
        ("HAY6", 80,
         (ec_ft20.ll > ec_sc20.ll) and (ec_ft20.ll > ec_lr20.ll) and (ec_ft20.vme < ec_lr20.vme),
         f"E. coli@20 LL: FT={ec_ft20.ll:.4f} vs ScrESM2={ec_sc20.ll:.4f} & ScrLin={ec_lr20.ll:.4f}; VME FT={ec_ft20.vme:.4f} vs ScrLin={ec_lr20.vme:.4f}"),
        ("HAY7", 70,
         (kp_ft20.ll > kp_sc20.ll) and (kp_ft20.ll > kp_lr20.ll),
         f"K. pneumo@20 LL: FT={kp_ft20.ll:.4f} vs ScrESM2={kp_sc20.ll:.4f} & ScrLin={kp_lr20.ll:.4f}"),
        ("HAY8", 70,
         ((kp_ft200.ll - kp_sc200.ll) < (kp_ft20.ll - kp_sc20.ll))
         and (kp_ft200.vme <= 0.15) and (kp_ft200.phu >= 0.88),
         f"K. pneumo FT-Scr gap: @20={kp_ft20.ll-kp_sc20.ll:+.4f} -> @200={kp_ft200.ll-kp_sc200.ll:+.4f}; @200 VME={kp_ft200.vme:.4f}, cov={kp_ft200.phu:.4f}"),
        ("HAY9", 65,
         (kp_th50.ll > kp_rec50.ll) and (kp_th50.rong < kp_rec50.rong) and (kp_th50.phu >= 0.88),
         f"K. pneumo@50 Thresh vs Recalib: LL {kp_th50.ll:.4f} vs {kp_rec50.ll:.4f}, width {kp_th50.rong:.3f} vs {kp_rec50.rong:.3f}, cov={kp_th50.phu:.4f}"),
        ("HAY10", 70,
         (ec_sc50.ll > ec_lr50.ll) and (kp_sc50.ll > kp_lr50.ll),
         f"Scratch@50 ESM2 vs LinRaw LL: E. coli {ec_sc50.ll:.4f} vs {ec_lr50.ll:.4f}; K. pneumo {kp_sc50.ll:.4f} vs {kp_lr50.ll:.4f}"),
    ]

    print("\n=== CHAM 10 DU DOAN HAY ===")
    n_dat = 0
    lrows = []
    for pid, conf, ok, note in preds:
        st = "dat" if ok else "truot"
        n_dat += int(ok)
        print(f"  {pid:5s} (tin {conf}): {st.upper():5s} | {note}")
        lrows.append(dict(
            round="HAY", pred_id=pid, night=97, confidence=conf, outcome=st,
            prereg_file="results/mic_coremask_fewshot_20270228/PREREGISTRATION_HAY.md",
            outcome_source="results/mic_coremask_fewshot_20270228/cham_hay.txt",
            note=note,
        ))
    print(f"\nTONG KET HAY: {len(preds)} phep thu that, {n_dat} dat, {len(preds)-n_dat} truot (du bao truot 2.45)")

    pd.DataFrame(lrows).to_csv(OUT / "ledger_rows.csv", index=False)
    rep = dict(
        g0a=g0a, g0b=meta["g0b"], mask_report=meta["mask_report"],
        p1_summary=t1.to_dict(orient="records"),
        p2_curves=T2.to_dict(orient="records"),
        preds=[dict(pred_id=p, confidence=c, outcome=("dat" if o else "truot"), note=n) for p, c, o, n in preds],
    )
    (OUT / "hay_so_bao_cao.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
