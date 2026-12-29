"""Cham 10 du doan chot truoc cua dot HAZ theo dung PREREGISTRATION_HAZ.md + kiem cong G0a."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"
HAY = ROOT / "results/mic_coremask_fewshot_20270228"
OUT = ROOT / "results/mic_unified_adaptive_20270301"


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
            n_cell=int(len(c20)),
        ))
    return pd.DataFrame(rows)


def agg_fewshot(df):
    rows = []
    for (sp, nl, meth), g in df.groupby(["species", "n_lab", "method"], sort=False):
        sd_ll = g.groupby("seed").ll.mean()
        sd_ea = g.groupby("seed").ea.mean()
        sd_ch = g.groupby("seed").chac.mean()
        sd_phu = g.groupby("seed").phu.mean()
        sd_rg = g.groupby("seed").rong.mean()
        sd_vme = g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False)
        rows.append(dict(
            species=sp, n_lab=int(nl), method=meth,
            ll=float(sd_ll.mean()), ea=float(sd_ea.mean()), chac=float(sd_ch.mean()),
            vme=float(sd_vme.mean()), phu=float(sd_phu.mean()), rong=float(sd_rg.mean()),
        ))
    return pd.DataFrame(rows)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 260)

    meta = json.loads((OUT / "haz_meta_run.json").read_text(encoding="utf-8"))
    haw_rep = json.loads((HAW / "haw_so_bao_cao.json").read_text(encoding="utf-8"))
    hax_rep = json.loads((HAX / "hax_so_bao_cao.json").read_text(encoding="utf-8"))
    p1 = pd.read_csv(OUT / "haz_p1_zeroshot.csv")
    p23 = pd.read_csv(OUT / "haz_p23_fewshot_active.csv")
    hay_p2 = pd.read_csv(HAY / "hay_p2_fewshot.csv")
    sel = pd.read_csv(OUT / "haz_adaptive_selected_lambda.csv")
    p4 = pd.read_csv(OUT / "haz_p4_cross_continent.csv")

    t1 = agg_p1(p1)
    haw_150 = [r for r in haw_rep["p2_hom"] if r["arm"] == "ESM2_150M_t85" and r["weight_tag"] == "w_prog_ess"][0]
    hax_ec = [r for r in hax_rep["p2_species"] if r["species"] == "E_coli" and r["model"] == "ESM2_150M_t85" and r["scheme"] == "w_prog_ess"][0]
    hax_kp = [r for r in hax_rep["p2_species"] if r["species"] == "K_pneumoniae" and r["model"] == "ESM2_150M_t85" and r["scheme"] == "w_prog_ess"][0]

    def _r1(sp, arm):
        return t1[(t1.species == sp) & (t1.arm == arm)].iloc[0]

    sal_raw, sal_sd = _r1("Salmonella_10", "ESM2_150M_Raw"), _r1("Salmonella_10", "ESM2_150M_SelfDecouple")
    ec_raw, ec_sd = _r1("E_coli", "ESM2_150M_Raw"), _r1("E_coli", "ESM2_150M_SelfDecouple")
    kp_raw, kp_sd = _r1("K_pneumoniae", "ESM2_150M_Raw"), _r1("K_pneumoniae", "ESM2_150M_SelfDecouple")

    g0a = dict(
        sal_sot_diff=int(sal_raw.sot) - int(haw_150["sot"]),
        ec_sot_diff=int(ec_raw.sot) - int(hax_ec["sot"]),
        kp_sot_diff=int(kp_raw.sot) - int(hax_kp["sot"]),
    )
    print("=== CONG G0a & G0b ===")
    print("  G0a:", g0a, "| G0b:", meta["g0b"])
    print("  SelfCoreDecouple:", meta["core_report"])

    print("\n=== 1. PHAN 1: ZERO-SHOT SelfCoreDecouple (n_lab = 0, w_prog_ess) ===")
    print(t1[["species", "arm", "chac", "sot", "vme", "phu_cell", "rong_cell", "ll"]].to_string(
        index=False, float_format=lambda x: f"{x:.4f}"))

    ec_fox_sd = p1[(p1.species == "E_coli") & (p1.thuoc == "cefoxitin") & (p1.arm == "ESM2_150M_SelfDecouple")].iloc[0]
    ec_aug_sd = p1[(p1.species == "E_coli") & (p1.thuoc == "amoxicillin/clavulanic acid") & (p1.arm == "ESM2_150M_SelfDecouple")].iloc[0]
    fox_sd_chac = float(ec_fox_sd.n_chac / ec_fox_sd.n)
    aug_sd_chac = float(ec_aug_sd.n_chac / ec_aug_sd.n)
    print(f"  E. coli SelfDecouple: FOX chac={fox_sd_chac:.4f} cov={ec_fox_sd.phu_mean:.4f} LL={ec_fox_sd.ll:.4f}; "
          f"AUG chac={aug_sd_chac:.4f} cov={ec_aug_sd.phu_mean:.4f} LL={ec_aug_sd.ll:.4f}")

    # Combine HAY baselines + HAZ new methods on the EXACT SAME 5 splits!
    comb = pd.concat([
        hay_p2[hay_p2.method.isin(["Transfer_FineTune", "Scratch_ESM2_HomGraph", "Scratch_LinRaw"])],
        p23,
    ], ignore_index=True)
    T23 = agg_fewshot(comb)
    print("\n=== 2 & 3. PHAN 2 & 3: FEW-SHOT + ADAPTIVE TRANSFER + ACTIVE SELECTION (TB 5 SPLITS) ===")
    for sp in ["E_coli", "K_pneumoniae"]:
        print(f"\n--- {sp} ---")
        print(T23[T23.species == sp].sort_values(["n_lab", "method"]).to_string(
            index=False, float_format=lambda x: f"{x:.4f}"))

    print("\n=== 2B. E. COLI AUG/FOX EA @ n_lab=100: Scratch_ESM2_Raw vs Scratch_ESM2_Decoupled ===")
    ec100 = comb[(comb.species == "E_coli") & (comb.n_lab == 100)].groupby(["thuoc", "method"]).ea.mean().unstack()
    print(ec100[["Scratch_ESM2_HomGraph", "Scratch_ESM2_Decoupled", "Scratch_LinRaw", "Transfer_FineTune", "AdaptiveTransfer"]].round(4).to_string())

    print("\n=== 2C. CUONG DO CHUYEN GIAO HIEU DUNG alpha0*lam0 CHON BOI INNER-CV (n_lab=50, 100) ===")
    sel50100 = sel[sel.n_lab.isin([50, 100])]
    print(sel50100.groupby(["species", "thuoc"])[["alpha0", "eff_lam"]].mean().round(3).to_string())

    # === 4. PHAN 4: CROSS-CONTINENT HOSPITAL DEPLOYMENT ===
    p4_dir_rows = []
    for (sp, dr, meth), g in p4.groupby(["species", "direction", "method"], sort=False):
        sd_ll = g.groupby("seed").ll.mean()
        sd_ea = g.groupby("seed").ea.mean()
        sd_ch = g.groupby("seed").chac.mean()
        sd_phu = g.groupby("seed").phu.mean()
        sd_rg = g.groupby("seed").rong.mean()
        sd_vme = g.groupby("seed").apply(lambda x: x.n_sot.sum() / x.n_R.sum(), include_groups=False)
        p4_dir_rows.append(dict(
            species=sp, direction=dr, method=meth,
            ll=float(sd_ll.mean()), ea=float(sd_ea.mean()), chac=float(sd_ch.mean()),
            vme=float(sd_vme.mean()), phu=float(sd_phu.mean()), rong=float(sd_rg.mean()),
        ))
    T4_dir = pd.DataFrame(p4_dir_rows)
    T4_all = T4_dir.groupby("method", sort=False).agg(
        ll=("ll", "mean"), ea=("ea", "mean"), chac=("chac", "mean"),
        vme=("vme", "mean"), phu=("phu", "mean"), min_phu=("phu", "min"), rong=("rong", "mean"),
    ).reset_index()

    print("\n=== 4. PHAN 4: CHUYEN GIAO XUYEN LUC DIA THUC TE (4 HUONG, TB 5 SEEDS) ===")
    print(T4_dir.sort_values(["species", "direction", "method"]).to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print("\n--- Trung binh 4 huong xuyen luc dia ---")
    print(T4_all.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    # === CHAM 10 DU DOAN HAZ1..HAZ10 ===
    def _f(sp, nl, meth):
        return T23[(T23.species == sp) & (T23.n_lab == nl) & (T23.method == meth)].iloc[0]

    aug_raw = float(ec100.loc["amoxicillin/clavulanic acid", "Scratch_ESM2_HomGraph"])
    aug_dec = float(ec100.loc["amoxicillin/clavulanic acid", "Scratch_ESM2_Decoupled"])
    fox_raw = float(ec100.loc["cefoxitin", "Scratch_ESM2_HomGraph"])
    fox_dec = float(ec100.loc["cefoxitin", "Scratch_ESM2_Decoupled"])

    ec_scd50, ec_lr50 = _f("E_coli", 50, "Scratch_ESM2_Decoupled"), _f("E_coli", 50, "Scratch_LinRaw")
    kp_scd50, kp_lr50 = _f("K_pneumoniae", 50, "Scratch_ESM2_Decoupled"), _f("K_pneumoniae", 50, "Scratch_LinRaw")

    ec_eff = float(sel50100[sel50100.species == "E_coli"].eff_lam.mean())
    kp_non_gen = sel50100[(sel50100.species == "K_pneumoniae") & (sel50100.thuoc != "gentamicin")].eff_lam.mean()
    kp_gen = sel50100[(sel50100.species == "K_pneumoniae") & (sel50100.thuoc == "gentamicin")].eff_lam.mean()

    kp_at_avg = float(np.mean([_f("K_pneumoniae", nb, "AdaptiveTransfer").ll for nb in (50, 100, 200)]))
    kp_ft_avg = float(np.mean([_f("K_pneumoniae", nb, "Transfer_FineTune").ll for nb in (50, 100, 200)]))
    kp_at100, kp_scd100 = _f("K_pneumoniae", 100, "AdaptiveTransfer"), _f("K_pneumoniae", 100, "Scratch_ESM2_Decoupled")
    kp_at200, kp_scd200 = _f("K_pneumoniae", 200, "AdaptiveTransfer"), _f("K_pneumoniae", 200, "Scratch_ESM2_Decoupled")

    ec_at20, ec_scd20, ec_lr20 = _f("E_coli", 20, "AdaptiveTransfer"), _f("E_coli", 20, "Scratch_ESM2_Decoupled"), _f("E_coli", 20, "Scratch_LinRaw")
    ec_at100, ec_scd100, ec_lr100 = _f("E_coli", 100, "AdaptiveTransfer"), _f("E_coli", 100, "Scratch_ESM2_Decoupled"), _f("E_coli", 100, "Scratch_LinRaw")

    ec_ac20, kp_ac20, kp_at20 = _f("E_coli", 20, "Active_Unweighted"), _f("K_pneumoniae", 20, "Active_Unweighted"), _f("K_pneumoniae", 20, "AdaptiveTransfer")
    ec_ac50_e, kp_ac50_e = _f("E_coli", 50, "Active_ProgESS"), _f("K_pneumoniae", 50, "Active_ProgESS")
    ec_at50, kp_at50 = _f("E_coli", 50, "AdaptiveTransfer"), _f("K_pneumoniae", 50, "AdaptiveTransfer")

    t4_zs = T4_all[T4_all.method == "ZeroShot_SelfDecouple"].iloc[0]
    t4_lr = T4_all[T4_all.method == "Scratch_LinRaw"].iloc[0]
    t4_un = T4_all[T4_all.method == "AdaptiveTransfer_Unw"].iloc[0]
    t4_es = T4_all[T4_all.method == "AdaptiveTransfer_ProgESS"].iloc[0]

    preds = [
        ("HAZ1", 90,
         (meta["core_report"]["Salmonella_10"]["sum_sal_edges_cut"] == 0)
         and (int(sal_sd.sot) == 46) and (abs(float(sal_sd.chac) - float(sal_raw.chac)) < 1e-12)
         and (abs(float(sal_sd.phu_cell) - float(sal_raw.phu_cell)) < 1e-12)
         and (fox_sd_chac >= 0.70) and (aug_sd_chac >= 0.45)
         and (ec_sd.ll > -1.70) and (ec_sd.phu_cell >= 0.77) and (ec_sd.vme <= 0.08),
         f"Sal10 cuts={meta['core_report']['Salmonella_10']['sum_sal_edges_cut']} sot={int(sal_sd.sot)}; E. coli SelfDec: FOX chac={fox_sd_chac:.4f}, AUG chac={aug_sd_chac:.4f}, LL={ec_sd.ll:.4f}, cov6={ec_sd.phu_cell:.4f}, VME={ec_sd.vme:.4f}"),
        ("HAZ2", 85,
         ((aug_dec - aug_raw) >= 0.20) and ((fox_dec - fox_raw) >= 0.15),
         f"E. coli@100 EA: AUG {aug_raw:.4f}->{aug_dec:.4f} ({aug_dec-aug_raw:+.4f}); FOX {fox_raw:.4f}->{fox_dec:.4f} ({fox_dec-fox_raw:+.4f})"),
        ("HAZ3", 75,
         (ec_scd50.ll > ec_lr50.ll) and (kp_scd50.ll > kp_lr50.ll),
         f"Scratch@50 Decoupled vs LinRaw LL: E. coli {ec_scd50.ll:.4f} vs {ec_lr50.ll:.4f}; K. pneumo {kp_scd50.ll:.4f} vs {kp_lr50.ll:.4f}"),
        ("HAZ4", 80,
         (ec_eff > float(kp_non_gen)) and (float(kp_gen) > float(kp_non_gen)),
         f"Mean eff_lam (n=50,100): E. coli={ec_eff:.3f}, K. pneumo GEN={kp_gen:.3f}, K. pneumo AUG/FOX/CIP={kp_non_gen:.3f}"),
        ("HAZ5", 75,
         (kp_at_avg > kp_ft_avg)
         and (kp_at100.ll >= kp_scd100.ll - 0.015) and (kp_at200.ll >= kp_scd200.ll - 0.015)
         and (kp_at100.vme <= 0.03) and (kp_at200.vme <= 0.03)
         and (kp_at100.phu >= 0.90) and (kp_at200.phu >= 0.90),
         f"K. pneumo LL avg(50,100,200) AT={kp_at_avg:.4f} vs FT={kp_ft_avg:.4f}; @100 AT={kp_at100.ll:.4f}/ScrD={kp_scd100.ll:.4f} (VME {kp_at100.vme:.4f}, cov {kp_at100.phu:.4f}); @200 AT={kp_at200.ll:.4f}/ScrD={kp_scd200.ll:.4f} (VME {kp_at200.vme:.4f}, cov {kp_at200.phu:.4f})"),
        ("HAZ6", 80,
         (ec_at20.ll > ec_scd20.ll) and (ec_at20.ll > ec_lr20.ll)
         and (ec_at20.ea > ec_scd20.ea) and (ec_at20.ea > ec_lr20.ea)
         and (ec_at100.ll > ec_scd100.ll) and (ec_at100.ll > ec_lr100.ll)
         and (ec_at100.ea > ec_scd100.ea) and (ec_at100.ea > ec_lr100.ea)
         and (ec_at100.ea >= 0.88) and (ec_at100.vme <= 0.05),
         f"E. coli AT vs ScrD/LinRaw: @20 LL {ec_at20.ll:.4f} vs {ec_scd20.ll:.4f}/{ec_lr20.ll:.4f}, EA {ec_at20.ea:.4f} vs {ec_scd20.ea:.4f}/{ec_lr20.ea:.4f}; @100 LL {ec_at100.ll:.4f} vs {ec_scd100.ll:.4f}/{ec_lr100.ll:.4f}, EA {ec_at100.ea:.4f}, VME {ec_at100.vme:.4f}"),
        ("HAZ7", 65,
         (ec_ac20.ll > ec_at20.ll) and (kp_ac20.ll > kp_at20.ll),
         f"Active vs Random @20 LL: E. coli {ec_ac20.ll:.4f} vs {ec_at20.ll:.4f}; K. pneumo {kp_ac20.ll:.4f} vs {kp_at20.ll:.4f}"),
        ("HAZ8", 65,
         (((ec_ac50_e.ll > ec_at50.ll) and (kp_ac50_e.ll >= kp_at50.ll - 0.05))
          or ((kp_ac50_e.ll > kp_at50.ll) and (ec_ac50_e.ll >= ec_at50.ll - 0.05)))
         and (ec_ac50_e.phu >= 0.88) and (kp_ac50_e.phu >= 0.88),
         f"Active@50 vs Rand LL: E. coli {ec_ac50_e.ll:.4f} vs {ec_at50.ll:.4f} (cov_ess {ec_ac50_e.phu:.4f}); K. pneumo {kp_ac50_e.ll:.4f} vs {kp_at50.ll:.4f} (cov_ess {kp_ac50_e.phu:.4f})"),
        ("HAZ9", 75,
         (t4_es.ll >= t4_zs.ll + 0.50) and (t4_es.ll > t4_lr.ll) and (t4_es.ea > t4_lr.ea) and (t4_es.vme <= 0.08),
         f"CrossCont 4-dir mean: AT_ESS LL={t4_es.ll:.4f} (ZS {t4_zs.ll:.4f}, Lin {t4_lr.ll:.4f}), EA={t4_es.ea:.4f} (Lin {t4_lr.ea:.4f}), VME={t4_es.vme:.4f}"),
        ("HAZ10", 65,
         (t4_es.min_phu >= t4_un.min_phu) and (t4_es.phu >= 0.88) and (t4_es.vme <= 0.08),
         f"CrossCont ProgESS vs Unw: min_cov {t4_es.min_phu:.4f} vs {t4_un.min_phu:.4f}, mean_cov {t4_es.phu:.4f} vs {t4_un.phu:.4f}, VME {t4_es.vme:.4f}"),
    ]

    print("\n=== CHAM 10 DU DOAN HAZ ===")
    n_dat = 0
    lrows = []
    for pid, conf, ok, note in preds:
        st = "dat" if ok else "truot"
        n_dat += int(ok)
        print(f"  {pid:5s} (tin {conf}): {st.upper():5s} | {note}")
        lrows.append(dict(
            round="HAZ", pred_id=pid, night=98, confidence=conf, outcome=st,
            prereg_file="results/mic_unified_adaptive_20270301/PREREGISTRATION_HAZ.md",
            outcome_source="results/mic_unified_adaptive_20270301/cham_haz.txt",
            note=note,
        ))
    print(f"\nTONG KET HAZ: {len(preds)} phep thu that, {n_dat} dat, {len(preds)-n_dat} truot (du bao truot 2.45)")

    pd.DataFrame(lrows).to_csv(OUT / "ledger_rows.csv", index=False)
    rep = dict(
        g0a=g0a, g0b=meta["g0b"], core_report=meta["core_report"],
        p1_summary=t1.to_dict(orient="records"),
        p23_summary=T23.to_dict(orient="records"),
        p4_dir=T4_dir.to_dict(orient="records"),
        p4_all=T4_all.to_dict(orient="records"),
        preds=[dict(pred_id=p, confidence=c, outcome=("dat" if o else "truot"), note=n) for p, c, o, n in preds],
    )
    (OUT / "haz_so_bao_cao.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
