"""Cham 10 du doan chot truoc cua dot HAW theo dung PREREGISTRATION_HAW.md + kiem cong G0a/G0b."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_prog_scale_20270226"
HAT = ROOT / "results/mic_dac_trung_mo_rong_20270223"
HAV = ROOT / "results/mic_esm2_homgraph_20270225"


def agg_p1(df):
    rows = []
    for (mod, sch), g in df.groupby(["model", "scheme"], sort=False):
        nt, nr = int(g.n.sum()), int(g.n_R.sum())
        c20 = g[g.n_cx >= 20]
        ty = g[g.serovar == "Typhimurium"]
        ty20 = ty[ty.n_cx >= 20]
        nt_sub = g[g.serovar != "Typhimurium"]
        dll = g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False)
        rows.append(dict(
            model=mod, scheme=sch,
            ll=float(dll.mean()),
            chac=float(g.n_chac.sum() / nt),
            sot=int(g.n_sot.sum()),
            vme=float(g.n_sot.sum() / nr),
            ghep_sot=int(g.n_ghep_sot.sum()),
            non_typh_sot=int(nt_sub.n_sot.sum()),
            typh_chac=float(ty.n_chac.sum() / ty.n.sum()) if len(ty) else np.nan,
            typh_sot=int(ty.n_sot.sum()) if len(ty) else -1,
            typh_phu=float(ty20.phu_mean.mean()) if len(ty20) else np.nan,
            phu_cell=float(c20.phu_mean.mean()) if len(c20) else np.nan,
            rong_cell=float(c20.rong_mean.mean()) if len(c20) else np.nan,
            n_cell=int(len(c20)),
            kish_med=float(g.kish.median()),
            beta_med=float(g.beta.median()),
        ))
    return pd.DataFrame(rows)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 260)

    meta = json.loads((OUT / "haw_meta_run.json").read_text(encoding="utf-8"))
    hat_rep = json.loads((HAT / "hat_so_bao_cao.json").read_text(encoding="utf-8"))
    hav_rep = json.loads((HAV / "hav_so_bao_cao.json").read_text(encoding="utf-8"))

    p1_ext = pd.read_csv(OUT / "haw_p1_ext10.csv")
    p1_ctrl = pd.read_csv(OUT / "haw_p1_ctrl3.csv")
    p1_loso = pd.read_csv(OUT / "haw_p1_loso.csv")
    conj = pd.read_csv(OUT / "haw_p1b_conjunction.csv")
    p2_zs = pd.read_csv(OUT / "haw_p2_zeroshot_scale.csv")
    p2_hom = pd.read_csv(OUT / "haw_p2_hom_scale_ext10.csv")
    p2_dil = pd.read_csv(OUT / "haw_p2_hom_scale_dilution.csv")
    p3_lofo = pd.read_csv(OUT / "haw_p3_lofo.csv")
    p4_sd = pd.read_csv(OUT / "haw_p4_seed_audit.csv")

    t1_ext = agg_p1(p1_ext)
    t1_loso = agg_p1(p1_loso)
    t1_ctrl = agg_p1(p1_ctrl)

    # === CONG G0a: TAI LAP CHINH XAC HAT_A, HAT_B, HAV ESM2_HomGraph_w30 ===
    hat_m = {r["nhanh"]: r for r in hat_rep["moi"]}
    hav_p3 = {r["arm"]: r for r in hav_rep["p3_tab"]}
    r_A = t1_ext[(t1_ext.model == "HAT_A") & (t1_ext.scheme == "w_raw")].iloc[0]
    r_B = t1_ext[(t1_ext.model == "HAT_B") & (t1_ext.scheme == "w_raw")].iloc[0]
    r_H30 = t1_ext[(t1_ext.model == "ESM2_Hom179") & (t1_ext.scheme == "w30_ref")].iloc[0]
    g0a = dict(
        hat_A_sot_diff=int(r_A.sot) - int(hat_m["A"]["bo_sot"]),
        hat_A_phu_diff=abs(float(r_A.phu_cell) - float(hat_m["A"]["phu_cell"])),
        hat_B_sot_diff=int(r_B.sot) - int(hat_m["B"]["bo_sot"]),
        hat_B_phu_diff=abs(float(r_B.phu_cell) - float(hat_m["B"]["phu_cell"])),
        hav_H_sot_diff=int(r_H30.sot) - int(hav_p3["ESM2_HomGraph_w30"]["sot"]),
        hav_H_phu_diff=abs(float(r_H30.phu_cell) - float(hav_p3["ESM2_HomGraph_w30"]["phu_cell"])),
    )
    print("=== CONG G0a (TAI LAP HAT_A, HAT_B, HAV ESM2_HomGraph_w30) ===")
    print(" ", g0a)

    print("\n=== 1. PHAN 1: PROGNOSTIC-SCORE & ESS-FLOOR CONFORMAL (10 SEROVAR MOI, 14.683 OBS, 2.172 R) ===")
    cols1 = ["model", "scheme", "chac", "sot", "vme", "non_typh_sot", "typh_chac", "typh_phu",
             "phu_cell", "rong_cell", "kish_med", "beta_med", "ghep_sot"]
    print(t1_ext[cols1].to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    print("\n=== 1B. PHAN 1 COHORT LOSO (11.563 OBS, 868 R) ===")
    print(t1_loso[["model", "scheme", "chac", "sot", "vme", "phu_cell", "rong_cell", "kish_med", "ghep_sot"]].to_string(
        index=False, float_format=lambda x: f"{x:.4f}"))

    print("\n=== 1C. GHEP GIAO 100% KHONG DANH MUC (ESM2_Hom179 ∩ ESM2_ResCrossAttn) ===")
    conj_rows = []
    for wt, g in conj.groupby("weight_tag", sort=False):
        nt, nr = int(g.n.sum()), int(g.n_R.sum())
        conj_rows.append(dict(
            weight_tag=wt,
            hom_chac=g.hom_chac.sum() / nt, hom_sot=int(g.hom_sot.sum()),
            ca_chac=g.ca_chac.sum() / nt, ca_sot=int(g.ca_sot.sum()),
            conj_chac=g.conj_chac.sum() / nt, conj_sot=int(g.conj_sot.sum()),
            conj_vme=g.conj_sot.sum() / nr, conj_ghep_sot=int(g.conj_ghep_sot.sum()),
        ))
    t_conj = pd.DataFrame(conj_rows)
    print(t_conj.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    print("\n=== 2A. DINH LUAT TY LE ESM-2 ZERO-SHOT 48 PROTEIN MOI (ESM2_Mean_ChemBERTa) ===")
    print(p2_zs.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    print("\n=== 2B. DINH LUAT TY LE ESM-2 HOMOLOGY GRAPH 179 (10 SEROVAR MOI) ===")
    p2_agg_rows = []
    for (an, wt), g in p2_hom.groupby(["arm", "weight_tag"], sort=False):
        nt, nr = int(g.n.sum()), int(g.n_R.sum())
        c20 = g[g.n_cx >= 20]
        dll = g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False)
        p2_agg_rows.append(dict(
            arm=an, weight_tag=wt, tau_mean=float(g.tau_used.mean()), edges_mean=float(g.n_edges.mean()),
            ext_ll=float(dll.mean()), ext_ea=float(np.nanmean(g.ea)),
            chac=float(g.n_chac.sum() / nt), sot=int(g.n_sot.sum()), vme=float(g.n_sot.sum() / nr),
            phu_cell=float(c20.phu_mean.mean()), rong_cell=float(c20.rong_mean.mean()),
            kish_med=float(g.kish.median()), ghep_sot=int(g.n_ghep_sot.sum()),
        ))
    t2_hom = pd.DataFrame(p2_agg_rows)
    print(t2_hom.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    print("\n=== 2C. DON GENE (floR & sul2) THEO TY LE ESM-2 ===")
    print(p2_dil.pivot(index="arm", columns="gene", values="single_gene_eta").to_string(float_format=lambda x: f"{x:.4f}"))

    print("\n=== 3. LEAVE-ONE-FAMILY-OUT (LOFO: DELTA ETA TRUYEN SANG HO BI AN HOAN TOAN) ===")
    lpiv = p3_lofo.pivot(index="model", columns="case", values="delta_eta")
    lcnt = p3_lofo.groupby("model").transferred.sum()
    lpiv["n_passed(>1.0)"] = lcnt
    print(lpiv.to_string(float_format=lambda x: f"{x:.3f}"))

    print("\n=== 4. KIEM TOAN DA HAT GIONG ESM2_ResCrossAttn (SEEDS 42, 7, 123) ===")
    print(p4_sd[["seed", "zs_all48", "zs_homolog", "zs_novelfold", "all179_mean_drug_auc",
                 "cmy_aug_enrich", "cmy_cef_enrich"]].to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    # === CHAM 10 DU DOAN CHOT TRUOC HAW1..HAW10 ===
    def _p1(mod, sch):
        return t1_ext[(t1_ext.model == mod) & (t1_ext.scheme == sch)].iloc[0]

    h_pe = _p1("ESM2_Hom179", "w_prog_ess")
    h_un = _p1("ESM2_Hom179", "w_unweighted")
    a_raw = _p1("HAT_A", "w_raw")
    a_pe = _p1("HAT_A", "w_prog_ess")
    b_raw = _p1("HAT_B", "w_raw")
    b_re = _p1("HAT_B", "w_raw_ess")
    b_pe = _p1("HAT_B", "w_prog_ess")

    c_w30 = t_conj[t_conj.weight_tag == "w30"].iloc[0]
    h8_85 = t2_hom[(t2_hom.arm == "ESM2_8M_t85") & (t2_hom.weight_tag == "w30")].iloc[0]
    h150_85 = t2_hom[(t2_hom.arm == "ESM2_150M_t85") & (t2_hom.weight_tag == "w30")].iloc[0]
    sh150_85 = t2_hom[(t2_hom.arm == "ShufESM2_150M_t85") & (t2_hom.weight_tag == "w30")].iloc[0]
    h150_null = t2_hom[(t2_hom.arm == "ESM2_150M_tnull") & (t2_hom.weight_tag == "w30")].iloc[0]
    dil_p = p2_dil.pivot(index="arm", columns="gene", values="single_gene_eta")

    zs_map = p2_zs.set_index("arm")["zs_all48"].to_dict()
    lofo_35 = int(lcnt.loc["ESM2_35M_t85"])
    lofo_km = int(lcnt.loc["Kmer3_HomGraph"])
    lofo_sh = int(lcnt.loc["ShufESM2_35M"])

    min_zs_3s = float(p4_sd.zs_all48.min())
    min_aug_enr = float(p4_sd.cmy_aug_enrich.min())

    preds = [
        ("HAW1", 80,
         (h_pe.kish_med >= 0.15) and (h_pe.phu_cell >= 0.90) and (h_pe.chac >= 0.65) and (h_pe.sot <= 60),
         f"ESM2_Hom(w_prog_ess): Kish={h_pe.kish_med:.4f}, cov62={h_pe.phu_cell:.4f}, chac={h_pe.chac:.4f}, sot={int(h_pe.sot)} (<=60)"),
        ("HAW2", 75,
         (a_pe.typh_chac - a_raw.typh_chac >= 0.10) and (a_pe.typh_phu >= 0.90) and (a_pe.phu_cell >= 0.90),
         f"HAT_A Typh chac: {a_raw.typh_chac:.4f}->{a_pe.typh_chac:.4f} ({a_pe.typh_chac-a_raw.typh_chac:+.4f}), Typh cov={a_pe.typh_phu:.4f}, cov62={a_pe.phu_cell:.4f}"),
        ("HAW3", 80,
         (b_re.chac - b_raw.chac >= 0.15) and (b_pe.chac - b_raw.chac >= 0.15)
         and (b_re.kish_med >= 0.15) and (b_pe.kish_med >= 0.15)
         and (b_re.phu_cell >= 0.90) and (b_pe.phu_cell >= 0.90),
         f"HAT_B chac raw={b_raw.chac:.4f} -> raw_ess={b_re.chac:.4f} (Kish={b_re.kish_med:.3f}, cov={b_re.phu_cell:.4f}), prog_ess={b_pe.chac:.4f} (Kish={b_pe.kish_med:.3f}, cov={b_pe.phu_cell:.4f})"),
        ("HAW4", 65,
         (h_pe.typh_phu > h_un.typh_phu) and (h_pe.phu_cell >= 0.90),
         f"ESM2_Hom Typh cov: w_prog_ess={h_pe.typh_phu:.4f} vs w_unweighted={h_un.typh_phu:.4f}; cov62={h_pe.phu_cell:.4f}"),
        ("HAW5", 65,
         (int(c_w30.conj_sot) <= 45) and ((c_w30.hom_chac - c_w30.conj_chac) <= 0.08),
         f"Conjunction(w30): sot={int(c_w30.conj_sot)} (<=45 vs Hom=48), chac={c_w30.conj_chac:.4f} (drop={c_w30.hom_chac-c_w30.conj_chac:.4f})"),
        ("HAW6", 65,
         (h150_85.ext_ll > h8_85.ext_ll) and (int(h150_85.sot) <= 55) and ((int(sh150_85.sot) - int(h150_85.sot)) >= 80),
         f"150M LL={h150_85.ext_ll:.4f} vs 8M={h8_85.ext_ll:.4f}; sot 150M={int(h150_85.sot)} vs Shuf150M={int(sh150_85.sot)}"),
        ("HAW7", 70,
         (int(h150_null.sot) <= 55) and (h150_null.phu_cell >= 0.90)
         and (dil_p.loc["ESM2_150M_tnull", "floR"] > 3.0) and (dil_p.loc["ESM2_150M_tnull", "sul2"] > 2.5),
         f"150M tau_null={h150_null.tau_mean:.4f}: sot={int(h150_null.sot)}, cov62={h150_null.phu_cell:.4f}, floR={dil_p.loc['ESM2_150M_tnull','floR']:+.2f}, sul2={dil_p.loc['ESM2_150M_tnull','sul2']:+.2f}"),
        ("HAW8", 60,
         (zs_map["ESM2_150M_Real"] >= 0.88) and (zs_map["ESM2_150M_Real"] > zs_map["ESM2_8M_Real"])
         and ((zs_map["ESM2_150M_Real"] - zs_map["ESM2_150M_Shuf"]) >= 0.10),
         f"ZS48 150M={zs_map['ESM2_150M_Real']:.4f} vs 8M={zs_map['ESM2_8M_Real']:.4f} & Shuf150M={zs_map['ESM2_150M_Shuf']:.4f}"),
        ("HAW9", 75,
         (lofo_35 >= 3) and (lofo_35 > lofo_km) and (lofo_35 > lofo_sh),
         f"LOFO transferred (>+1.0): ESM2_35M={lofo_35}/5 vs Kmer3={lofo_km}/5 & ShufESM2={lofo_sh}/5"),
        ("HAW10", 55,
         (min_zs_3s >= 0.90) and (min_aug_enr < 2.0),
         f"3-seed ResCA: min ZS48={min_zs_3s:.4f} (>=0.90); cmy_aug enrich={p4_sd.cmy_aug_enrich.round(3).tolist()} (min={min_aug_enr:.3f}x)"),
    ]

    print("\n=== CHAM 10 DU DOAN HAW ===")
    n_dat = 0
    lrows = []
    for pid, conf, ok, note in preds:
        st = "dat" if ok else "truot"
        n_dat += int(ok)
        print(f"  {pid:5s} (tin {conf}): {st.upper():5s} | {note}")
        lrows.append(dict(
            round="HAW", pred_id=pid, night=95, confidence=conf, outcome=st,
            prereg_file="results/mic_prog_scale_20270226/PREREGISTRATION_HAW.md",
            outcome_source="results/mic_prog_scale_20270226/cham_haw.txt",
            note=note,
        ))
    print(f"\nTONG KET HAW: {len(preds)} phep thu that, {n_dat} dat, {len(preds)-n_dat} truot (du bao truot 3.10)")

    pd.DataFrame(lrows).to_csv(OUT / "ledger_rows.csv", index=False)
    rep = dict(
        g0a=g0a, g0b=meta["g0b_ess"],
        p1_ext=t1_ext.to_dict(orient="records"),
        p1_loso=t1_loso.to_dict(orient="records"),
        p1_ctrl=t1_ctrl.to_dict(orient="records"),
        p1b_conj=t_conj.to_dict(orient="records"),
        p2_zs=p2_zs.to_dict(orient="records"),
        p2_hom=t2_hom.to_dict(orient="records"),
        p2_dil=p2_dil.to_dict(orient="records"),
        p3_lofo=p3_lofo.to_dict(orient="records"),
        p4_seeds=p4_sd.to_dict(orient="records"),
        preds=[dict(pred_id=p, confidence=c, outcome=("dat" if o else "truot"), note=n) for p, c, o, n in preds],
    )
    (OUT / "haw_so_bao_cao.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
