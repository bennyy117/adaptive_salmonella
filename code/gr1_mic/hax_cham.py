"""Cham 10 du doan chot truoc cua dot HAX theo dung PREREGISTRATION_HAX.md + phan tang xuyen quoc gia/lab."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_cross_genus_20270227"


def agg_species(df):
    rows = []
    for (sp, mod, sch), g in df.groupby(["species", "model", "scheme"], sort=False):
        nt, nr = int(g.n.sum()), int(g.n_R.sum())
        c20 = g[g.n_cx >= 20]
        dll = g.groupby("thuoc").apply(lambda x: np.average(x.ll, weights=x.n), include_groups=False)
        rows.append(dict(
            species=sp, model=mod, scheme=sch,
            n=nt, n_R=nr, ll=float(dll.mean()), ea=float(np.nanmean(g.ea)),
            chac=float(g.n_chac.sum() / nt), sot=int(g.n_sot.sum()), vme=float(g.n_sot.sum() / nr),
            ghep_chac=float(g.n_ghep_chac.sum() / nt), ghep_sot=int(g.n_ghep_sot.sum()),
            ghep_vme=float(g.n_ghep_sot.sum() / nr),
            rule_chac=float(g.n_rule_chac.sum() / nt), rule_sot=int(g.n_rule_sot.sum()),
            phu_cell=float(c20.phu_mean.mean()) if len(c20) else np.nan,
            rong_cell=float(c20.rong_mean.mean()) if len(c20) else np.nan,
            n_cell=int(len(c20)), kish_med=float(g.kish.median()),
        ))
    return pd.DataFrame(rows)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 260)

    zs = pd.read_csv(OUT / "hax_p1_zeroshot_183.csv")
    bat = pd.read_csv(OUT / "hax_p2_batches.csv")
    gen = pd.read_csv(OUT / "hax_p2_genomes.csv", dtype={"genome_id": str})
    nb = json.loads((OUT / "hax_new_protein_neighbors.json").read_text(encoding="utf-8"))

    print("=== 1. PHAN 1: ZERO-SHOT XUYEN CHI TREN 183 PROTEIN MOI (1.281 CAP, 64 NHAN QUA) ===")
    print(zs[["arm", "n_pairs", "n_pos", "zs_new183_auc", "mean_drug_auc"]].to_string(
        index=False, float_format=lambda x: f"{x:.4f}"))

    t_sp = agg_species(bat)
    print("\n=== 2. PHAN 2: KIEM DINH NGOAI MU XUYEN CHI (E. COLI & K. PNEUMONIAE, 0% RETRAIN) ===")
    cols = ["species", "model", "scheme", "chac", "sot", "vme", "ghep_sot", "phu_cell", "rong_cell", "n_cell", "kish_med", "ll"]
    print(t_sp[cols].to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    print("\n=== 2B. CHI TIET THEO THUOC (w_prog_ess): ESM2_150M_t85 vs Lin179_Raw vs Kmer3 vs HAT_A vs Rule ===")
    sub_pe = bat[bat.scheme == "w_prog_ess"]
    for sp_tag in ["E_coli", "K_pneumoniae"]:
        print(f"\n--- {sp_tag} (bo sot / n_R | chac | phu) ---")
        s = sub_ab = sub_pe[sub_pe.species == sp_tag]
        piv_sot = s.pivot(index="thuoc", columns="model", values="n_sot")
        piv_sot["n_R"] = s[s.model == "ESM2_150M_t85"].set_index("thuoc")["n_R"]
        piv_sot["rule_sot"] = s[s.model == "ESM2_150M_t85"].set_index("thuoc")["n_rule_sot"]
        piv_sot["chac_150M"] = (s[s.model == "ESM2_150M_t85"].set_index("thuoc")["n_chac"]
                                / s[s.model == "ESM2_150M_t85"].set_index("thuoc")["n"]).round(3)
        piv_sot["chac_Lin"] = (s[s.model == "Lin179_Raw"].set_index("thuoc")["n_chac"]
                               / s[s.model == "Lin179_Raw"].set_index("thuoc")["n"]).round(3)
        piv_sot["phu_150M"] = s[s.model == "ESM2_150M_t85"].set_index("thuoc")["phu_mean"].round(3)
        print(piv_sot[["n_R", "rule_sot", "HAT_A", "Lin179_Raw", "ShufESM2_150M", "Kmer3_HomGraph",
                       "ESM2_150M_t85", "ESM2_150M_tnull", "chac_150M", "chac_Lin", "phu_150M"]].to_string())

    print("\n=== 3. PHAN TANG XUYEN QUOC GIA & CHUAN DO (ESM2_150M_t85, w_prog_ess) ===")
    g150 = gen[(gen.model == "ESM2_150M_t85") & (gen.scheme == "w_prog_ess")].copy()
    g150["is_us"] = np.where(g150.country == "USA", "USA", "Non-USA")
    strat_rows = []
    for sp_tag, grp_name, col in [
        ("E_coli", "US vs Non-US", "is_us"),
        ("E_coli", "Standard", "standard"),
        ("K_pneumoniae", "Country(top)", "country"),
        ("K_pneumoniae", "Method", "method"),
    ]:
        sub = g150[g150.species == sp_tag]
        for val, d in sub.groupby(col):
            if len(d) < 80:
                continue
            nr = int(d.khang.sum())
            sot = int(((d.chac == 1) & (d.khang == 1)).sum())
            cx = d[d.kind == 0]
            strat_rows.append(dict(
                species=sp_tag, axis=grp_name, group=val, n=len(d), n_R=nr,
                chac=float(d.chac.mean()), sot=sot, vme=(sot / nr if nr else np.nan),
                phu_obs=float(cx.phu.mean()) if len(cx) else np.nan,
            ))
    ST = pd.DataFrame(strat_rows)
    ST.to_csv(OUT / "hax_p3_stratified.csv", index=False)
    print(ST.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    print("\n=== 4. HANG XOM ESM-2 150M TRONG SALMONELLA CUA CAC PROTEIN MOI CHU CHOT ===")
    for item in nb:
        print(f"  {item['source_id']} ({item['ky_hieu'] or item['product'][:26]}, ec={item['n_ecoli']}, kp={item['n_kpneumo']}): {item['top_sal_neighbors_150m']}")

    # === CHAM 10 DU DOAN CHOT TRUOC HAX1..HAX10 ===
    zs_m = zs.set_index("arm")["zs_new183_auc"].to_dict()
    def _sp(sp_tag, mod, sch):
        return t_sp[(t_sp.species == sp_tag) & (t_sp.model == mod) & (t_sp.scheme == sch)].iloc[0]

    ec_150 = _sp("E_coli", "ESM2_150M_t85", "w_prog_ess")
    ec_lin = _sp("E_coli", "Lin179_Raw", "w_prog_ess")
    ec_sh = _sp("E_coli", "ShufESM2_150M", "w_prog_ess")
    ec_km = _sp("E_coli", "Kmer3_HomGraph", "w_prog_ess")
    ec_a = _sp("E_coli", "HAT_A", "w_prog_ess")

    kp_150 = _sp("K_pneumoniae", "ESM2_150M_t85", "w_prog_ess")
    kp_lin = _sp("K_pneumoniae", "Lin179_Raw", "w_prog_ess")
    kp_km = _sp("K_pneumoniae", "Kmer3_HomGraph", "w_prog_ess")
    kp_a = _sp("K_pneumoniae", "HAT_A", "w_prog_ess")

    # Per-drug helpers
    def _cell(sp_tag, ab, mod, sch):
        return bat[(bat.species == sp_tag) & (bat.thuoc == ab) & (bat.model == mod) & (bat.scheme == sch)].iloc[0]

    ec_gen_150 = _cell("E_coli", "gentamicin", "ESM2_150M_t85", "w_prog_ess")
    ec_gen_lin = _cell("E_coli", "gentamicin", "Lin179_Raw", "w_prog_ess")
    ec_fox_150 = _cell("E_coli", "cefoxitin", "ESM2_150M_t85", "w_prog_ess")
    ec_fox_lin = _cell("E_coli", "cefoxitin", "Lin179_Raw", "w_prog_ess")
    kp_gen_150 = _cell("K_pneumoniae", "gentamicin", "ESM2_150M_t85", "w_prog_ess")

    # Combined 10 coverage cells for ESM2_150M_t85 w_prog_ess vs w_unweighted
    b150_pe = bat[(bat.model == "ESM2_150M_t85") & (bat.scheme == "w_prog_ess")]
    b150_un = bat[(bat.model == "ESM2_150M_t85") & (bat.scheme == "w_unweighted")]
    cov10_pe = float(b150_pe[b150_pe.n_cx >= 20].phu_mean.mean())
    cov10_un = float(b150_un[b150_un.n_cx >= 20].phu_mean.mean())
    kish12_med = float(b150_pe.kish.median())

    # E. coli US vs Non-US VME
    ec_g = g150[g150.species == "E_coli"]
    us_d = ec_g[ec_g.is_us == "USA"]
    nus_d = ec_g[ec_g.is_us == "Non-USA"]
    vme_us = float(((us_d.chac == 1) & (us_d.khang == 1)).sum() / us_d.khang.sum())
    vme_nus = float(((nus_d.chac == 1) & (nus_d.khang == 1)).sum() / nus_d.khang.sum())

    chac_fox_150 = float(ec_fox_150.n_chac / ec_fox_150.n)
    chac_fox_lin = float(ec_fox_lin.n_chac / ec_fox_lin.n)
    vme_ec_gen = float(ec_gen_150.n_sot / ec_gen_150.n_R)
    vme_kp_gen = float(kp_gen_150.n_sot / kp_gen_150.n_R)

    tot_sot_150 = int(ec_150.sot + kp_150.sot)
    tot_sot_km = int(ec_km.sot + kp_km.sot)

    preds = [
        ("HAX1", 75,
         (zs_m["ESM2_35M_ResCrossAttn"] >= 0.75) and (zs_m["ESM2_35M_Mean_ChemBERTa"] >= 0.75)
         and ((zs_m["ESM2_35M_Mean_ChemBERTa"] - zs_m["ESM2_35M_ShufSeq_ChemBERTa"]) >= 0.10),
         f"ZS183: ResCA={zs_m['ESM2_35M_ResCrossAttn']:.4f}, Mean35M={zs_m['ESM2_35M_Mean_ChemBERTa']:.4f} vs Shuf={zs_m['ESM2_35M_ShufSeq_ChemBERTa']:.4f}"),
        ("HAX2", 75,
         ((int(ec_lin.sot) - int(ec_150.sot)) >= 100) and (int(ec_150.sot) < int(ec_sh.sot)),
         f"E. coli sot: 150M={int(ec_150.sot)} vs Lin179={int(ec_lin.sot)} (diff={int(ec_lin.sot-ec_150.sot)}) & Shuf={int(ec_sh.sot)}"),
        ("HAX3", 70,
         (int(ec_gen_150.n_sot) <= 0.5 * int(ec_gen_lin.n_sot)) and (vme_ec_gen < 0.15),
         f"E. coli GEN: 150M sot={int(ec_gen_150.n_sot)} (VME={vme_ec_gen:.4f}) vs Lin179={int(ec_gen_lin.n_sot)}"),
        ("HAX4", 70,
         (chac_fox_150 < 0.35) and ((chac_fox_lin - chac_fox_150) >= 0.25),
         f"E. coli FOX (blaEC effect): chac 150M={chac_fox_150:.4f} (<0.35) vs Lin179={chac_fox_lin:.4f} (drop={chac_fox_lin-chac_fox_150:.4f})"),
        ("HAX5", 70,
         (ec_150.phu_cell > kp_150.phu_cell) and (kp_150.phu_cell < 0.90),
         f"Cov (w_prog_ess): E. coli(6 cells)={ec_150.phu_cell:.4f} vs K. pneumo(4 cells)={kp_150.phu_cell:.4f} (<0.90)"),
        ("HAX6", 65,
         (cov10_pe > cov10_un) and (kish12_med >= 0.15),
         f"10 cross-genus cells cov: w_prog_ess={cov10_pe:.4f} vs w_unweighted={cov10_un:.4f}; Kish12_med={kish12_med:.4f}"),
        ("HAX7", 65,
         tot_sot_150 < tot_sot_km,
         f"Combined cross-genus sot: ESM2_150M={tot_sot_150} (ec={int(ec_150.sot)}, kp={int(kp_150.sot)}) vs Kmer3={tot_sot_km} (ec={int(ec_km.sot)}, kp={int(kp_km.sot)})"),
        ("HAX8", 70,
         (int(kp_150.sot) < int(kp_lin.sot)) and (vme_kp_gen < 0.25),
         f"K. pneumo: 150M sot={int(kp_150.sot)} vs Lin179={int(kp_lin.sot)}; GEN VME={vme_kp_gen:.4f} ({int(kp_gen_150.n_sot)}/{int(kp_gen_150.n_R)})"),
        ("HAX9", 70,
         abs(vme_nus - vme_us) <= 0.10,
         f"E. coli VME: Non-US={vme_nus:.4f} vs US={vme_us:.4f} (|diff|={abs(vme_nus-vme_us):.4f} <=0.10)"),
        ("HAX10", 70,
         (int(ec_150.ghep_sot) < int(ec_150.sot)) and (int(ec_150.ghep_sot) < int(ec_a.sot))
         and (int(kp_150.ghep_sot) < int(kp_150.sot)) and (int(kp_150.ghep_sot) < int(kp_a.sot)),
         f"+rule sot: E. coli {int(ec_150.ghep_sot)} (vs 150M={int(ec_150.sot)}, A={int(ec_a.sot)}); K. pneumo {int(kp_150.ghep_sot)} (vs 150M={int(kp_150.sot)}, A={int(kp_a.sot)})"),
    ]

    print("\n=== CHAM 10 DU DOAN HAX ===")
    n_dat = 0
    lrows = []
    for pid, conf, ok, note in preds:
        st = "dat" if ok else "truot"
        n_dat += int(ok)
        print(f"  {pid:5s} (tin {conf}): {st.upper():5s} | {note}")
        lrows.append(dict(
            round="HAX", pred_id=pid, night=96, confidence=conf, outcome=st,
            prereg_file="results/mic_cross_genus_20270227/PREREGISTRATION_HAX.md",
            outcome_source="results/mic_cross_genus_20270227/cham_hax.txt",
            note=note,
        ))
    print(f"\nTONG KET HAX: {len(preds)} phep thu that, {n_dat} dat, {len(preds)-n_dat} truot (du bao truot 3.00)")

    pd.DataFrame(lrows).to_csv(OUT / "ledger_rows.csv", index=False)
    rep = dict(
        p1_zs183=zs.to_dict(orient="records"),
        p2_species=t_sp.to_dict(orient="records"),
        p3_stratified=ST.to_dict(orient="records"),
        new_neighbors=nb,
        preds=[dict(pred_id=p, confidence=c, outcome=("dat" if o else "truot"), note=n) for p, c, o, n in preds],
    )
    (OUT / "hax_so_bao_cao.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
