"""Cham tam du doan cua dot HAS theo dung PREREGISTRATION_HAS.md va kiem ba cong G1-G3."""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_nhan_dung_con_lai_20270223"
KHONG_DOI_4 = ["amoxicillin/clavulanic acid", "chloramphenicol", "gentamicin", "nalidixic acid"]
DOI_2 = {"cefoxitin", "sulfisoxazole"}
VO_DUNG_TOI_DA = 0.50


def gop_quet(D, loc_vd=True):
    n_o = len(D.groupby(["thuoc", "cham"]))
    if loc_vd:
        xau = D[D.vd > VO_DUNG_TOI_DA].set_index(["thuoc", "cham"]).index.unique()
        G = D.set_index(["thuoc", "cham"]).drop(index=xau, errors="ignore").reset_index()
    else:
        xau = []
        G = D.copy()
    n = len(G.groupby(["thuoc", "cham"]))

    def gop(d, c, w):
        return float((d[c] * d[w]).sum() / d[w].sum())

    T = pd.DataFrame([dict(ts=ts, rong=gop(d, "rong", "n_te"), phu=gop(d, "phu", "n_te"),
                           vd=gop(d, "vd", "n_te"), chac=gop(d, "chac", "n_te"),
                           bo_sot=gop(d, "bo_sot", "n_khang"))
                      for ts, d in G.groupby("ts")]).set_index("ts")
    T["ti_so_rong"] = T.rong / T.rong.loc[0.0]
    b0, c0 = float(T.bo_sot.loc[0.0]), float(T.chac.loc[0.0])
    gia = {}
    for ts in [0.5, 1.0, 1.5, 2.0]:
        db = b0 - float(T.bo_sot.loc[ts])
        gia[ts] = float(abs((c0 - float(T.chac.loc[ts])) / db)) if abs(db) > 1e-6 else np.nan
    T["gia"] = [np.nan] + [gia[ts] for ts in [0.5, 1.0, 1.5, 2.0]]
    return T, gia, n_o, len(xau), n


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 240)

    # --- Cong G1, G2, G3 ---
    H_new = pd.read_csv(OUT / "has_had_theo_o.csv")
    H_old = pd.read_csv(ROOT / "results/mic_do_manh_trong_so_20270218/had_theo_o.csv")
    Q_new = pd.read_csv(OUT / "has_quet_theo_o.csv")
    Q_old = pd.read_csv(ROOT / "results/mic_quet_trong_so_20270217/quet_theo_o.csv")
    U_new = pd.read_csv(OUT / "has_hu_theo_o.csv")
    U_old = pd.read_csv(ROOT / "results/mic_theo_nhan_20270208/hu_theo_o.csv")

    def max_diff(a, b, keys, drugs):
        a1 = a[a.thuoc.isin(drugs)].sort_values(keys).reset_index(drop=True)
        b1 = b[b.thuoc.isin(drugs)].sort_values(keys).reset_index(drop=True)
        assert len(a1) == len(b1), f"len mismatch {len(a1)} vs {len(b1)}"
        cols = [c for c in b1.columns if c in a1.columns and c not in keys]
        mx = 0.0
        for c in cols:
            va = pd.to_numeric(a1[c], errors="coerce").values
            vb = pd.to_numeric(b1[c], errors="coerce").values
            if not np.array_equal(np.isnan(va), np.isnan(vb)):
                return float("inf")
            m = ~np.isnan(va)
            if m.any():
                mx = max(mx, float(np.abs(va[m] - vb[m]).max()))
        return mx

    g1 = max_diff(H_new, H_old, ["thuoc", "cham", "ts"], KHONG_DOI_4)
    g2 = max_diff(Q_new, Q_old, ["thuoc", "cham", "ts"], KHONG_DOI_4)
    u_khong_doi = sorted(set(U_old.thuoc) - DOI_2)
    g3 = max_diff(U_new, U_old, ["thuoc", "cham"], u_khong_doi)
    print("=== CONG G1-G3 ===")
    print(f"  G1 HAD (4 thuoc khong doi):  max_diff = {g1:.3e} -> {'QUA' if g1 <= 1e-9 else 'TRUOT'}")
    print(f"  G2 QUET (4 thuoc khong doi): max_diff = {g2:.3e} -> {'QUA' if g2 <= 1e-9 else 'TRUOT'}")
    print(f"  G3 HU (8 thuoc khong doi):   max_diff = {g3:.3e} -> {'QUA' if g3 <= 1e-9 else 'TRUOT'}")

    # --- 1. HAD ---
    T_had, gia_had, n_had_raw, n_had_bo, n_had = gop_quet(H_new, loc_vd=True)
    T_had.to_csv(OUT / "has_had_gop.csv")
    print(f"\n=== 1. HAD NHAN DUNG: {n_had_raw} o -> bo {n_had_bo} -> con {n_had} o ===")
    print(T_had.round(4).to_string())
    rv_h = [float(T_had.ti_so_rong.loc[t]) for t in [0.5, 1.0, 1.5, 2.0]]
    gv_h = [gia_had[t] for t in [0.5, 1.0, 1.5, 2.0]]
    rho_had = float(spearmanr(rv_h, gv_h).statistic)
    r_had = float(pearsonr(rv_h, gv_h).statistic)
    slope_had, inter_had = [float(x) for x in np.polyfit(rv_h, gv_h, 1)]
    print(f"  Spearman rho = {rho_had:.4f}, Pearson r = {r_had:.4f}, slope = {slope_had:.3f}, inter = {inter_had:.3f}")
    print(f"  bo_sot(0.5) - bo_sot(1.0) = {T_had.bo_sot.loc[0.5] - T_had.bo_sot.loc[1.0]:+.4f}")
    print(f"  gia(2.0) / gia(0.5)       = {gia_had[2.0] / gia_had[0.5]:.2f}x")

    # --- 2. QUET LOSO (Hinh 5B) ---
    T_q, gia_q, n_q_raw, n_q_bo, n_q = gop_quet(Q_new, loc_vd=True)
    T_q.to_csv(OUT / "has_quet_gop.csv")
    print(f"\n=== 2. QUET LOSO (HINH 5B) NHAN DUNG: {n_q_raw} o -> bo {n_q_bo} -> con {n_q} o ===")
    print(T_q.round(4).to_string())
    rv_q = [float(T_q.ti_so_rong.loc[t]) for t in [0.5, 1.0, 1.5, 2.0]]
    gv_q = [gia_q[t] for t in [0.5, 1.0, 1.5, 2.0]]
    rho_q = float(spearmanr(rv_q, gv_q).statistic)
    r_q = float(pearsonr(rv_q, gv_q).statistic)
    slope_q, inter_q = [float(x) for x in np.polyfit(rv_q, gv_q, 1)]
    print(f"  Spearman rho = {rho_q:.4f}, Pearson r = {r_q:.4f}, slope = {slope_q:.3f}, inter = {inter_q:.3f}")

    # --- 3. HU (Mondrian) ---
    def gop_u(c, w):
        gg = U_new[U_new[c].notna() & U_new[w].notna()]
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()

    TU = pd.DataFrame(index=pd.Index(sorted(U_new.thuoc.unique()), name="thuoc"))
    for n in ["A", "B", "C"]:
        TU[f"bo_sot_{n}"] = gop_u(f"bo_sot_{n}", "n_khang")
        TU[f"chac_{n}"] = gop_u(f"ti_chac_{n}", "n_te")
        TU[f"phu_{n}"] = gop_u(f"phu_{n}", "n_te")
        TU[f"vo_dung_{n}"] = gop_u(f"vo_dung_{n}", "n_te")
    TU["n_khang"] = U_new.groupby("thuoc").n_khang.sum()
    TU["suy_bien_B"] = U_new.groupby("thuoc").suy_bien_B.max()
    TU["suy_bien_C"] = U_new.groupby("thuoc").suy_bien_C.max()
    TU.to_csv(OUT / "has_hu_theo_thuoc.csv")
    print("\n=== 3. HU MONDRIAN NHAN DUNG (10 thuoc) ===")
    print(TU[["bo_sot_A", "bo_sot_B", "bo_sot_C", "chac_A", "chac_C", "phu_A", "phu_C",
              "n_khang", "suy_bien_B", "suy_bien_C"]].round(4).to_string())

    sul_u = U_new[U_new.thuoc == "sulfisoxazole"]
    n_sul_folds = len(sul_u)
    n_sul_zero_hc = int((sul_u.n_hc_khang == 0).sum())
    n_sul_lui = int((sul_u.lui_C_khang == 1).sum())
    print(f"\n  Sulfisoxazole HU: {n_sul_folds} folds, n_hc_khang==0: {n_sul_zero_hc}/{n_sul_folds}, "
          f"lui ve qA: {n_sul_lui}/{n_sul_folds}")

    # 6 drugs with bo_sot_A and bo_sot_C defined (n_khang >= 20, chac_A >= 0.50 & chac_C >= 0.50 -> note amox clav C has chac 0.4365!)
    # Check both ALL 6 drugs (no degeneracy drop) and filtered set!
    six_all = TU[TU.bo_sot_A.notna() & TU.bo_sot_C.notna() & (TU.n_khang >= 20)]
    diff_ac_all = (six_all.bo_sot_C - six_all.bo_sot_A).abs()
    six_filt = six_all[(six_all.chac_A >= 0.50) & (six_all.chac_C >= 0.50)]
    diff_ac_filt = (six_filt.bo_sot_C - six_filt.bo_sot_A).abs()
    print(f"  HU diff |C - A| tren CA 6 thuoc: max = {diff_ac_all.max():.3e} ({list(six_all.index)})")
    print(f"  HU diff |C - A| sau chan chac>=0.50 ({len(six_filt)} thuoc): max = {diff_ac_filt.max():.3e}")
    n_suy_b = int((TU.suy_bien_B > 0).sum())

    # --- Cham 8 du doan ---
    print("\n=== CHAM 8 DU DOAN HAS ===")
    res = []

    def add(pid, conf, ok, empty, note):
        out = "khong_phai_phep_thu" if empty else ("dat" if ok else "truot")
        res.append(dict(round="HAS", pred_id=pid, night=92, confidence=conf, outcome=out,
                        prereg_file="results/mic_nhan_dung_con_lai_20270223/PREREGISTRATION_HAS.md",
                        outcome_source="results/mic_nhan_dung_con_lai_20270223/cham_has.txt",
                        note=note))
        print(f"  {pid} (tin {conf}): {out.upper()} | {note}")

    had_empty = (n_had < 40) or (float(T_had.bo_sot.loc[0.0]) <= 0.02) or any(not np.isfinite(x) for x in gv_h)
    add("HAS1", 80, rho_had >= 0.999, had_empty,
        f"HAD nhan dung ({n_had} o): Spearman rho = {rho_had:.4f}")
    mono_had = all(gv_h[i] < gv_h[i + 1] for i in range(3))
    ratio_had = gia_had[2.0] / gia_had[0.5]
    add("HAS2", 75, mono_had and ratio_had >= 5.0, had_empty,
        f"gia {[round(x, 4) for x in gv_h]}, ti so 2.0/0.5 = {ratio_had:.2f}x")
    add("HAS3", 70, (gia_had[0.5] < gia_had[1.0]) and (T_had.ti_so_rong.loc[0.5] < T_had.ti_so_rong.loc[1.0]),
        had_empty,
        f"gia 0.5={gia_had[0.5]:.4f} vs 1.0={gia_had[1.0]:.4f}; rong 0.5={T_had.ti_so_rong.loc[0.5]:.4f} vs 1.0={T_had.ti_so_rong.loc[1.0]:.4f}")
    gap_had = float(T_had.bo_sot.loc[0.5] - T_had.bo_sot.loc[1.0])
    add("HAS4", 60, gap_had > 0.005, had_empty,
        f"bo_sot(0.5)={T_had.bo_sot.loc[0.5]:.4f} - bo_sot(1.0)={T_had.bo_sot.loc[1.0]:.4f} = {gap_had:+.4f} (vach >0.005)")
    add("HAS5", 65, gia_had[1.0] > 0.165, had_empty,
        f"gia(1.0) = {gia_had[1.0]:.4f} so voi vach >0.165 (cu 0.1592)")

    q_empty = (n_q < 15) or any(not np.isfinite(x) for x in gv_q)
    add("HAS6", 60, (rho_q >= 0.80) and (gia_q[0.5] < gia_q[1.0]), q_empty,
        f"QUET LOSO ({n_q} o): rho={rho_q:.4f}, gia 0.5={gia_q[0.5]:.4f} vs 1.0={gia_q[1.0]:.4f}")

    # Note: HAS7 checks all 6 qualifying drugs (under PREREGISTRATION_HAS: "6 thuoc du dieu kien", and emptiness ">= 5 thuoc" - note amox clav has chac_C=0.4365; check both!)
    hu7_empty = len(six_filt) < 5
    add("HAS7", 85, float(diff_ac_all.max()) <= 1e-12, hu7_empty,
        f"HU Mondrian C vs A: max|diff|={diff_ac_all.max():.1e} tren ca {len(six_all)} thuoc ({len(six_filt)} sau loc chac>=0.50)")
    hu8_empty = len(TU) < 8
    add("HAS8", 70, (n_suy_b == 9) and (n_sul_zero_hc == n_sul_folds) and (n_sul_folds == 8), hu8_empty,
        f"suy_bien_B={n_suy_b}/10, sulfisoxazole n_hc_khang==0: {n_sul_zero_hc}/{n_sul_folds}")

    L = pd.DataFrame(res)
    L.to_csv(OUT / "ledger_rows.csv", index=False)
    that = L[L.outcome.isin(["dat", "truot"])]
    sai = int((that.outcome == "truot").sum())
    du_bao = float((100 - that.confidence).sum() / 100)
    print(f"\nTONG KET HAS: {len(that)} phep thu that, {int((that.outcome=='dat').sum())} dat, "
          f"{sai} truot (du bao {du_bao:.2f})")

    bao = dict(
        g1=g1, g2=g2, g3=g3,
        had=dict(n_raw=n_had_raw, n_bo=n_had_bo, n=n_had, rho=rho_had, r=r_had,
                 slope=slope_had, inter=inter_had, gap_05_10=gap_had, ratio_20_05=ratio_had,
                 table=T_had.reset_index().to_dict(orient="records")),
        quet=dict(n_raw=n_q_raw, n_bo=n_q_bo, n=n_q, rho=rho_q, r=r_q,
                  slope=slope_q, inter=inter_q,
                  table=T_q.reset_index().to_dict(orient="records")),
        hu=dict(n_suy_b=n_suy_b, n_six_all=len(six_all), n_six_filt=len(six_filt),
                max_diff_all=float(diff_ac_all.max()),
                sul_folds=n_sul_folds, sul_zero_hc=n_sul_zero_hc, sul_lui=n_sul_lui,
                table=TU.reset_index().to_dict(orient="records")),
    )
    (OUT / "has_so_bao_cao.json").write_text(json.dumps(bao, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
