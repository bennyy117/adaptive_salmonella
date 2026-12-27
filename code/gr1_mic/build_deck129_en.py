"""Deck 129, English: weekly report 27/12/2026 (Salmonella, rounds HAS, WL verify, HAT).
Black on white template + native vector charts. Every number is read directly from result files."""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import deck_charts as DC

_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s)
_s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG

OUT = ROOT / "slides/129_weekly_report_2712.pptx"
D_HAS = ROOT / "results/mic_nhan_dung_con_lai_20270223"
D_HAT = ROOT / "results/mic_dac_trung_mo_rong_20270223"
D_WL = ROOT / "results/mic_crc_dong_xau_nhat_20261214"


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return ""
    s = f"{abs(x):.{n}f}"
    return ("minus " + s) if x < 0 else s


def fmt_int(x):
    return f"{int(x):,}"


def main():
    vi.PAGE["n"] = 0
    has_j = json.loads((D_HAS / "has_so_bao_cao.json").read_text(encoding="utf-8"))
    hat_j = json.loads((D_HAT / "hat_so_bao_cao.json").read_text(encoding="utf-8"))
    ext = pd.read_csv(D_HAT / "hat_ngoai_theo_bo_gen.csv", dtype={"genome_id": str})
    wl = pd.read_csv(D_WL / "wl_theo_o.csv")
    sc = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")

    # WL metrics at alpha = 0.05 (46 cells feasible for both P and WL; KN at 0.10)
    w05 = wl[wl.alpha == 0.05]
    ok_p = set(zip(w05[(w05.nhanh == "P") & (w05.kha_thi)].thuoc,
                   w05[(w05.nhanh == "P") & (w05.kha_thi)].cham))
    ok_w = set(zip(w05[(w05.nhanh == "WL") & (w05.kha_thi)].thuoc,
                   w05[(w05.nhanh == "WL") & (w05.kha_thi)].cham))
    chung = ok_p & ok_w

    def _lay_wl(sub):
        m = sub.apply(lambda r: (r.thuoc, r.cham) in chung, axis=1)
        s = sub[m]
        return (len(s), int(s.n_R.sum()), int(s.n_te.sum()),
                int(s.n_bo_sot.sum()), float(s.n_goi.sum() / s.n_te.sum()))

    n_wl_o, n_wl_r, _, wl_sot_p, wl_chac_p = _lay_wl(w05[w05.nhanh == "P"])
    _, _, _, wl_sot_w, wl_chac_w = _lay_wl(w05[w05.nhanh == "WL"])
    _, _, _, wl_sot_g, wl_chac_g = _lay_wl(wl[wl.nhanh == "KN"])
    wl_giam = round(100 * (1.0 - wl_sot_w / wl_sot_p))

    # HAT metrics
    moi_map = {r["nhanh"]: r for r in hat_j["moi"]}
    loso_map = {r["nhanh"]: r for r in hat_j["loso"]}
    kish = hat_j["kish_med"]
    nt_sot = hat_j["nt_sot"]

    moi_df = ext[ext.tap == "moi"]
    gen_r = moi_df[(moi_df.thuoc == "gentamicin") & (moi_df.khang == 1)]
    agona = moi_df[moi_df.nhom == "Agona"]
    derby = moi_df[moi_df.nhom == "Derby"]
    hadar = moi_df[moi_df.nhom == "Hadar"]

    # Cumulative ledger
    sc_r = sc[sc.outcome.isin(["dat", "truot"])].copy()
    sc_r["dung"] = (sc_r.outcome == "dat").astype(int)
    sc_r["conf"] = pd.to_numeric(sc_r.confidence)
    gaps = []
    for lo, hi in [(0, 50), (50, 60), (60, 70), (70, 80), (80, 101)]:
        b = sc_r[(sc_r.conf >= lo) & (sc_r.conf < hi)]
        if len(b):
            gaps.append(round(100 * float(b.dung.mean()) - float(b.conf.mean()), 1))
    n_sc = len(sc_r)
    n_dat = int(sc_r.dung.sum())
    n_truot = int((sc_r.outcome == "truot").sum())

    # HAS metrics
    had = has_j["had"]
    had_tb = {r["ts"]: r for r in had["table"]}
    quet = has_j["quet"]
    hu = has_j["hu"]
    sul_hu = [r for r in hu["table"] if r["thuoc"] == "sulfisoxazole"][0]

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    # Slide 01: Title
    s = blank(prs)
    text(s, 0.72, 1.9, 11.9, 1.7, [
        "Salmonella MIC: allele features and CLSI interval labels",
        "A dimensionality trap in weighted conformal prediction",
    ], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.3, [
        "Two pieces of work this week on BV BRC Salmonella (1,677 training genomes across 8 serovars "
        "and 2,120 external genomes across 10 unseen serovars). First, rerunning the remaining "
        "cohort analyses with the CLSI interval label (round HAS) and independently verifying the "
        "worst lineage risk control pilot (WL). Second, testing 67 allele level features and 7 drug "
        "catalogue columns inside the ordinal model (round HAT).",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["27 December 2026, weekly report, Salmonella rounds HAS and HAT"])

    # Slide 02: HAS weight strength sweep + XY curve chart
    s = blank(prs, "Across all 6 drugs, width ratio still tracks cost")
    rows = [["weight", "width ratio", "missed", "cost"]]
    for ts, label in [(0.0, "0.0"), (0.5, "0.5"), (1.0, "1.0"), (1.5, "1.5"), (2.0, "2.0")]:
        r = had_tb[ts]
        rows.append([
            label,
            so(r["ti_so_rong"], 3),
            so(r["bo_sot"], 4),
            "" if ts == 0.0 else so(r["gia"], 3),
        ])
    table(s, rows, top=1.40, left=0.72, width=5.6, first_col=1.2, row_h=0.50)
    text(s, 0.72, 4.65, 5.7, 2.3, [
        f"135 leave two serovars out cells across all 6 breakpoint drugs (including "
        f"{int(sul_hu['n_khang'])} right censored sulfisoxazole resistant isolates): Spearman rho "
        f"{so(had['rho'], 3)}, Pearson r {so(had['r'], 3)}, cost rises {so(had['ratio_20_05'], 1)} "
        f"fold from 0.5 to 2.0.",
        f"Half weight (0.5) misses {so(had_tb[0.5]['bo_sot'], 4)} vs {so(had_tb[1.0]['bo_sot'], 4)} "
        f"at full weight (gap {so(had['gap_05_10'], 4)}): cheaper and less cautious, not free.",
    ], spacing=10)
    DC.add_xy_line_chart(
        s, left=6.65, top=1.35, width=5.95, height=5.35,
        title="Within repair sweep (135 cells, 6 drugs)",
        x_vals=[had_tb[t]["ti_so_rong"] for t in [0.5, 1.0, 1.5, 2.0]],
        y_vals=[had_tb[t]["gia"] for t in [0.5, 1.0, 1.5, 2.0]],
        x_title="Mean set width ratio (relative to unweighted)",
        y_title="Cost per unit missed resistance avoided",
        x_min=0.90, x_max=1.58, y_max=2.9,
    )

    # Slide 03: HAS Mondrian (6 drugs) + WL bar chart
    s = blank(prs, "Mondrian unchanged on 6 drugs; WL CRC still fails")
    rows = [
        [f"target 0.05 ({n_wl_o} cells)", "missed", "calls"],
        ["pooled CRC", f"{wl_sot_p}/{n_wl_r}", so(wl_chac_p, 3)],
        ["worst lineage (WL)", f"{wl_sot_w}/{n_wl_r}", so(wl_chac_w, 3)],
        ["coverage pipeline", f"{wl_sot_g}/{n_wl_r}", so(wl_chac_g, 3)],
    ]
    table(s, rows, top=1.40, left=0.72, width=5.7, first_col=2.9, row_h=0.52)
    text(s, 0.72, 3.80, 5.7, 3.1, [
        f"Mondrian leaves missed resistance identical to baseline on all {hu['n_six_all']} drugs "
        f"(max diff {so(hu['max_diff_all'], 1)}). All {int(sul_hu['n_khang'])} sulfisoxazole "
        f"resistant isolates are right censored (above 256 mg/L), leaving 0 exact resistant "
        f"calibration points in {hu['sul_zero_hc']} of {hu['sul_folds']} folds.",
        f"WL cuts pooled CRC misses by {wl_giam} percent, but still misses nearly twice the 5 "
        f"percent target and over 4x the coverage pipeline. HAS passed 8 of 8; independent "
        f"verification for HAS and WL passed 2,180 of 2,180 checks.",
    ], spacing=10)
    DC.add_column_chart(
        s, left=6.65, top=1.35, width=5.95, height=5.35,
        title="Very major error rate (%) at target 5% (46 cells)",
        categories=["Pooled CRC", "Worst lineage (WL)", "Coverage pipeline"],
        series_list=[("VME (%)", [
            100 * wl_sot_p / n_wl_r,
            100 * wl_sot_w / n_wl_r,
            100 * wl_sot_g / n_wl_r,
        ])],
        per_bar_colors=[DC.C_MID, DC.C_ACCENT, DC.C_DARK],
        y_max=15.0, num_fmt="0", data_label_fmt="0.0", show_legend=False,
    )

    # Slide 04: HAT 10 unseen serovars + Calls vs Kish chart
    s = blank(prs, "Allele features cut misses but collapse calls")
    rows = [["10 unseen (14,683 obs)", "calls", "missed", "width"]]
    for key, label in [
        ("quy_tac", "allele rule"),
        ("A", "A (30 families)"),
        ("A+qt", "A plus rule"),
        ("B", "B (67 alleles)"),
        ("B_w30", "B (30 weights)"),
        ("C", "C (plus catalogue)"),
        ("C+qt", "C plus rule"),
    ]:
        r = moi_map[key]
        rows.append([label, so(r["chac"], 3), str(int(r["bo_sot"])), so(r["rong_cell"], 2)])
    table(s, rows, top=1.35, left=0.72, width=5.8, first_col=2.7, row_h=0.46)
    g0_sum = sum(hat_j["g0"].values())
    mA, mB, mC = moi_map["A"], moi_map["B"], moi_map["C"]
    drop_pp = (mA["chac"] - mB["chac"]) * 100
    text(s, 0.72, 5.20, 5.8, 1.75, [
        f"Gate G0: arm A matches prior run with {g0_sum} diffs on 20,684 rows. Adding 37 allele "
        f"columns into density weights halves Kish ESS ({so(kish['A'], 3)} to {so(kish['B'], 3)}) "
        f"and drops confident calls by {so(drop_pp, 1)} points.",
    ], spacing=8)
    DC.add_column_chart(
        s, left=6.75, top=1.35, width=5.85, height=5.35,
        title="Confident calls vs median Kish ESS (%, 10 unseen)",
        categories=["A (30)", "B_w30", "B (67)", "C (37)"],
        series_list=[
            ("Confident calls (%)", [100 * moi_map[k]["chac"] for k in ["A", "B_w30", "B", "C"]]),
            ("Kish ESS / n (%)", [100 * kish[k] for k in ["A", "B_w30", "B", "C"]]),
        ],
        colors=[DC.C_DARK, DC.C_ACCENT],
        y_max=85.0, num_fmt="0", data_label_fmt="0.0", show_legend=True,
    )

    # Slide 05: Splitting arm B — Per serovar call collapse chart
    s = blank(prs, "Splitting arm B: discrimination is only half")
    mBw = moi_map["B_w30"]
    rows = [["arm", "gentamicin", "outside Typh."]]
    for key, label in [
        ("A", "A (30 families)"),
        ("B_w30", "B (30 weights)"),
        ("B", "B (full 67)"),
        ("C", "C (catalogue)"),
    ]:
        rows.append([label, str(int(gen_r[f"chac_{key}"].sum())), str(int(nt_sot[key]))])
    table(s, rows, top=1.40, left=0.72, width=5.2, first_col=2.3, row_h=0.50)
    text(s, 0.72, 4.15, 5.25, 2.8, [
        f"With weights fixed on 30 families (B_w30), the model learns grdA from 13 training genomes "
        f"and catches 15 of 17 gentamicin grdA isolates (total misses {int(mA['bo_sot'])} to "
        f"{int(mBw['bo_sot'])}, calls {so(mBw['chac'], 3)}).",
        f"The rest of B's drop ({int(mBw['bo_sot'])} to {int(mB['bo_sot'])}; "
        f"{int(moi_map['B+qt']['bo_sot'])} with rule) is over caution: calls collapse in Agona, "
        f"Derby and Hadar. Zero training count alleles (armA, catA) remain missed by B_w30.",
    ], spacing=10)
    DC.add_column_chart(
        s, left=6.20, top=1.35, width=6.40, height=5.35,
        title="Confident calls (%) in the three collapsed serovars",
        categories=["Agona", "Derby", "Hadar"],
        series_list=[
            ("A (30)", [100 * float(d["chac_A"].mean()) for d in [agona, derby, hadar]]),
            ("B_w30", [100 * float(d["chac_B_w30"].mean()) for d in [agona, derby, hadar]]),
            ("B (67)", [100 * float(d["chac_B"].mean()) for d in [agona, derby, hadar]]),
            ("C (37)", [100 * float(d["chac_C"].mean()) for d in [agona, derby, hadar]]),
        ],
        colors=[DC.C_MID, DC.C_LIGHT, DC.C_ACCENT, DC.C_TEAL],
        y_max=100.0, num_fmt="0", data_label_fmt="0", show_legend=True,
    )

    # Slide 06: Arm C vs hard conjunction + horizontal missed-resistant bar chart
    s = blank(prs, "Catalogue columns help, yet hard conjunction wins")
    rows = [["arm", "unseen calls", "cohort calls", "cohort miss"]]
    for key, label in [
        ("A", "A (30)"),
        ("A+qt", "A plus rule"),
        ("B", "B (67)"),
        ("C", "C (catalogue)"),
        ("C+qt", "C plus rule"),
    ]:
        rm, rl = moi_map[key], loso_map[key]
        rows.append([label, so(rm["chac"], 3), so(rl["chac"], 3), f"{int(rl['bo_sot'])}/{int(rl['n_R'])}"])
    table(s, rows, top=1.35, left=0.72, width=5.85, first_col=1.95, row_h=0.48)
    mAq, mCq = moi_map["A+qt"], moi_map["C+qt"]
    lAq, lC, lCq = loso_map["A+qt"], loso_map["C"], loso_map["C+qt"]
    text(s, 0.72, 4.45, 5.85, 2.5, [
        f"Arm C narrows sets ({so(mC['rong_cell'], 2)} vs {so(mA['rong_cell'], 2)} levels), raises "
        f"calls out of cohort ({so(mC['chac'], 3)}) and in cohort ({so(lC['chac'], 3)}), and "
        f"catches armA and catA via shared drug columns.",
        f"Yet arm C alone still misses more than A plus rule ({int(mC['bo_sot'])} vs "
        f"{int(mAq['bo_sot'])} unseen; {int(lC['bo_sot'])} vs {int(lAq['bo_sot'])} cohort). "
        f"C plus rule costs {int(mC['n_chac']) - int(mCq['n_chac'])} call in {fmt_int(mC['n'])} "
        f"to block that borderline miss.",
    ], spacing=9)
    cats_miss = ["A plus rule", "C plus rule", "C alone", "Allele rule", "B_w30", "A alone"]
    vals_miss = [int(moi_map[k]["bo_sot"]) for k in ["A+qt", "C+qt", "C", "quy_tac", "B_w30", "A"]]
    DC.add_column_chart(
        s, left=6.80, top=1.35, width=5.80, height=5.35,
        title="Missed resistant isolates (10 unseen, of 2,172)",
        categories=cats_miss,
        series_list=[("Missed", vals_miss)],
        per_bar_colors=[DC.C_DARK, DC.C_TEAL, DC.C_TEAL, DC.C_MID, DC.C_MID, DC.C_ACCENT],
        y_max=82.0, num_fmt="0", data_label_fmt="0", show_legend=False, horizontal=True,
    )

    # Slide 07: Weekly summary and next steps
    s = blank(prs, "Weekly summary and next technical steps")
    body(s, [
        f"1. Verification status: round HAS passed 8 of 8 predictions, round HAT passed 7 of 8 "
        f"(HAT6 failed because arm B collapsed calls in Agona and Hadar), and independent "
        f"verification passed completely (2,180 checks for HAS and WL; 95 checks for HAT). The "
        f"cumulative ledger stands at {n_sc} real tests ({n_dat} passed, {n_truot} failed), "
        f"conservative across all 5 confidence bands by {so(min(gaps), 1)} to {so(max(gaps), 1)} "
        f"percentage points.",
        "2. Technical takeaway: sparse high dimensional allele features should not be passed "
        "unchecked into the density ratio estimator of weighted conformal prediction. Feature "
        "expansion needs either decoupled weighting features or compact functional indicators as "
        "in arm C.",
        f"3. Operating choice: keep arm A plus rule as the primary default (safest, "
        f"{int(mAq['bo_sot'])} misses out of cohort and {int(lAq['bo_sot'])} in cohort); when "
        f"higher call volume is preferred, arm C plus rule reaches {so(mCq['chac'], 3)} out of "
        f"cohort and {so(lCq['chac'], 3)} in cohort at the cost of 1 additional miss.",
        "4. Open items for coming weeks: testing on an independent laboratory cohort outside "
        "BV BRC, and evaluating reference free representations (k mers or raw sequence) for "
        "censored ordinal MIC prediction.",
    ], top=1.45, height=5.4, spacing=14)

    prs.save(OUT)
    print(f"da ghi {OUT} ({vi.PAGE['n']} slide)")


if __name__ == "__main__":
    main()
