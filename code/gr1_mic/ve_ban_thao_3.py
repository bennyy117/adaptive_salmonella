"""Sinh 3 bang tong hop CSV va 4 hinh cong bo do phan giai cao (2400x1400 PNG, 2x supersampled)
cho Ban thao 3 (UniMIC-ESM2) tu chinh cac tep CSV da kiem chung doc lap cua dot HAV..HBB.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[2]
HAV = ROOT / "results/mic_esm2_homgraph_20270225"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAX = ROOT / "results/mic_cross_genus_20270227"
HAY = ROOT / "results/mic_coremask_fewshot_20270228"
HAZ = ROOT / "results/mic_unified_adaptive_20270301"
HBA = ROOT / "results/mic_tauprior_panel_20270302"
HBB = ROOT / "results/mic_unimic_final_20270303"
HBC = ROOT / "results/mic_q1_reviewer_proof_20270304"
HBD = ROOT / "results/mic_q1_fair_sensitivity_20270305"
HBE = ROOT / "results/mic_q1_hbe_extensions_20270306"
OUT = ROOT / "results/ban_thao_3_unimic"
OUT.mkdir(parents=True, exist_ok=True)

# Clean Nature/Science colorblind-safe palette
C_NAVY = (21, 56, 102)
C_TEAL = (0, 134, 125)
C_CORAL = (214, 76, 48)
C_AMBER = (224, 148, 22)
C_PURPLE = (118, 72, 162)
C_SLATE = (108, 120, 134)
C_LIGHT = (234, 238, 243)
C_GRID = (222, 228, 234)
C_TEXT = (28, 34, 42)
C_SUB = (88, 98, 110)
C_WHITE = (255, 255, 255)


def load_font(size: int, bold: bool = False):
    candidates = (
        ["C:/Windows/Fonts/segoeuib.ttf", "C:/Windows/Fonts/arialbd.ttf", "C:/Windows/Fonts/calibrib.ttf"]
        if bold else
        ["C:/Windows/Fonts/segoeui.ttf", "C:/Windows/Fonts/arial.ttf", "C:/Windows/Fonts/calibri.ttf"]
    )
    for p in candidates:
        if Path(p).exists():
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()


def draw_dashed_hline(draw, x0, x1, y, color, width=4, dash=18, gap=12):
    x = x0
    while x < x1:
        draw.line([(x, y), (min(x + dash, x1), y)], fill=color, width=width)
        x += dash + gap


def draw_text_center(draw, x, y, txt, font, fill):
    bb = draw.textbbox((0, 0), txt, font=font)
    w, h = bb[2] - bb[0], bb[3] - bb[1]
    draw.text((x - w / 2, y - h / 2), txt, font=font, fill=fill)


def draw_text_right(draw, x, y, txt, font, fill):
    bb = draw.textbbox((0, 0), txt, font=font)
    w, h = bb[2] - bb[0], bb[3] - bb[1]
    draw.text((x - w, y - h / 2), txt, font=font, fill=fill)


def save_hi_res(img_2x: Image.Image, stem: str):
    w, h = img_2x.size
    final = img_2x.resize((w // 2, h // 2), Image.Resampling.LANCZOS)
    final.save(OUT / f"{stem}.png", dpi=(300, 300))
    # Also save crisp PDF wrapper via Pillow for direct manuscript compilation
    final.convert("RGB").save(OUT / f"{stem}.pdf", resolution=300.0)


# =============================================================================
# BUILD TABLES 1, 2, 3 (EXACT FROM VERIFIED JSON/CSVs)
# =============================================================================

def build_tables():
    haw_rep = json.loads((HAW / "haw_so_bao_cao.json").read_text(encoding="utf-8"))
    hax_rep = json.loads((HAX / "hax_so_bao_cao.json").read_text(encoding="utf-8"))
    hba_rep = json.loads((HBA / "hba_so_bao_cao.json").read_text(encoding="utf-8"))
    hbb_rep = json.loads((HBB / "hbb_so_bao_cao.json").read_text(encoding="utf-8"))
    hav_rep = json.loads((HAV / "hav_so_bao_cao.json").read_text(encoding="utf-8"))

    # --- Table 1: Salmonella 10 Unseen Serovars (14,683 obs, 2,172 R) + LOFO ---
    def _haw_hom(arm, wt):
        return [r for r in haw_rep["p2_hom"] if r["arm"] == arm and r["weight_tag"] == wt][0]

    def _haw_hat(mod, sch):
        return [r for r in haw_rep["p1_ext"] if r["model"] == mod and r["scheme"] == sch][0]

    def _hav_ext(arm):
        return [r for r in hav_rep["p3_tab"] if r["arm"] == arm][0]

    sal_unimic = [r for r in hbb_rep["p1_summary"] if r["species"] == "Salmonella_10" and r["arm"] == "UniMIC_ZeroShot_SelfTau"][0]
    conj_35 = [r for r in haw_rep["p1b_conj"] if r["weight_tag"] == "w_prog_ess"][0]

    t1 = pd.DataFrame([
        dict(pipeline="HAT A (Manual P1a + w30)", catalog="P1a (30 groups)", calls=_haw_hat("HAT_A", "w_raw")["chac"],
             misses=int(_haw_hat("HAT_A", "w_raw")["sot"]), vme=_haw_hat("HAT_A", "w_raw")["vme"],
             cov62=_haw_hat("HAT_A", "w_raw")["phu_cell"], width=_haw_hat("HAT_A", "w_raw")["rong_cell"],
             ll=_haw_hat("HAT_A", "w_raw")["ll"], lofo_5="N/A"),
        dict(pipeline="HAT B (P1a + alB, w_prog_ess)", catalog="P1a + alB", calls=_haw_hat("HAT_B", "w_prog_ess")["chac"],
             misses=int(_haw_hat("HAT_B", "w_prog_ess")["sot"]), vme=_haw_hat("HAT_B", "w_prog_ess")["vme"],
             cov62=_haw_hat("HAT_B", "w_prog_ess")["phu_cell"], width=_haw_hat("HAT_B", "w_prog_ess")["rong_cell"],
             ll=_haw_hat("HAT_B", "w_prog_ess")["ll"], lofo_5="N/A"),
        dict(pipeline="HAT A + alB rule (Manual)", catalog="P1a + alB", calls=np.nan,
             misses=int(_haw_hat("HAT_A", "w_raw")["ghep_sot"]), vme=int(_haw_hat("HAT_A", "w_raw")["ghep_sot"]) / 2172.0,
             cov62=_haw_hat("HAT_A", "w_raw")["phu_cell"], width=_haw_hat("HAT_A", "w_raw")["rong_cell"],
             ll=_haw_hat("HAT_A", "w_raw")["ll"], lofo_5="N/A"),
        dict(pipeline="Lin179_Raw (Discrete, w30)", catalog="None (w30)", calls=_hav_ext("Lin179_Raw_w30")["chac"],
             misses=int(_hav_ext("Lin179_Raw_w30")["sot"]), vme=_hav_ext("Lin179_Raw_w30")["vme"],
             cov62=_hav_ext("Lin179_Raw_w30")["phu_cell"], width=_hav_ext("Lin179_Raw_w30")["rong_cell"],
             ll=_hav_ext("Lin179_Raw_w30")["ext_ll_drug"], lofo_5="0/5"),
        dict(pipeline="ShufESM2_HomGraph (Control)", catalog="None (w30)", calls=_hav_ext("ShufESM2_HomGraph_w30")["chac"],
             misses=int(_hav_ext("ShufESM2_HomGraph_w30")["sot"]), vme=_hav_ext("ShufESM2_HomGraph_w30")["vme"],
             cov62=_hav_ext("ShufESM2_HomGraph_w30")["phu_cell"], width=_hav_ext("ShufESM2_HomGraph_w30")["rong_cell"],
             ll=_hav_ext("ShufESM2_HomGraph_w30")["ext_ll_drug"], lofo_5="0/5"),
        dict(pipeline="Kmer3_HomGraph (tau=0.30)", catalog="None (w30)", calls=_hav_ext("Kmer3_HomGraph_w30")["chac"],
             misses=int(_hav_ext("Kmer3_HomGraph_w30")["sot"]), vme=_hav_ext("Kmer3_HomGraph_w30")["vme"],
             cov62=_hav_ext("Kmer3_HomGraph_w30")["phu_cell"], width=_hav_ext("Kmer3_HomGraph_w30")["rong_cell"],
             ll=_hav_ext("Kmer3_HomGraph_w30")["ext_ll_drug"], lofo_5="0/5"),
        dict(pipeline="ESM2_150M_HomGraph (w_prog_ess)", catalog="0% Catalog-Free", calls=_haw_hom("ESM2_150M_t85", "w_prog_ess")["chac"],
             misses=int(_haw_hom("ESM2_150M_t85", "w_prog_ess")["sot"]), vme=_haw_hom("ESM2_150M_t85", "w_prog_ess")["vme"],
             cov62=_haw_hom("ESM2_150M_t85", "w_prog_ess")["phu_cell"], width=_haw_hom("ESM2_150M_t85", "w_prog_ess")["rong_cell"],
             ll=_haw_hom("ESM2_150M_t85", "w_prog_ess")["ext_ll"], lofo_5="4/5"),
        dict(pipeline="ESM2_35M Hom ∩ ResCrossAttn", catalog="0% Catalog-Free", calls=conj_35["conj_chac"],
             misses=int(conj_35["conj_sot"]), vme=conj_35["conj_vme"],
             cov62=np.nan, width=np.nan, ll=np.nan, lofo_5="4/5"),
        dict(pipeline="UniMIC-ESM2 ZeroShot (SelfTau)", catalog="0% Catalog-Free", calls=sal_unimic["chac"],
             misses=int(sal_unimic["sot"]), vme=sal_unimic["vme"],
             cov62=sal_unimic["phu_cell"], width=sal_unimic["rong_cell"], ll=sal_unimic["ll"], lofo_5="4/5"),
    ])
    t1.to_csv(OUT / "bang_1_salmonella_catalog_free.csv", index=False)

    # --- Table 2: Complete Few-Shot Curve (n_lab = 0, 20, 50, 100, 200) ---
    t2_all = pd.DataFrame(hbb_rep["p2_curves"])
    keep_m = ["ZeroShot_CoreMask", "Scratch_LinRaw", "Scratch_ESM2_Decoupled_NoTau",
              "Scratch_ESM2_Decoupled_SelfTau", "AdaptiveTransfer_NoTau",
              "AdaptiveTransfer_SalTau", "AdaptiveTransfer_SelfTau", "AdaptiveTransfer_SelfTau_ProgESS"]
    t2 = t2_all[t2_all.method.isin(keep_m)].sort_values(["species", "n_lab", "method"])
    t2.to_csv(OUT / "bang_2_fewshot_curves.csv", index=False)

    # --- Table 3: Real Cross-Continent Hospital Deployment (4 Directions + Mean) ---
    t3_dir = pd.DataFrame(hba_rep["p1_dir"])
    t3_all = pd.DataFrame(hba_rep["p1_all"])
    keep_c = ["ZeroShot_SelfDecouple", "Scratch_LinRaw", "AdaptiveTransfer_NoTau_Unw",
              "AdaptiveTransfer_NoTau_ProgESS", "AdaptiveTransfer_SalTau_ProgESS",
              "AdaptiveTransfer_SelfTau_Unw", "AdaptiveTransfer_SelfTau_ProgESS"]
    t3_d = t3_dir[t3_dir.method.isin(keep_c)].copy()
    t3_a = t3_all[t3_all.method.isin(keep_c)].copy()
    t3_a.insert(0, "direction", "MEAN_4_DIRS")
    t3_a.insert(0, "species", "ALL")
    t3 = pd.concat([t3_d, t3_a[t3_d.columns]], ignore_index=True)
    t3.to_csv(OUT / "bang_3_cross_continent.csv", index=False)

    # --- Table 4: Community ML Baselines, Cross-Order A. baumannii, Temporal Shift & Stats ---
    hbc_rep = json.loads((HBC / "hbc_so_bao_cao.json").read_text(encoding="utf-8"))
    t4_rows = []
    for r in hbc_rep["t1a_sal10"]:
        t4_rows.append(dict(regime="Sal10_ZeroShot", method=r["arm"], ll=r["ll"], vme=r["vme"],
                            cov=r["cov62"], auroc=r["sr_auroc"], f1=r["sr_f1"]))
    for r in hbc_rep["t1b_cg_ml"]:
        if r["n_lab"] == 100:
            t4_rows.append(dict(regime=f"{r['species']}_n100", method=r["method"], ll=r["ll"], vme=r["vme"],
                                cov=r["phu"], auroc=r["auroc"], f1=r["f1"]))
    for r in hbc_rep["t2a_abau_zs"]:
        t4_rows.append(dict(regime="Abau_CrossOrder_ZS_GEN", method=r["method"], ll=r["ll"], vme=r["vme"],
                            cov=r["phu"], auroc=r["auroc"], f1=r["f1"]))
    for r in hbc_rep["t2b_abau_fs"]:
        if r["n_lab"] == 100:
            t4_rows.append(dict(regime="Abau_CrossOrder_n100", method=r["method"], ll=r["ll"], vme=r["vme"],
                                cov=r["phu"], auroc=r["auroc"], f1=np.nan))
    for r in hbc_rep["t3_temporal"]:
        t4_rows.append(dict(regime=f"{r['species']}_Temporal", method=r["method"], ll=r["ll"], vme=r["vme"],
                            cov=r["phu"], auroc=np.nan, f1=np.nan))
    t4 = pd.DataFrame(t4_rows)
    t4.to_csv(OUT / "bang_4_ml_crossorder_temporal.csv", index=False)
    pd.DataFrame(hbc_rep["stats"]).to_csv(OUT / "bang_4b_bootstrap_wilcoxon.csv", index=False)

    # --- Table 5: Fair Unweighted ML Baselines + Sensitivity Plateaus (HBD) ---
    hbd_rep = json.loads((HBD / "hbd_so_bao_cao.json").read_text(encoding="utf-8"))
    t5_rows = []
    for r in hbd_rep["t1a"]:
        t5_rows.append(dict(regime="Sal10_ZeroShot_Fair", method=r["arm"], ll=r["ll"], vme=r["vme"],
                            cov=r["cov62"], auroc=r["sr_auroc"], f1=r["sr_f1"]))
    for r in hbd_rep["t1b"]:
        if r["n_lab"] == 100:
            t5_rows.append(dict(regime=f"{r['species']}_n100_Fair", method=r["method"], ll=r["ll"], vme=r["vme"],
                                cov=r["phu"], auroc=r["auroc"], f1=r["f1"]))
    for r in hbd_rep["t1c_zs"]:
        t5_rows.append(dict(regime="Abau_ZS_GEN_Fair", method=r["method"], ll=r["ll"], vme=r["vme"],
                            cov=r["phu"], auroc=r["auroc"], f1=r["f1"]))
    for r in hbd_rep["t1c_fs"]:
        t5_rows.append(dict(regime="Abau_n100_Fair", method=r["method"], ll=r["ll"], vme=r["vme"],
                            cov=r["phu"], auroc=r["auroc"], f1=np.nan))
    pd.DataFrame(t5_rows).to_csv(OUT / "bang_5_fair_ml_baselines.csv", index=False)
    pd.DataFrame(hbd_rep["stats"]).to_csv(OUT / "bang_5b_fair_bootstrap_wilcoxon.csv", index=False)
    pd.DataFrame(hbd_rep["sens_core"]).to_csv(OUT / "bang_s1_sens_selfcore.csv", index=False)
    pd.DataFrame(hbd_rep["sens_cc_lam"]).to_csv(OUT / "bang_s2_sens_selftau_cc.csv", index=False)
    pd.DataFrame(hbd_rep["sens_rho"]).to_csv(OUT / "bang_s3_sens_rho_ess.csv", index=False)

    # --- Table 6: Round HBE Modular QRDR/Porin + 6-Drug CRAB A. baumannii + 3rd-Order P. aeruginosa ---
    p1a = pd.read_csv(HBE / "hbe_p1a_qrdr_porin_fewshot.csv")
    p1b = pd.read_csv(HBE / "hbe_p1b_qrdr_porin_temporal.csv")
    p2 = pd.read_csv(HBE / "hbe_p2_abau6_crab.csv")
    p3 = pd.read_csv(HBE / "hbe_p3_paer6_order3.csv")
    st_e = pd.read_csv(HBE / "hbe_p4_stats_bootstrap_wilcoxon.csv")

    t6_rows = []
    for (sp, m), g in p1a.groupby(["species", "method"]):
        t6_rows.append(dict(regime=f"QRDR_{sp}_n100", method=m, ll=g.ll.mean(), ea=g.ea.mean(),
                            vme=g.vme.mean(), cov=g.phu.mean(), auroc=g.auroc.mean(), f1=g.f1.mean()))
    for (sp, m), g in p1b.groupby(["species", "method"]):
        t6_rows.append(dict(regime=f"QRDR_{sp}_Temporal", method=m, ll=g.ll.mean(), ea=g.ea.mean(),
                            vme=g.vme.mean(), cov=g.phu.mean(), auroc=g.auroc.mean(), f1=g.f1.mean()))
    for m, g in p2.groupby("method"):
        t6_rows.append(dict(regime="Abau6_CRAB_n100", method=m, ll=g.ll.mean(), ea=g.ea.mean(),
                            vme=g.vme.mean(), cov=g.phu.mean(), auroc=g.auroc.mean(), f1=g.f1.mean()))
    for m, g in p3.groupby("method"):
        t6_rows.append(dict(regime="Paer6_Order3_n100", method=m, ll=g.ll.mean(), ea=g.ea.mean(),
                            vme=g.vme.mean(), cov=g.phu.mean(), auroc=g.auroc.mean(), f1=g.f1.mean()))
    t6 = pd.DataFrame(t6_rows)
    t6.to_csv(OUT / "bang_6_hbe_extensions.csv", index=False)
    st_e.to_csv(OUT / "bang_6b_hbe_wilcoxon.csv", index=False)

    return t1, t2, t3, t4, t6, haw_rep, hax_rep, hba_rep, hbb_rep, hbc_rep, hbd_rep


# =============================================================================
# FIGURE 1: SALMONELLA CATALOG-FREE PARETO + LOFO FAMILY TRANSFER (2 PANELS)
# =============================================================================

def draw_fig1(t1: pd.DataFrame, haw_rep: dict):
    W, H = 4800, 2400  # 2x supersample -> final 2400x1200
    img = Image.new("RGB", (W, H), C_WHITE)
    d = ImageDraw.Draw(img)
    f_title = load_font(76, bold=True)
    f_sub = load_font(54, bold=True)
    f_ax = load_font(46, bold=True)
    f_tk = load_font(40, bold=False)
    f_lb = load_font(38, bold=True)

    d.text((120, 60), "Figure 1. Catalog-Free ESM-2 Homology Graph Matches Manual Catalogs & Transfers Novel Gene Families",
           font=f_title, fill=C_TEXT)

    # --- Panel A: Misses on 10 Unseen Salmonella Serovars (2,172 R) ---
    d.text((120, 210), "A. Blind 10 Unseen Salmonella Serovars (14,683 MICs; 2,172 R)", font=f_sub, fill=C_NAVY)
    px0, py0, px1, py1 = 860, 340, 2260, 2100
    items_a = [
        ("ShufESM2 (Null)", 167, C_SLATE, "7.69%"),
        ("Lin179_Raw (Discrete)", 166, C_SLATE, "7.64%"),
        ("HAT A (Manual P1a)", 70, C_AMBER, "3.22%"),
        ("HAT B (P1a+alB, w_prog_ess)", 56, C_AMBER, "2.58%"),
        ("Kmer3 HomGraph", 53, C_PURPLE, "2.44%"),
        ("UniMIC ZeroShot (SelfTau)", 46, C_TEAL, "2.12% | LL -0.961"),
        ("ESM2_150M (w_prog_ess)", 46, C_NAVY, "2.12% | 72.1% calls"),
        ("ESM2_35M Hom ∩ Attn*", 42, C_CORAL, "1.93% (0% catalog)"),
        ("HAT A + alB rule (Manual)", 41, C_AMBER, "1.89%"),
    ]
    n_a = len(items_a)
    row_h = (py1 - py0) / n_a
    max_v = 185.0
    for gv in [0, 50, 100, 150]:
        gx = px0 + (gv / max_v) * (px1 - px0)
        d.line([(gx, py0), (gx, py1)], fill=C_GRID, width=3)
        draw_text_center(d, gx, py1 + 48, str(gv), f_tk, C_SUB)
    draw_text_center(d, (px0 + px1) / 2, py1 + 125, "Very Major Errors / Missed Resistant Isolates (out of 2,172 R)", f_ax, C_TEXT)

    for i, (lbl, val, col, note) in enumerate(items_a):
        yc = py0 + (i + 0.5) * row_h
        bh = row_h * 0.56
        bx1 = px0 + (val / max_v) * (px1 - px0)
        d.rounded_rectangle([px0, yc - bh / 2, bx1, yc + bh / 2], radius=12, fill=col)
        draw_text_right(d, px0 - 28, yc, lbl, f_lb, C_TEXT)
        d.text((bx1 + 20, yc - 22), f"{val} ({note})", font=f_tk, fill=C_TEXT)
    d.line([(px0, py0), (px0, py1)], fill=C_TEXT, width=5)
    d.line([(px0, py1), (px1, py1)], fill=C_TEXT, width=5)

    # --- Panel B: Strict Leave-One-Family-Out (LOFO) Zero-Shot Shift Δ_R ---
    d.text((2520, 210), "B. Strict Leave-One-Family-Out (LOFO) Zero-Shot Shift (Δ_R)", font=f_sub, fill=C_NAVY)
    lofo_df = pd.read_csv(HAW / "haw_p3_lofo.csv")
    fams = [
        ("cmlA_from_floR", "cmlA"),
        ("aac3IVa_from_aac3", "aac(3)-IVa"),
        ("aac3IId_from_aac3", "aac(3)-IId"),
        ("blaFOX_from_blaCMY", "blaFOX"),
        ("sul3_from_sul12", "sul3"),
    ]
    arms_b = [("Lin179_Raw", "Lin179 / Shuf", C_SLATE),
              ("Kmer3_HomGraph", "3-mer HomGraph", C_PURPLE),
              ("ESM2_35M_t85", "ESM-2 35M", C_NAVY),
              ("ESM2_150M_t85", "ESM-2 150M", C_TEAL)]

    bx0, by0, bx1, by1 = 2640, 410, 4640, 1980
    ymin, ymax = -0.5, 9.6

    def _y(v):
        return by1 - (v - ymin) / (ymax - ymin) * (by1 - by0)

    for gv in [0, 2, 4, 6, 8]:
        gy = _y(gv)
        d.line([(bx0, gy), (bx1, gy)], fill=C_GRID, width=3)
        draw_text_right(d, bx0 - 24, gy, f"+{gv}" if gv > 0 else "0", f_tk, C_SUB)
    draw_dashed_hline(d, bx0, bx1, _y(1.0), C_CORAL, width=5, dash=20, gap=14)
    d.text((bx1 - 440, _y(1.0) - 54), "Transfer threshold (+1.0)", font=f_tk, fill=C_CORAL)

    grp_w = (bx1 - bx0) / len(fams)
    bar_w = grp_w * 0.18
    f1_rows = []
    for fi, (f_case, fam_lbl) in enumerate(fams):
        gxc = bx0 + (fi + 0.5) * grp_w
        draw_text_center(d, gxc, by1 + 52, fam_lbl, f_lb, C_TEXT)
        for ai, (ak, albl, col) in enumerate(arms_b):
            sub = lofo_df[(lofo_df.case == f_case) & (lofo_df.model == ak)]
            val = float(sub.delta_eta.iloc[0]) if len(sub) else 0.0
            f1_rows.append(dict(case=f_case, family=fam_lbl, arm=albl, delta_eta=val))
            xc = gxc + (ai - 1.5) * (bar_w + 10)
            y0, y1 = _y(max(val, 0.0)), _y(min(val, 0.0))
            d.rectangle([xc - bar_w / 2, y0, xc + bar_w / 2, y1], fill=col)
            if val > 0.5:
                draw_text_center(d, xc, y0 - 28, f"{val:.1f}", load_font(32, bold=True), col)
    d.line([(bx0, by0), (bx0, by1)], fill=C_TEXT, width=5)
    d.line([(bx0, by1), (bx1, by1)], fill=C_TEXT, width=5)
    draw_text_center(d, (bx0 + bx1) / 2, by1 + 135, "Held-Out Resistance Gene Family (0% training instances)", f_ax, C_TEXT)

    # Legend Panel B
    lx = 2720
    ly = 310
    for ak, albl, col in arms_b:
        d.rectangle([lx, ly - 16, lx + 38, ly + 16], fill=col)
        d.text((lx + 52, ly - 24), albl, font=f_tk, fill=C_TEXT)
        lx += 470

    pd.DataFrame(f1_rows).to_csv(OUT / "hinh_1_data.csv", index=False)
    save_hi_res(img, "hinh_1_salmonella_lofo")


# =============================================================================
# FIGURE 2: CROSS-GENUS SelfCoreDecouple RESCUE (ZERO-SHOT + SCRATCH E. COLI)
# =============================================================================

def draw_fig2():
    W, H = 4800, 2400
    img = Image.new("RGB", (W, H), C_WHITE)
    d = ImageDraw.Draw(img)
    f_title = load_font(74, bold=True)
    f_sub = load_font(52, bold=True)
    f_ax = load_font(44, bold=True)
    f_tk = load_font(38, bold=False)
    f_lb = load_font(38, bold=True)

    d.text((120, 60), "Figure 2. Source-Free Core-Accessory Decoupling (SelfCoreDecouple) Cures blaEC Collision Across Regimes",
           font=f_title, fill=C_TEXT)

    # --- Panel A: E. coli Zero-Shot (n=0) Calls & Coverage on FOX, AUG, Overall ---
    d.text((120, 210), "A. Blind Zero-Shot E. coli (0% Labels): Raw ESM-2 vs SelfCoreDecouple", font=f_sub, fill=C_NAVY)
    p1_haz = pd.read_csv(HAZ / "haz_p1_zeroshot.csv")
    ec_p1 = p1_haz[p1_haz.species == "E_coli"]
    def _ec_m(ab, arm):
        r = ec_p1[(ec_p1.thuoc == ab) & (ec_p1.arm == arm)].iloc[0]
        return float(r.n_chac / r.n) * 100.0, float(r.phu_mean) * 100.0

    fox_r, fox_d = _ec_m("cefoxitin", "ESM2_150M_Raw"), _ec_m("cefoxitin", "ESM2_150M_SelfDecouple")
    aug_r, aug_d = _ec_m("amoxicillin/clavulanic acid", "ESM2_150M_Raw"), _ec_m("amoxicillin/clavulanic acid", "ESM2_150M_SelfDecouple")
    hbb_p1 = pd.read_csv(HBB / "hbb_p1_zeroshot.csv")
    ec_uni = hbb_p1[(hbb_p1.species == "E_coli") & (hbb_p1.arm == "UniMIC_ZeroShot_SelfTau")]
    ec_u_cov = float(ec_uni[ec_uni.n_cx >= 20].phu_mean.mean()) * 100.0
    ec_r_cov = float(ec_p1[(ec_p1.arm == "ESM2_150M_Raw") & (ec_p1.n_cx >= 20)].phu_mean.mean()) * 100.0
    ec_d_cov = float(ec_p1[(ec_p1.arm == "ESM2_150M_SelfDecouple") & (ec_p1.n_cx >= 20)].phu_mean.mean()) * 100.0
    ec_r_ch = float(ec_p1[ec_p1.arm == "ESM2_150M_Raw"].n_chac.sum() / ec_p1[ec_p1.arm == "ESM2_150M_Raw"].n.sum()) * 100.0
    ec_d_ch = float(ec_p1[ec_p1.arm == "ESM2_150M_SelfDecouple"].n_chac.sum() / ec_p1[ec_p1.arm == "ESM2_150M_SelfDecouple"].n.sum()) * 100.0

    cats_a = [
        ("FOX\nCalls", fox_r[0], fox_d[0]),
        ("FOX\nCoverage", fox_r[1], fox_d[1]),
        ("AUG\nCalls", aug_r[0], aug_d[0]),
        ("AUG\nCoverage", aug_r[1], aug_d[1]),
        ("6-Drug\nCalls", ec_r_ch, ec_d_ch),
        ("6-Drug\nCoverage", ec_r_cov, ec_u_cov),
    ]
    ax0, ay0, ax1, ay1 = 240, 380, 2240, 1980
    def _ya(v): return ay1 - (v / 100.0) * (ay1 - ay0)
    for gv in [0, 20, 40, 60, 80, 100]:
        gy = _ya(gv)
        d.line([(ax0, gy), (ax1, gy)], fill=C_GRID, width=3)
        draw_text_right(d, ax0 - 22, gy, f"{gv}%", f_tk, C_SUB)
    draw_dashed_hline(d, ax0, ax1, _ya(90.0), C_CORAL, width=4, dash=18, gap=12)

    gw = (ax1 - ax0) / len(cats_a)
    bw = gw * 0.30
    f2_rows = []
    for i, (lbl, v_raw, v_dec) in enumerate(cats_a):
        xc = ax0 + (i + 0.5) * gw
        f2_rows.append(dict(panel="A_ZeroShot", metric=lbl.replace("\n", " "), raw=v_raw, decoupled=v_dec))
        d.rectangle([xc - bw - 8, _ya(v_raw), xc - 8, ay1], fill=C_CORAL)
        d.rectangle([xc + 8, _ya(v_dec), xc + bw + 8, ay1], fill=C_TEAL)
        draw_text_center(d, xc - bw / 2 - 8, _ya(v_raw) - 28, f"{v_raw:.1f}", load_font(32, True), C_CORAL)
        draw_text_center(d, xc + bw / 2 + 8, _ya(v_dec) - 28, f"{v_dec:.1f}", load_font(32, True), C_TEAL)
        for li, part in enumerate(lbl.split("\n")):
            draw_text_center(d, xc, ay1 + 45 + li * 46, part, f_lb, C_TEXT)
    d.line([(ax0, ay0), (ax0, ay1)], fill=C_TEXT, width=5)
    d.line([(ax0, ay1), (ax1, ay1)], fill=C_TEXT, width=5)
    d.rectangle([300, 305, 340, 338], fill=C_CORAL); d.text((356, 298), "Raw ESM-2 (blaEC collision)", font=f_tk, fill=C_TEXT)
    d.rectangle([1060, 305, 1100, 338], fill=C_TEAL); d.text((1116, 298), "SelfCoreDecouple (+SelfTau for 6-Drug cov)", font=f_tk, fill=C_TEXT)

    # --- Panel B: From-Scratch E. coli @ n_lab=100 EA across 6 drugs ---
    d.text((2520, 210), "B. From-Scratch E. coli (n_lab = 100): Essential Agreement (±1 dil)", font=f_sub, fill=C_NAVY)
    hay_p2 = pd.read_csv(HAY / "hay_p2_fewshot.csv")
    haz_p23 = pd.read_csv(HAZ / "haz_p23_fewshot_active.csv")
    comb_ec = pd.concat([
        hay_p2[(hay_p2.species == "E_coli") & (hay_p2.n_lab == 100) & (hay_p2.method.isin(["Scratch_ESM2_HomGraph", "Scratch_LinRaw"]))],
        haz_p23[(haz_p23.species == "E_coli") & (haz_p23.n_lab == 100) & (haz_p23.method.isin(["Scratch_ESM2_Decoupled", "AdaptiveTransfer"]))],
    ], ignore_index=True)
    piv = comb_ec.groupby(["thuoc", "method"]).ea.mean().unstack() * 100.0
    drug_map = [("amoxicillin/clavulanic acid", "AUG"), ("cefoxitin", "FOX"), ("chloramphenicol", "CHL"),
                ("ciprofloxacin", "CIP"), ("gentamicin", "GEN"), ("nalidixic acid", "NAL")]
    meths_b = [("Scratch_ESM2_HomGraph", "Scratch ESM-2 Raw", C_CORAL),
               ("Scratch_LinRaw", "Scratch LinRaw", C_SLATE),
               ("Scratch_ESM2_Decoupled", "Scratch + SelfCoreDecouple", C_TEAL),
               ("AdaptiveTransfer", "AdaptiveTransfer", C_NAVY)]

    bx0, by0, bx1, by1 = 2640, 380, 4660, 1980
    def _yb(v): return by1 - ((v - 40.0) / 65.0) * (by1 - by0)
    for gv in [40, 50, 60, 70, 80, 90, 100]:
        gy = _yb(gv)
        d.line([(bx0, gy), (bx1, gy)], fill=C_GRID, width=3)
        draw_text_right(d, bx0 - 22, gy, f"{gv}%", f_tk, C_SUB)
    draw_dashed_hline(d, bx0, bx1, _yb(90.0), C_AMBER, width=4, dash=18, gap=12)

    gwb = (bx1 - bx0) / len(drug_map)
    bwb = gwb * 0.18
    for i, (ab, sh) in enumerate(drug_map):
        xc = bx0 + (i + 0.5) * gwb
        draw_text_center(d, xc, by1 + 52, sh, f_lb, C_TEXT)
        for mi, (mk, mlbl, col) in enumerate(meths_b):
            val = float(piv.loc[ab, mk])
            f2_rows.append(dict(panel="B_Scratch100", metric=f"{sh}_{mlbl}", raw=np.nan, decoupled=val))
            xm = xc + (mi - 1.5) * (bwb + 8)
            d.rectangle([xm - bwb / 2, _yb(val), xm + bwb / 2, by1], fill=col)
            if sh in ("AUG", "FOX") and mk in ("Scratch_ESM2_HomGraph", "Scratch_ESM2_Decoupled"):
                draw_text_center(d, xm, _yb(val) - 26, f"{val:.1f}", load_font(30, True), col)
    d.line([(bx0, by0), (bx0, by1)], fill=C_TEXT, width=5)
    d.line([(bx0, by1), (bx1, by1)], fill=C_TEXT, width=5)
    lx, ly = 2560, 308
    for _, mlbl, col in meths_b:
        d.rectangle([lx, ly - 14, lx + 34, ly + 14], fill=col)
        d.text((lx + 44, ly - 22), mlbl, font=load_font(33, False), fill=C_TEXT)
        lx += 535 if "Decouple" in mlbl else 485

    pd.DataFrame(f2_rows).to_csv(OUT / "hinh_2_data.csv", index=False)
    save_hi_res(img, "hinh_2_selfcore_decouple")


# =============================================================================
# FIGURE 3: FEW-SHOT LEARNING CURVES (E. COLI & K. PNEUMONIAE, n = 0 -> 200)
# =============================================================================

def draw_fig3(t2: pd.DataFrame):
    W, H = 4800, 2400
    img = Image.new("RGB", (W, H), C_WHITE)
    d = ImageDraw.Draw(img)
    f_title = load_font(74, bold=True)
    f_sub = load_font(54, bold=True)
    f_ax = load_font(46, bold=True)
    f_tk = load_font(40, bold=False)
    f_lb = load_font(38, bold=True)

    d.text((120, 60), "Figure 3. Few-Shot Cross-Genus Adaptation: UniMIC-ESM2 Eliminates the n=20 Collapse & Dominates Curves",
           font=f_title, fill=C_TEXT)

    curves = [
        ("Scratch_LinRaw", "Scratch LinRaw (discrete)", C_SLATE, False),
        ("AdaptiveTransfer_NoTau", "AdaptiveTransfer (NoTau)", C_AMBER, False),
        ("AdaptiveTransfer_SalTau", "AdaptiveTransfer (SalTau)", C_PURPLE, False),
        ("Scratch_ESM2_Decoupled_SelfTau", "Scratch ESM-2 + SelfTau", C_NAVY, True),
        ("AdaptiveTransfer_SelfTau", "UniMIC-ESM2 (Adaptive + SelfTau)", C_TEAL, True),
    ]
    xs_pos = {0: 0.0, 20: 1.0, 50: 2.0, 100: 3.0, 200: 4.0}
    f3_rows = []

    for pi, (sp, title, bx0, bx1, n_list, ymin, ymax) in enumerate([
        ("E_coli", "A. E. coli (6 drugs; n=0→100 all 6, n=200 3 drugs)", 360, 2260, [0, 20, 50, 100, 200], -2.4, -0.85),
        ("K_pneumoniae", "B. K. pneumoniae MDR (4 drugs; 97.3% non-US)", 2680, 4640, [0, 20, 50, 100, 200], -3.05, -0.65),
    ]):
        by0, by1 = 420, 1980
        d.text((bx0 - 100, 210), title, font=f_sub, fill=C_NAVY)

        def _x(nl): return bx0 + (xs_pos[nl] / 4.0) * (bx1 - bx0)
        def _y(v): return by1 - (v - ymin) / (ymax - ymin) * (by1 - by0)

        for gv in np.arange(np.ceil(ymin * 2) / 2, ymax + 0.01, 0.5):
            gy = _y(gv)
            d.line([(bx0, gy), (bx1, gy)], fill=C_GRID, width=3)
            draw_text_right(d, bx0 - 24, gy, f"{gv:.1f}", f_tk, C_SUB)
        for nl in n_list:
            gx = _x(nl)
            d.line([(gx, by0), (gx, by1)], fill=C_GRID, width=3)
            draw_text_center(d, gx, by1 + 52, str(nl), f_lb, C_TEXT)

        # Zero-shot dot
        zs_v = float(t2[(t2.species == sp) & (t2.n_lab == 0) & (t2.method == "ZeroShot_CoreMask")].ll.iloc[0])
        draw_dashed_hline(d, bx0, bx1, _y(zs_v), C_CORAL, width=4, dash=18, gap=14)
        d.text((bx1 - 540, _y(zs_v) - 48), f"Zero-Shot (n=0): {zs_v:.2f}", font=load_font(36, True), fill=C_CORAL)

        for m_key, m_lbl, col, is_bold in curves:
            pts = []
            for nl in [20, 50, 100, 200]:
                sub = t2[(t2.species == sp) & (t2.n_lab == nl) & (t2.method == m_key)]
                if len(sub):
                    v = float(sub.ll.iloc[0])
                    pts.append((_x(nl), _y(v)))
                    f3_rows.append(dict(species=sp, n_lab=nl, method=m_lbl, ll=v))
            if m_key == "AdaptiveTransfer_SelfTau":
                pts = [(_x(0), _y(zs_v))] + pts
            w_ln = 10 if m_key == "AdaptiveTransfer_SelfTau" else (7 if is_bold else 5)
            for k in range(len(pts) - 1):
                d.line([pts[k], pts[k + 1]], fill=col, width=w_ln)
            r_pt = 16 if m_key == "AdaptiveTransfer_SelfTau" else 11
            for (px, py) in pts:
                d.ellipse([px - r_pt, py - r_pt, px + r_pt, py + r_pt], fill=col, outline=C_WHITE, width=3)

        # Annotate UniMIC key points
        for nl_a, dy_a in [(20, -48), (100, -48), (200, -48)]:
            v = float(t2[(t2.species == sp) & (t2.n_lab == nl_a) & (t2.method == "AdaptiveTransfer_SelfTau")].ll.iloc[0])
            draw_text_center(d, _x(nl_a), _y(v) + dy_a, f"{v:.2f}", load_font(36, True), C_TEAL)

        d.line([(bx0, by0), (bx0, by1)], fill=C_TEXT, width=5)
        d.line([(bx0, by1), (bx1, by1)], fill=C_TEXT, width=5)
        draw_text_center(d, (bx0 + bx1) / 2, by1 + 130, "Target-Species Labeled Isolates (n_lab)", f_ax, C_TEXT)
    d.text((60, 1140), "Held-Out\nCensored\nLL (nats)", font=f_ax, fill=C_TEXT)

    # Shared Legend at top
    lx, ly = 180, 320
    for m_key, m_lbl, col, _ in curves:
        d.line([(lx, ly), (lx + 64, ly)], fill=col, width=10)
        d.ellipse([lx + 22, ly - 10, lx + 42, ly + 10], fill=col)
        d.text((lx + 80, ly - 24), m_lbl, font=load_font(38, m_key == "AdaptiveTransfer_SelfTau"), fill=C_TEXT)
        lx += 880 if m_key != "AdaptiveTransfer_SelfTau" else 900

    pd.DataFrame(f3_rows).to_csv(OUT / "hinh_3_data.csv", index=False)
    save_hi_res(img, "hinh_3_fewshot_curves")


# =============================================================================
# FIGURE 4: REAL CROSS-CONTINENT HOSPITAL SHIFT (LL RESCUE + COVERAGE RESCUE)
# =============================================================================

def draw_fig4(t3: pd.DataFrame):
    W, H = 4800, 2400
    img = Image.new("RGB", (W, H), C_WHITE)
    d = ImageDraw.Draw(img)
    f_title = load_font(74, bold=True)
    f_sub = load_font(52, bold=True)
    f_ax = load_font(44, bold=True)
    f_tk = load_font(38, bold=False)
    f_lb = load_font(38, bold=True)

    d.text((120, 60), "Figure 4. Real Cross-Continent Hospital Deployment: SelfTau Rescues Panel-Shift LL & w_prog_ess Protects 90% Coverage",
           font=f_title, fill=C_TEXT)

    dirs = [
        ("E_coli", "NA->EU", "E. coli\nNA → EU"),
        ("E_coli", "EU->NA", "E. coli\nEU → NA"),
        ("K_pneumoniae", "EUAm->SEA", "K. pneumo\nEU/Am → SEA"),
        ("K_pneumoniae", "SEA->EUAm", "K. pneumo\nSEA → EU/Am"),
        ("ALL", "MEAN_4_DIRS", "4-Dir\nMEAN"),
    ]
    f4_rows = []

    # --- Panel A: Held-Out Censored LL (higher / closer to 0 is better) ---
    d.text((120, 210), "A. Blind Cross-Continent Log-Likelihood (SelfTau cures narrow-panel collapse)", font=f_sub, fill=C_NAVY)
    meths_a = [("ZeroShot_SelfDecouple", "Zero-Shot (n=0)", C_SLATE),
               ("AdaptiveTransfer_NoTau_ProgESS", "Adaptive (NoTau)", C_CORAL),
               ("AdaptiveTransfer_SalTau_ProgESS", "Adaptive (SalTau)", C_PURPLE),
               ("AdaptiveTransfer_SelfTau_ProgESS", "UniMIC (SelfTau)", C_TEAL)]
    ax0, ay0, ax1, ay1 = 260, 390, 2260, 1960
    ymin_a, ymax_a = -4.2, -0.5
    def _ya(v): return ay1 - (v - ymin_a) / (ymax_a - ymin_a) * (ay1 - ay0)
    for gv in [-4.0, -3.5, -3.0, -2.5, -2.0, -1.5, -1.0]:
        gy = _ya(gv)
        d.line([(ax0, gy), (ax1, gy)], fill=C_GRID, width=3)
        draw_text_right(d, ax0 - 20, gy, f"{gv:.1f}", f_tk, C_SUB)

    gw = (ax1 - ax0) / len(dirs)
    bw = gw * 0.18
    for i, (sp, dk, lbl) in enumerate(dirs):
        xc = ax0 + (i + 0.5) * gw
        for li, part in enumerate(lbl.split("\n")):
            draw_text_center(d, xc, ay1 + 48 + li * 46, part, f_lb, C_TEXT)
        for mi, (mk, mlbl, col) in enumerate(meths_a):
            val = float(t3[(t3.species == sp) & (t3.direction == dk) & (t3.method == mk)].ll.iloc[0])
            f4_rows.append(dict(panel="A_LL", direction=dk, method=mlbl, val=val))
            xm = xc + (mi - 1.5) * (bw + 8)
            # Draw bar downward from top (or upward from bottom -4.2) -> upward from -4.2 makes higher=taller!
            d.rectangle([xm - bw / 2, _ya(val), xm + bw / 2, ay1], fill=col)
            if mk in ("AdaptiveTransfer_NoTau_ProgESS", "AdaptiveTransfer_SelfTau_ProgESS"):
                draw_text_center(d, xm, _ya(val) - 26, f"{val:.2f}", load_font(30, True), col)
    d.line([(ax0, ay0), (ax0, ay1)], fill=C_TEXT, width=5)
    d.line([(ax0, ay1), (ax1, ay1)], fill=C_TEXT, width=5)
    lx, ly = 240, 315
    for _, mlbl, col in meths_a:
        d.rectangle([lx, ly - 14, lx + 34, ly + 14], fill=col)
        d.text((lx + 44, ly - 22), mlbl, font=load_font(34, False), fill=C_TEXT)
        lx += 500

    # --- Panel B: Two-Sided Coverage (%) — Unweighted Collapse vs w_prog_ess Rescue ---
    d.text((2520, 210), "B. Two-Sided Conformal Coverage (90% Nominal Target)", font=f_sub, fill=C_NAVY)
    meths_b = [("ZeroShot_SelfDecouple", "Zero-Shot (n=0)", C_SLATE),
               ("AdaptiveTransfer_NoTau_Unw", "Adaptive Unweighted", C_CORAL),
               ("AdaptiveTransfer_SelfTau_Unw", "UniMIC Unweighted", C_AMBER),
               ("AdaptiveTransfer_SelfTau_ProgESS", "UniMIC + w_prog_ess", C_TEAL)]
    bx0, by0, bx1, by1 = 2640, 390, 4660, 1960
    def _yb(v): return by1 - ((v - 50.0) / 52.0) * (by1 - by0)
    for gv in [50, 60, 70, 80, 90, 100]:
        gy = _yb(gv)
        d.line([(bx0, gy), (bx1, gy)], fill=C_GRID, width=3)
        draw_text_right(d, bx0 - 20, gy, f"{gv}%", f_tk, C_SUB)
    draw_dashed_hline(d, bx0, bx1, _yb(90.0), C_NAVY, width=5, dash=20, gap=12)
    draw_text_center(d, bx0 + 2.5 * ((bx1 - bx0) / len(dirs)), _yb(90.0) - 48, "90% nominal target", load_font(36, True), C_NAVY)

    gwb = (bx1 - bx0) / len(dirs)
    bwb = gwb * 0.18
    for i, (sp, dk, lbl) in enumerate(dirs):
        xc = bx0 + (i + 0.5) * gwb
        for li, part in enumerate(lbl.split("\n")):
            draw_text_center(d, xc, by1 + 48 + li * 46, part, f_lb, C_TEXT)
        for mi, (mk, mlbl, col) in enumerate(meths_b):
            val = float(t3[(t3.species == sp) & (t3.direction == dk) & (t3.method == mk)].phu.iloc[0]) * 100.0
            f4_rows.append(dict(panel="B_Cov", direction=dk, method=mlbl, val=val))
            xm = xc + (mi - 1.5) * (bwb + 8)
            d.rectangle([xm - bwb / 2, _yb(val), xm + bwb / 2, by1], fill=col)
            if mk in ("AdaptiveTransfer_NoTau_Unw", "AdaptiveTransfer_SelfTau_ProgESS"):
                draw_text_center(d, xm, _yb(val) - 26, f"{val:.1f}", load_font(30, True), col)
    d.line([(bx0, by0), (bx0, by1)], fill=C_TEXT, width=5)
    d.line([(bx0, by1), (bx1, by1)], fill=C_TEXT, width=5)
    lx, ly = 2620, 315
    for _, mlbl, col in meths_b:
        d.rectangle([lx, ly - 14, lx + 34, ly + 14], fill=col)
        d.text((lx + 44, ly - 22), mlbl, font=load_font(34, False), fill=C_TEXT)
        lx += 505

    pd.DataFrame(f4_rows).to_csv(OUT / "hinh_4_data.csv", index=False)
    save_hi_res(img, "hinh_4_cross_continent")


def draw_fig5(hbc_rep: dict):
    W, H = 4800, 2400
    img = Image.new("RGB", (W, H), C_WHITE)
    d = ImageDraw.Draw(img)
    f_title = load_font(72, bold=True)
    f_sub = load_font(50, bold=True)
    f_tk = load_font(38, bold=False)
    f_lb = load_font(38, bold=True)

    d.text((120, 60), "Figure 5. Community ML Baselines, Cross-Order A. baumannii Transfer & Prospective Temporal Shift",
           font=f_title, fill=C_TEXT)

    # --- Panel A: Held-Out Censored LL vs GBDT / RF / MLP across 4 Genera (2 Orders) ---
    d.text((120, 210), "A. Censored LL vs Community ML Baselines Across 4 Genera (2 Bacterial Orders)", font=f_sub, fill=C_NAVY)
    t1a = {r["arm"]: r for r in hbc_rep["t1a_sal10"]}
    t1b = {(r["species"], r["n_lab"], r["method"]): r for r in hbc_rep["t1b_cg_ml"]}
    t2b = {(r["n_lab"], r["method"]): r for r in hbc_rep["t2b_abau_fs"]}

    groups_a = [
        ("Salmonella\n10 sv (n=0)", t1a["GBDT_Ordinal"]["ll"], t1a["RF_Ordinal"]["ll"], t1a["MLP_Ordinal"]["ll"], t1a["UniMIC_ZeroShot_SelfTau"]["ll"]),
        ("E. coli\n(n=100)", t1b[("E_coli", 100, "GBDT_Ordinal")]["ll"], t1b[("E_coli", 100, "RF_Ordinal")]["ll"], t1b[("E_coli", 100, "MLP_Ordinal")]["ll"], t1b[("E_coli", 100, "UniMIC_SelfTau")]["ll"]),
        ("K. pneumo\n(n=100)", t1b[("K_pneumoniae", 100, "GBDT_Ordinal")]["ll"], t1b[("K_pneumoniae", 100, "RF_Ordinal")]["ll"], t1b[("K_pneumoniae", 100, "MLP_Ordinal")]["ll"], t1b[("K_pneumoniae", 100, "UniMIC_SelfTau")]["ll"]),
        ("A. baumannii*\n(n=100)", t2b[(100, "GBDT_Ordinal")]["ll"], t2b[(100, "RF_Ordinal")]["ll"], t2b[(100, "AdaptiveTransfer_NoTau")]["ll"], t2b[(100, "AdaptiveTransfer_SelfTau")]["ll"]),
    ]
    ax0, ay0, ax1, ay1 = 260, 390, 2280, 1960
    ymin_a, ymax_a = -2.8, -0.3
    def _ya(v): return ay1 - (v - ymin_a) / (ymax_a - ymin_a) * (ay1 - ay0)
    for gv in [-2.5, -2.0, -1.5, -1.0, -0.5]:
        gy = _ya(gv)
        d.line([(ax0, gy), (ax1, gy)], fill=C_GRID, width=3)
        draw_text_right(d, ax0 - 20, gy, f"{gv:.1f}", f_tk, C_SUB)

    cols_a = [C_CORAL, C_AMBER, C_PURPLE, C_TEAL]
    lbls_a = ["GBDT (LightGBM-class)", "Random Forest", "MLP / NoTau*", "UniMIC-ESM2 (p<1e-5)"]
    gw = (ax1 - ax0) / len(groups_a)
    bw = gw * 0.18
    f5_rows = []
    for i, (glbl, v0, v1, v2, v3) in enumerate(groups_a):
        xc = ax0 + (i + 0.5) * gw
        for li, part in enumerate(glbl.split("\n")):
            draw_text_center(d, xc, ay1 + 48 + li * 46, part, f_lb, C_TEXT)
        for mi, (val, col, ml) in enumerate(zip([v0, v1, v2, v3], cols_a, lbls_a)):
            f5_rows.append(dict(panel="A_ML_LL", group=glbl.replace("\n", " "), method=ml, val=val))
            xm = xc + (mi - 1.5) * (bw + 10)
            d.rectangle([xm - bw / 2, _ya(val), xm + bw / 2, ay1], fill=col)
            if mi in (0, 3):
                draw_text_center(d, xm, _ya(val) - 26, f"{val:.2f}", load_font(32, True), col)
    d.line([(ax0, ay0), (ax0, ay1)], fill=C_TEXT, width=5)
    d.line([(ax0, ay1), (ax1, ay1)], fill=C_TEXT, width=5)
    lx, ly = 180, 315
    for ml, col in zip(lbls_a, cols_a):
        d.rectangle([lx, ly - 14, lx + 32, ly + 14], fill=col)
        d.text((lx + 42, ly - 22), ml, font=load_font(32, ml.startswith("UniMIC")), fill=C_TEXT)
        lx += 545 if "GBDT" in ml else (480 if "UniMIC" in ml else 420)

    # --- Panel B: Cross-Order A. baumannii Zero-Shot AUROC & Prospective Temporal Shift LL ---
    d.text((2520, 210), "B. Cross-Order Zero-Shot AUROC (Moraxellales) & Future-Year Shift", font=f_sub, fill=C_NAVY)
    t2a = {r["method"]: r for r in hbc_rep["t2a_abau_zs"]}
    t3 = {(r["species"], r["method"]): r for r in hbc_rep["t3_temporal"]}

    # Sub-block left (AUROC % on Sal10, E. coli@100, K. pneumo@100, A. baumannii ZS GEN, A. baumannii@100)
    aucs = [
        ("Sal 10 sv\n(n=0)", t1a["GBDT_Ordinal"]["sr_auroc"] * 100, t1a["UniMIC_ZeroShot_SelfTau"]["sr_auroc"] * 100),
        ("E. coli\n(n=100)", t1b[("E_coli", 100, "GBDT_Ordinal")]["auroc"] * 100, t1b[("E_coli", 100, "UniMIC_SelfTau")]["auroc"] * 100),
        ("K. pneumo\n(n=100)", t1b[("K_pneumoniae", 100, "GBDT_Ordinal")]["auroc"] * 100, t1b[("K_pneumoniae", 100, "UniMIC_SelfTau")]["auroc"] * 100),
        ("A. baumannii\nZS GEN (n=0)", t2a["GBDT_Ordinal"]["auroc"] * 100, t2a["UniMIC_ZeroShot_SelfTau"]["auroc"] * 100),
        ("A. baumannii\n(n=100)", t2b[(100, "GBDT_Ordinal")]["auroc"] * 100, t2b[(100, "AdaptiveTransfer_SelfTau")]["auroc"] * 100),
    ]
    bx0, by0, bx1, by1 = 2640, 390, 4660, 1960
    def _yb(v): return by1 - ((v - 60.0) / 43.0) * (by1 - by0)
    for gv in [60, 70, 80, 90, 100]:
        gy = _yb(gv)
        d.line([(bx0, gy), (bx1, gy)], fill=C_GRID, width=3)
        draw_text_right(d, bx0 - 20, gy, f"{gv}%", f_tk, C_SUB)
    draw_dashed_hline(d, bx0, bx1, _yb(90.0), C_NAVY, width=4, dash=18, gap=12)

    gwb = (bx1 - bx0) / len(aucs)
    bwb = gwb * 0.30
    for i, (lbl, v_gb, v_un) in enumerate(aucs):
        xc = bx0 + (i + 0.5) * gwb
        f5_rows.append(dict(panel="B_AUROC", group=lbl.replace("\n", " "), method="GBDT_Ordinal", val=v_gb))
        f5_rows.append(dict(panel="B_AUROC", group=lbl.replace("\n", " "), method="UniMIC-ESM2", val=v_un))
        d.rectangle([xc - bwb - 8, _yb(v_gb), xc - 8, by1], fill=C_CORAL)
        d.rectangle([xc + 8, _yb(v_un), xc + bwb + 8, by1], fill=C_TEAL)
        draw_text_center(d, xc - bwb / 2 - 8, _yb(v_gb) - 26, f"{v_gb:.1f}", load_font(32, True), C_CORAL)
        draw_text_center(d, xc + bwb / 2 + 8, _yb(v_un) - 26, f"{v_un:.1f}", load_font(32, True), C_TEAL)
        for li, part in enumerate(lbl.split("\n")):
            draw_text_center(d, xc, by1 + 48 + li * 46, part, f_lb, C_TEXT)
    d.line([(bx0, by0), (bx0, by1)], fill=C_TEXT, width=5)
    d.line([(bx0, by1), (bx1, by1)], fill=C_TEXT, width=5)
    d.rectangle([2720, 312, 2758, 342], fill=C_CORAL); d.text((2774, 304), "GBDT_Ordinal (S/R AUROC %)", font=f_tk, fill=C_TEXT)
    d.rectangle([3600, 312, 3638, 342], fill=C_TEAL); d.text((3654, 304), "UniMIC-ESM2 (S/R AUROC %)", font=load_font(38, True), fill=C_TEXT)

    # Subtle callout box for Prospective Temporal Shift inside top-right? Put clean subtitle footer!
    ec_t = t3[("E_coli", "AdaptiveTransfer_SelfTau_ProgESS")]; ec_gb = t3[("E_coli", "GBDT_Ordinal")]
    kp_t = t3[("K_pneumoniae", "AdaptiveTransfer_SelfTau_ProgESS")]; kp_gb = t3[("K_pneumoniae", "GBDT_Ordinal")]
    d.text((2560, 2125),
           f"Prospective Temporal Shift LL (EA):  E. coli (2013–2022) UniMIC {ec_t['ll']:.2f} ({ec_t['ea']*100:.1f}%) vs GBDT {ec_gb['ll']:.2f} ({ec_gb['ea']*100:.1f}%)",
           font=load_font(33, True), fill=C_NAVY)
    d.text((2560, 2178),
           f"K. pneumoniae (2011–2016) UniMIC {kp_t['ll']:.2f} ({kp_t['ea']*100:.1f}%) vs GBDT {kp_gb['ll']:.2f} ({kp_gb['ea']*100:.1f}%)",
           font=load_font(33, True), fill=C_NAVY)

    pd.DataFrame(f5_rows).to_csv(OUT / "hinh_5_data.csv", index=False)
    save_hi_res(img, "hinh_5_q1_ml_abau_temporal")


def draw_fig6(hbd_rep: dict):
    W, H = 4800, 2400
    img = Image.new("RGB", (W, H), C_WHITE)
    d = ImageDraw.Draw(img)
    f_title = load_font(72, bold=True)
    f_sub = load_font(50, bold=True)
    f_ax = load_font(44, bold=True)
    f_tk = load_font(38, bold=False)
    f_lb = load_font(38, bold=True)

    d.text((120, 60), "Figure 6. Fair-Calibrated ML Decomposition (LL vs VME) and Hyperparameter Sensitivity Plateaus",
           font=f_title, fill=C_TEXT)

    # --- Panel A: Salmonella 10 sv Fair ML (class_weight=None) vs UniMIC: LL and VME (%) ---
    d.text((120, 210), "A. Fair Unweighted ML & Representation Decomposition (Sal 10 sv)", font=f_sub, fill=C_NAVY)
    t1a = {r["arm"]: r for r in hbd_rep["t1a"]}
    items_a = [
        ("GBDT_Fair\n(Raw)", t1a["GBDT_Fair"]["ll"], t1a["GBDT_Fair"]["vme"] * 100, C_CORAL),
        ("RF_Fair\n(Raw)", t1a["RF_Fair"]["ll"], t1a["RF_Fair"]["vme"] * 100, C_AMBER),
        ("MLP_Fair\n(Raw)", t1a["MLP_Fair"]["ll"], t1a["MLP_Fair"]["vme"] * 100, C_SLATE),
        ("GBDT on\nESM2 Hom*", t1a["GBDT_on_ESM2_HomGraph"]["ll"], t1a["GBDT_on_ESM2_HomGraph"]["vme"] * 100, C_PURPLE),
        ("UniMIC-ESM2\n(SelfTau)", t1a["UniMIC_ZeroShot_SelfTau"]["ll"], t1a["UniMIC_ZeroShot_SelfTau"]["vme"] * 100, C_TEAL),
    ]
    ax0, ay0, ax1, ay1 = 260, 410, 2240, 1940
    # Dual visual: VME bars (0..55%) + LL annotation badges above!
    def _ya(v): return ay1 - (v / 56.0) * (ay1 - ay0)
    for gv in [0, 10, 20, 30, 40, 50]:
        gy = _ya(gv)
        d.line([(ax0, gy), (ax1, gy)], fill=C_GRID, width=3)
        draw_text_right(d, ax0 - 22, gy, f"{gv}%", f_tk, C_SUB)
    draw_dashed_hline(d, ax0, ax1, _ya(3.0), C_NAVY, width=4, dash=18, gap=12)

    gw = (ax1 - ax0) / len(items_a)
    bw = gw * 0.50
    f6_rows = []
    for i, (lbl, ll_v, vme_v, col) in enumerate(items_a):
        xc = ax0 + (i + 0.5) * gw
        f6_rows.append(dict(panel="A_Fair_Sal10", key=lbl.replace("\n", " "), val1=ll_v, val2=vme_v))
        d.rectangle([xc - bw / 2, _ya(vme_v), xc + bw / 2, ay1], fill=col)
        y_off = 105 if vme_v < 5.0 else 72
        draw_text_center(d, xc, _ya(vme_v) - y_off, f"VME {vme_v:.1f}%", load_font(34, True), col)
        draw_text_center(d, xc, _ya(vme_v) - (y_off - 42), f"(LL {ll_v:.2f})", load_font(32, False), C_TEXT)
        for li, part in enumerate(lbl.split("\n")):
            draw_text_center(d, xc, ay1 + 48 + li * 46, part, f_lb, C_TEXT)
    d.line([(ax0, ay0), (ax0, ay1)], fill=C_TEXT, width=5)
    d.line([(ax0, ay1), (ax1, ay1)], fill=C_TEXT, width=5)
    d.text((130, 310), "Unweighted GBDT/RF suffer 49% VME; UniMIC wins BOTH LL (p<=0.02) & VME (2.1%, dashed=3% ref)",
           font=load_font(33, True), fill=C_NAVY)

    # --- Panel B: Sensitivity Plateaus for SelfTau (lam_delta) & w_prog_ess (rho_min) ---
    d.text((2520, 210), "B. Hyperparameter Sensitivity Plateaus (4-Continent Mean)", font=f_sub, fill=C_NAVY)
    s_lam = pd.DataFrame(hbd_rep["sens_cc_lam"])
    s_rho = pd.DataFrame(hbd_rep["sens_rho"])

    # Upper sub-panel: SelfTau lam_delta -> 4-Continent LL (y: -2.45..-1.20)
    bx0, by0, bx1, by1 = 2660, 360, 4640, 1080
    lams = s_lam.lam_delta.tolist()
    lls = s_lam.ll.tolist()
    def _xl(i): return bx0 + (i / (len(lams) - 1)) * (bx1 - bx0)
    def _yl(v): return by1 - (v - (-2.45)) / (1.25) * (by1 - by0)
    for gv in [-2.4, -2.0, -1.6, -1.2]:
        gy = _yl(gv)
        d.line([(bx0, gy), (bx1, gy)], fill=C_GRID, width=3)
        draw_text_right(d, bx0 - 20, gy, f"{gv:.1f}", f_tk, C_SUB)
    pts_l = [(_xl(i), _yl(v)) for i, v in enumerate(lls)]
    for i in range(len(pts_l) - 1):
        d.line([pts_l[i], pts_l[i + 1]], fill=C_TEAL, width=10)
    for i, ((px, py), lm, lv) in enumerate(zip(pts_l, lams, lls)):
        f6_rows.append(dict(panel="B1_Sens_lam", key=f"lam={lm}", val1=lv, val2=float(s_lam.phu.iloc[i])))
        col = C_CORAL if lm == 0 else (C_NAVY if lm == 2.0 else C_TEAL)
        d.ellipse([px - 16, py - 16, px + 16, py + 16], fill=col, outline=C_WHITE, width=3)
        draw_text_center(d, px + (55 if i == 0 else 0), py - 42, f"{lv:.2f}", load_font(34, True), col)
        draw_text_center(d, px, by1 + 42, f"{lm:g}" + ("*" if lm == 2.0 else ""), f_lb, C_TEXT)
    d.line([(bx0, by0), (bx0, by1)], fill=C_TEXT, width=5)
    d.line([(bx0, by1), (bx1, by1)], fill=C_TEXT, width=5)
    draw_text_center(d, (bx0 + bx1) / 2, by1 + 100, "SelfTau Spacing Regularization λ_δ (0 = NoTau; *default 2.0)", load_font(38, True), C_TEXT)
    d.text((2540, 295), "4-Continent Mean LL (nats) — flat plateau across 16× span [0.5, 8.0]", font=load_font(34, True), fill=C_TEAL)

    # Lower sub-panel: w_prog_ess rho_min -> 4-Continent Coverage (%) & Salmonella Coverage (%)
    cx0, cy0, cx1, cy1 = 2660, 1340, 4640, 1980
    rhos = s_rho.rho_min.tolist()
    cc_c = (s_rho.cc_phu * 100.0).tolist()
    sal_c = (s_rho.sal10_cov62 * 100.0).tolist()
    def _xr(i): return cx0 + (i / (len(rhos) - 1)) * (cx1 - cx0)
    def _yr(v): return cy1 - (v - 74.0) / 22.0 * (cy1 - cy0)
    for gv in [75, 80, 85, 90, 95]:
        gy = _yr(gv)
        d.line([(cx0, gy), (cx1, gy)], fill=C_GRID, width=3)
        draw_text_right(d, cx0 - 20, gy, f"{gv}%", f_tk, C_SUB)
    draw_dashed_hline(d, cx0, cx1, _yr(90.0), C_NAVY, width=4, dash=18, gap=12)
    draw_dashed_hline(d, cx0, cx1, _yr(76.48), C_CORAL, width=4, dash=18, gap=12)
    d.text((cx1 - 600, _yr(76.48) - 44), "Unweighted 4-Cont: 76.5%", font=load_font(32, True), fill=C_CORAL)

    pts_cc = [(_xr(i), _yr(v)) for i, v in enumerate(cc_c)]
    pts_sa = [(_xr(i), _yr(v)) for i, v in enumerate(sal_c)]
    for i in range(len(pts_cc) - 1):
        d.line([pts_cc[i], pts_cc[i + 1]], fill=C_TEAL, width=9)
        d.line([pts_sa[i], pts_sa[i + 1]], fill=C_NAVY, width=8)
    for i, (rm, vc, vs) in enumerate(zip(rhos, cc_c, sal_c)):
        f6_rows.append(dict(panel="B2_Sens_rho", key=f"rho={rm}", val1=vc, val2=vs))
        d.ellipse([pts_cc[i][0] - 14, pts_cc[i][1] - 14, pts_cc[i][0] + 14, pts_cc[i][1] + 14], fill=C_TEAL, outline=C_WHITE, width=3)
        d.ellipse([pts_sa[i][0] - 14, pts_sa[i][1] - 14, pts_sa[i][0] + 14, pts_sa[i][1] + 14], fill=C_NAVY, outline=C_WHITE, width=3)
        draw_text_center(d, pts_cc[i][0] + (55 if i == 0 else 0), pts_cc[i][1] + 38, f"{vc:.1f}%", load_font(32, True), C_TEAL)
        draw_text_center(d, pts_sa[i][0] + (55 if i == 0 else 0), pts_sa[i][1] - 36, f"{vs:.1f}%", load_font(32, True), C_NAVY)
        draw_text_center(d, pts_cc[i][0], cy1 + 42, f"{rm:.2f}" + ("*" if abs(rm - 0.15) < 1e-6 else ""), f_lb, C_TEXT)
    d.line([(cx0, cy0), (cx0, cy1)], fill=C_TEXT, width=5)
    d.line([(cx0, cy1), (cx1, cy1)], fill=C_TEXT, width=5)
    draw_text_center(d, (cx0 + cx1) / 2, cy1 + 105, "w_prog_ess Unsupervised ESS Floor ρ_min (*default 0.15)", load_font(38, True), C_TEXT)
    d.text((2540, 1270), "Two-Sided Coverage (%) — Teal: 4-Continent Mean; Navy: Salmonella 10 sv (all sot=46)", font=load_font(34, True), fill=C_NAVY)

    pd.DataFrame(f6_rows).to_csv(OUT / "hinh_6_data.csv", index=False)
    save_hi_res(img, "hinh_6_fair_ml_sensitivity")


# =============================================================================
# FIGURE 7 (HBE): MODULAR QRDR/PORIN GAINS + 6-DRUG CRAB ABAU & 3RD-ORDER PAER
# =============================================================================

def draw_fig7(t6: pd.DataFrame):
    W, H = 4800, 2400
    img = Image.new("RGB", (W, H), C_WHITE)
    d = ImageDraw.Draw(img)
    f_title = load_font(68, bold=True)
    f_sub = load_font(50, bold=True)
    f_ax = load_font(42, bold=True)
    f_tk = load_font(36, bold=False)
    f_lb = load_font(34, bold=True)

    d.text((120, 58), "Figure 7. Modular QRDR/Porin Integration & Multi-Order Generalization Across 3 Bacterial Orders (HBE)",
           font=f_title, fill=C_TEXT)

    f7_rows = []

    # --- Panel A: Modular QRDR/Porin Extension (Few-Shot @100 & Prospective Temporal Shift) ---
    d.text((120, 200), "A. Modular QRDR (gyrA/parC) + Porin Gain (Held-Out LL)", font=f_sub, fill=C_NAVY)
    groups_a = [
        ("E. coli\n@100", "QRDR_E_coli_n100", "UniMIC_CDS_Only", "UniMIC_QRDR_Porin", "GBDT_Fair_QRDR_Porin", "p=1.4e-5"),
        ("K. pneumo\n@100", "QRDR_K_pneumoniae_n100", "UniMIC_CDS_Only", "UniMIC_QRDR_Porin", "GBDT_Fair_QRDR_Porin", "p=0.007"),
        ("E. coli\n2013-22", "QRDR_E_coli_Temporal", "UniMIC_CDS_ProgESS", "UniMIC_QRDR_Porin_ProgESS", None, "+0.404 nats!"),
        ("K. pneumo\n2011-16", "QRDR_K_pneumoniae_Temporal", "UniMIC_CDS_ProgESS", "UniMIC_QRDR_Porin_ProgESS", None, "+0.102 nats"),
    ]
    ax0, ay0, ax1, ay1 = 260, 410, 2260, 1950
    ymin_a, ymax_a = -1.75, -0.55
    def _ya(v): return ay1 - (v - ymin_a) / (ymax_a - ymin_a) * (ay1 - ay0)
    for gv in [-1.6, -1.4, -1.2, -1.0, -0.8, -0.6]:
        gy = _ya(gv)
        d.line([(ax0, gy), (ax1, gy)], fill=C_GRID, width=3)
        draw_text_right(d, ax0 - 20, gy, f"{gv:.1f}", f_tk, C_SUB)

    gwa = (ax1 - ax0) / len(groups_a)
    bwa = gwa * 0.23
    for i, (glbl, reg, m_cds, m_qrdr, m_gb, badge) in enumerate(groups_a):
        xc = ax0 + (i + 0.5) * gwa
        for li, part in enumerate(glbl.split("\n")):
            draw_text_center(d, xc, ay1 + 48 + li * 44, part, f_lb, C_TEXT)
        bars = []
        if m_gb is not None:
            v_gb = float(t6[(t6.regime == reg) & (t6.method == m_gb)].ll.iloc[0])
            bars.append(("GBDT+QRDR", v_gb, C_CORAL))
        v_cds = float(t6[(t6.regime == reg) & (t6.method == m_cds)].ll.iloc[0])
        v_q = float(t6[(t6.regime == reg) & (t6.method == m_qrdr)].ll.iloc[0])
        bars.append(("UniMIC CDS", v_cds, C_SLATE))
        bars.append(("UniMIC+QRDR", v_q, C_TEAL))

        nb = len(bars)
        for bi, (blbl, val, col) in enumerate(bars):
            f7_rows.append(dict(panel="A_QRDR", group=reg, method=blbl, val=val))
            xm = xc + (bi - (nb - 1) / 2.0) * (bwa + 12)
            d.rectangle([xm - bwa / 2, _ya(val), xm + bwa / 2, ay1], fill=col)
            draw_text_center(d, xm, _ya(val) - 26, f"{val:.2f}", load_font(30, True), col)
        draw_text_center(d, xc, _ya(v_q) - 76, badge, load_font(32, True), C_NAVY)

    d.line([(ax0, ay0), (ax0, ay1)], fill=C_TEXT, width=5)
    d.line([(ax0, ay1), (ax1, ay1)], fill=C_TEXT, width=5)
    lx, ly = 240, 315
    for mlbl, col in [("GBDT Fair + QRDR/Porin", C_CORAL), ("UniMIC (CDS Only)", C_SLATE), ("UniMIC + QRDR/Porin", C_TEAL)]:
        d.rectangle([lx, ly - 14, lx + 34, ly + 14], fill=col)
        d.text((lx + 44, ly - 22), mlbl, font=load_font(34, False), fill=C_TEXT)
        lx += 660
    d.text((130, 2110), "E. coli temporal (2013-22): EA 80.0%->84.3%, VME 12.6%->11.1%, AUROC 0.894->0.931; E. coli CIP VME=0.0%",
           font=load_font(33, True), fill=C_NAVY)

    # --- Panel B: Multi-Order 6-Drug CRAB A. baumannii (828 exact) & 3rd-Order P. aeruginosa (1,490 exact) ---
    d.text((2500, 200), "B. Expanded CRAB A. baumannii (6 Drugs) & 3rd-Order P. aeruginosa", font=f_sub, fill=C_NAVY)
    groups_b = [
        ("A. baumannii CRAB\n(Order 2; 6 drugs, 828 exact)", "Abau6_CRAB_n100", "Cov 89.9% | AUROC 0.902"),
        ("P. aeruginosa\n(Order 3; 6 drugs, 1,490 exact)", "Paer6_Order3_n100", "Cov 91.1% | #1 LL & AUROC"),
    ]
    meths_b = [
        ("GBDT_on_ESM2_HomGraph", "GBDT(ESM2)", C_PURPLE),
        ("GBDT_Fair", "GBDT Fair", C_CORAL),
        ("NoTau", "NoTau", C_AMBER),
        ("RF_Fair", "RF Fair", C_SLATE),
        ("UniMIC_SelfTau", "UniMIC (SelfTau)", C_TEAL),
    ]
    bx0, by0, bx1, by1 = 2640, 410, 4680, 1950
    ymin_b, ymax_b = -2.55, -0.65
    def _yb(v): return by1 - (v - ymin_b) / (ymax_b - ymin_b) * (by1 - by0)
    for gv in [-2.4, -2.0, -1.6, -1.2, -0.8]:
        gy = _yb(gv)
        d.line([(bx0, gy), (bx1, gy)], fill=C_GRID, width=3)
        draw_text_right(d, bx0 - 20, gy, f"{gv:.1f}", f_tk, C_SUB)

    gwb = (bx1 - bx0) / len(groups_b)
    bwb = gwb * 0.14
    for i, (glbl, reg, badge) in enumerate(groups_b):
        xc = bx0 + (i + 0.5) * gwb
        for li, part in enumerate(glbl.split("\n")):
            draw_text_center(d, xc, by1 + 48 + li * 44, part, f_lb, C_TEXT)
        v_top = -99.0
        for mi, (mk, mlbl, col) in enumerate(meths_b):
            val = float(t6[(t6.regime == reg) & (t6.method == mk)].ll.iloc[0])
            v_top = max(v_top, val)
            f7_rows.append(dict(panel="B_Orders", group=reg, method=mlbl, val=val))
            xm = xc + (mi - 2.0) * (bwb + 14)
            d.rectangle([xm - bwb / 2, _yb(val), xm + bwb / 2, by1], fill=col)
            draw_text_center(d, xm, _yb(val) - 26, f"{val:.2f}", load_font(29, True), col)
        draw_text_center(d, xc, _yb(v_top) - 78, badge, load_font(33, True), C_NAVY)

    d.line([(bx0, by0), (bx0, by1)], fill=C_TEXT, width=5)
    d.line([(bx0, by1), (bx1, by1)], fill=C_TEXT, width=5)
    lx, ly = 2580, 315
    for _, mlbl, col in meths_b:
        d.rectangle([lx, ly - 14, lx + 30, ly + 14], fill=col)
        d.text((lx + 38, ly - 22), mlbl, font=load_font(31, False), fill=C_TEXT)
        lx += 420
    d.text((2540, 2110), "SelfCoreDecouple: 225/225 (100%) intrinsic core precision across 4 target genera & 3 orders (0 carbapenemase FP)",
           font=load_font(33, True), fill=C_TEAL)

    pd.DataFrame(f7_rows).to_csv(OUT / "hinh_7_data.csv", index=False)
    save_hi_res(img, "hinh_7_qrdr_crab_paer")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t1, t2, t3, t4, t6, haw_rep, hax_rep, hba_rep, hbb_rep, hbc_rep, hbd_rep = build_tables()
    draw_fig1(t1, haw_rep)
    draw_fig2()
    draw_fig3(t2)
    draw_fig4(t3)
    draw_fig5(hbc_rep)
    draw_fig6(hbd_rep)
    draw_fig7(t6)
    print("DA SINH XONG 6 BANG CSV + 3 PHU LUC VA 7 HINH CONG BO TAI:", OUT)


if __name__ == "__main__":
    main()
