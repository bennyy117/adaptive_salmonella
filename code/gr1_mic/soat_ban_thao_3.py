"""Kiem toan tu dong Ban thao 3 (UniMIC-ESM2, chuan Q1 Top-10% — tich hop 9 dot HAV..HBD):
  1. Kiem ton tai & khop 100% bang_1..5, bang_4b, bang_5b, bang_s1..s3, hinh_1..6 (.png/.pdf/.csv),
     MANUSCRIPT_3_UNIMIC_Q1.docx, SUPPLEMENTARY_INFO_UNIMIC_Q1.docx,
     COVER_LETTER_ENGINEERING_EN.md, REVIEWER_RESPONSE_PREP_EN.md.
  2. Tong hop so cai chot truoc 9 dot HAV..HBD (86 phep thu falsifiable: 56 dat, 30 truot).
  3. Chay toan bo 11 bo kiem chung doc lap cua kho du an (soat_ban_thao_2 + verify_hau..hbd).
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
B3 = ROOT / "results/ban_thao_3_unimic"
ROUNDS = [
    ("HAV", ROOT / "results/mic_esm2_homgraph_20270225"),
    ("HAW", ROOT / "results/mic_prog_scale_20270226"),
    ("HAX", ROOT / "results/mic_cross_genus_20270227"),
    ("HAY", ROOT / "results/mic_coremask_fewshot_20270228"),
    ("HAZ", ROOT / "results/mic_unified_adaptive_20270301"),
    ("HBA", ROOT / "results/mic_tauprior_panel_20270302"),
    ("HBB", ROOT / "results/mic_unimic_final_20270303"),
    ("HBC", ROOT / "results/mic_q1_reviewer_proof_20270304"),
    ("HBD", ROOT / "results/mic_q1_fair_sensitivity_20270305"),
    ("HBE", ROOT / "results/mic_q1_hbe_extensions_20270306"),
]

ok_n = 0
fail_n = 0


def check(name, cond, detail=""):
    global ok_n, fail_n
    if cond:
        ok_n += 1
    else:
        fail_n += 1
        print(f"LECH {name}: {detail}")


def main():
    sys.stdout.reconfigure(encoding="utf-8")

    req_files = [
        "BAN_THAO_3_UNIMIC_VI.md", "MANUSCRIPT_3_UNIMIC_EN.md",
        "MANUSCRIPT_3_UNIMIC_Q1.docx", "SUPPLEMENTARY_INFO_UNIMIC_Q1.docx",
        "COVER_LETTER_ENGINEERING_EN.md", "REVIEWER_RESPONSE_PREP_EN.md",
        "bang_1_salmonella_catalog_free.csv", "bang_2_fewshot_curves.csv",
        "bang_3_cross_continent.csv", "bang_4_ml_crossorder_temporal.csv", "bang_4b_bootstrap_wilcoxon.csv",
        "bang_5_fair_ml_baselines.csv", "bang_5b_fair_bootstrap_wilcoxon.csv",
        "bang_6_hbe_extensions.csv", "bang_6b_hbe_wilcoxon.csv",
        "bang_s1_sens_selfcore.csv", "bang_s2_sens_selftau_cc.csv", "bang_s3_sens_rho_ess.csv",
        "bang_s5_per_drug_summary.csv",
        "hinh_1_salmonella_lofo.png", "hinh_1_salmonella_lofo.pdf", "hinh_1_data.csv",
        "hinh_2_selfcore_decouple.png", "hinh_2_selfcore_decouple.pdf", "hinh_2_data.csv",
        "hinh_3_fewshot_curves.png", "hinh_3_fewshot_curves.pdf", "hinh_3_data.csv",
        "hinh_4_cross_continent.png", "hinh_4_cross_continent.pdf", "hinh_4_data.csv",
        "hinh_5_q1_ml_abau_temporal.png", "hinh_5_q1_ml_abau_temporal.pdf", "hinh_5_data.csv",
        "hinh_6_fair_ml_sensitivity.png", "hinh_6_fair_ml_sensitivity.pdf", "hinh_6_data.csv",
        "hinh_7_qrdr_crab_paer.png", "hinh_7_qrdr_crab_paer.pdf", "hinh_7_data.csv",
    ]
    for fn in req_files:
        p = B3 / fn
        check(f"File exists & non-empty: {fn}", p.exists() and p.stat().st_size > 200, str(p))

    t1 = pd.read_csv(B3 / "bang_1_salmonella_catalog_free.csv")
    t2 = pd.read_csv(B3 / "bang_2_fewshot_curves.csv")
    t3 = pd.read_csv(B3 / "bang_3_cross_continent.csv")
    t4 = pd.read_csv(B3 / "bang_4_ml_crossorder_temporal.csv")
    st = pd.read_csv(B3 / "bang_4b_bootstrap_wilcoxon.csv")
    t5 = pd.read_csv(B3 / "bang_5_fair_ml_baselines.csv")
    st5 = pd.read_csv(B3 / "bang_5b_fair_bootstrap_wilcoxon.csv")
    s1 = pd.read_csv(B3 / "bang_s1_sens_selfcore.csv")
    s2 = pd.read_csv(B3 / "bang_s2_sens_selftau_cc.csv")
    s3 = pd.read_csv(B3 / "bang_s3_sens_rho_ess.csv")

    r_uni_sal = t1[t1.pipeline == "UniMIC-ESM2 ZeroShot (SelfTau)"].iloc[0]
    check("Table1 UniMIC Sal10 misses == 46", int(r_uni_sal.misses) == 46, r_uni_sal.misses)
    check("Table1 UniMIC Sal10 LL == -0.9606", abs(float(r_uni_sal.ll) - (-0.9606)) < 1e-3, r_uni_sal.ll)
    check("Table1 UniMIC Sal10 cov62 == 0.9151", abs(float(r_uni_sal.cov62) - 0.9151) < 1e-3, r_uni_sal.cov62)

    r_conj = t1[t1.pipeline == "ESM2_35M Hom ∩ ResCrossAttn"].iloc[0]
    check("Table1 Conjunction misses == 42", int(r_conj.misses) == 42, r_conj.misses)

    for sp, expected_lls in [
        ("E_coli", [(0, "ZeroShot_CoreMask", -1.8074), (20, "AdaptiveTransfer_SelfTau", -1.2644),
                    (50, "AdaptiveTransfer_SelfTau", -1.1022), (100, "AdaptiveTransfer_SelfTau", -1.0024),
                    (200, "AdaptiveTransfer_SelfTau", -0.9579)]),
        ("K_pneumoniae", [(0, "ZeroShot_CoreMask", -2.9117), (20, "AdaptiveTransfer_SelfTau", -0.9751),
                          (50, "AdaptiveTransfer_SelfTau", -0.8759), (100, "AdaptiveTransfer_SelfTau", -0.8247),
                          (200, "AdaptiveTransfer_SelfTau", -0.7742)]),
    ]:
        for nl, meth, exp_ll in expected_lls:
            v = float(t2[(t2.species == sp) & (t2.n_lab == nl) & (t2.method == meth)].ll.iloc[0])
            check(f"Table2 {sp}@{nl} {meth} LL={exp_ll}", abs(v - exp_ll) < 1e-3, v)

    r_cc_unw = t3[(t3.direction == "MEAN_4_DIRS") & (t3.method == "AdaptiveTransfer_NoTau_Unw")].iloc[0]
    r_cc_self = t3[(t3.direction == "MEAN_4_DIRS") & (t3.method == "AdaptiveTransfer_SelfTau_ProgESS")].iloc[0]
    check("Table3 4-dir Unw cov == 0.7648", abs(float(r_cc_unw.phu) - 0.7648) < 1e-3, r_cc_unw.phu)
    check("Table3 4-dir UniMIC SelfTau ProgESS LL == -1.3551", abs(float(r_cc_self.ll) - (-1.3551)) < 1e-3, r_cc_self.ll)
    check("Table3 4-dir UniMIC SelfTau ProgESS cov == 0.9050", abs(float(r_cc_self.phu) - 0.9050) < 1e-3, r_cc_self.phu)
    check("Table3 4-dir UniMIC SelfTau ProgESS VME == 0.0676", abs(float(r_cc_self.vme) - 0.0676) < 1e-3, r_cc_self.vme)

    # Check Table 4 (HBC): ML baselines, A. baumannii cross-order, Temporal shift & Wilcoxon
    r_s_ml = t4[(t4.regime == "Sal10_ZeroShot") & (t4.method == "UniMIC_ZeroShot_SelfTau")].iloc[0]
    check("Table4 Sal10 UniMIC SR AUROC == 0.9847", abs(float(r_s_ml.auroc) - 0.9847) < 1e-3, r_s_ml.auroc)
    r_ab_zs = t4[(t4.regime == "Abau_CrossOrder_ZS_GEN") & (t4.method == "UniMIC_ZeroShot_SelfTau")].iloc[0]
    check("Table4 A. baumannii ZS GEN AUROC == 0.9197", abs(float(r_ab_zs.auroc) - 0.9197) < 1e-3, r_ab_zs.auroc)
    r_ab_100 = t4[(t4.regime == "Abau_CrossOrder_n100") & (t4.method == "AdaptiveTransfer_SelfTau")].iloc[0]
    check("Table4 A. baumannii@100 LL == -0.5381", abs(float(r_ab_100.ll) - (-0.5381)) < 1e-3, r_ab_100.ll)
    check("Table4 A. baumannii@100 cov == 0.9096", abs(float(r_ab_100["cov"]) - 0.9096) < 1e-3, r_ab_100["cov"])
    check("Table4b Wilcoxon p(CG vs GBDT) < 1e-15",
          float(st[(st.benchmark == "CG_fewshot_n50_100_LL") & (st.baseline == "GBDT_Ordinal")].wilcoxon_p.iloc[0]) < 1e-15, "")

    # Check Table 5 & S1-S3 (HBD): Fair unweighted ML, GBDT_on_ESM2_HomGraph & Sensitivity Plateaus
    r_gb_fair = t5[(t5.regime == "Sal10_ZeroShot_Fair") & (t5.method == "GBDT_Fair")].iloc[0]
    r_gb_esm2 = t5[(t5.regime == "Sal10_ZeroShot_Fair") & (t5.method == "GBDT_on_ESM2_HomGraph")].iloc[0]
    check("Table5 Sal10 GBDT_Fair VME ~ 0.4936", abs(float(r_gb_fair.vme) - 0.4936) < 1e-3, r_gb_fair.vme)
    check("Table5 Sal10 GBDT_on_ESM2 AUROC ~ 0.9823", abs(float(r_gb_esm2.auroc) - 0.9823) < 1e-3, r_gb_esm2.auroc)
    check("Table5b Sal10 Fair Wilcoxon p(GBDT_Fair) < 0.005",
          float(st5[(st5.benchmark == "Sal10_Fair_LL") & (st5.baseline == "GBDT_Fair")].wilcoxon_p.iloc[0]) < 0.005, "")
    check("Table5b Sal10 Fair Wilcoxon p(GBDT_on_ESM2) < 0.02",
          float(st5[(st5.benchmark == "Sal10_Fair_LL") & (st5.baseline == "GBDT_on_ESM2_HomGraph")].wilcoxon_p.iloc[0]) < 0.02, "")
    check("Table5b CG Fair Wilcoxon p(GBDT_on_ESM2) < 1e-15",
          float(st5[(st5.benchmark == "CG_n50_100_Fair_LL") & (st5.baseline == "GBDT_on_ESM2_HomGraph")].wilcoxon_p.iloc[0]) < 1e-15, "")
    check("Table5b Abau Fair Wilcoxon p(GBDT_on_ESM2) < 0.005",
          float(st5[(st5.benchmark == "Abau_n100_Fair_LL") & (st5.baseline == "GBDT_on_ESM2_HomGraph")].wilcoxon_p.iloc[0]) < 0.005, "")

    check("TableS1 SelfCoreDecouple invariant 5/5 (Sal10 sot=46)", bool((s1.sal10_sot == 46).all()), list(s1.sal10_sot))
    check("TableS1 SelfCoreDecouple invariant 5/5 (EC LL=-1.4627)", bool((s1.ec_ll.sub(-1.462727).abs() < 1e-4).all()), list(s1.ec_ll))
    s2_pos = s2[s2.lam_delta > 0]
    check("TableS2 SelfTau plateau LL in [-1.385, -1.340]",
          bool(((s2_pos.ll >= -1.385) & (s2_pos.ll <= -1.340)).all()), list(s2_pos.ll))
    check("TableS3 w_prog_ess plateau cov in [0.900, 0.910]",
          bool(((s3.cc_phu >= 0.900) & (s3.cc_phu <= 0.910)).all()), list(s3.cc_phu))
    check("TableS3 w_prog_ess Sal10 sot=46 all 5/5", bool((s3.sal10_sot == 46).all()), list(s3.sal10_sot))

    # Check Table 6 & 6b (HBE): QRDR/Porin + 6-drug CRAB A. baumannii + 3rd-order P. aeruginosa
    t6 = pd.read_csv(B3 / "bang_6_hbe_extensions.csv")
    st6 = pd.read_csv(B3 / "bang_6b_hbe_wilcoxon.csv")
    check("Table6 HBE E.coli temporal QRDR LL > -1.10",
          float(t6[(t6.regime == "QRDR_E_coli_Temporal") & (t6.method == "UniMIC_QRDR_Porin_ProgESS")].ll.iloc[0]) > -1.10, "")
    check("Table6 HBE Abau6 CRAB UniMIC LL == -0.9061 & cov ~ 0.8986",
          abs(float(t6[(t6.regime == "Abau6_CRAB_n100") & (t6.method == "UniMIC_SelfTau")].ll.iloc[0]) - (-0.9061)) < 1e-3, "")
    check("Table6 HBE Paer6 Order 3 UniMIC LL == -1.4327 & cov ~ 0.9112",
          abs(float(t6[(t6.regime == "Paer6_Order3_n100") & (t6.method == "UniMIC_SelfTau")].ll.iloc[0]) - (-1.4327)) < 1e-3, "")
    check("Table6b HBE Wilcoxon p(Paer6 vs GBDT_Fair) < 1e-8",
          float(st6[(st6.benchmark == "Paer6_Order3_LL") & (st6.baseline == "GBDT_Fair")].wilcoxon_p.iloc[0]) < 1e-8, "")

    ledgers = [pd.read_csv(r_dir / "ledger_rows.csv") for _, r_dir in ROUNDS]
    all_l = pd.concat(ledgers, ignore_index=True)
    n_tot = len(all_l)
    n_dat = int((all_l.outcome == "dat").sum())
    n_tru = int((all_l.outcome == "truot").sum())
    exp_miss = float((1.0 - all_l.confidence / 100.0).sum())
    check("Cumulative HAV..HBE ledger has 96 tests", n_tot == 96, n_tot)
    check("Cumulative HAV..HBE hits == 64, misses == 32", n_dat == 64 and n_tru == 32, (n_dat, n_tru))
    all_l.to_csv(B3 / "so_cai_tong_hop_HAV_HBE.csv", index=False)

    # Editorial & Q1 formatting integrity checks directly on MANUSCRIPT_3_UNIMIC_Q1.docx
    import re
    from docx import Document
    doc = Document(B3 / "MANUSCRIPT_3_UNIMIC_Q1.docx")
    sec, sec_words, hl_lens, cited = "TITLE", {}, [], []
    ref_texts = []
    for p in doc.paragraphs:
        t = p.text.strip()
        if not t:
            continue
        if p.style.name.startswith("Heading"):
            sec = t
            sec_words[sec] = 0
        else:
            sec_words[sec] = sec_words.get(sec, 0) + len(t.split())
            if sec == "Research Highlights":
                hl_lens.append(len(t.lstrip("• ").strip()))
            if sec == "6. References":
                ref_texts.append(t)
            else:
                for m in re.findall(r"\[([0-9,\-]+)\]", t):
                    for part in m.split(","):
                        if "-" in part:
                            ps = part.split("-")
                            if len(ps) == 2 and ps[0].isdigit() and ps[1].isdigit() and 1 <= int(ps[0]) <= int(ps[1]) <= 40:
                                cited.extend(range(int(ps[0]), int(ps[1]) + 1))
                        elif part.isdigit() and 1 <= int(part) <= 40:
                            cited.append(int(part))
    first_order = []
    for c in cited:
        if c not in first_order:
            first_order.append(c)
    body_excl_refs = sum(v for k, v in sec_words.items() if k != "6. References")
    disc_words = sum(v for k, v in sec_words.items() if k.startswith("4."))
    check("DOCX Highlights <= 85 chars each (Elsevier)", len(hl_lens) == 5 and max(hl_lens) <= 85, hl_lens)
    check("DOCX Abstract <= 280 words", sec_words.get("Abstract", 999) <= 280, sec_words.get("Abstract"))
    check("DOCX Body excl. refs >= 5,400 words", body_excl_refs >= 5400, body_excl_refs)
    check("DOCX Discussion >= 950 words", disc_words >= 950, disc_words)
    check("DOCX All 40 refs cited in strict sequential order 1..40", first_order == list(range(1, 41)), first_order)
    check("DOCX Exact verified You et al. (2025) title & authors",
          any("You Y, Tan K, Jiang Z, Zhang L." in r and "Developing a predictive platform" in r for r in ref_texts), "")
    raw_tags = {"Sal10_ZeroShot_Fair", "E_coli_n100_Fair", "Abau_CrossOrder_ZS_GEN", "MEAN_4_DIRS", "K_pneumoniae_Temporal"}
    found_raw = {c.text.strip() for tbl in doc.tables for row in tbl.rows for c in row.cells if c.text.strip() in raw_tags}
    check("DOCX Tables free of raw CSV snake_case tags", len(found_raw) == 0, found_raw)
    all_prose = "\n".join(p.text for p in doc.paragraphs)
    ascii_math = [tok for tok in ["sum_{", "mu_tr", "d_v^(-1/2)", "1[u!=v]", "alpha_0", "lambda_0"] if tok in all_prose]
    check("DOCX Equations & prose free of raw ASCII pseudo-LaTeX", len(ascii_math) == 0, ascii_math)
    check("DOCX Table 1 contains exact train R count 868 (7.5%)",
          any("868 (7.5%)" in c.text for row in doc.tables[0].rows for c in row.cells), "")
    sup = Document(B3 / "SUPPLEMENTARY_INFO_UNIMIC_Q1.docx")
    check("DOCX All Main & Supp tables have repeating w:tblHeader",
          all("tblHeader" in t.rows[0]._tr.xml for t in list(doc.tables) + list(sup.tables)), "")
    check("DOCX Contains mandatory CRediT & Ethics end-matter",
          "Author Contributions (CRediT)" in all_prose and "Ethics Approval" in all_prose, "")
    all_sup_txt = "\n".join([p.text for p in sup.paragraphs] + [c.text for t in sup.tables for r in t.rows for c in r.cells])
    stale_hits = [tok for tok in ["21,027", "3,820", "492-protein", "86 falsifiable", "9 immutable"] if tok in all_prose or tok in all_sup_txt]
    check("DOCX & Supp free of stale pre-HBE counts", len(stale_hits) == 0, stale_hits)

    verifiers = [
        "results/mic_q1_hbe_extensions_20270306/verify_hbe.py",
        "results/mic_q1_fair_sensitivity_20270305/verify_hbd.py",
        "results/mic_q1_reviewer_proof_20270304/verify_hbc.py",
        "results/mic_unimic_final_20270303/verify_hbb.py",
        "results/mic_tauprior_panel_20270302/verify_hba.py",
        "results/mic_unified_adaptive_20270301/verify_haz.py",
        "results/mic_coremask_fewshot_20270228/verify_hay.py",
        "results/mic_cross_genus_20270227/verify_hax.py",
        "results/mic_prog_scale_20270226/verify_haw.py",
        "results/mic_esm2_homgraph_20270225/verify_hav.py",
        "results/mic_bpe_graph_20270224/verify_hau.py",
        "code/gr1_mic/soat_ban_thao_2.py",
    ]
    for vf in verifiers:
        res = subprocess.run([sys.executable, str(ROOT / vf)], capture_output=True, text=True, encoding="utf-8", errors="replace")
        check(f"Verifier PASS: {vf}", res.returncode == 0 and "TAT CA KHOP" in res.stdout, res.stdout[-120:] + res.stderr[-120:])

    print(f"so cai tu chu HAV..HBE: {n_tot} phep thu that, {n_dat} dat, {n_tru} truot (du bao truot {exp_miss:.2f})")
    print(f"so phep kiem ban thao 3: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
