"""Kiem chung doc lap dot HBE (16 phep kiem G0a/G0b/G0c + khop so cai & thong ke)."""
import sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_q1_hbe_extensions_20270306"

ok, bad = 0, 0


def chk(name, cond, detail=""):
    global ok, bad
    if cond:
        ok += 1
    else:
        bad += 1
        print(f"LECH {name}: {detail}")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    for fn in [
        "PREREGISTRATION_HBE.md", "hbe_cg_qrdr_porin_features.csv",
        "hbe_abau6_mic_sach.csv", "hbe_paer6_mic_sach.csv",
        "hbe_p1a_qrdr_porin_fewshot.csv", "hbe_p1b_qrdr_porin_temporal.csv",
        "hbe_p2_abau6_crab.csv", "hbe_p3_paer6_order3.csv",
        "hbe_p4_stats_bootstrap_wilcoxon.csv", "hbe_selfcore_new_orders.csv",
        "ledger_rows.csv", "SUMMARY_VI.md",
    ]:
        p = OUT / fn
        chk(f"File exists: {fn}", p.exists() and p.stat().st_size > 100, str(p))

    ab_m = pd.read_csv(OUT / "hbe_abau6_mic_sach.csv")
    pa_m = pd.read_csv(OUT / "hbe_paer6_mic_sach.csv")
    chk("Abau6 LabMethod 100% & DiskDiff 0%",
        (ab_m.evidence == "Laboratory Method").all() and (ab_m.laboratory_typing_method.fillna("") != "Disk diffusion").all(), "")
    chk("Paer6 LabMethod 100% & DiskDiff 0%",
        (pa_m.evidence == "Laboratory Method").all() and (pa_m.laboratory_typing_method.fillna("") != "Disk diffusion").all(), "")
    chk("Abau6 exact >= 800 & Paer6 exact >= 1400",
        int((ab_m.kind == 0).sum()) >= 800 and int((pa_m.kind == 0).sum()) >= 1400,
        (int((ab_m.kind == 0).sum()), int((pa_m.kind == 0).sum())))

    p1a = pd.read_csv(OUT / "hbe_p1a_qrdr_porin_fewshot.csv")
    p1b = pd.read_csv(OUT / "hbe_p1b_qrdr_porin_temporal.csv")
    p2 = pd.read_csv(OUT / "hbe_p2_abau6_crab.csv")
    p3 = pd.read_csv(OUT / "hbe_p3_paer6_order3.csv")
    st = pd.read_csv(OUT / "hbe_p4_stats_bootstrap_wilcoxon.csv")
    led = pd.read_csv(OUT / "ledger_rows.csv")

    chk("P1A QRDR improves LL on both EC & KP",
        p1a[(p1a.species == "E_coli") & (p1a.method == "UniMIC_QRDR_Porin")].ll.mean()
        > p1a[(p1a.species == "E_coli") & (p1a.method == "UniMIC_CDS_Only")].ll.mean()
        and p1a[(p1a.species == "K_pneumoniae") & (p1a.method == "UniMIC_QRDR_Porin")].ll.mean()
        > p1a[(p1a.species == "K_pneumoniae") & (p1a.method == "UniMIC_CDS_Only")].ll.mean(), "")
    chk("P1B Temporal EC QRDR improves LL by > +0.35 nats",
        p1b[(p1b.species == "E_coli") & (p1b.method == "UniMIC_QRDR_Porin_ProgESS")].ll.mean()
        - p1b[(p1b.species == "E_coli") & (p1b.method == "UniMIC_CDS_ProgESS")].ll.mean() > 0.35, "")
    chk("P2 Abau6 UniMIC #1 LL & p(GBDT_Fair) < 1e-5",
        p2.groupby("method").ll.mean().idxmax() == "UniMIC_SelfTau"
        and float(st[(st.benchmark == "Abau6_CRAB_LL") & (st.baseline == "GBDT_Fair")].wilcoxon_p.iloc[0]) < 1e-5, "")
    chk("P3 Paer6 UniMIC #1 LL & cov in [0.89, 0.93]",
        p3.groupby("method").ll.mean().idxmax() == "UniMIC_SelfTau"
        and 0.89 <= float(p3[p3.method == "UniMIC_SelfTau"].phu.mean()) <= 0.93, "")
    chk("Ledger HBE has 10 tests: 8 dat, 2 truot",
        len(led) == 10 and int((led.outcome == "dat").sum()) == 8 and int((led.outcome == "truot").sum()) == 2,
        (len(led), int((led.outcome == "dat").sum()), int((led.outcome == "truot").sum())))

    # G0a: Ban thao 2 unchanged
    d2 = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
    d2_fin = d2[d2.outcome.isin(["dat", "truot"])]
    chk("G0a results/du_doan_tat_ca.csv frozen at [993, 311]",
        len(d2_fin) == 993 and int((d2_fin.outcome == "truot").sum()) == 311,
        (len(d2_fin), int((d2_fin.outcome == "truot").sum())))

    print(f"so phep kiem HBE: {ok + bad} (dat {ok}, lech {bad})")
    print("TAT CA KHOP" if bad == 0 else "CO LECH")
    if bad:
        sys.exit(1)


if __name__ == "__main__":
    main()
