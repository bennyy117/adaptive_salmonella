"""Chep lai cac con so trong SUMMARY_VI.md roi tinh lai tu CSV.

Neu van ban lech khoi du lieu thi kiem tra nay truot. Cung kieu voi
`code/gr1_lineage/test_lineage.py` cua giai doan 2.

  .venv-string/bin/python code/gr1_scaling/test_summary_numbers.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohort as CO
from summarise import cell_means, paired, boot_mean  # noqa: F401

OUT = CO.OUT
DOC = (OUT / "SUMMARY_VI.md").read_text()
P = CO.PRIMARY


def vn(value, places=4):
    """0.0078 -> '0,0078', dung dau phay thap phan nhu van ban."""
    return f"{value:.{places}f}".replace(".", ",")


def main():
    curve = pd.read_csv(OUT / "curve_family.csv")
    curve = curve[curve.drug.isin(P)]
    ref = pd.read_csv(OUT / "reference_family.csv")
    ref = ref[ref.drug.isin(P)]
    per_drug = pd.read_csv(OUT / "per_drug_rule.csv")
    per_drug = per_drug[per_drug.space == "family"]
    sens = pd.read_csv(OUT / "catalog_sensitivity.csv")
    weights = pd.read_csv(OUT / "family_weights.csv")
    internal = pd.read_csv(OUT / "internal_secondary.csv")
    artifact = pd.read_csv(OUT / "label_artifact_check.csv")
    vme = pd.read_csv(OUT / "vme_curve_diff.csv")

    def armB(level, metric="ap"):
        sub = curve[(curve.arm == "B") & (curve.budget.astype(str) == level)]
        return sub.groupby(["drug", "serovar"])[metric].mean().mean()

    def armA(K, metric="ap"):
        sub = curve[(curve.arm == "A") & (curve.K == K)]
        return sub.groupby(["drug", "serovar"])[metric].mean().mean()

    def reference(name, metric="ap"):
        return ref[ref.reference == name][metric].mean()

    ball, b700, b175 = armB("all"), armB("700"), armB("175")
    checks = [
        ("ket luan Mot, chenh 700 len tat ca", ball - b700, 4),
        ("nhanh A K=7", armA(7), 4),
        ("nhanh A K=1", armA(1), 4),
        ("nhanh A K=4", armA(4), 4),
        ("ket luan Hai, chenh K=1 len K=7", armA(7) - armA(1), 4),
        ("nhanh B 175", b175, 4),
        ("nhanh B 350", armB("350"), 4),
        ("nhanh B 700", b700, 4),
        ("nhanh B 1400", armB("1400"), 4),
        ("nhanh B tat ca", ball, 4),
        ("nhanh B 175 VME", armB("175", "vme"), 4),
        ("nhanh B tat ca VME", armB("all", "vme"), 4),
        ("nhanh B 175 F1", armB("175", "f1"), 4),
        ("nhanh A K=1 VME", armA(1, "vme"), 4),
        ("nhanh A K=7 VME", armA(7, "vme"), 4),
        ("tran trong serovar", reference("in_serovar_ceiling"), 4),
        ("luat tra catalog", reference("rule_catalog"), 4),
        ("chung am ti le nen", reference("prevalence"), 4),
        ("tran trong serovar F1", reference("in_serovar_ceiling", "f1"), 4),
        ("do nhay catalog FIS ngoai", sens[sens.drug == "FIS"].sens_catalog_ngoai.iloc[0], 4),
        ("do nhay catalog CHL ngoai", sens[sens.drug == "CHL"].sens_catalog_ngoai.iloc[0], 4),
        ("trong so sul huan luyen ngoai",
         weights[weights.family == "sul"].w_ngoai.iloc[0], 3),
        ("trong so sul huan luyen noi bo",
         weights[weights.family == "sul"].w_noi_bo.iloc[0], 3),
        ("chuyen vao Typhimurium, trung binh",
         internal[internal.test == "giu_Typhimurium"].ap_external_only.mean(), 4),
        ("tran trong cohort noi bo",
         internal[internal.test == "giu_Typhimurium"].ap_ceiling.mean(), 4),
        ("luat tren cohort noi bo",
         internal[internal.test == "giu_Typhimurium"].ap_rule.mean(), 4),
        ("them Typhimurium vao tap cho",
         internal[internal.test == "them_Typhimurium"].delta.mean(), 4),
        ("VME FIS khi chuyen vao",
         internal[(internal.test == "giu_Typhimurium")
                  & (internal.drug == "FIS")].vme_external_only.iloc[0], 4),
        ("chenh F1 tu 175 len tat ca",
         vme[(vme.metric == "f1") & (vme.so_voi.astype(str) == "175")].delta_tat_ca_tru_muc_nay.iloc[0], 4),
        ("chenh VME tu 175 len tat ca",
         -vme[(vme.metric == "vme") & (vme.so_voi.astype(str) == "175")].delta_tat_ca_tru_muc_nay.iloc[0], 4),
        ("chenh VME tu 700 len tat ca",
         -vme[(vme.metric == "vme") & (vme.so_voi.astype(str) == "700")].delta_tat_ca_tru_muc_nay.iloc[0], 4),
        ("hoc tru luat, FIS", per_drug[per_drug.drug == "FIS"].delta.iloc[0], 4),
        ("hoc tru luat, AMP", per_drug[per_drug.drug == "AMP"].delta.iloc[0], 4),
        ("luat o FOX", per_drug[per_drug.drug == "FOX"].ap_rule.iloc[0], 4),
        ("hoc o FOX", per_drug[per_drug.drug == "FOX"].ap_learned.iloc[0], 4),
        ("CHL Anatum do nhay",
         artifact[(artifact.drug == "CHL") & (artifact.serovar == "Anatum")].sens_all.iloc[0], 3),
        ("CHL Enteritidis do nhay",
         artifact[(artifact.drug == "CHL")
                  & (artifact.serovar == "Enteritidis")].sens_all.iloc[0], 3),
    ]
    missing = []
    for name, value, places in checks:
        text = vn(value, places)
        if text not in DOC:
            missing.append(f"{name}: tinh ra {text}, khong thay trong van ban")
    # ti le phan tram va hai con so ty le mang sul
    extras = [("96,9", b175 / ball * 100, 1), ("91,0", armA(1) / ball * 100, 1)]
    for shown, value, places in extras:
        if f"{value:.{places}f}".replace(".", ",") != shown:
            missing.append(f"ti le {shown} tinh lai thanh {value:.{places}f}")
    if missing:
        print(f"TRUOT {len(missing)} con so")
        for line in missing:
            print("  " + line)
        raise SystemExit(1)
    print(f"{len(checks) + len(extras)} con so trong SUMMARY_VI.md khop voi CSV")


if __name__ == "__main__":
    main()
