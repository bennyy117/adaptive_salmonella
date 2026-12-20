"""Bo sung A11: 12 bo gen Typhimurium khang AMP ma trong determinant.

Buoc 1 (can bang NCBI 882 MB, chay mot lan): trich AST va thong so lap rap.
Buoc 2: phan xu.

  .venv-string/bin/python code/gr1_reannot/run_a11.py [duong dan amr.metadata.tsv]
"""
from pathlib import Path
import csv
import sys
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_a10 as T
CO, C, OUT = T.CO, T.C, T.OUT
META = OUT / "a11_internal_meta.csv"
NAME = {"AMP": "ampicillin", "AUG": "amoxicillin-clavulanic acid", "AXO": "ceftriaxone",
        "FOX": "cefoxitin", "CHL": "chloramphenicol", "FIS": "sulfisoxazole",
        "TET": "tetracycline"}


def extract(path):
    csv.field_size_limit(10 ** 9)
    raw = pd.read_csv(OUT / "unified_raw_calls.csv", dtype=str, keep_default_na=False)
    want = dict(zip(raw[raw.cohort == "internal"].target_acc, raw[raw.cohort == "internal"].key))
    need = ["asm_stats_length_bp", "asm_stats_n_contig", "asm_stats_contig_n50",
            "AST_phenotypes", "number_drugs_tested", "asm_acc"]
    rows = []
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        col = {n: i for i, n in enumerate(next(reader))}
        for row in reader:
            if len(row) > col["AST_phenotypes"] and row[col["target_acc"]] in want:
                rows.append(dict(key=want[row[col["target_acc"]]],
                                 **{n: row[col[n]] for n in need}))
    pd.DataFrame(rows).to_csv(META, index=False)


def ast(cell, name):
    """'ampicillin=R,...' -> 'R' / 'S' / 'I' / None."""
    for tok in str(cell).strip('"').split(","):
        k, _, v = tok.strip().partition("=")
        if k == name:
            return v
    return None


def main():
    if len(sys.argv) > 1:
        extract(sys.argv[1])
    meta = pd.read_csv(META, dtype=str, keep_default_na=False).set_index("key")
    Xu, cols, lab, ser, clean = T.load()
    inn = [k for k in meta.index if k in Xu.index and ser[k] == "Typhimurium"]
    meta = meta.loc[inn]
    for c in ("asm_stats_length_bp", "asm_stats_n_contig", "asm_stats_contig_n50"):
        meta[c] = pd.to_numeric(meta[c], errors="coerce")
    print(f"{len(meta)} bo gen noi bo co dong NCBI; thieu do dai:",
          int(meta.asm_stats_length_bp.isna().sum()))
    rows = []
    for drug in CO.PRIMARY:
        cm = [c for c in cols if c in C.FAM_DRUG[drug]]
        y = lab.loc[inn, drug]
        has = Xu.loc[inn, cm].max(axis=1) > 0
        grp = pd.Series(np.where(y == 1, np.where(has, "C", "D"), np.where(y == 0, "S", "")),
                        index=inn)
        meta[f"grp_{drug}"] = grp
        meta[f"ncbi_{drug}"] = [ast(a, NAME[drug]) for a in meta.AST_phenotypes]
        for g in "DCS":
            sub = meta[grp == g]
            rows.append(dict(drug=drug, group=g, n=len(sub),
                             len_median=sub.asm_stats_length_bp.median(),
                             contig_median=sub.asm_stats_n_contig.median(),
                             n50_median=sub.asm_stats_contig_n50.median(),
                             ncbi_R=int((sub[f"ncbi_{drug}"] == "R").sum()),
                             ncbi_S=int((sub[f"ncbi_{drug}"] == "S").sum()),
                             ncbi_I=int((sub[f"ncbi_{drug}"] == "I").sum()),
                             ncbi_none=int(sub[f"ncbi_{drug}"].isna().sum())))
    tab = pd.DataFrame(rows)
    tab.to_csv(OUT / "a11_groups.csv", index=False)
    print(tab.round(0).to_string(index=False))
    meta.drop(columns="AST_phenotypes").to_csv(OUT / "a11_per_genome.csv")

    v = []
    def judge(code, value, ok, rule):
        v.append(dict(code=code, value=float(value), passed=ok, rule=rule))
    a = tab[tab.drug == "AMP"].set_index("group")
    D = meta[meta.grp_AMP == "D"]
    Cg = meta[meta.grp_AMP == "C"]
    n_rec = int(a.loc["D", "ncbi_R"] + a.loc["D", "ncbi_S"] + a.loc["D", "ncbi_I"])
    frac = a.loc["D", "ncbi_R"] / n_rec if n_rec else np.nan
    judge("A11.1", frac, "khong ket luan" if n_rec < 6 else bool(frac >= 0.8),
          f">= 0.8 trong {n_rec} bo gen co ghi")
    gap = a.loc["C", "len_median"] - a.loc["S", "len_median"]
    judge("A11.2_C_tru_S", gap, bool(gap >= 30000), ">= 30 kb")
    dS = abs(a.loc["D", "len_median"] - a.loc["S", "len_median"])
    dC = abs(a.loc["D", "len_median"] - a.loc["C", "len_median"])
    judge("A11.2_D_gan_S", dS - dC, bool(dS < dC), "|D-S| < |D-C|")
    p = mannwhitneyu(D.asm_stats_length_bp.dropna(), Cg.asm_stats_length_bp.dropna(),
                     alternative="less").pvalue
    judge("A11.2_MW_p", p, bool(p < 0.05), "< 0.05 thi 'manh'")
    v = pd.DataFrame(v)
    v.to_csv(OUT / "verdicts_A11.csv", index=False)
    print("\n===== phan xu A11 =====")
    print(v.to_string(index=False))
    print("\n12 bo gen D cua AMP:")
    show = D[["asm_stats_length_bp", "asm_stats_n_contig", "asm_stats_contig_n50", "ncbi_AMP"]
             + [f"grp_{d}" for d in CO.PRIMARY]]
    print(show.to_string())


if __name__ == "__main__":
    main()
