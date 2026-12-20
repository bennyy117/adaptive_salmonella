"""Dot EA: bo gen luat bo sot co ngan hon chinh sinh doi cua no khong (dem thu hai muoi sau).

  /c/Python313/python.exe code/gr1_era/part_ea.py > results/gr1_era_20261213/part_ea_console.txt

Moi dinh nghia chep tu results/gr1_era_20261213/PREREGISTRATION_EA.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261213"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
M = pd.read_csv(ROOT / "results/gr1_reannot_20261120/a11_internal_meta.csv", dtype={"key": str}).set_index("key")
for c in ("asm_stats_length_bp", "asm_stats_n_contig", "asm_stats_contig_n50"):
    M[c] = pd.to_numeric(M[c], errors="coerce")
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
sot = set()
for d in K.PRIMARY:
    y = Yi[d].dropna(); lu = K.rule_pred(Xi.loc[y.index], CAT, d)
    sot |= set(y.index[(y.to_numpy() > 0) & ~lu])
sot = sorted(sot)
print(f"so bo gen bi luat bo sot o it nhat mot thuoc: {len(sot)}")
nhom = {}
for k in Xi.index:
    nhom.setdefault(ALS.get(str(k), ""), []).append(k)
COT = ["asm_stats_length_bp", "asm_stats_n_contig", "asm_stats_contig_n50"]
rows = []
for k in sot:
    anh_em = [j for j in nhom[ALS.get(str(k), "")] if j != k]
    r = dict(bo_gen=k, tap_allele=ALS.get(str(k), "(trong)"), co_nhom=len(anh_em))
    for c in COT:
        r[c] = float(M.at[k, c]) if k in M.index else np.nan
        r[f"{c}_trung_vi_nhom"] = float(M.loc[anh_em, c].median()) if anh_em else np.nan
        r[f"{c}_hieu"] = r[c] - r[f"{c}_trung_vi_nhom"]
    rows.append(r)
T = pd.DataFrame(rows)
T.round(2).to_csv(OUT / "ea_sinh_doi_lap_rap.csv", index=False)
pd.set_option("display.width", 240)
print(T[["bo_gen", "co_nhom", "asm_stats_length_bp", "asm_stats_length_bp_trung_vi_nhom",
         "asm_stats_length_bp_hieu", "asm_stats_n_contig_hieu"]].round(1).to_string(index=False))
du = T[T.co_nhom >= 2]
print(f"\nso bo gen co nhom sinh doi tu hai bo gen khac tro len: {len(du)} tren {len(T)}")
h = du.asm_stats_length_bp_hieu.dropna()
hc = du.asm_stats_n_contig_hieu.dropna()
print(f"hieu do dai: trung vi {h.median():.0f} bp, so am {int((h < 0).sum())} tren {len(h)}")
print(f"hieu so contig: trung vi {hc.median():.1f}, so am {int((hc < 0).sum())} tren {len(hc)}")
p = wilcoxon(h, alternative="less").pvalue if len(h) >= 5 else np.nan
print(f"Wilcoxon dau hang mot phia (ngan hon): p = {p:.4g}")
print(f"\nde doi chieu, dot A11: nhom D (12 bo gen AMP) trung vi 4.844.877 bp, nhom C 5.005.276 bp, nhom S 4.873.894 bp")

print("\n" + "=" * 30, "cham du doan")
print(f"EA1 du doan: trung vi hieu do dai la so am -> {h.median():.0f} -> {'dat' if h.median() < 0 else 'TRUOT'}")
print(f"EA2 du doan: Wilcoxon mot phia p duoi 0,05 -> {p:.4g} -> {'dat' if p < 0.05 else 'TRUOT'}")
print(f"EA3 du doan: trung vi hieu so contig la so am -> {hc.median():.1f} -> {'dat' if hc.median() < 0 else 'TRUOT'}")
print(f"EA4 du doan: it nhat 15 bo gen co nhom tu hai bo gen khac tro len -> {len(du)} -> "
      f"{'dat' if len(du) >= 15 else 'TRUOT'}")
