"""Dot EB, phan lam sau thu hai: so contig la dau hieu sinh hoc hay dau hieu LO giai trinh tu (dem thu hai muoi sau).

Khong co du doan chot truoc.

  /c/Python313/python.exe code/gr1_era/part_eb_lo.py > results/gr1_era_20261213/part_eb_lo_console.txt
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261213"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
M = pd.read_csv(ROOT / "results/gr1_reannot_20261120/a11_internal_meta.csv", dtype={"key": str}).set_index("key")
M["asm_stats_n_contig"] = pd.to_numeric(M["asm_stats_n_contig"], errors="coerce")
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
am = set(); sot = set()
for d in K.PRIMARY:
    y = Yi[d].dropna(); lu = K.rule_pred(Xi.loc[y.index], CAT, d)
    am |= set(y.index[~lu]); sot |= set(y.index[(y.to_numpy() > 0) & ~lu])
nam = s.year.reindex(Xi.index)
ids = sorted(k for k in am if not ALS.get(str(k), ""))
yv = np.array([k in sot for k in ids])
ct = M.loc[ids, "asm_stats_n_contig"].to_numpy(dtype=float)
y_ = nam.reindex(ids).to_numpy()
print(f"nhom khong mang allele nao trong luat goi am: {len(ids)} bo gen, {int(yv.sum())} bi bo sot")
print("\nso contig trung vi theo nam:")
D = pd.DataFrame(dict(nam=y_, contig=ct, bo_sot=yv))
print(D.groupby("nam").agg(n=("contig", "size"), contig_trung_vi=("contig", "median"),
                           bo_sot=("bo_sot", "sum")).to_string())
print("\ndien tich ROC cua so contig, tinh RIENG trong tung nam co it nhat 2 ca bo sot:")
rows = []
for nm, g in D.groupby("nam"):
    if g.bo_sot.sum() >= 2 and (~g.bo_sot).sum() >= 5:
        a = roc_auc_score(g.bo_sot, g.contig)
        rows.append(dict(nam=nm, n=len(g), bo_sot=int(g.bo_sot.sum()), auc=max(a, 1 - a)))
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "eb_theo_nam.csv", index=False)
print(T.round(4).to_string(index=False) if len(T) else "  khong nam nao du dieu kien")
cu = D.nam <= 2016
print(f"\nhai thoi ky: lo 2015 toi 2016 co {int(cu.sum())} bo gen, {int(D.bo_sot[cu].sum())} bi bo sot, "
      f"trung vi contig {D.contig[cu].median():.0f}")
print(f"           lo 2017 tro di co {int((~cu).sum())} bo gen, {int(D.bo_sot[~cu].sum())} bi bo sot, "
      f"trung vi contig {D.contig[~cu].median():.0f}")
for ten, m in (("lo cu 2015 toi 2016", cu), ("lo moi 2017 tro di", ~cu)):
    g = D[m]
    if g.bo_sot.sum() >= 2:
        a = roc_auc_score(g.bo_sot, g.contig)
        print(f"  dien tich ROC trong {ten}: {max(a, 1 - a):.4f} ({int(g.bo_sot.sum())} ca bo sot tren {len(g)})")
print("\n=> doc: neu dien tich ROC trong tung nam van cao thi so contig khong phai dau hieu lo; neu tut han thi no la.")
