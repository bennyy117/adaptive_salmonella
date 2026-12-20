"""Dot EB, phan lam sau: so contig co con tach duoc khi chi xet bo gen KHONG mang allele nao (dem thu hai muoi sau).

Khong co du doan chot truoc. Nhom luat goi am cho mot thuoc van co the mang gene cua thuoc khac, nen so contig
co the chi dang do chuyen "co mang yeu to di dong hay khong". Tep nay loai cho ay.

  /c/Python313/python.exe code/gr1_era/part_eb_nhieu.py > results/gr1_era_20261213/part_eb_nhieu_console.txt
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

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
COT = ["asm_stats_length_bp", "asm_stats_n_contig", "asm_stats_contig_n50"]
for c in COT:
    M[c] = pd.to_numeric(M[c], errors="coerce")
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
am = set(); sot = set()
for d in K.PRIMARY:
    y = Yi[d].dropna(); lu = K.rule_pred(Xi.loc[y.index], CAT, d)
    am |= set(y.index[~lu]); sot |= set(y.index[(y.to_numpy() > 0) & ~lu])
rows = []
for ten, loc in (("moi bo gen luat goi am", lambda k: True),
                 ("chi bo gen KHONG mang allele nao", lambda k: not ALS.get(str(k), "")),
                 ("chi bo gen CO mang allele", lambda k: bool(ALS.get(str(k), "")))):
    ids = sorted(k for k in am if loc(k))
    yv = np.array([k in sot for k in ids])
    if yv.sum() < 3 or (~yv).sum() < 3:
        rows.append(dict(nhom=ten, n=len(ids), duong=int(yv.sum()), **{c: np.nan for c in COT}))
        continue
    r = dict(nhom=ten, n=len(ids), duong=int(yv.sum()))
    for c in COT:
        v = M.loc[ids, c].to_numpy(dtype=float); ok = ~np.isnan(v)
        a = roc_auc_score(yv[ok], v[ok]); r[c] = max(a, 1 - a)
    rows.append(r)
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "eb_nhieu.csv", index=False)
pd.set_option("display.width", 220)
print(T.round(4).to_string(index=False))
print("\nso contig trung vi theo nhom:")
for ten, loc in (("khong mang allele, bi bo sot", lambda k: not ALS.get(str(k), "") and k in sot),
                 ("khong mang allele, khong bi bo sot", lambda k: not ALS.get(str(k), "") and k not in sot),
                 ("co mang allele, trong nhom luat goi am", lambda k: bool(ALS.get(str(k), "")) and k in am)):
    ids = [k for k in am if loc(k)]
    if ids:
        print(f"  {ten}: n {len(ids)}, trung vi contig {M.loc[ids, 'asm_stats_n_contig'].median():.0f}, "
              f"trung vi do dai {M.loc[ids, 'asm_stats_length_bp'].median():.0f}")
print("\n=> doc: neu dien tich ROC tut han khi chi xet bo gen khong mang allele nao, thi 0,76 cua dot EB phan lon la")
print("   do contig dang do chuyen co mang yeu to di dong hay khong, khong phai do chat luong lap rap.")
