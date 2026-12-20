"""Dot EB: co co nao khong can nhan bao duoc cho luat se hong khong (dem thu hai muoi sau).

  /c/Python313/python.exe code/gr1_era/part_eb.py > results/gr1_era_20261213/part_eb_console.txt

Moi dinh nghia chep tu results/gr1_era_20261213/PREREGISTRATION_EB.md.
"""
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
k150 = s.k150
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
    am |= set(y.index[~lu])
    sot |= set(y.index[(y.to_numpy() > 0) & ~lu])
ids = sorted(am)
yv = np.array([k in sot for k in ids])
print(f"nhom luat goi am gop bay thuoc: {len(ids)} bo gen, trong do bi bo sot o it nhat mot thuoc: {int(yv.sum())}")
F = M.loc[ids, COT].copy()
cl = k150.reindex(ids)
Z = pd.DataFrame(index=ids)
for c in COT:
    g = F[c].groupby(cl.values)
    med = g.transform("median"); mad = g.transform(lambda v: (v - v.median()).abs().median())
    Z[c] = (F[c].to_numpy() - med.to_numpy()) / np.where(mad.to_numpy() > 0, mad.to_numpy(), np.nan)
rows = []
for ten, D in (("tho", F), ("chuan hoa trong cum k150", Z)):
    for c in COT:
        v = D[c].to_numpy(dtype=float)
        ok = ~np.isnan(v)
        a = roc_auc_score(yv[ok], v[ok])
        rows.append(dict(ban=ten, dac_trung=c, n_dung_duoc=int(ok.sum()),
                         auc=max(a, 1 - a), chieu="cao hon thi de bo sot" if a >= 0.5 else "thap hon thi de bo sot"))
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "eb_co_khong_can_nhan.csv", index=False)
pd.set_option("display.width", 220)
print("\n" + T.round(4).to_string(index=False))
tho = T[(T.ban == "tho") & (T.dac_trung == "asm_stats_length_bp")].auc.iloc[0]
cu = T[(T.ban != "tho") & (T.dac_trung == "asm_stats_length_bp")].auc.iloc[0]
ct = T[(T.ban == "tho") & (T.dac_trung == "asm_stats_n_contig")].auc.iloc[0]

print("\n" + "=" * 30, "cham du doan")
print(f"EB1 du doan: do dai lap rap tho duoi 0,70 -> {tho:.4f} -> {'dat' if tho < 0.70 else 'TRUOT'}")
print(f"EB2 du doan: ban chuan hoa cao hon ban tho it nhat 0,05 -> {cu:.4f} so {tho:.4f} -> "
      f"{'dat' if cu - tho >= 0.05 else 'TRUOT'}")
mx = float(T.auc.max())
print(f"EB3 du doan: khong dac trung nao dat 0,80 -> cao nhat {mx:.4f} "
      f"({T.loc[T.auc.idxmax(), 'dac_trung']}, {T.loc[T.auc.idxmax(), 'ban']}) -> {'dat' if mx < 0.80 else 'TRUOT'}")
print(f"EB4 du doan: so contig tho duoi 0,60 -> {ct:.4f} -> {'dat' if ct < 0.60 else 'TRUOT'}")
