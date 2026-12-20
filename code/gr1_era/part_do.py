"""Dot DO: hai bo gen cung serovar va cung dung tap allele ma nhan khac nhau thi bao nhieu (dem thu hai muoi tu).

  /c/Python313/python.exe code/gr1_era/part_do.py > results/gr1_era_20261211/part_do_console.txt

Moi dinh nghia chep tu results/gr1_era_20261211/PREREGISTRATION_DO.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261211"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")
d = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def tap(x):
    if not isinstance(x, str):
        return frozenset()
    return frozenset({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO)


ALS = dict(zip(d.key.astype(str), d.AMR_genotypes.map(tap)))
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, sv = K.load_external()
COH = {"noi bo": (Yi, pd.Series("Typhimurium", index=Yi.index)), "ngoai cohort": (Ye, sv)}

rows = []
for ten, (Y, serovar) in COH.items():
    for bo_trong in (False, True):
        for d_ in K.PRIMARY:
            y = Y[d_].dropna()
            grp = {}
            for k in y.index:
                a = ALS.get(str(k), frozenset())
                if bo_trong and not a:
                    continue
                grp.setdefault((serovar.get(k, "?"), a), []).append(float(y[k]) > 0)
            cap = lech = 0
            for v in grp.values():
                n1 = int(sum(v)); n0 = len(v) - n1
                cap += len(v) * (len(v) - 1) // 2
                lech += n1 * n0
            rows.append(dict(cohort=ten, bo_nhom_trong=bo_trong, thuoc=d_, n_nhom=len(grp),
                             so_cap=cap, cap_lech=lech, ti_le=lech / cap if cap else np.nan))
T = pd.DataFrame(rows)
T.round(6).to_csv(OUT / "do_sinh_doi.csv", index=False)
pd.set_option("display.width", 220)
print(T[~T.bo_nhom_trong].round(5).to_string(index=False))
G = T.groupby(["cohort", "bo_nhom_trong"]).agg(so_cap=("so_cap", "sum"), cap_lech=("cap_lech", "sum"))
G["ti_le"] = G.cap_lech / G.so_cap
print("\ngop bay thuoc chinh:\n" + G.round(6).to_string())
print("\nsan cua dot AZ (131 cap BioSample cung asm_acc): 0,0033")

print("\n" + "=" * 30, "cham du doan")
r_ng = float(G.loc[("ngoai cohort", False), "ti_le"]); r_noi = float(G.loc[("noi bo", False), "ti_le"])
r_ng_bo = float(G.loc[("ngoai cohort", True), "ti_le"])
print(f"DO1 du doan: ngoai cohort cao hon 0,0033 -> {r_ng:.5f} -> {'dat' if r_ng > 0.0033 else 'TRUOT'}")
print(f"DO2 du doan: duoi 0,10 -> {r_ng:.5f} -> {'dat' if r_ng < 0.10 else 'TRUOT'}")
print(f"DO3 du doan: bo nhom trong allele thi ti le cao hon -> {r_ng_bo:.5f} so {r_ng:.5f} -> "
      f"{'dat' if r_ng_bo > r_ng else 'TRUOT'}")
print(f"DO4 du doan: noi bo thap hon ngoai cohort -> {r_noi:.5f} so {r_ng:.5f} -> {'dat' if r_noi < r_ng else 'TRUOT'}")
