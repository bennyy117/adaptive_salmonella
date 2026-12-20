"""Dot EF: con so hoi cuu thoi phong bao nhieu (dem thu hai muoi bay).

  /c/Python313/python.exe code/gr1_era/part_ef.py > results/gr1_era_20261214/part_ef_console.txt

Moi dinh nghia chep tu results/gr1_era_20261214/PREREGISTRATION_EF.md. Chi cham tren o cua nam 2016 tro di.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261214"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
s, _, _ = C.load()
nam = s.year
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
rows = []
for chi_mang in (False, True):
    for cach in ("a hoi cuu toan cohort", "b chuyen tiep chi kho qua khu", "c toan cohort tru chinh no"):
        o = bat = sot = sotbat = nham = nhambat = 0
        for d in K.PRIMARY:
            y = Yi[d].dropna()
            ids = [k for k in y.index if nam[k] >= 2016 and ((not chi_mang) or ALS.get(str(k), ""))]
            if not ids:
                continue
            yv = (y[ids].to_numpy() > 0)
            lu = K.rule_pred(Xi.loc[ids], CAT, d)
            fl = np.zeros(len(ids), bool)
            for i, k in enumerate(ids):
                a = ALS.get(str(k), "")
                if cach.startswith("a"):
                    ban = [j for j in y.index if ALS.get(str(j), "") == a]
                elif cach.startswith("b"):
                    ban = [j for j in y.index if ALS.get(str(j), "") == a and nam[j] < nam[k]]
                else:
                    ban = [j for j in y.index if ALS.get(str(j), "") == a and j != k]
                if ban and any((float(y[j]) > 0) != yv[i] for j in ban):
                    fl[i] = True
            o += len(ids); bat += int(fl.sum())
            s_ = yv & ~lu; n_ = (~yv) & lu
            sot += int(s_.sum()); sotbat += int((s_ & fl).sum())
            nham += int(n_.sum()); nhambat += int((n_ & fl).sum())
        rows.append(dict(chi_bo_gen_mang_allele=chi_mang, cach=cach, o=o, o_bat=bat, ti_le_bat=bat / max(o, 1),
                         bo_sot=sot, bo_sot_bat=sotbat, ti_le_bat_duoc=sotbat / max(sot, 1),
                         gia=bat / max(sotbat + nhambat, 1)))
T = pd.DataFrame(rows)
T.round(5).to_csv(OUT / "ef_ba_cach.csv", index=False)
pd.set_option("display.width", 240)
print(T.round(4).to_string(index=False))


def g(chi, pre):
    return T[(T.chi_bo_gen_mang_allele == chi) & (T.cach.str.startswith(pre))].iloc[0]


print("\n" + "=" * 30, "cham du doan")
a0, b0, c0 = g(False, "a"), g(False, "b"), g(False, "c")
a1, b1 = g(True, "a"), g(True, "b")
print(f"EF1 du doan: (a) hon (b) it nhat 0,10 -> {a0.ti_le_bat_duoc:.4f} so {b0.ti_le_bat_duoc:.4f} -> "
      f"{'dat' if a0.ti_le_bat_duoc - b0.ti_le_bat_duoc >= 0.10 else 'TRUOT'}")
giua = min(a0.ti_le_bat_duoc, b0.ti_le_bat_duoc) <= c0.ti_le_bat_duoc <= max(a0.ti_le_bat_duoc, b0.ti_le_bat_duoc)
print(f"EF2 du doan: (c) nam giua (a) va (b) -> {c0.ti_le_bat_duoc:.4f} -> {'dat' if giua else 'TRUOT'}")
print(f"EF3 du doan: gia cua (b) dat hon (a) -> {b0.gia:.1f} so {a0.gia:.1f} -> {'dat' if b0.gia > a0.gia else 'TRUOT'}")
d0 = a0.ti_le_bat_duoc - b0.ti_le_bat_duoc; d1 = a1.ti_le_bat_duoc - b1.ti_le_bat_duoc
print(f"EF4 du doan: chenh lech o ban han che lon hon -> {d1:+.4f} so {d0:+.4f} -> {'dat' if d1 > d0 else 'TRUOT'}")
