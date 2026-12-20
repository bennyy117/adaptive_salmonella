"""Dot EE: phep hau kiem co chay duoc khi chi co du lieu qua khu khong (dem thu hai muoi bay).

  /c/Python313/python.exe code/gr1_era/part_ee.py > results/gr1_era_20261214/part_ee_console.txt

Moi dinh nghia chep tu results/gr1_era_20261214/PREREGISTRATION_EE.md.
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
NAM = sorted(int(v) for v in nam.unique())
rows = []
for chi_mang in (False, True):
    for Y in NAM[1:]:
        kho_ids = [k for k in Xi.index if nam[k] < Y]
        o = bat = sot = sotbat = nham = nhambat = 0
        for d in K.PRIMARY:
            y = Yi[d].dropna()
            kho = {}
            for k in y.index:
                if nam[k] < Y:
                    kho.setdefault(ALS.get(str(k), ""), set()).add(float(y[k]) > 0)
            ids = [k for k in y.index if nam[k] == Y and ((not chi_mang) or ALS.get(str(k), ""))]
            if not ids:
                continue
            yv = (y[ids].to_numpy() > 0)
            lu = K.rule_pred(Xi.loc[ids], CAT, d)
            fl = np.array([(ALS.get(str(k), "") in kho) and ((not yv[i]) in kho[ALS.get(str(k), "")])
                           for i, k in enumerate(ids)])
            o += len(ids); bat += int(fl.sum())
            s_ = yv & ~lu; n_ = (~yv) & lu
            sot += int(s_.sum()); sotbat += int((s_ & fl).sum())
            nham += int(n_.sum()); nhambat += int((n_ & fl).sum())
        rows.append(dict(chi_bo_gen_mang_allele=chi_mang, nam=Y, kho=len(kho_ids), o=o, o_bat=bat,
                         ti_le_bat=bat / max(o, 1), bo_sot=sot, bo_sot_bat=sotbat, bao_nham=nham,
                         bao_nham_bat=nhambat,
                         gia=bat / max(sotbat + nhambat, 1)))
T = pd.DataFrame(rows)
T.round(5).to_csv(OUT / "ee_co_chuyen_tiep.csv", index=False)
pd.set_option("display.width", 240)
for chi in (False, True):
    q = T[T.chi_bo_gen_mang_allele == chi]
    print(f"\n{'chi bo gen mang allele' if chi else 'moi bo gen'}:")
    print(q.drop(columns="chi_bo_gen_mang_allele").round(4).to_string(index=False))
    print(f"  gop: o {int(q.o.sum())}, bat {int(q.o_bat.sum())} ({q.o_bat.sum()/q.o.sum():.4f}), "
          f"bo sot {int(q.bo_sot.sum())}, bat duoc {int(q.bo_sot_bat.sum())} "
          f"({q.bo_sot_bat.sum()/max(q.bo_sot.sum(),1):.4f}), gia {q.o_bat.sum()/max(q.bo_sot_bat.sum()+q.bao_nham_bat.sum(),1):.1f}")
k0 = T[~T.chi_bo_gen_mang_allele]
ti = k0.bo_sot_bat.sum() / max(k0.bo_sot.sum(), 1)
dau = k0[k0.nam == NAM[1]]
cuoi = k0[k0.nam >= NAM[-3]]
print("\nde doi chieu, dot DS hoi cuu tren toan cohort: bat 36 tren 38 (0,9474), gia 153,3")

print("\n" + "=" * 30, "cham du doan")
print(f"EE1 du doan: ti le bat duoc thap hon 0,9474 cua ban hoi cuu -> {ti:.4f} -> {'dat' if ti < 0.9474 else 'TRUOT'}")
print(f"EE2 du doan: van bat duoc it nhat mot nua -> {ti:.4f} -> {'dat' if ti >= 0.50 else 'TRUOT'}")
a = dau.bo_sot_bat.sum() / max(dau.bo_sot.sum(), 1); b = cuoi.bo_sot_bat.sum() / max(cuoi.bo_sot.sum(), 1)
print(f"EE3 du doan: ba nam cuoi bat duoc nhieu hon nam dau -> {b:.4f} so {a:.4f} -> {'dat' if b > a else 'TRUOT'}")
nmax = int(k0.sort_values("bo_sot", ascending=False).nam.iloc[0])
print(f"EE4 du doan: nam nhieu ca bo sot nhat la 2016 -> {nmax} -> {'dat' if nmax == 2016 else 'TRUOT'}")
