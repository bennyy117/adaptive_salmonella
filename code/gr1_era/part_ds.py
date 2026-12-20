"""Dot DS: co bao "o nay khong dang tin" dung tu sinh doi (dem thu hai muoi tu).

  /c/Python313/python.exe code/gr1_era/part_ds.py > results/gr1_era_20261211/part_ds_console.txt

Moi dinh nghia chep tu results/gr1_era_20261211/PREREGISTRATION_DS.md.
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
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
COH = {"noi bo": (Xi, Yi, pd.Series("Typhimurium", index=Yi.index)), "ngoai cohort": (Xe, Ye, sv)}


def co(X, Y, serovar, d_, chi_mang=False):
    """Tra (ids, nhan, luat goi, co bat)."""
    y = Y[d_].dropna()
    ids = [k for k in y.index if (not chi_mang) or ALS.get(str(k), frozenset())]
    yv = (y[ids].to_numpy() > 0)
    lu = K.rule_pred(X.loc[ids], CAT, d_)
    g = {}
    for i, k in enumerate(ids):
        g.setdefault((serovar.get(k, "?"), ALS.get(str(k), frozenset())), []).append(i)
    flag = np.zeros(len(ids), bool)
    for v in g.values():
        yy = yv[v]
        if yy.any() and (~yy).any():
            flag[v] = True
    return np.asarray(ids, dtype=object), yv, lu, flag


rows = []
for ten, (X, Y, serovar) in COH.items():
    for chi_mang in (False, True):
        o = bat = sot = sot_bat = nham = nham_bat = 0
        for d_ in K.PRIMARY:
            ids, yv, lu, fl = co(X, Y, serovar, d_, chi_mang)
            if not len(ids):
                continue
            o += len(ids); bat += int(fl.sum())
            s_ = yv & ~lu; n_ = (~yv) & lu
            sot += int(s_.sum()); sot_bat += int((s_ & fl).sum())
            nham += int(n_.sum()); nham_bat += int((n_ & fl).sum())
        rows.append(dict(cohort=ten, chi_bo_gen_mang_allele=chi_mang, o=o, o_bat_co=bat,
                         ti_le_bat=bat / o, bo_sot=sot, bo_sot_bat=sot_bat,
                         bat_duoc_bo_sot=sot_bat / max(sot, 1), bao_nham=nham, bao_nham_bat=nham_bat,
                         bat_duoc_bao_nham=nham_bat / max(nham, 1),
                         do_chinh_xac_co=(sot_bat + nham_bat) / max(bat, 1)))
T = pd.DataFrame(rows)
T.round(5).to_csv(OUT / "ds_co_bao.csv", index=False)
pd.set_option("display.width", 260)
print(T.round(4).to_string(index=False))

print("\n" + "=" * 30, "cham du doan")
r = T[(T.cohort == "ngoai cohort") & (~T.chi_bo_gen_mang_allele)].iloc[0]
print(f"DS1 du doan: co bat o duoi 25 phan tram tong so o -> {r.ti_le_bat:.4f} -> "
      f"{'dat' if r.ti_le_bat < 0.25 else 'TRUOT'}")
print(f"DS2 du doan: bat it nhat 70 phan tram ca bo sot -> {r.bat_duoc_bo_sot:.4f} -> "
      f"{'dat' if r.bat_duoc_bo_sot >= 0.70 else 'TRUOT'}")
print(f"DS3 du doan: bat it nhat 50 phan tram ca bao nham -> {r.bat_duoc_bao_nham:.4f} -> "
      f"{'dat' if r.bat_duoc_bao_nham >= 0.50 else 'TRUOT'}")
print(f"DS4 du doan: do chinh xac cua co duoi 0,10 -> {r.do_chinh_xac_co:.4f} -> "
      f"{'dat' if r.do_chinh_xac_co < 0.10 else 'TRUOT'}")
