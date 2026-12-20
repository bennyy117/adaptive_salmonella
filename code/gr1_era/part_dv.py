"""Dot DV: co hau kiem co dung duoc khi ban giong het nam o cohort khac khong (dem thu hai muoi lam).

  /c/Python313/python.exe code/gr1_era/part_dv.py > results/gr1_era_20261212/part_dv_console.txt

Moi dinh nghia chep tu results/gr1_era_20261212/PREREGISTRATION_DV.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261212"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")
d = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


ALS = dict(zip(d.key.astype(str), d.AMR_genotypes.map(tap)))
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, sv = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
COH = {"noi bo": (Xi, Yi), "ngoai cohort": (Xe, Ye)}

rows = []
for dich, nguon in (("ngoai cohort", "noi bo"), ("noi bo", "ngoai cohort")):
    Xd, Yd = COH[dich]; Xn, Yn = COH[nguon]
    for chi_mang in (False, True):
        o = bat = sot = sotbat = nham = nhambat = 0
        for d_ in K.PRIMARY:
            yn = Yn[d_].dropna()
            kho = {}
            for k in yn.index:
                kho.setdefault(ALS.get(str(k), ""), set()).add(float(yn[k]) > 0)
            yd = Yd[d_].dropna()
            ids = [k for k in yd.index if (not chi_mang) or ALS.get(str(k), "")]
            if not ids:
                continue
            yv = (yd[ids].to_numpy() > 0)
            lu = K.rule_pred(Xd.loc[ids], CAT, d_)
            fl = np.array([(ALS.get(str(k), "") in kho) and ((not yv[i]) in kho[ALS.get(str(k), "")])
                           for i, k in enumerate(ids)])
            o += len(ids); bat += int(fl.sum())
            s_ = yv & ~lu; n_ = (~yv) & lu
            sot += int(s_.sum()); sotbat += int((s_ & fl).sum())
            nham += int(n_.sum()); nhambat += int((n_ & fl).sum())
        rows.append(dict(cham_o=dich, tra_vao=nguon, chi_bo_gen_mang_allele=chi_mang, o=o, o_bat=bat,
                         ti_le_bat=bat / o, bo_sot=sot, bo_sot_bat=sotbat, bat_duoc_bo_sot=sotbat / max(sot, 1),
                         bao_nham=nham, bao_nham_bat=nhambat,
                         do_chinh_xac=(sotbat + nhambat) / max(bat, 1)))
T = pd.DataFrame(rows)
T.round(5).to_csv(OUT / "dv_co_cheo.csv", index=False)
pd.set_option("display.width", 260)
print(T.round(4).to_string(index=False))
print("\nde doi chieu, dot DS (cung cohort, co dieu kien cung serovar): ngoai cohort bat 0,2169 va bat duoc 0,8148;")
print("ban han che bat 0,0644 va bat duoc 0,6552")

print("\n" + "=" * 30, "cham du doan")
ng = T[(T.cham_o == "ngoai cohort") & (~T.chi_bo_gen_mang_allele)].iloc[0]
noi = T[(T.cham_o == "noi bo") & (~T.chi_bo_gen_mang_allele)].iloc[0]
print(f"DV1 du doan: co cheo bat duoc it nhat 50 phan tram ca bo sot ngoai cohort -> {ng.bat_duoc_bo_sot:.4f} -> "
      f"{'dat' if ng.bat_duoc_bo_sot >= 0.50 else 'TRUOT'}")
print(f"DV2 du doan: bat duoi 40 phan tram so o ngoai cohort -> {ng.ti_le_bat:.4f} -> "
      f"{'dat' if ng.ti_le_bat < 0.40 else 'TRUOT'}")
print(f"DV3 du doan: chieu nguoc bat duoc it nhat 50 phan tram ca bo sot noi bo -> {noi.bat_duoc_bo_sot:.4f} -> "
      f"{'dat' if noi.bat_duoc_bo_sot >= 0.50 else 'TRUOT'}")
ok4 = ng.do_chinh_xac < 0.10 and noi.do_chinh_xac < 0.10
print(f"DV4 du doan: do chinh xac duoi 0,10 o ca hai chieu -> {ng.do_chinh_xac:.4f} va {noi.do_chinh_xac:.4f} -> "
      f"{'dat' if ok4 else 'TRUOT'}")
