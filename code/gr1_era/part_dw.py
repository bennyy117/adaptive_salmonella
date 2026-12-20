"""Dot DW: co hau kiem ton bao nhieu lan do lai cho moi ca lay lai duoc (dem thu hai muoi lam).

  /c/Python313/python.exe code/gr1_era/part_dw.py > results/gr1_era_20261212/part_dw_console.txt

Moi dinh nghia chep tu results/gr1_era_20261212/PREREGISTRATION_DW.md. Co lay dung nhu dot DS.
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
COH = {"noi bo": (Xi, Yi, {k: "Typhimurium" for k in Yi.index}),
       "ngoai cohort": (Xe, Ye, dict(zip(sv.index, sv.values)))}

rows = []; duong = []
for ten, (X, Y, ser) in COH.items():
    for chi_mang in (False, True):
        bat_ti = []; bat_sai = []
        o = bat = sai = sai_bat = 0
        for d_ in K.PRIMARY:
            y = Y[d_].dropna()
            ids = [k for k in y.index if (not chi_mang) or ALS.get(str(k), "")]
            if not ids:
                continue
            yv = (y[ids].to_numpy() > 0)
            lu = K.rule_pred(X.loc[ids], CAT, d_)
            g = {}
            for i, k in enumerate(ids):
                g.setdefault(f"{ser.get(k, '?')}|{ALS.get(str(k), '')}", []).append(i)
            fl = np.zeros(len(ids), bool); ti = np.ones(len(ids))
            for v in g.values():
                yy = yv[v]
                n1 = int(yy.sum()); n0 = len(yy) - n1
                if n1 and n0:
                    fl[v] = True
                    ti[v] = min(n1, n0) / len(yy)
            err = (yv != lu)
            o += len(ids); bat += int(fl.sum()); sai += int(err.sum()); sai_bat += int((err & fl).sum())
            bat_ti.extend(ti[fl]); bat_sai.extend(err[fl])
        gia = bat / max(sai_bat, 1)
        rows.append(dict(cohort=ten, chi_bo_gen_mang_allele=chi_mang, o=o, o_bat=bat, o_sai=sai,
                         o_sai_bi_bat=sai_bat, gia_moi_o_sai=gia))
        ti = np.asarray(bat_ti); er = np.asarray(bat_sai)
        thu = np.argsort(ti, kind="stable")
        for q in (0.10, 0.25, 0.50, 1.00):
            n = int(round(q * len(thu)))
            duong.append(dict(cohort=ten, chi_bo_gen_mang_allele=chi_mang, phan_tram_do_lai=q,
                              so_o_do_lai=n, o_sai_lay_lai=int(er[thu[:n]].sum()),
                              ti_le_lay_lai=float(er[thu[:n]].sum()) / max(er.sum(), 1)))
T = pd.DataFrame(rows); D = pd.DataFrame(duong)
T.round(4).to_csv(OUT / "dw_gia.csv", index=False)
D.round(4).to_csv(OUT / "dw_duong_xep_hang.csv", index=False)
pd.set_option("display.width", 240)
print(T.round(3).to_string(index=False))
print("\nxep hang theo ti le nhan thieu so trong nhom, do lai dan:\n" + D.round(3).to_string(index=False))

print("\n" + "=" * 30, "cham du doan")
ng = T[(T.cohort == "ngoai cohort") & (~T.chi_bo_gen_mang_allele)].iloc[0]
ngh = T[(T.cohort == "ngoai cohort") & (T.chi_bo_gen_mang_allele)].iloc[0]
noi = T[(T.cohort == "noi bo") & (~T.chi_bo_gen_mang_allele)].iloc[0]
noih = T[(T.cohort == "noi bo") & (T.chi_bo_gen_mang_allele)].iloc[0]
print(f"DW1 du doan: gia ngoai cohort tren 30 -> {ng.gia_moi_o_sai:.1f} -> {'dat' if ng.gia_moi_o_sai > 30 else 'TRUOT'}")
ok2 = ngh.gia_moi_o_sai < ng.gia_moi_o_sai and noih.gia_moi_o_sai < noi.gia_moi_o_sai
print(f"DW2 du doan: ban han che re hon o ca hai cohort -> ngoai {ngh.gia_moi_o_sai:.1f} so {ng.gia_moi_o_sai:.1f}, "
      f"noi bo {noih.gia_moi_o_sai:.1f} so {noi.gia_moi_o_sai:.1f} -> {'dat' if ok2 else 'TRUOT'}")
q = D[(D.cohort == "ngoai cohort") & (~D.chi_bo_gen_mang_allele) & (D.phan_tram_do_lai == 0.25)].iloc[0]
print(f"DW3 du doan: do lai 25 phan tram lay lai it nhat 50 phan tram -> {q.ti_le_lay_lai:.4f} -> "
      f"{'dat' if q.ti_le_lay_lai >= 0.50 else 'TRUOT'}")
print(f"DW4 du doan: noi bo dat hon ngoai cohort -> {noi.gia_moi_o_sai:.1f} so {ng.gia_moi_o_sai:.1f} -> "
      f"{'dat' if noi.gia_moi_o_sai > ng.gia_moi_o_sai else 'TRUOT'}")
