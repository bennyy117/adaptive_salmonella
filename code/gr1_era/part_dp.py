"""Dot DP: cho luat bo sot co phai chinh cho nhan khong dang tin khong (dem thu hai muoi tu).

  /c/Python313/python.exe code/gr1_era/part_dp.py > results/gr1_era_20261211/part_dp_console.txt

Moi dinh nghia chep tu results/gr1_era_20261211/PREREGISTRATION_DP.md.

CHU Y, viet khi cham: voi nhom KHONG mang allele nao, "co sinh doi lech nhan" gan nhu la cach noi khac cua
"luat bo sot", nen phep thu nay gan voi tu dung. Em van cham dung thu da chot truoc, va bao ban han che o cuoi.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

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

rows = []
for ten, (X, Y, serovar) in COH.items():
    for chi_mang in (False, True):
        a = b = c = e = 0            # a: bo sot va co sinh doi lech | b: bo sot khong sinh doi lech | c, e: khong bo sot
        for d_ in K.PRIMARY:
            y = Y[d_].dropna()
            idx = [k for k in y.index if (not chi_mang) or ALS.get(str(k), frozenset())]
            if not idx:
                continue
            yv = (y[idx].to_numpy() > 0)
            lu = K.rule_pred(X.loc[idx], CAT, d_)
            g = {}
            for i, k in enumerate(idx):
                g.setdefault((serovar.get(k, "?"), ALS.get(str(k), frozenset())), []).append(i)
            co_lech = np.zeros(len(idx), bool)
            for v in g.values():
                yy = yv[v]
                if yy.any() and (~yy).any():
                    co_lech[v] = True
            sot = yv & ~lu
            a += int((sot & co_lech).sum()); b += int((sot & ~co_lech).sum())
            c += int((~sot & co_lech).sum()); e += int((~sot & ~co_lech).sum())
        orr = (a * e) / (b * c) if b and c else np.inf
        p = fisher_exact([[a, b], [c, e]])[1]
        rows.append(dict(cohort=ten, chi_bo_gen_mang_allele=chi_mang, bo_sot_co_sinh_doi_lech=a,
                         bo_sot_khong=b, khac_co_sinh_doi_lech=c, khac_khong=e, ti_so_chenh=orr, p=p,
                         ti_le_bo_sot_co_sinh_doi=a / max(a + b, 1)))
T = pd.DataFrame(rows)
T.round(6).to_csv(OUT / "dp_sinh_doi_va_bo_sot.csv", index=False)
pd.set_option("display.width", 240)
print(T.round(4).to_string(index=False))

print("\n" + "=" * 30, "cham du doan")
r = T[(T.cohort == "ngoai cohort") & (~T.chi_bo_gen_mang_allele)].iloc[0]
rn = T[(T.cohort == "noi bo") & (~T.chi_bo_gen_mang_allele)].iloc[0]
print(f"DP1 du doan: ti so chenh it nhat 3 o cohort ngoai -> {r.ti_so_chenh:.1f} -> "
      f"{'dat' if r.ti_so_chenh >= 3 else 'TRUOT'}")
print(f"DP2 du doan: Fisher p duoi 0,001 o cohort ngoai -> {r.p:.3g} -> {'dat' if r.p < 0.001 else 'TRUOT'}")
print(f"DP3 du doan: it nhat mot nua ca bo sot co sinh doi lech -> {r.ti_le_bo_sot_co_sinh_doi:.4f} -> "
      f"{'dat' if r.ti_le_bo_sot_co_sinh_doi >= 0.5 else 'TRUOT'}")
print(f"DP4 du doan: cohort noi bo cung chieu, ti so chenh it nhat 3 -> {rn.ti_so_chenh:.1f} -> "
      f"{'dat' if rn.ti_so_chenh >= 3 else 'TRUOT'}")
print("\nBAN HAN CHE (phan lam sau, chi bo gen MANG it nhat mot allele, de tranh chuyen tu dung):")
print(T[T.chi_bo_gen_mang_allele].round(4).to_string(index=False))
