"""Phan lam sau cua dot EO: cap lech CO trung gian cach nhau bao xa tren thang MIC.

  /c/Python313/python.exe code/gr1_era/part_eo_khoang_cach.py > results/gr1_era_20261216/part_eo_khoang_cach_console.txt

Phan nay KHONG nam trong ban chot truoc. Ba trong bon du doan cua dot EO hoa ra bi chinh cau truc
lop quy dinh, nen phan nay hoi mot cau khong bi quy dinh truoc: cap lech co mot ben trung gian nam
cach nhau may bac tren thang MIC day. Dem thu hai muoi tam khong thay cap nao ke nhau, nhung dem ay
chi nhin cac o CO NHAN, tuc da bo het o trung gian truoc khi nhin.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261216"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
pd.set_option("display.width", 250)
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
s, _, _ = C.load()
Xi, _, _, _ = K.load_internal()
NHOM = {}
for k in Xi.index:
    NHOM.setdefault(ALS.get(str(k), ""), []).append(k)


def tv(h):
    if not h:
        return float("nan")
    g = np.array(sorted(h)); w = np.array([h[k] for k in sorted(h)], float); c = np.cumsum(w)
    return float(g[np.searchsorted(c, c[-1] / 2.0)])


rows = []
for d in K.PRIMARY:
    cl = s[f"{d}_c"].loc[Xi.index]; mic = s[f"{d}_mic"]
    ids = [k for k in Xi.index if cl.get(k) in ("S", "I", "R") and not np.isnan(mic.get(k, np.nan))]
    luoi = sorted({float(mic[k]) for k in ids}); hng = {v: i for i, v in enumerate(luoi)}
    hi, hsr = {}, {}
    for al, ks in NHOM.items():
        ks2 = [k for k in ks if k in set(ids)]
        for i in range(len(ks2)):
            for j in range(i + 1, len(ks2)):
                a, b = ks2[i], ks2[j]
                if cl[a] == cl[b]:
                    continue
                k_ = abs(hng[float(mic[a])] - hng[float(mic[b])])
                if "I" in (cl[a], cl[b]):
                    hi[k_] = hi.get(k_, 0) + 1
                else:
                    hsr[k_] = hsr.get(k_, 0) + 1
    ni, nsr = sum(hi.values()), sum(hsr.values())
    rows.append(dict(thuoc=d, cap_lech_co_tg=ni, tv_co_tg=tv(hi), ke_co_tg=hi.get(1, 0) / max(ni, 1),
                     cap_lech_khong_tg=nsr, tv_khong_tg=tv(hsr), ke_khong_tg=hsr.get(1, 0) / max(nsr, 1),
                     phan_bo_co_tg=" ".join(f"{k}:{v}" for k, v in sorted(hi.items()))))
T = pd.DataFrame(rows)
T.drop(columns="phan_bo_co_tg").round(5).to_csv(OUT / "eo_khoang_cach.csv", index=False)
print(T.drop(columns="phan_bo_co_tg").round(4).to_string(index=False))
print("\nphan bo khoang cach bac luoi day cua cap lech CO trung gian:")
for r in rows:
    if r["cap_lech_co_tg"]:
        print(f"  {r['thuoc']}: {r['phan_bo_co_tg']}")
co = T[T.cap_lech_co_tg > 0]
ni = int(co.cap_lech_co_tg.sum()); nsr = int(T.cap_lech_khong_tg.sum())
ke_i = float((co.ke_co_tg * co.cap_lech_co_tg).sum() / ni)
ke_sr = float((T.ke_khong_tg * T.cap_lech_khong_tg).sum() / nsr)
print(f"\ngop: {ni} cap lech co trung gian, ti le ke nhau {ke_i:.4f} | "
      f"{nsr} cap lech khong trung gian, ti le ke nhau {ke_sr:.4f}")
print("Dem thu hai muoi tam bao 0,0014 cho cap lech cua o co nhan, va con so ay dung;"
      " no chi khong nhin thay dai trung gian vi du an da bo dai ay truoc khi dem nhin.")
