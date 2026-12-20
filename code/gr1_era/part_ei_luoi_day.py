"""Phan lam sau cua dot EI: tinh lai tren LUOI DAY, ke ca gia tri chi mang o trung gian.

  /c/Python313/python.exe code/gr1_era/part_ei_luoi_day.py > results/gr1_era_20261215/part_ei_luoi_day_console.txt

Phan nay KHONG nam trong ban chot truoc va la mot phep tu sua. Ban chot dinh nghia "luoi quan sat
duoc" tren cac o CO NHAN du an, ma du an bo o trung gian. Bon thuoc (AUG, CHL, FOX, TET) vi the
mat han mot bac khoi luoi, nen hai gia tri thuc ra cach nhau hai bac bi dem thanh ke nhau. CHL mat
bac 16, va CHL chinh la thuoc duy nhat trong dot EI co trung vi bang 1.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261215"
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
Xi, Yi, _, _ = K.load_internal()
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
    y = Yi[d].dropna(); mic = s[f"{d}_mic"]
    ids = [k for k in y.index if not np.isnan(mic.get(k, np.nan))]
    luoi_nhan = sorted({float(mic[k]) for k in ids})
    luoi_day = sorted({float(mic[k]) for k in Xi.index if not np.isnan(mic.get(k, np.nan))})
    hn = {v: i for i, v in enumerate(luoi_nhan)}; hd = {v: i for i, v in enumerate(luoi_day)}
    h1, h2 = {}, {}
    for al, ks in NHOM.items():
        ks2 = [k for k in ks if k in set(ids)]
        if len(ks2) < 2:
            continue
        vr = [float(mic[k]) for k in ks2 if float(y[k]) > 0]
        vs = [float(mic[k]) for k in ks2 if float(y[k]) <= 0]
        cr = pd.Series(vr).value_counts() if vr else pd.Series(dtype=float)
        cs = pd.Series(vs).value_counts() if vs else pd.Series(dtype=float)
        for a, na in cr.items():
            for b, nb in cs.items():
                k1 = abs(hn[a] - hn[b]); h1[k1] = h1.get(k1, 0) + na * nb
                k2 = abs(hd[a] - hd[b]); h2[k2] = h2.get(k2, 0) + na * nb
    n = sum(h1.values())
    rows.append(dict(thuoc=d, bac_mat="/".join(f"{v:g}" for v in luoi_day if v not in hn) or "khong",
                     cap_lech=n, tv_luoi_co_nhan=tv(h1), tv_luoi_day=tv(h2),
                     ke_luoi_co_nhan=h1.get(1, 0) / max(n, 1), ke_luoi_day=h2.get(1, 0) / max(n, 1)))
T = pd.DataFrame(rows)
T.round(5).to_csv(OUT / "ei_luoi_day.csv", index=False)
print(T.round(4).to_string(index=False))
nl = int(T.cap_lech.sum())
ke1 = float((T.ke_luoi_co_nhan * T.cap_lech).sum() / nl)
ke2 = float((T.ke_luoi_day * T.cap_lech).sum() / nl)
print(f"\ngop bay thuoc: {nl} cap lech nhan | ti le ke nhau tren luoi co nhan {ke1:.4f} | tren luoi day {ke2:.4f}")
print(f"so thuoc mat it nhat mot bac vi du an bo o trung gian: {int((T.bac_mat != 'khong').sum())}")
print(f"so thuoc co trung vi duoi 2 tren luoi co nhan: {int((T.tv_luoi_co_nhan < 2).sum())} | tren luoi day: "
      f"{int((T.tv_luoi_day < 2).sum())}")
q = T[T.thuoc == "CHL"].iloc[0]
print(f"\nCHL: tren luoi co nhan trung vi {q.tv_luoi_co_nhan:.0f} va {q.ke_luoi_co_nhan:.4f} cap ke nhau; "
      f"tren luoi day trung vi {q.tv_luoi_day:.0f} va {q.ke_luoi_day:.4f} cap ke nhau")
