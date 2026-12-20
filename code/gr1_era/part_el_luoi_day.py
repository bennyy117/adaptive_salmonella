"""Phan hieu chinh cua dot EL: tinh lai cohort ngoai tren LUOI DAY.

  /c/Python313/python.exe code/gr1_era/part_el_luoi_day.py > results/gr1_era_20261215/part_el_luoi_day_console.txt

Cung loi nhu dot EI: luoi dung trong dot EL dung tu bo gen CO NHAN, ma cohort ngoai co bo gen co
MIC nhung khong co nhan, nen AXO mat gia tri 2 va TET mat gia tri 8.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261215"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
pd.set_option("display.width", 250)
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")
AB = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO",
      "chloramphenicol": "CHL", "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET"}


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
Xe, Ye, sve = K.load_external()
SV = dict(zip(map(str, Xe.index), sve)) if not hasattr(sve, "items") else {str(k): v for k, v in sve.items()}
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
lab = raw[(raw.evidence == "Laboratory Method") & raw.antibiotic.isin(AB)].copy()
lab["drug"] = lab.antibiotic.map(AB)
lab["mic"] = pd.to_numeric(lab.measurement_value, errors="coerce")
lab = lab[lab.mic.notna() & (lab.measurement_unit == "mg/L")]


def tvl(v):
    a = np.sort(np.asarray(v, float))
    return float(a[(len(a) - 1) // 2])


MIC = {}
for (g, d), q in lab.groupby(["genome_id", "drug"]):
    MIC[(str(g), d)] = tvl(q.mic.to_numpy())


def tv(h):
    if not h:
        return float("nan")
    g = np.array(sorted(h)); w = np.array([h[k] for k in sorted(h)], float); c = np.cumsum(w)
    return float(g[np.searchsorted(c, c[-1] / 2.0)])


NH = {}
for k in Xe.index:
    NH.setdefault((SV.get(str(k), ""), ALS.get(str(k), "")), []).append(k)
moi = set(map(str, Xe.index))
rows = []
for d in K.PRIMARY:
    if d not in Ye.columns:
        continue
    y = Ye[d].dropna()
    ids = [k for k in y.index if (str(k), d) in MIC]
    ln = sorted({MIC[(str(k), d)] for k in ids})
    ld = sorted({v for (g, dd), v in MIC.items() if dd == d and g in moi})
    hn = {v: i for i, v in enumerate(ln)}; hd = {v: i for i, v in enumerate(ld)}
    co = set(ids); h1, h2 = {}, {}
    for kh, ks in NH.items():
        ks2 = [k for k in ks if k in co]
        if len(ks2) < 2:
            continue
        vr = [MIC[(str(k), d)] for k in ks2 if float(y[k]) > 0]
        vs = [MIC[(str(k), d)] for k in ks2 if float(y[k]) <= 0]
        cr = pd.Series(vr).value_counts() if vr else pd.Series(dtype=float)
        cs = pd.Series(vs).value_counts() if vs else pd.Series(dtype=float)
        for a, na in cr.items():
            for b, nb in cs.items():
                k1 = abs(hn[a] - hn[b]); h1[k1] = h1.get(k1, 0) + na * nb
                k2 = abs(hd[a] - hd[b]); h2[k2] = h2.get(k2, 0) + na * nb
    n = sum(h1.values())
    rows.append(dict(thuoc=d, bac_mat="/".join(f"{v:g}" for v in ld if v not in hn) or "khong", cap_lech=n,
                     tv_luoi_co_nhan=tv(h1), tv_luoi_day=tv(h2),
                     ke_luoi_co_nhan=h1.get(1, 0) / max(n, 1), ke_luoi_day=h2.get(1, 0) / max(n, 1)))
T = pd.DataFrame(rows)
T.round(5).to_csv(OUT / "el_luoi_day.csv", index=False)
print(T.round(4).to_string(index=False))
n = int(T.cap_lech.sum())
print(f"\ngop: {n} cap lech nhan | ti le ke nhau tren luoi co nhan "
      f"{float((T.ke_luoi_co_nhan * T.cap_lech).sum() / n):.4f} | tren luoi day "
      f"{float((T.ke_luoi_day * T.cap_lech).sum() / n):.4f}")
print(f"so thuoc mat bac: {int((T.bac_mat != 'khong').sum())} | so thuoc co trung vi duoi 2 tren luoi day: "
      f"{int((T.tv_luoi_day < 2).sum())}")
