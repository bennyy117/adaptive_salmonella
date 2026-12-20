"""Dung chung cho dem thu ba muoi hai: thu hep danh muc va cham tren hai cohort.

Moi dinh nghia chep tu results/gr1_era_20261219/PREREGISTRATION_EY.md va _EZ.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402


def o_ngoai(ALS, nam, Xe, Ye):
    """Tap o cua dot EQ: bo gen ngoai co nam, mang allele, tu nam thu hai co o tro di."""
    nams = N.nam_co_o(ALS, nam, Xe, Ye)
    ra = {}
    for d in K.PRIMARY:
        if d not in Ye.columns:
            continue
        y = Ye[d].dropna()
        ids = [k for k in y.index if not pd.isna(nam.get(str(k), np.nan))
               and int(nam[str(k)]) > nams[0] and ALS.get(str(k), "")]
        if ids:
            ra[d] = (ids, np.array([float(y[k]) > 0 for k in ids]))
    return ra


def o_noi(Xi, Yi):
    """Tap o noi bo: moi o co nhan du an."""
    ra = {}
    for d in K.PRIMARY:
        y = Yi[d].dropna()
        if len(y):
            ra[d] = (list(y.index), (y.to_numpy() > 0))
    return ra


def dem_sai(X, tap, cat):
    """Tra ve (bo_sot, bao_nham) tren tap o da cho."""
    sot = nham = 0
    for d, (ids, yv) in tap.items():
        lu = K.rule_pred(X.loc[ids], cat, d)
        sot += int((yv & ~lu).sum()); nham += int(((~yv) & lu).sum())
    return sot, nham


def cap_bo_duoc(X, cat):
    """Cac cap (thuoc, ho gene) co cot trong ma tran, xep theo thu tu chu cai."""
    ra = []
    for d in K.PRIMARY:
        for f in sorted(cat.get(d, [])):
            if f in X.columns:
                ra.append((d, f))
    return sorted(ra)


def bo_cap(cat, d, f):
    moi = {k: list(v) for k, v in cat.items()}
    if f in moi.get(d, []):
        moi[d].remove(f)
    return moi


def tham_lam(X, tap, cat, log=None):
    """Bo lan luot cap co lai rong lon nhat, dung khi khong con cap nao lai duong."""
    hien = {k: list(v) for k, v in cat.items()}
    s0, n0 = dem_sai(X, tap, hien)
    duong = []
    while True:
        tot = None
        for d, f in cap_bo_duoc(X, hien):
            s1, n1 = dem_sai(X, tap, bo_cap(hien, d, f))
            lai = (s0 + n0) - (s1 + n1)
            if tot is None or lai > tot[0]:
                tot = (lai, d, f, s1, n1)
        if tot is None or tot[0] <= 0:
            break
        lai, d, f, s1, n1 = tot
        hien = bo_cap(hien, d, f)
        duong.append(dict(buoc=len(duong) + 1, thuoc=d, ho_gene=f, lai_rong=lai,
                          bo_sot=s1, bao_nham=n1, o_sai=s1 + n1))
        if log:
            log(f"  buoc {len(duong)}: bo ({d}, {f}), lai rong {lai}, con {s1 + n1} o sai "
                f"({s1} bo sot, {n1} bao nham)")
        s0, n0 = s1, n1
    return hien, pd.DataFrame(duong)
