"""Dung chung cho dem thu ba muoi: cohort ngoai theo thu tu thoi gian.

Moi dinh nghia chep tu results/gr1_era_20261217/PREREGISTRATION_EQ.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261217"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


def nap():
    rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
    ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
    Xi, Yi, _, _ = K.load_internal()
    Xe, Ye, sve = K.load_external()
    SV = {str(k): v for k, v in sve.items()} if hasattr(sve, "items") else dict(zip(map(str, Xe.index), sve))
    m = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).rename(columns={"Unnamed: 0": "key"})
    nam = dict(zip(m.key.astype(str), pd.to_numeric(m.year, errors="coerce")))
    # danh muc chinh: soat tren cohort NOI BO, de khong ro ri sang du lieu dang cham
    Yi2 = Yi.copy()
    for d in K.DRUGS:
        if d not in Yi2.columns:
            Yi2[d] = np.nan
    cat_noi = K.revise(K.audit(Xi, Yi2, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
    cat_ngoai = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
    return ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi2


def nam_co_o(ALS, nam, Xe, Ye):
    """Cac nam CO it nhat mot o (bo gen co nam, co nhan, co allele), xep tang dan.

    Ban chot truoc viet "moi nam co it nhat mot o, tru nam nho nhat", nen danh sach nay phai
    dung tu o chu khong tu bo gen: nam 1949 va 1956 co bo gen nhung khong co o nao.
    """
    co = set()
    for d in K.PRIMARY:
        if d not in Ye.columns:
            continue
        for k in Ye[d].dropna().index:
            sk = str(k)
            if not pd.isna(nam.get(sk, np.nan)) and ALS.get(sk, ""):
                co.add(int(nam[sk]))
    return sorted(co)


def chay(ALS, SV, nam, Xe, Ye, cat, co_serovar=True, chi_mang=True):
    """Cham tung nam theo thu tu thoi gian. Tra ve mot dong moi (nam, thuoc)."""
    nams = nam_co_o(ALS, nam, Xe, Ye)
    rows = []
    for Y in nams[1:]:
        for d in K.PRIMARY:
            if d not in Ye.columns:
                continue
            y = Ye[d].dropna()
            kho = {}
            for k in y.index:
                sk = str(k)
                if pd.isna(nam.get(sk, np.nan)) or int(nam[sk]) >= Y or not ALS.get(sk, ""):
                    continue
                kh = (SV.get(sk, ""), ALS[sk]) if co_serovar else ("", ALS[sk])
                kho.setdefault(kh, set()).add(float(y[k]) > 0)
            ids = [k for k in y.index
                   if not pd.isna(nam.get(str(k), np.nan)) and int(nam[str(k)]) == Y
                   and ((not chi_mang) or ALS.get(str(k), ""))]
            if not ids:
                continue
            yv = np.array([float(y[k]) > 0 for k in ids])
            lu = K.rule_pred(Xe.loc[ids], cat, d)
            fl = []
            for i, k in enumerate(ids):
                sk = str(k)
                kh = (SV.get(sk, ""), ALS.get(sk, "")) if co_serovar else ("", ALS.get(sk, ""))
                fl.append((kh in kho) and ((not yv[i]) in kho[kh]))
            fl = np.array(fl)
            sai = yv != lu
            rows.append(dict(nam=Y, thuoc=d, o=len(ids), khang=int(yv.sum()), o_bat=int(fl.sum()),
                             o_sai=int(sai.sum()), o_sai_bat=int((sai & fl).sum()),
                             bo_sot=int((yv & ~lu).sum()), bo_sot_bat=int((yv & ~lu & fl).sum()),
                             bao_nham=int((~yv & lu).sum()), bao_nham_bat=int((~yv & lu & fl).sum())))
    return pd.DataFrame(rows)


def theo_serovar(ALS, SV, nam, Xe, Ye, cat):
    """Nhu chay() nhung gom theo serovar thay vi theo nam."""
    nams = nam_co_o(ALS, nam, Xe, Ye)
    gom = {}
    for Y in nams[1:]:
        for d in K.PRIMARY:
            if d not in Ye.columns:
                continue
            y = Ye[d].dropna()
            kho = {}
            for k in y.index:
                sk = str(k)
                if pd.isna(nam.get(sk, np.nan)) or int(nam[sk]) >= Y or not ALS.get(sk, ""):
                    continue
                kho.setdefault((SV.get(sk, ""), ALS[sk]), set()).add(float(y[k]) > 0)
            ids = [k for k in y.index
                   if not pd.isna(nam.get(str(k), np.nan)) and int(nam[str(k)]) == Y and ALS.get(str(k), "")]
            if not ids:
                continue
            yv = np.array([float(y[k]) > 0 for k in ids])
            lu = K.rule_pred(Xe.loc[ids], cat, d)
            for i, k in enumerate(ids):
                sk = str(k); sv = SV.get(sk, "")
                kh = (sv, ALS.get(sk, ""))
                f = (kh in kho) and ((not yv[i]) in kho[kh])
                g = gom.setdefault(sv, dict(serovar=sv, o=0, o_bat=0, o_sai=0, o_sai_bat=0))
                g["o"] += 1; g["o_bat"] += int(f); g["o_sai"] += int(yv[i] != lu[i])
                g["o_sai_bat"] += int((yv[i] != lu[i]) and f)
    return pd.DataFrame(sorted(gom.values(), key=lambda r: -r["o"]))
