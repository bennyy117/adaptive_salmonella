"""Kiem toan ac_ad, buoc 1: tinh lai xac suat cua ba nhanh dot AC bang ma moi.

  python code/gr1_audit/audit_ac_ad_c1c2_run.py L2 0 50
  python code/gr1_audit/audit_ac_ad_c1c2_run.py L1 0 50

Giao thuc ngau nhien (thu tu goi bo sinh so) theo PREREGISTRATION_AC.md va part_ac.py de so duoc
tung hat; con nap du lieu va vong lap la cua toi. Chi luu xac suat tren tap kiem (thoi ky cu),
phan cham nam o audit_ac_ad_c1c2_report.py.
"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(k, "1")
import sys
import time
import warnings
import numpy as np
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import audit_ac_ad_common as A  # noqa: E402

A.utf8()
warnings.filterwarnings("ignore")
pen, lo, hi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
SEEDS = list(range(lo, hi))


def mo_hinh():
    if pen == "L2":
        return LogisticRegression(C=1.0, max_iter=3000, random_state=0)          # lbfgs, phat L2
    return LogisticRegression(penalty="l1", solver="liblinear", C=1.0, random_state=0)


s, M, ids = A.nap_noi_bo()
cu = s.year.to_numpy() <= 2016
print(f"{len(s)} bo gen | {M.shape[1]} cot | cu {int(cu.sum())} | moi {int((~cu).sum())} | "
      f"{pen} | hat {lo}..{hi - 1}", flush=True)
assert M.shape == (1167, 4073) and cu.sum() == 454


def doan(tr, te, y):
    lop = np.unique(y[tr])
    if len(lop) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return mo_hinh().fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]


luu = {"seeds": np.array(SEEDS)}
t0 = time.time()
for d in A.PRIMARY:
    ok, y = A.nhan_R_S(s, d)
    co_nhan = np.flatnonzero(ok)
    kiem = np.flatnonzero(ok & cu)
    huan_kia = np.flatnonzero(ok & ~cu)
    vi_tri = {g: i for i, g in enumerate(kiem)}
    p_vuot = doan(huan_kia, kiem, y)
    P_du = np.full((len(SEEDS), len(kiem)), np.nan)
    P_cat = np.full((len(SEEDS), len(kiem)), np.nan)
    for si, seed in enumerate(SEEDS):
        g = np.random.default_rng(seed)
        # nhanh ngau nhien du co: 5 lop tren moi bo gen co nhan
        xao = g.permutation(co_nhan)
        lop_cua = np.empty(len(xao), dtype=int); lop_cua[:] = np.arange(len(xao)) % 5
        for f in range(5):
            giu = xao[lop_cua == f]
            con = np.array(sorted(set(co_nhan.tolist()) - set(giu.tolist())))
            assert len(con) + len(giu) == len(co_nhan)
            pf = doan(con, giu, y)
            for gi, pv in zip(giu, pf):
                if gi in vi_tri:
                    P_du[si, vi_tri[gi]] = pv
        # nhanh cat co: 5 lop tren bo gen thoi ky kiem, tap huan luyen la mau cung co voi nhanh vuot
        xao2 = g.permutation(kiem)
        for f in range(5):
            giu = xao2[np.arange(len(xao2)) % 5 == f]
            be = np.array(sorted(set(co_nhan.tolist()) - set(giu.tolist())))
            lay = g.choice(be, size=min(len(huan_kia), len(be)), replace=False)
            assert len(set(lay.tolist()) & set(giu.tolist())) == 0 and len(lay) == len(huan_kia)
            pf = doan(lay, giu, y)
            for gi, pv in zip(giu, pf):
                P_cat[si, vi_tri[gi]] = pv
    assert not np.isnan(P_du).any() and not np.isnan(P_cat).any()
    luu[f"{d}|kiem"] = kiem; luu[f"{d}|y"] = y[kiem]; luu[f"{d}|vuot"] = p_vuot
    luu[f"{d}|du"] = P_du; luu[f"{d}|cat"] = P_cat
    luu[f"{d}|n_huan_vuot"] = np.array([len(huan_kia)]); luu[f"{d}|n_co_nhan"] = np.array([len(co_nhan)])
    print(f"  {d}: kiem {len(kiem)} | khang {int(y[kiem].sum())} | huan vuot {len(huan_kia)} | "
          f"co nhan {len(co_nhan)} | {time.time() - t0:.0f}s", flush=True)
ten = A.OUT / f"ac_ad_probs_{pen}_{lo}_{hi}.npz"
np.savez_compressed(ten, **luu)
print("ghi", ten.name, f"sau {time.time() - t0:.0f}s")
