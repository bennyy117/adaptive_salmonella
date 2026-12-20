"""Kiem toan doc lap dot AI, buoc 3: bootstrap tren BO GEN cua tap kiem (thoi ky cu).

  python code/gr1_audit/audit_ai_aj_ai_boot.py > results/gr1_audit_20261208/ai_aj_ai_boot_console.txt

Ban goc chi bao do rai giua 10 hat (va bootstrap tren 70 cap hat x thuoc). Ca hai deu coi tap kiem
la co dinh. O day: huan luyen lai dung giao thuc (hat 0 toi 9), giu lai diem du doan, roi lay mau
lai 454 BO GEN thoi ky cu (mot bo gen keo theo ca 7 o cua no, nen cac o cua mot bo gen khong bi coi
la doc lap). Mo hinh giu nguyen, nen day chi la bat dinh do lay mau tap kiem: mot can DUOI cua bat
dinh that.

Dai luong: khoang cach AP va AUC (cat co tru vuot), ti so AUC tren AP, phan khoang cach AP nam o
recall tren 0,9, khoang cach precision tai tung recall, va so o bo sot o ngan sach bang luat.
"""
import sys
import time
import warnings
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import audit_ai_aj_common as A  # noqa: E402

warnings.filterwarnings("ignore")
A.utf8()
HAT = list(range(10))
B = 2000
RECALLS = np.array([0.50, 0.70, 0.80, 0.90, 0.95, 0.99])
MOC = np.array([0.0, 0.5, 0.7, 0.8, 0.9, 1.0])
PHAT = {"L2": dict(penalty="l2", C=1.0, max_iter=3000, random_state=0),
        "L1": dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)}

t0 = time.time()
s, X, nam, Y, F = A.nap_noi_bo()
M = X[:, A.dai(X)]
cu = nam <= 2016
cu_idx = np.where(cu)[0]


def hoc(tr, te, y, kw):
    return LogisticRegression(**kw).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]


# ------------------------------------------------------------- huan luyen lai, giu diem du doan
KHO = {}
for ten, kw in PHAT.items():
    for d in A.PRIMARY:
        co = Y[d].notna().to_numpy()
        y = np.where(co, Y[d].to_numpy(), 0).astype(int)
        idx = np.where(co)[0]; te = np.where(co & cu)[0]; tr_kia = np.where(co & ~cu)[0]
        r = A.luat(F, A.CAT_SUA, d)[te]
        pv = hoc(tr_kia, te, y, kw)
        pdu = np.zeros((len(HAT), len(te))); pcat = np.zeros((len(HAT), len(te)))
        for h in HAT:
            g = np.random.default_rng(h)
            p1 = np.full(len(y), np.nan); xao = g.permutation(idx)
            for f in range(5):
                tef = xao[f::5]; p1[tef] = hoc(np.setdiff1d(idx, tef), tef, y, kw)
            p2 = np.full(len(y), np.nan); xao2 = g.permutation(te)
            for f in range(5):
                tef = xao2[f::5]; be = np.setdiff1d(idx, tef)
                trf = g.choice(be, size=min(len(tr_kia), len(be)), replace=False)
                p2[tef] = hoc(trf, tef, y, kw)
            pdu[h] = p1[te]; pcat[h] = p2[te]
        KHO[(ten, d)] = dict(te=te, t=y[te].astype(bool), r=r, vuot=pv, du_co=pdu, cat_co=pcat)
print(f"huan luyen lai xong sau {time.time() - t0:.0f} giay")
np.savez_compressed(A.OUT / "ai_aj_ai_probs_0_10.npz",
                    **{f"{k[0]}|{k[1]}|{n}": v[n] for k, v in KHO.items() for n in v})


def cham(t, p, k):
    """Mot lan sap xep, tra (AP, AUC, AP theo 5 dai, precision tai 6 recall, FN ky vong o ngan sach k)."""
    o = np.argsort(-p, kind="mergesort")
    ys = t[o].astype(float); ps = p[o]
    cuoi = np.r_[np.where(np.diff(ps) != 0)[0], len(ps) - 1]
    ctp = np.cumsum(ys)
    tp = ctp[cuoi]; n_goi = cuoi + 1.0
    R = ctp[-1]; N0 = len(ys) - R
    pr = tp / n_goi; rc = tp / R
    truoc = np.r_[0.0, rc[:-1]]
    ap = float(np.sum((rc - truoc) * pr))
    dai = [float(np.sum(np.clip(np.minimum(rc, b) - np.maximum(truoc, a), 0, None) * pr))
           for a, b in zip(MOC[:-1], MOC[1:])]
    hau = np.maximum.accumulate(pr[::-1])[::-1]               # precision cao nhat tu vi tri nay ve sau
    vt = np.searchsorted(rc, RECALLS - 1e-12, side="left")
    prr = hau[np.minimum(vt, len(hau) - 1)]
    # AUC theo nhom hoa
    tp_nhom = np.diff(np.r_[0.0, tp]); n_nhom = np.diff(np.r_[0.0, n_goi]); fp_nhom = n_nhom - tp_nhom
    fp_luy = np.cumsum(fp_nhom)
    auc = float(np.sum(tp_nhom * (N0 - fp_luy + 0.5 * fp_nhom)) / (R * N0))
    # FN o ngan sach k, pha hoa ky vong
    if k <= 0:
        fn = float(R)
    elif k >= len(ys):
        fn = 0.0
    else:
        gi = int(np.searchsorted(n_goi, k, side="left"))       # nhom chua vi tri thu k
        tp_tr = tp[gi - 1] if gi > 0 else 0.0
        n_tr = n_goi[gi - 1] if gi > 0 else 0.0
        fn = float(R - (tp_tr + (k - n_tr) * tp_nhom[gi] / n_nhom[gi]))
    return ap, auc, dai, prr, fn


# kiem tra ham cham bang cac ham viet tay o tep dung chung, tren du lieu that
v = KHO[("L1", "AMP")]
ap, auc, dai, prr, fn = cham(v["t"], v["cat_co"][3], int(v["r"].sum()))
assert abs(ap - A.ap_tay(v["t"], v["cat_co"][3])) < 1e-12
assert abs(auc - A.auc_tay(v["t"], v["cat_co"][3])) < 1e-12
assert np.allclose(prr, [A.pr_tai(v["t"], v["cat_co"][3], r_) for r_ in RECALLS])
assert abs(fn - A.fn_ngan_sach(v["t"], v["cat_co"][3], int(v["r"].sum()))[2]) < 1e-9
assert np.allclose(dai, A.ap_theo_dai(v["t"], v["cat_co"][3], MOC))


def mot_lan(ve):
    """ve: mang so lan moi bo gen thoi ky cu duoc rut (do dai 1.167, 0 ngoai thoi ky cu)."""
    out = {}
    for ten in PHAT:
        acc = dict(ap=np.zeros((7, 3)), auc=np.zeros((7, 3)), dai=np.zeros((7, 3, 5)),
                   prr=np.zeros((7, 3, 6)), fn=np.zeros((7, 3)))
        fn_hat = np.zeros((7, len(HAT), 2))
        for di, d in enumerate(A.PRIMARY):
            v = KHO[(ten, d)]
            lap = np.repeat(np.arange(len(v["te"])), ve[v["te"]])
            t = v["t"][lap]; k = int(v["r"][lap].sum())
            if t.sum() == 0 or t.all():
                return None
            a = cham(t, v["vuot"][lap], k)
            acc["ap"][di, 2] = a[0]; acc["auc"][di, 2] = a[1]; acc["dai"][di, 2] = a[2]
            acc["prr"][di, 2] = a[3]; acc["fn"][di, 2] = a[4]
            for bi, nh in enumerate(("du_co", "cat_co")):
                res = [cham(t, v[nh][h][lap], k) for h in HAT]
                acc["ap"][di, bi] = np.mean([x[0] for x in res])
                acc["auc"][di, bi] = np.mean([x[1] for x in res])
                acc["dai"][di, bi] = np.mean([x[2] for x in res], axis=0)
                acc["prr"][di, bi] = np.mean([x[3] for x in res], axis=0)
                acc["fn"][di, bi] = np.mean([x[4] for x in res])
                fn_hat[di, :, bi] = [x[4] for x in res]
        out[ten] = dict(ap=acc["ap"].mean(0), auc=acc["auc"].mean(0), dai=acc["dai"].mean(0),
                        prr=acc["prr"].mean(0), fn=acc["fn"].sum(0))
    return out


goc = np.zeros(len(s), int); goc[cu_idx] = 1
G0 = mot_lan(goc)
print("\nuoc luong diem (tap kiem that, trung binh 10 hat), de doi chieu voi buoc 2:")
for ten in PHAT:
    g = G0[ten]
    print(f"  [{ten}] AP du co {g['ap'][0]:.4f} cat co {g['ap'][1]:.4f} vuot {g['ap'][2]:.4f} | AUC "
          f"{g['auc'][0]:.4f} {g['auc'][1]:.4f} {g['auc'][2]:.4f} | FN o ngan sach luat {g['fn'][0]:.1f} "
          f"{g['fn'][1]:.1f} {g['fn'][2]:.1f}")

rng = np.random.default_rng(2026)
res = []
for b in range(B):
    ve = np.zeros(len(s), int)
    np.add.at(ve, rng.choice(cu_idx, size=len(cu_idx), replace=True), 1)
    r_ = mot_lan(ve)
    if r_ is not None:
        res.append(r_)
print(f"\nbootstrap tren bo gen: {len(res)}/{B} lan dung duoc | {time.time() - t0:.0f} giay")


def kh(x, a=2.5, b=97.5):
    return f"[{np.percentile(x, a):+.4f}; {np.percentile(x, b):+.4f}]"


for ten in PHAT:
    ap = np.array([r_[ten]["ap"] for r_ in res]); auc = np.array([r_[ten]["auc"] for r_ in res])
    dai = np.array([r_[ten]["dai"] for r_ in res]); prr = np.array([r_[ten]["prr"] for r_ in res])
    fn = np.array([r_[ten]["fn"] for r_ in res])
    kap = ap[:, 1] - ap[:, 2]; kauc = auc[:, 1] - auc[:, 2]
    g = G0[ten]
    print("\n" + "=" * 100)
    print(f"[{ten}] bootstrap tren 454 bo gen thoi ky cu, {len(res)} lan, khoang phan vi 95%")
    print(f"   khoang cach AP  (cat co tru vuot): diem {g['ap'][1] - g['ap'][2]:+.4f} {kh(kap)} | "
          f"khoang 80% {kh(kap, 10, 90)} | P(<=0) = {(kap <= 0).mean():.3f}")
    print(f"   khoang cach AUC (cat co tru vuot): diem {g['auc'][1] - g['auc'][2]:+.4f} {kh(kauc)} | P(<=0) = {(kauc <= 0).mean():.3f}")
    if ten == "L2":
        ts = kauc / kap
        print(f"   ti so AUC/AP: diem {(g['auc'][1] - g['auc'][2]) / (g['ap'][1] - g['ap'][2]):.3f} | 95% "
              f"[{np.percentile(ts, 2.5):.3f}; {np.percentile(ts, 97.5):.3f}] | P(ti so < 0,5) = {(ts < 0.5).mean():.3f}")
    kd = dai[:, 1, :] - dai[:, 2, :]
    gd = g["dai"][1] - g["dai"][2]
    for i, (a_, b_) in enumerate(zip(MOC[:-1], MOC[1:])):
        print(f"   phan khoang cach AP o recall ({a_:.2f}; {b_:.2f}]: diem {gd[i]:+.5f} {kh(kd[:, i])}")
    tren = kd[:, 4]; duoi = kd[:, :4].sum(1)
    tl = tren / kap
    print(f"   phan nam TREN recall 0,9: diem {gd[4] / gd.sum():.1%} | 95% [{np.percentile(tl, 2.5):.1%}; "
          f"{np.percentile(tl, 97.5):.1%}] | P(phan tren 0,9 >= 90%) = {(tl >= 0.9).mean():.3f}")
    print(f"   phan nam TU 0,9 TRO XUONG (tuyet doi): diem {gd[:4].sum():+.5f} {kh(duoi)} | P(<=0) = {(duoi <= 0).mean():.3f}")
    kp = prr[:, 1, :] - prr[:, 2, :]
    gp = g["prr"][1] - g["prr"][2]
    for i, r_ in enumerate(RECALLS):
        print(f"   khoang cach precision tai recall {r_:.2f}: diem {gp[i]:+.4f} {kh(kp[:, i])} | P(<=0) = {(kp[:, i] <= 0).mean():.3f}")
    kf = fn[:, 2] - fn[:, 1]
    print(f"   FN o ngan sach bang luat, vuot tru cat co: diem {g['fn'][2] - g['fn'][1]:+.2f} o | 95% "
          f"[{np.percentile(kf, 2.5):+.2f}; {np.percentile(kf, 97.5):+.2f}] | 80% [{np.percentile(kf, 10):+.2f}; "
          f"{np.percentile(kf, 90):+.2f}] | P(vuot bo sot IT hon, <0) = {(kf < 0).mean():.3f} | P(>=0) = {(kf >= 0).mean():.3f}")
    kf2 = fn[:, 2] - fn[:, 0]
    print(f"   FN o ngan sach bang luat, vuot tru du co: diem {g['fn'][2] - g['fn'][0]:+.2f} o | 95% "
          f"[{np.percentile(kf2, 2.5):+.2f}; {np.percentile(kf2, 97.5):+.2f}]")
print(f"\ntong thoi gian {time.time() - t0:.0f} giay")
