"""Kiem toan ac_ad, C3 phan phu: dat hoi quy logistic vao DUNG thiet ke cua dot AD.

  python code/gr1_audit/audit_ac_ad_c3_lr.py > results/gr1_audit_20261208/ac_ad_c3_lr_console.txt

Cau hoi: dot AD noi 'G3 chi tut 0,0278 AP, it hon hoi quy logistic (0,042)'. Nhung 0,042 cua hoi quy
logistic do tren CUNG bo gen kiem (du doan cheo), con 0,0278 cua G3 do giua HAI tap kiem khac nhau
(234 bo gen giu lai cua chia ngau nhien, tron ca hai thoi ky, so voi tron mot thoi ky). O day hoi quy
logistic L2 (C = 1, 4.073 cot accessory) duoc huan luyen tren dung cac tap huan luyen cua G3 (816 /
642 / 409 bo gen), cham tren dung cac tap kiem cua G3, voi dung bang nhan graphs.npz. Neu trong thiet
ke nay hoi quy logistic cung tut it hon 0,042 thi chenh lech 'G3 it hon' la do thiet ke, khong do mo hinh.
Khong huan luyen mang nao.
"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(k, "1")
import json
import sys
import warnings
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import audit_ac_ad_common as A  # noqa: E402

A.utf8()
warnings.filterwarnings("ignore")
D5 = A.GCN_DRUGS
s, M, ids = A.nap_noi_bo()
cu = s.year.to_numpy() <= 2016
g = np.load(A.ROOT / "data/gr1_gcn/graphs.npz", allow_pickle=False)
assert (np.array([str(x) for x in g["genomes"]]) == ids).all()
Yg = g["y"].astype(int)
splits = json.loads((A.ROOT / "data/gr1_gcn/splits.json").read_text())


def chia_thoi_ky(huan_cu):
    """Chep giao thuc cua geneset_era.py: thoi ky huan luyen xao bang hat 42, 10% dau lam validation."""
    era_tr = cu if huan_cu else ~cu
    pool = np.random.default_rng(42).permutation(np.flatnonzero(era_tr))
    n_val = int(round(0.10 * len(pool)))
    return np.sort(pool[n_val:]), np.sort(pool[:n_val]), np.flatnonzero(~era_tr)


TR = {"ngau_nhien": {d: (np.array(splits[d]["train"]), np.array(splits[d]["val"]), np.array(splits[d]["test"]))
                     for d in D5},
      "train_moi_kiem_cu": {d: chia_thoi_ky(False) for d in D5},
      "train_cu_kiem_moi": {d: chia_thoi_ky(True) for d in D5}}
print("co tap (huan, validation, kiem):", {k: tuple(len(x) for x in v["AMP"]) for k, v in TR.items()})
assert tuple(len(x) for x in TR["train_moi_kiem_cu"]["AMP"]) == (642, 71, 454)
assert tuple(len(x) for x in TR["train_cu_kiem_moi"]["AMP"]) == (409, 45, 713)

PR = {}
for k in TR:
    for d in D5:
        tr, va, te = TR[k][d]
        y = Yg[:, D5.index(d)]
        m = LogisticRegression(C=1.0, max_iter=3000, random_state=0).fit(M[tr], y[tr])
        PR[(k, d)] = (te, m.predict_proba(M[te])[:, 1])

# doi chieu voi G3 tu tep da luu
G3 = {}
vt = {x: i for i, x in enumerate(ids)}
for k in TR:
    P = pd.read_csv(A.ERA / f"ad_probs_{k}.csv"); P = P[P.thang == "G3_wide_attn"]
    for d in D5:
        sub = P[P.thuoc == d]
        G3[(k, d)] = (np.array([vt[x] for x in sub.genome]), sub.p.to_numpy())


def bang(SRC, ten):
    print("\n" + "=" * 100); print(ten)
    tb = {}
    for k in TR:
        aps = []; fn05 = fnt = R = 0
        for d in D5:
            te, p = SRC[(k, d)]; y = Yg[te, D5.index(d)]
            aps.append(A.ap_tu_viet(y, p)); fn05 += int(((p < .5) & (y == 1)).sum())
            fnt += A.nguong_than(y, p)[0]; R += int(y.sum())
        tb[k] = (np.mean(aps), fn05 / R, fnt / R, R)
        print(f"  {k:18s} AP TB {np.mean(aps):.4f} | bo sot 0,5 {fn05}/{R} = {fn05 / R:.4f} | nguong than {fnt}/{R} = {fnt / R:.4f}")
    for k in ("train_moi_kiem_cu", "train_cu_kiem_moi"):
        kc05 = tb[k][1] - tb["ngau_nhien"][1]; kct = tb[k][2] - tb["ngau_nhien"][2]
        print(f"  THIET KE AD (moc = 234 bo gen giu lai, tron hai thoi ky) {k}: AP tut {tb['ngau_nhien'][0] - tb[k][0]:+.4f} | "
              f"khoang cach 0,5 {kc05:+.4f} | than {kct:+.4f} | xoa {1 - kct / kc05:.1%}")
    # cung o
    for k, mask, t in (("train_moi_kiem_cu", cu, "kiem CU"), ("train_cu_kiem_moi", ~cu, "kiem MOI")):
        ar, av = [], []; a = dict(r05=0, v05=0, rt=0, vt=0, R=0)
        for d in D5:
            ter, pr = SRC[("ngau_nhien", d)]; tev, pv = SRC[(k, d)]
            chung = np.array(sorted(set(ter.tolist()) & set(tev.tolist())))
            assert mask[chung].all()
            pr_ = pd.Series(pr, index=ter).loc[chung].to_numpy(); pv_ = pd.Series(pv, index=tev).loc[chung].to_numpy()
            y = Yg[chung, D5.index(d)]
            ar.append(A.ap_tu_viet(y, pr_)); av.append(A.ap_tu_viet(y, pv_))
            a["r05"] += int(((pr_ < .5) & (y == 1)).sum()); a["v05"] += int(((pv_ < .5) & (y == 1)).sum())
            a["rt"] += A.nguong_than(y, pr_)[0]; a["vt"] += A.nguong_than(y, pv_)[0]; a["R"] += int(y.sum())
        kc05 = (a["v05"] - a["r05"]) / a["R"]; kct = (a["vt"] - a["rt"]) / a["R"]
        print(f"  CUNG O ({t}, R = {a['R']}): AP ngau nhien {np.mean(ar):.4f} | vuot {np.mean(av):.4f} | tut "
              f"{np.mean(ar) - np.mean(av):+.4f} || bo sot 0,5: {a['r05']} so voi {a['v05']} (khoang cach {kc05:+.4f}) | "
              f"nguong than: {a['rt']} so voi {a['vt']} (khoang cach {kct:+.4f})"
              + (f" | xoa {1 - kct / kc05:.1%}" if kc05 > 0 else ""))


bang(G3, "G3 (tu tep xac suat da luu), bang nhan graphs.npz, nam thuoc")
bang(PR, "HOI QUY LOGISTIC L2 C=1 tren 4.073 cot, CUNG tap huan luyen, CUNG tap kiem, CUNG bang nhan")
print("\nde so: trong thiet ke cua dot Y va AC (cung bo gen kiem, du doan cheo 5 lop, bay thuoc, nhan R/S), hoi quy")
print("logistic L2 tut 0,0421 AP (0,9330 xuong 0,8910); con so nay toi tinh lai trong audit_ac_ad_c1c2_report.py.")

# bien the: hoi quy logistic huan luyen tren ca train + validation (933 / 713 / 454 bo gen), vi no khong can validation
PR2 = {}
for k in TR:
    for d in D5:
        tr, va, te = TR[k][d]
        tv = np.sort(np.concatenate([tr, va])); y = Yg[:, D5.index(d)]
        m = LogisticRegression(C=1.0, max_iter=3000, random_state=0).fit(M[tv], y[tv])
        PR2[(k, d)] = (te, m.predict_proba(M[te])[:, 1])
bang(PR2, "BIEN THE: HOI QUY LOGISTIC L2 huan luyen tren train + validation (933 / 713 / 454 bo gen)")
