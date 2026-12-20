"""Dot BQ, em tu tinh lai nhung cho kiem toan vien nhom nguong (thr_yab) noi khac ban goc.

Duong thu ba: khong goi ma cua kiem toan vien, khong goi cac ham do cua part_w4/part_y/part_aa.
Khoang cach Jaccard tu tinh bang tich ma tran. Bo nap du lieu la cua du an (da kiem nhieu lan).

  V1  X2: "bo ca nhom" (ban goc) so voi "bo chinh no" (kiem toan vien)
  V2  phu song theo HIEU, rieng o khang: lang gieng khang gan nhat, chia ngau nhien so voi khac thoi ky
  V3  AA: so khong cung cach cat (ban goc) so voi hai ve cung cat o phan vi ti le that, 10 hat
  V4  EM sau Platt (CV trong thoi ky huan luyen) roi cat o phan vi
  V5  dem ca bo sot lan bao nham, 10 hat chia ngau nhien du co
  V6  hoi tu: lbfgs tol 1e-8
  V7  so hoc tren ay_luoi.csv (dem thu tam, da nam tren dia): bat doi xung theo tong loi tren ca luoi C

  /c/Python313/python.exe code/gr1_audit/xac_minh_bq.py > results/gr1_audit_20261208/xac_minh_bq_console.txt
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
T0 = time.time()
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc)
M = Xacc[:, band]
DR = list(K.PRIMARY)[:7]
assert DR == ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"], DR
print(f"bo gen {len(s)} | cot trong dai {M.shape[1]} | cu {int(old.sum())} moi {int((~old).sum())} | thuoc {DR}")

# Jaccard tu tinh
B = M.astype(np.float32)
inter = B @ B.T
cnt = B.sum(axis=1)
union = cnt[:, None] + cnt[None, :] - inter
JD = 1.0 - np.divide(inter, union, out=np.ones_like(inter), where=union > 0)
del inter, union


def lab(d):
    yv = Y[d]; ok = yv.notna().to_numpy()
    return ok, np.where(ok, yv.to_numpy(), 0).astype(int)


def fit(tr, y, **kw):
    a = dict(C=1.0, max_iter=3000); a.update(kw)
    return LogisticRegression(**a).fit(M[tr], y[tr])


# ---------- mo hinh khac thoi ky, mac dinh nhu ban goc, dung lai cho V1, V3..V6
KT = {}
for d in DR:
    ok, y = lab(d)
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        KT[(d, e)] = dict(te=te, tr=tr, y=y, p=fit(tr, y).predict_proba(M[te])[:, 1])
print(f"[khop khac thoi ky xong, {time.time()-T0:.0f}s]")

# ======================= V1
print("\n" + "=" * 20, "V1. X2: lang gieng khang CUNG thoi ky, hai cach loai tru")


def nn_min(rows, cols, drop):
    out = []
    for r in rows:
        c = cols[cols != r] if drop == "self" else np.setdiff1d(cols, rows)
        out.append(JD[r, c].min())
    return np.array(out)


v1 = []
for (d, e), k in KT.items():
    te, y, p = k["te"], k["y"], k["p"]
    ok, _ = lab(d)
    t = y[te] == 1
    miss = te[t & (p < .5)]; hit = te[t & (p >= .5)]
    if len(miss) < 3 or len(hit) < 3:
        continue
    m_ = old if e == "cu" else ~old
    r_same = np.where(ok & m_ & (y == 1))[0]
    r_tr = np.where(ok & ~m_ & (y == 1))[0]
    row = dict(thoi_ky=e, thuoc=d, n_bo_sot=len(miss), n_bat=len(hit),
               W2=np.median(nn_min(miss, r_tr, "none")) / np.median(nn_min(hit, r_tr, "none")))
    for drop in ("group", "self"):
        row[f"X2_{drop}"] = np.median(nn_min(miss, r_same, drop)) / np.median(nn_min(hit, r_same, drop))
    v1.append(row)
V1 = pd.DataFrame(v1)
print(V1.round(4).to_string(index=False))
g1 = V1.groupby("thoi_ky")[["W2", "X2_group", "X2_self"]].mean().round(3)
print(g1.to_string())
V1.round(4).to_csv(OUT / "bq_v1_x2.csv", index=False)

# ======================= V2
print("\n" + "=" * 20, "V2. phu song theo hieu, rieng o khang (10 hat chia ngau nhien)")
rng = np.random.default_rng(20261208)
acc = {("cu", "nn"): [], ("moi", "nn"): [], ("cu", "kt"): [], ("moi", "kt"): []}
for d in DR:
    ok, y = lab(d)
    idx = np.where(ok)[0]
    for e, m_ in (("cu", old), ("moi", ~old)):
        rt = np.where(ok & m_ & (y == 1))[0]; ro = np.where(ok & ~m_ & (y == 1))[0]
        acc[(e, "kt")].append(JD[np.ix_(rt, ro)].min(axis=1))
nn_seed = {"cu": [], "moi": []}
for sd in range(10):
    g = np.random.default_rng(1000 + sd)
    per = {"cu": [], "moi": []}
    for d in DR:
        ok, y = lab(d)
        idx = np.where(ok)[0]; perm = g.permutation(idx)
        for f in range(5):
            te = perm[f::5]; tr = np.setdiff1d(idx, te)
            rtr = tr[y[tr] == 1]
            for e, m_ in (("cu", old), ("moi", ~old)):
                rte = te[(y[te] == 1) & m_[te]]
                if len(rte):
                    per[e].append(JD[np.ix_(rte, rtr)].min(axis=1))
    for e in ("cu", "moi"):
        nn_seed[e].append(float(np.median(np.concatenate(per[e]))))
for e in ("cu", "moi"):
    kt = float(np.median(np.concatenate(acc[(e, "kt")])))
    nn = float(np.mean(nn_seed[e]))
    print(f"  o khang thoi ky {e}: NN khang chia ngau nhien tb 10 hat {nn:.4f} (min {min(nn_seed[e]):.4f} max "
          f"{max(nn_seed[e]):.4f}) | khac thoi ky {kt:.4f} | xa them +{kt-nn:.4f} (x{kt/nn:.3f})")

# ======================= V3, V5: nhanh ngau nhien 10 hat, du co
print("\n" + "=" * 20, "V3 + V5. nhanh chia ngau nhien du co, 10 hat")


def quant_k(p, k):
    """goi khang dung k diem cao nhat"""
    c = np.zeros(len(p), bool)
    if k > 0:
        c[np.argsort(-p, kind="stable")[:k]] = True
    return c


rows = []
for sd in range(10):
    g = np.random.default_rng(20261208) if sd == 0 else np.random.default_rng(sd)
    for d in DR:
        ok, y = lab(d)
        idx = np.where(ok)[0]
        pr = np.full(len(y), np.nan); perm = g.permutation(idx)
        for f in range(5):
            te = perm[f::5]; tr = np.setdiff1d(idx, te)
            pr[te] = fit(tr, y).predict_proba(M[te])[:, 1]
        for e in ("cu", "moi"):
            k = KT[(d, e)]; te = k["te"]; t = y[te] == 1; R = int(t.sum())
            pk, pn = k["p"], pr[te]
            ck, cn = quant_k(pk, R), quant_k(pn, R)
            rows.append(dict(hat=sd, thuoc=d, thoi_ky=e, R=R,
                             FNk=int((t & (pk < .5)).sum()), FPk=int((~t & (pk >= .5)).sum()),
                             FNn=int((t & (pn < .5)).sum()), FPn=int((~t & (pn >= .5)).sum()),
                             FNkq=int((t & ~ck).sum()), FNnq=int((t & ~cn).sum())))
    print(f"   ... hat {sd} xong, {time.time()-T0:.0f}s")
R3 = pd.DataFrame(rows)
R3.to_csv(OUT / "bq_v3v5_hat.csv", index=False)
G = R3.groupby(["thoi_ky", "hat"]).sum(numeric_only=True)
for e in ("cu", "moi"):
    h = G.loc[e]; R = int(h.R.iloc[0])
    une = (h.FNkq - h.FNn) / R           # ban goc: kt cat phan vi, nn o 0,5
    both = (h.FNkq - h.FNnq) / R         # hai ve cung cat phan vi
    d_fn = h.FNk - h.FNn; d_fp = h.FPk - h.FPn
    print(f"  [{e}] R {R} | kt o 0,5 FN {int(h.FNk.iloc[0])} FP {int(h.FPk.iloc[0])} | kt cat phan vi FN {int(h.FNkq.iloc[0])}")
    print(f"     V3 so khong cung cat: tb {une.mean():+.4f} (min {une.min():+.4f} max {une.max():+.4f}, so hat <= 0: {int((une <= 0).sum())}/10)"
          f" | hat 0 (= hat cua Y) {une.iloc[0]:+.4f}")
    print(f"     V3 hai ve cung cat phan vi: tb {both.mean():+.4f} (min {both.min():+.4f} max {both.max():+.4f}, so hat <= 0: {int((both <= 0).sum())}/10)")
    print(f"     V5 o 0,5: thua bo sot tb {d_fn.mean():+.1f} o | thua bao nham tb {d_fp.mean():+.1f} o | thua tong loi tb {(d_fn + d_fp).mean():+.1f} o")

# ======================= V4: Platt trong thoi ky huan luyen, EM, cat phan vi
print("\n" + "=" * 20, "V4. EM sau Platt (CV 5 phan trong thoi ky huan luyen), cat o phan vi")


def em(p0, pi0, it=2000, tol=1e-12):
    pi = float(np.mean(p0))
    for _ in range(it):
        a = pi / pi0 * p0; b = (1 - pi) / (1 - pi0) * (1 - p0)
        pn = float(np.mean(a / np.maximum(a + b, 1e-300)))
        if abs(pn - pi) < tol:
            return pn
        pi = pn
    return pi


def logit(p):
    p = np.clip(p, 1e-9, 1 - 1e-9)
    return np.log(p / (1 - p))


rows = []
for (d, e), k in KT.items():
    te, tr, y, p = k["te"], k["tr"], k["y"], k["p"]
    g = np.random.default_rng(7)
    perm = g.permutation(tr); pcv = np.full(len(y), np.nan)
    for f in range(5):
        vt = perm[f::5]; vtr = np.setdiff1d(tr, vt)
        pcv[vt] = fit(vtr, y).predict_proba(M[vt])[:, 1]
    cal = LogisticRegression(C=1e6, max_iter=1000).fit(logit(pcv[tr]).reshape(-1, 1), y[tr])
    pc = cal.predict_proba(logit(p).reshape(-1, 1))[:, 1]
    pi0 = float(y[tr].mean()); t = y[te] == 1; n = len(te)
    pi_raw = em(p, pi0); pi_pl = em(pc, pi0)
    # BBSE (Lipton va cs. 2018): TPR, FPR o 0,5 uoc bang CV trong thoi ky huan luyen, q tren tap kiem
    tpr = float((pcv[tr][y[tr] == 1] >= .5).mean()); fpr = float((pcv[tr][y[tr] == 0] >= .5).mean())
    q = float((p >= .5).mean())
    pi_bb = float(np.clip((q - fpr) / max(tpr - fpr, 1e-9), 0, 1))
    row = dict(thuoc=d, thoi_ky=e, n=n, R=int(t.sum()), pi_train=pi0, pi_that=float(t.mean()),
               pi_em=pi_raw, pi_em_platt=pi_pl, pi_bbse=pi_bb, slope=float(cal.coef_[0, 0]))
    for nm, pi in (("that", float(t.mean())), ("em", pi_raw), ("platt", pi_pl), ("bbse", pi_bb)):
        c = quant_k(p, int(round(n * pi)))
        row[f"FN_{nm}"] = int((t & ~c).sum()); row[f"FP_{nm}"] = int((~t & c).sum())
    row["FN05"] = int((t & (p < .5)).sum()); row["FP05"] = int((~t & (p >= .5)).sum())
    rows.append(row)
V4 = pd.DataFrame(rows)
V4.round(4).to_csv(OUT / "bq_v4_platt_em.csv", index=False)
print(V4.round(4).to_string(index=False))
for e in ("cu", "moi"):
    h = V4[V4.thoi_ky == e]; R = int(h.R.sum())
    s_ = {c: int(h[c].sum()) for c in ["FN05", "FP05", "FN_that", "FP_that", "FN_em", "FP_em", "FN_platt", "FP_platt",
                                        "FN_bbse", "FP_bbse"]}
    rec = (s_["FN05"] - s_["FN_platt"]) / max(s_["FN05"] - s_["FN_that"], 1)
    rec_b = (s_["FN05"] - s_["FN_bbse"]) / max(s_["FN05"] - s_["FN_that"], 1)
    print(f"  [{e}] BBSE: FN {s_['FN_bbse']} FP {s_['FP_bbse']} | phan lay lai {rec_b:.2f}"
          f" | sai so ti le tb {np.mean(abs(h.pi_bbse-h.pi_that)):.4f}")
    print(f"  [{e}] R {R} | 0,5 FN {s_['FN05']} FP {s_['FP05']} | phan vi ti le that FN {s_['FN_that']} FP {s_['FP_that']}"
          f" | EM tho FN {s_['FN_em']} FP {s_['FP_em']} | EM sau Platt FN {s_['FN_platt']} FP {s_['FP_platt']}"
          f" | phan lay lai so voi ti le that {rec:.2f}"
          f" | sai so ti le tb: train {np.mean(abs(h.pi_train-h.pi_that)):.4f} EM {np.mean(abs(h.pi_em-h.pi_that)):.4f}"
          f" Platt {np.mean(abs(h.pi_em_platt-h.pi_that)):.4f}")

# ======================= V6
print("\n" + "=" * 20, "V6. hoi tu: lbfgs tol 1e-8, max_iter 20000")
for e in ("cu", "moi"):
    fn = fp = 0; dmax = 0.0; it_def = []
    for d in DR:
        k = KT[(d, e)]; te, tr, y = k["te"], k["tr"], k["y"]
        m0 = fit(tr, y); it_def.append(int(m0.n_iter_[0]))
        pt = fit(tr, y, tol=1e-8, max_iter=20000).predict_proba(M[te])[:, 1]
        t = y[te] == 1
        fn += int((t & (pt < .5)).sum()); fp += int((~t & (pt >= .5)).sum())
        dmax = max(dmax, float(np.abs(pt - k["p"]).max()))
    print(f"  [{e}] hoi tu: FN05 {fn} FP05 {fp} | so vong lbfgs mac dinh {it_def} | lech diem lon nhat {dmax:.3f}")

# ======================= V7
print("\n" + "=" * 20, "V7. so hoc tren ay_luoi.csv (da tren dia tu dem thu tam): tong loi theo tung C")
A = pd.read_csv(ROOT / "results/gr1_era_20261208/ay_luoi.csv")
fnn = [c for c in A.columns if c.startswith("FN_nn_")]; fpn = [c for c in A.columns if c.startswith("FP_nn_")]
A["FNn"] = A[fnn].mean(axis=1); A["FPn"] = A[fpn].mean(axis=1)
H = A.groupby(["phat", "C", "thoi_ky"])[["R", "FN_kt", "FP_kt", "FNn", "FPn"]].sum().reset_index()
H["phat_bo_sot"] = (H.FN_kt - H.FNn) / H.R
H["phat_tong_o"] = (H.FN_kt + H.FP_kt) - (H.FNn + H.FPn)
P7 = H.pivot_table(index=["phat", "C"], columns="thoi_ky", values=["phat_bo_sot", "phat_tong_o"])
P7.columns = [f"{a}_{b}" for a, b in P7.columns]
print(P7.round(4).to_string())
P7.round(4).to_csv(OUT / "bq_v7_ay_tong_loi.csv")
print(f"\nxong, {time.time()-T0:.0f}s")
