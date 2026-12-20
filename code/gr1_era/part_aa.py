"""Dot AA: hieu chinh tien nghiem bang EM, khong nhin nhan tap kiem.

  python code/gr1_era/part_aa.py > results/gr1_era_20261208/part_aa_console.txt
"""
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402
K.utf8()
rng = np.random.default_rng(20261208)
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc); M = Xacc[:, band]


def em_prior(p0, pi0, iters=200, tol=1e-9):
    """Saerens, Latinne, Decaestecker. Chi dung p0 va pi0, khong dung nhan tap kiem."""
    pi = float(np.mean(p0))
    for _ in range(iters):
        a = (pi / pi0) * p0
        b = ((1 - pi) / (1 - pi0)) * (1 - p0)
        p = a / np.maximum(a + b, 1e-12)
        pin = float(np.mean(p))
        if abs(pin - pi) < tol:
            pi = pin
            break
        pi = pin
    a = (pi / pi0) * p0
    b = ((1 - pi) / (1 - pi0)) * (1 - p0)
    return a / np.maximum(a + b, 1e-12), pi


rows = []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    idx = np.where(ok)[0]
    p_rand = np.full(len(y), np.nan); perm = rng.permutation(idx)
    for f in range(5):
        te = perm[f::5]; tr = np.setdiff1d(idx, te)
        p_rand[te] = LogisticRegression(C=1.0, max_iter=3000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        pi0 = float(y[tr].mean())
        p0 = LogisticRegression(C=1.0, max_iter=3000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
        pem, pi_hat = em_prior(p0, pi0)
        t = y[te] == 1
        rows.append(dict(thuoc=d, thoi_ky=e, R=int(t.sum()), n=len(te),
                         pi_train=pi0, pi_that=float(t.mean()), pi_em=pi_hat,
                         FN_ngau_nhien=int((t & (p_rand[te] < .5)).sum()),
                         FN_05=int((t & (p0 < .5)).sum()), FP_05=int((~t & (p0 >= .5)).sum()),
                         FN_em=int((t & (pem < .5)).sum()), FP_em=int((~t & (pem >= .5)).sum())))
A = pd.DataFrame(rows)
A.round(4).to_csv(OUT / "aa_em_prior.csv", index=False)
print(A.round(4).to_string(index=False))
g = A.groupby("thoi_ky").agg(R=("R", "sum"), n=("n", "sum"), FN_nn=("FN_ngau_nhien", "sum"),
                             FN05=("FN_05", "sum"), FP05=("FP_05", "sum"),
                             FNem=("FN_em", "sum"), FPem=("FP_em", "sum"))
g["bo_sot_ngau_nhien"] = (g.FN_nn / g.R).round(4)
g["bo_sot_05"] = (g.FN05 / g.R).round(4)
g["bo_sot_em"] = (g.FNem / g.R).round(4)
g["khoang_cach_05"] = (g.bo_sot_05 - g.bo_sot_ngau_nhien).round(4)
g["khoang_cach_em"] = (g.bo_sot_em - g.bo_sot_ngau_nhien).round(4)
print()
print(g[["R", "bo_sot_ngau_nhien", "bo_sot_05", "bo_sot_em", "khoang_cach_05", "khoang_cach_em",
         "FP05", "FPem"]].to_string())
g.round(4).to_csv(OUT / "aa_pooled.csv")
kc = float(g.at["cu", "khoang_cach_em"])
print(f"\nAA1 du doan: khoang cach o thoi ky cu duoi 0,0727 -> {kc:+.4f} -> "
      f"{'dat' if kc < 0.0727 else 'TRUOT'} (nguong than la +0,0291, nguong 0,5 la +0,1162)")
ok2 = []
for e in ("cu", "moi"):
    sub = A[A.thoi_ky == e]
    d_em = float(np.mean(np.abs(sub.pi_em - sub.pi_that)))
    d_tr = float(np.mean(np.abs(sub.pi_train - sub.pi_that)))
    print(f"  {e}: |pi_em tru pi_that| {d_em:.4f} | |pi_train tru pi_that| {d_tr:.4f}")
    ok2.append(d_em < d_tr)
print(f"AA2 du doan: EM gan ti le that hon tap huan luyen o ca hai chieu -> {'dat' if all(ok2) else 'TRUOT'}")
xau = float(g.at["moi", "khoang_cach_em"] - g.at["moi", "khoang_cach_05"])
print(f"AA3 du doan: o thoi ky moi, EM lam xau di duoi 0,02 -> {xau:+.4f} -> "
      f"{'dat' if xau < 0.02 else 'TRUOT'}")

print("\n" + "=" * 30, "AA4 (lam sau): neu biet truoc ti le khang that cua noi trien khai")
print("Khong phai nhan tung bo gen, chi mot con so tong: thu duoc tu giam sat dich te.")
rows = []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        pi0 = float(y[tr].mean()); pit = float(y[te].mean())
        p0 = LogisticRegression(C=1.0, max_iter=3000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
        a = (pit / pi0) * p0
        b = ((1 - pit) / (1 - pi0)) * (1 - p0)
        pfix = a / np.maximum(a + b, 1e-12)
        # nguong tuong duong: cat o phan vi 1 - pit cua diem goc
        thr = float(np.quantile(p0, 1 - pit))
        t = y[te] == 1
        rows.append(dict(thuoc=d, thoi_ky=e, R=int(t.sum()),
                         FN_05=int((t & (p0 < .5)).sum()), FP_05=int((~t & (p0 >= .5)).sum()),
                         FN_tile=int((t & (pfix < .5)).sum()), FP_tile=int((~t & (pfix >= .5)).sum()),
                         FN_phanvi=int((t & (p0 < thr)).sum()), FP_phanvi=int((~t & (p0 >= thr)).sum()),
                         nguong_phanvi=round(thr, 4)))
B = pd.DataFrame(rows)
B.to_csv(OUT / "aa4_known_prevalence.csv", index=False)
h = B.groupby("thoi_ky").agg(R=("R", "sum"), FN05=("FN_05", "sum"), FP05=("FP_05", "sum"),
                             FNt=("FN_tile", "sum"), FPt=("FP_tile", "sum"),
                             FNq=("FN_phanvi", "sum"), FPq=("FP_phanvi", "sum"))
for c, n in (("05", "nguong 0,5"), ("t", "chinh theo ti le that"), ("q", "cat o phan vi 1 tru ti le that")):
    h[f"bo_sot_{c}"] = (h[f"FN{c}"] / h.R).round(4)
print(h[["R", "bo_sot_05", "bo_sot_t", "bo_sot_q", "FP05", "FPt", "FPq"]].to_string())
base = {"cu": 0.1477, "moi": 0.1634}
for e in ("cu", "moi"):
    print(f"  {e}: khoang cach so voi chia ngau nhien | nguong 0,5 {h.at[e,'bo_sot_05']-base[e]:+.4f}"
          f" | chinh theo ti le that {h.at[e,'bo_sot_t']-base[e]:+.4f}"
          f" | cat o phan vi {h.at[e,'bo_sot_q']-base[e]:+.4f}")
print("nguong phan vi trung binh theo thuoc:", B.groupby("thoi_ky").nguong_phanvi.mean().round(4).to_dict())

print("\n" + "=" * 30, "AA5 (lam sau): cat o phan vi, nhung dung ti le do CHINH EM uoc luong")
print("Hoan toan khong dung nhan nao cua tap kiem, cung khong dung so lieu ben ngoai.")
rows = []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    idx = np.where(ok)[0]
    p_rand = np.full(len(y), np.nan); perm = rng.permutation(idx)
    for f in range(5):
        te = perm[f::5]; tr = np.setdiff1d(idx, te)
        p_rand[te] = LogisticRegression(C=1.0, max_iter=3000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        pi0 = float(y[tr].mean())
        p0 = LogisticRegression(C=1.0, max_iter=3000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
        _, pi_em = em_prior(p0, pi0)
        t = y[te] == 1
        out = dict(thuoc=d, thoi_ky=e, R=int(t.sum()), FN_nn=int((t & (p_rand[te] < .5)).sum()),
                   FP_nn=int((~t & (p_rand[te] >= .5)).sum()))
        for nm, pi in (("em", pi_em), ("train", pi0), ("that", float(t.mean()))):
            thr = float(np.quantile(p0, 1 - pi))
            out[f"FN_{nm}"] = int((t & (p0 < thr)).sum()); out[f"FP_{nm}"] = int((~t & (p0 >= thr)).sum())
        rows.append(out)
E = pd.DataFrame(rows)
E.to_csv(OUT / "aa5_quantile.csv", index=False)
h = E.groupby("thoi_ky").agg(R=("R", "sum"), **{f"{p}_{n}": (f"{p}_{n}", "sum")
                                                for p in ("FN", "FP") for n in ("nn", "em", "train", "that")})
for n, lab in (("nn", "chia ngau nhien o 0,5"), ("em", "cat o phan vi, ti le do EM uoc"),
               ("train", "cat o phan vi, ti le cua tap huan luyen"), ("that", "cat o phan vi, ti le that")):
    h[f"bo_sot_{n}"] = (h[f"FN_{n}"] / h.R).round(4)
print(h[["R"] + [f"bo_sot_{n}" for n in ("nn", "em", "train", "that")]
      + [f"FP_{n}" for n in ("nn", "em", "train", "that")]].to_string())
for e in ("cu", "moi"):
    b = float(h.at[e, "bo_sot_nn"])
    print(f"  {e}: khoang cach so voi chia ngau nhien | EM {h.at[e,'bo_sot_em']-b:+.4f}"
          f" | ti le tap huan luyen {h.at[e,'bo_sot_train']-b:+.4f} | ti le that {h.at[e,'bo_sot_that']-b:+.4f}")
