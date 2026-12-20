"""Dot AI: nua AP cua muc phat thoi ky, dieu treo so 6.

  python code/gr1_era/part_ai.py > results/gr1_era_20261208/part_ai_console.txt

O nguong than khoang cach thoi ky gan bang khong, ma o AP no la 0,0239. AP tom ca duong cong,
nguong than la mot diem tren duong cong ay. Dot nay doc xem thoi ky lam hong CHO NAO cua bang xep
hang, va cho ay co ai dung khong.

Ba nhanh, 10 hat, hai hinh phat dung nhu part_ac.py. Moi dinh nghia chep tu PREREGISTRATION_AI.md.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score, precision_recall_curve

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
SEEDS = list(range(10))
RECALLS = [0.50, 0.70, 0.80, 0.90, 0.95, 0.99]
PENS = {"L2": dict(penalty="l2", C=1.0, max_iter=3000, random_state=0),
        "L1": dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)}
BR = ["du_co", "cat_co", "vuot"]

s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc); M = Xacc[:, band]
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
print(f"{len(s)} bo gen | {M.shape[1]} cot | cu {int(old.sum())} | moi {int((~old).sum())}")


def fit_predict(tr, te, y, kw):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return LogisticRegression(**kw).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]


def prec_at(y, p, r_min):
    """Do chinh xac cao nhat dat duoc tai recall tu r_min tro len."""
    pr, rc, _ = precision_recall_curve(y, p)
    m = rc >= r_min
    return float(pr[m].max()) if m.any() else np.nan


def top_k(p, k):
    out = np.zeros(len(p), bool)
    if k > 0:
        out[np.argsort(-p)[:min(k, len(p))]] = True
    return out


rows = []
for pen, kw in PENS.items():
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        idx = np.where(ok)[0]
        te = np.where(ok & old)[0]
        tr_other = np.where(ok & ~old)[0]
        t = y[te].astype(bool)
        r = K.rule_pred(Xfam, cat_sua, d)[te]
        ngan_sach = int(r.sum())            # luat khong huan luyen, nen ngan sach khong doi theo nhanh
        p_cross = fit_predict(tr_other, te, y, kw)
        for seed in SEEDS:
            g = np.random.default_rng(seed)
            p_full = np.full(len(y), np.nan); perm = g.permutation(idx)
            for f in range(5):
                tef = perm[f::5]
                p_full[tef] = fit_predict(np.setdiff1d(idx, tef), tef, y, kw)
            p_m = np.full(len(y), np.nan); sub = g.permutation(te)
            for f in range(5):
                tef = sub[f::5]
                pool = np.setdiff1d(idx, tef)
                trf = g.choice(pool, size=min(len(tr_other), len(pool)), replace=False)
                p_m[tef] = fit_predict(trf, tef, y, kw)
            P = dict(du_co=p_full[te], cat_co=p_m[te], vuot=p_cross)
            row = dict(phat=pen, thuoc=d, hat=seed, R=int(t.sum()), n=len(te),
                       ngan_sach=ngan_sach, FN_luat=int((t & ~r).sum()))
            for b in BR:
                pb = P[b]
                row[f"ap_{b}"] = float(average_precision_score(t, pb))
                row[f"auc_{b}"] = float(roc_auc_score(t, pb))
                row[f"FN_khop_{b}"] = int((t & ~top_k(pb, ngan_sach)).sum())
                for rc in RECALLS:
                    row[f"pr{int(rc * 100)}_{b}"] = prec_at(t, pb, rc)
            rows.append(row)
A = pd.DataFrame(rows)
A.round(4).to_csv(OUT / "ai_branches.csv", index=False)

for pen in PENS:
    print("=" * 30, pen)
    sub = A[A.phat == pen]
    m = sub.groupby("hat")[[f"{k}_{b}" for k in ("ap", "auc") for b in BR]].mean()
    print("AP va AUC trung binh theo thuoc, tung hat (trung binh 10 hat o dong cuoi):")
    print(m.round(4).to_string())
    print("trung binh:", m.mean().round(4).to_dict())
    for k, ten in (("ap", "AP"), ("auc", "AUC")):
        gia_co = (m[f"{k}_du_co"] - m[f"{k}_cat_co"])
        kc = (m[f"{k}_cat_co"] - m[f"{k}_vuot"])
        print(f"  {ten}: gia cua co {gia_co.mean():+.4f} "
              f"[{np.percentile(gia_co, 10):+.4f}; {np.percentile(gia_co, 90):+.4f}] | "
              f"thoi ky sau khi cat co {kc.mean():+.4f} "
              f"[{np.percentile(kc, 10):+.4f}; {np.percentile(kc, 90):+.4f}]")

# bootstrap tren cap (hat, thuoc), 2.000 lan
print("\n" + "=" * 30, "bootstrap 2.000 lan tren cap (hat, thuoc)")
rng = np.random.default_rng(20261208)
boot = {}
for pen in PENS:
    sub = A[A.phat == pen].reset_index(drop=True)
    for k in ("ap", "auc"):
        v = (sub[f"{k}_cat_co"] - sub[f"{k}_vuot"]).to_numpy()
        bs = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(2000)])
        boot[(pen, k)] = bs
        print(f"{pen} {k.upper()}: thoi ky sau khi cat co {v.mean():+.4f} "
              f"[{np.percentile(bs, 10):+.4f}; {np.percentile(bs, 90):+.4f}] "
              f"(95%: [{np.percentile(bs, 2.5):+.4f}; {np.percentile(bs, 97.5):+.4f}])")

lo, hi = np.percentile(boot[("L1", "ap")], 10), np.percentile(boot[("L1", "ap")], 90)
print(f"\nAI1 du doan: voi L1, khoang AP chua so khong -> [{lo:+.4f}; {hi:+.4f}] -> "
      f"{'dat' if lo <= 0 <= hi else 'TRUOT'}")

m2 = A[A.phat == "L2"].groupby("hat")[[f"{k}_{b}" for k in ("ap", "auc") for b in BR]].mean()
kc_ap = float((m2.ap_cat_co - m2.ap_vuot).mean())
kc_auc = float((m2.auc_cat_co - m2.auc_vuot).mean())
print(f"AI2 du doan: voi L2, khoang cach AUC nho hon mot nua khoang cach AP -> "
      f"AUC {kc_auc:+.4f} so voi AP {kc_ap:+.4f} = {kc_auc / kc_ap:.1%} -> "
      f"{'dat' if kc_auc < 0.5 * kc_ap else 'TRUOT'}")

print("\n" + "=" * 30, "AI3 chỗ tụt nằm ở recall nào")
pr_rows = []
for pen in PENS:
    sub = A[A.phat == pen]
    for rc in RECALLS:
        c = sub.groupby("hat")[[f"pr{int(rc * 100)}_{b}" for b in BR]].mean().mean()
        pr_rows.append(dict(phat=pen, recall=rc,
                            du_co=round(float(c[f"pr{int(rc * 100)}_du_co"]), 4),
                            cat_co=round(float(c[f"pr{int(rc * 100)}_cat_co"]), 4),
                            vuot=round(float(c[f"pr{int(rc * 100)}_vuot"]), 4),
                            kc=round(float(c[f"pr{int(rc * 100)}_cat_co"]
                                           - c[f"pr{int(rc * 100)}_vuot"]), 4)))
PR = pd.DataFrame(pr_rows)
PR.to_csv(OUT / "ai_precision_recall.csv", index=False)
print(PR.to_string(index=False))
k95 = float(PR[(PR.phat == "L2") & (PR.recall == 0.95)].kc.iloc[0])
k50 = float(PR[(PR.phat == "L2") & (PR.recall == 0.50)].kc.iloc[0])
print(f"AI3 du doan: khoang cach tai recall 0,95 lon hon ba lan khoang cach tai recall 0,50 -> "
      f"{k95:.4f} so voi {k50:.4f} = {k95 / k50:.1f} lan -> "
      f"{'dat' if k95 > 3 * k50 else 'TRUOT'}")

print("\n" + "=" * 30, "AI4 thuoc nao ganh khoang cach AP")
pd_rows = []
for pen in PENS:
    sub = A[A.phat == pen].groupby("thuoc")[[f"ap_{b}" for b in BR]].mean()
    sub["kc_thoi_ky"] = (sub.ap_cat_co - sub.ap_vuot).round(4)
    sub["gia_co"] = (sub.ap_du_co - sub.ap_cat_co).round(4)
    sub["phat"] = pen
    pd_rows.append(sub.round(4))
PDR = pd.concat(pd_rows)
PDR.to_csv(OUT / "ai_by_drug.csv")
print(PDR.to_string())
l2 = PDR[PDR.phat == "L2"].kc_thoi_ky.sort_values(ascending=False)
hai = float(l2.iloc[:2].sum()); tong = float(l2.clip(lower=0).sum())
print(f"AI4 du doan: hai thuoc nang nhat ganh tu 60% khoang cach AP -> "
      f"{list(l2.index[:2])} ganh {hai:.4f} tren tong duong {tong:.4f} = {hai / tong:.1%} -> "
      f"{'dat' if hai / tong >= 0.6 else 'TRUOT'}")

print("\n" + "=" * 30, "AI5 o ngan sach bang luat, khoang cach thoi ky con may o")
for pen in PENS:
    sub = A[A.phat == pen]
    g = sub.groupby("hat").agg(R=("R", "sum"), FN_luat=("FN_luat", "sum"),
                               **{f"FN_khop_{b}": (f"FN_khop_{b}", "sum") for b in BR})
    print(f"{pen}: luat {int(g.FN_luat.mean())} o | du co {g.FN_khop_du_co.mean():.1f} | "
          f"cat co {g.FN_khop_cat_co.mean():.1f} | vuot {g.FN_khop_vuot.mean():.1f} "
          f"(tren {int(g.R.mean())} o khang)")
    if pen == "L1":
        kc = float((g.FN_khop_vuot - g.FN_khop_cat_co).mean())
        print(f"AI5 du doan: voi L1, khoang cach thoi ky sau khi cat co khong qua 3 o -> "
              f"{kc:+.1f} o -> {'dat' if kc <= 3 else 'TRUOT'}")
