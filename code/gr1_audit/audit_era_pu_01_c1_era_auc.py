"""Kiem toan era_pu, C1: thoi ky phan lap doc duoc tu ma tran gene o AUC 0,959.

  /c/Python313/python.exe code/gr1_audit/audit_era_pu_01_c1_era_auc.py > results/gr1_audit_20261208/era_pu_01_c1_console.txt

Ban goc: code/gr1_transfer/part_fgh.py dong 77 toi 92 (F4, 07/12): LR L2 C=1 tren 4.073 cot dai,
StratifiedKFold(5, shuffle, random_state=0..4), AUC cua du doan ngoai phan gop lai, trung binh 5 hat.
Duong doc lap o day:
  A. dung lai dung cach chia cua ban goc (de xem con so co tai lap chinh xac khong), AUC tu viet (Mann-Whitney);
  B. cach chia phan tang TU VIET, 10 hat khac (2000..2009), de xem phu thuoc hat;
  C. doi chung hoan vi nhan thoi ky (phai ve 0,5), de loai ro ri trong chinh quy trinh;
  D. giu tron dong K150 (ban goc bao 0,930), bang GroupKFold va bang cach gan nhom tu viet;
  E. boi canh: AUC tu 30 cot ho gene, tu ca 18.125 cot (chot truoc F4 viet 18.125), va cot don manh nhat.
"""
import sys
import time
import warnings
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, GroupKFold

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_era_pu_load as L  # noqa: E402

L.utf8()
D = L.load()
X = D["X"][:, D["band"]].astype(np.float64)
y = D["old"].astype(int)
n = len(y)
print(f"nhan: 1 = phan lap 2015 hoac 2016 | duong {int(y.sum())} tren {n} | ti le {y.mean():.4f}")


def lr():
    return LogisticRegression(C=1.0, max_iter=3000)


def oof(Xm, yy, folds):
    """folds: mang so nguyen 0..k-1 gan moi bo gen vao mot phan. Tra du doan ngoai phan."""
    p = np.full(len(yy), np.nan)
    for f in np.unique(folds):
        te = folds == f
        p[te] = lr().fit(Xm[~te], yy[~te]).predict_proba(Xm[te])[:, 1]
    assert not np.isnan(p).any()
    return p


def my_strat_folds(yy, k, seed):
    """Chia phan tang tu viet: xao tung lop roi chia vong tron."""
    g = np.random.default_rng(seed)
    folds = np.empty(len(yy), int)
    for c in (0, 1):
        idx = g.permutation(np.where(yy == c)[0])
        folds[idx] = np.arange(len(idx)) % k
    return folds


t0 = time.time()
print("=" * 30, "A. dung cach chia cua ban goc (StratifiedKFold, hat 0..4)")
aucs, perfold = [], []
for sd in range(5):
    folds = np.empty(n, int)
    for f, (_, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=sd).split(X, y)):
        folds[te] = f
    p = oof(X, y, folds)
    a = L.auc_rank(y, p)
    pf = [L.auc_rank(y[folds == f], p[folds == f]) for f in range(5)]
    aucs.append(a); perfold.append(np.mean(pf))
    print(f"  hat {sd}: AUC gop ngoai phan {a:.4f} | trung binh AUC tung phan {np.mean(pf):.4f} "
          f"(tu {min(pf):.4f} toi {max(pf):.4f})")
print(f"A. trung binh 5 hat: {np.mean(aucs):.4f} (tu {min(aucs):.4f} toi {max(aucs):.4f}) | "
      f"ban goc bao 0.9587 | trung binh AUC tung phan: {np.mean(perfold):.4f}")
print(f"   [{time.time() - t0:.0f} giay]")

print("=" * 30, "B. cach chia phan tang tu viet, hat 2000..2009")
aucs_b = []
for sd in range(2000, 2010):
    p = oof(X, y, my_strat_folds(y, 5, sd))
    aucs_b.append(L.auc_rank(y, p))
print("  AUC tung hat:", [round(a, 4) for a in aucs_b])
print(f"B. trung binh 10 hat: {np.mean(aucs_b):.4f} (tu {min(aucs_b):.4f} toi {max(aucs_b):.4f}), "
      f"do lech chuan {np.std(aucs_b, ddof=1):.4f}")
print(f"   [{time.time() - t0:.0f} giay]")

print("=" * 30, "C. doi chung: hoan vi nhan thoi ky roi chay dung quy trinh B (5 lan)")
g = np.random.default_rng(777)
aucs_c = []
for r in range(5):
    yp = g.permutation(y)
    p = oof(X, yp, my_strat_folds(yp, 5, 3000 + r))
    aucs_c.append(L.auc_rank(yp, p))
print("  AUC khi nhan bi hoan vi:", [round(a, 4) for a in aucs_c], "| trung binh", round(float(np.mean(aucs_c)), 4))
print(f"   [{time.time() - t0:.0f} giay]")

print("=" * 30, "D. giu tron dong K150 (ban goc bao 0.9300)")
import csv  # noqa: E402
k150 = {}
with open(L.ROOT / "results/gr1_gcn/lineage_20261116/folds.csv", newline="", encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        k150[r["genome_id"]] = int(r["cluster_L150"])
grp = np.array([k150[g_] for g_ in D["ids"]])
print(f"  {len(np.unique(grp))} cum K150 | cum lon nhat {np.bincount(grp).max()} bo gen")
folds = np.empty(n, int)
for f, (_, te) in enumerate(GroupKFold(5).split(X, y, grp)):
    folds[te] = f
p = oof(X, y, folds)
print(f"  GroupKFold(5) cua sklearn: AUC gop {L.auc_rank(y, p):.4f} | co phan: "
      f"{[int((folds == f).sum()) for f in range(5)]}")
# gan nhom tu viet: xao thu tu cum, gan cum vao phan dang nho nhat; 5 hat
aucs_d = []
for sd in range(5):
    gg = np.random.default_rng(4000 + sd)
    cl, cnt = np.unique(grp, return_counts=True)
    order = gg.permutation(len(cl))
    # cum lon truoc de can bang, nhung thu tu giua cac cum cung co la ngau nhien
    order = order[np.argsort(-cnt[order], kind="stable")]
    size = np.zeros(5, int); assign = {}
    for j in order:
        f = int(np.argmin(size)); assign[cl[j]] = f; size[f] += cnt[j]
    folds = np.array([assign[c] for c in grp])
    p = oof(X, y, folds)
    aucs_d.append(L.auc_rank(y, p))
print("  gan cum tu viet, 5 hat:", [round(a, 4) for a in aucs_d], "| trung binh", round(float(np.mean(aucs_d)), 4))
print(f"   [{time.time() - t0:.0f} giay]")

print("=" * 30, "E. boi canh")
F = D["F"].astype(np.float64)
aucs_f = [L.auc_rank(y, oof(F, y, my_strat_folds(y, 5, sd))) for sd in range(2000, 2005)]
print(f"  30 cot ho gene, 5 hat: AUC {np.mean(aucs_f):.4f} (tu {min(aucs_f):.4f} toi {max(aucs_f):.4f})")
Xall = D["X"].astype(np.float64)
aucs_all = [L.auc_rank(y, oof(Xall, y, my_strat_folds(y, 5, sd))) for sd in range(2000, 2002)]
print(f"  ca 18.125 cot (nhu chot truoc F4 viet), 2 hat: AUC {np.mean(aucs_all):.4f}")
# cot don: AUC cua tung cot nhi phan = 0,5 + |P(x=1|cu) - P(x=1|moi)| / 2
f1 = X[y == 1].mean(axis=0); f0 = X[y == 0].mean(axis=0)
single = 0.5 + np.abs(f1 - f0) / 2
top = np.argsort(-single)[:8]
print("  cot don manh nhat (AUC tren ca tap, khong CV):")
for j in top:
    print(f"    {D['genes'][D['band'][j]][:40]:<40} AUC {single[j]:.4f} | tan suat cu {f1[j]:.3f} | moi {f0[j]:.3f}")
print(f"   [{time.time() - t0:.0f} giay]")
