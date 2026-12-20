"""Tu kiem cac ham cham diem tu viet trong audit_ae_af_common.py (khong dung du lieu du an).

  /c/Python313/python.exe code/gr1_audit/audit_ae_af_0_selfcheck.py > results/gr1_audit_20261208/ae_af_0_selfcheck_console.txt
"""
import itertools
import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score
import audit_ae_af_common as A

A.utf8()
rng = np.random.default_rng(7)
bad = 0

# 1. ap_grouped phai bang sklearn, auc_mw phai bang sklearn, ke ca khi diem hoa nhieu
for _ in range(300):
    n = int(rng.integers(5, 60))
    y = rng.integers(0, 2, n)
    if y.sum() in (0, n):
        continue
    s = rng.integers(0, int(rng.integers(2, 8)), n).astype(float)
    bad += abs(A.ap_grouped(y, s) - average_precision_score(y, s)) > 1e-12
    bad += abs(A.auc_mw(y, s) - roc_auc_score(y, s)) > 1e-12
print("ap_grouped va auc_mw so voi sklearn, 300 vi du ngau nhien co hoa: so lan lech =", int(bad))

# 2. ap_expected phai bang trung binh AP tren MOI hoan vi trong nhom hoa (liet ke het, vi du nho)
bad2 = 0; worst = 0.0
for _ in range(60):
    n = int(rng.integers(4, 8))
    y = rng.integers(0, 2, n)
    if y.sum() in (0, n):
        continue
    s = rng.integers(0, 3, n).astype(float)
    vals = []
    for perm in itertools.permutations(range(n)):
        jit = np.empty(n); jit[list(perm)] = np.arange(n) / (10.0 * n)      # pha hoa theo hoan vi, khong doi thu tu nhom
        vals.append(A.ap_grouped(y, s + jit))
    d = abs(np.mean(vals) - A.ap_expected(y, s)); worst = max(worst, d)
    bad2 += d > 1e-10
print(f"ap_expected so voi liet ke het hoan vi, 60 vi du nho: so lan lech = {int(bad2)} | lech lon nhat {worst:.2e}")

# 3. fn_tie_range so voi liet ke het cach chon trong nhom hoa o bien
bad3 = 0
for _ in range(200):
    n = int(rng.integers(6, 14)); k = int(rng.integers(1, n))
    p = rng.integers(0, 4, n).astype(float); t = rng.integers(0, 2, n).astype(bool)
    lo, ex, hi, b, need = A.fn_tie_range(p, t, k)
    vk = np.sort(p)[::-1][k - 1]
    above = np.where(p > vk)[0]; tie = np.where(p == vk)[0]
    fns = []
    for comb in itertools.combinations(tie, k - len(above)):
        sel = np.zeros(n, bool); sel[above] = True; sel[list(comb)] = True
        fns.append(int((t & ~sel).sum()))
    bad3 += (min(fns) != lo) or (max(fns) != hi) or abs(np.mean(fns) - ex) > 1e-9
print("fn_tie_range so voi liet ke het, 200 vi du: so lan lech =", int(bad3))

# 4. wilson: vi du 218/228 cua ban goc
lo, hi = A.wilson(218, 228)
print(f"wilson(218, 228) = [{lo:.4f}; {hi:.4f}] (ban goc 0.9212; 0.9760)")
print("TAT CA KHOP" if (bad + bad2 + bad3) == 0 else "CO LECH")
