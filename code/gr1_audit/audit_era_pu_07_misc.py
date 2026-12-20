"""Kiem toan era_pu, buoc 7: cac kiem tra le.

  /c/Python313/python.exe -u code/gr1_audit/audit_era_pu_07_misc.py > results/gr1_audit_20261208/era_pu_07_misc_console.txt

  a. gia tri tho cua cot Data Year (dau * o 2019..2022) va cac cot phe duyet;
  b. nhanh khac thoi ky cua L2 co phu thuoc dung sai dung cua lbfgs khong (mac dinh tol 1e-4 dung sau 20..61 vong);
  c. 109 o bi bo sot (C4) nam trong bao nhieu bo gen. Doc tep era_pu_02_cross_era_old_cells.csv do buoc 02 ghi.
"""
import csv
import sys
import warnings
from collections import Counter
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_era_pu_load as L  # noqa: E402

L.utf8()
D = L.load()
old = D["old"]; n = len(old)
with open(L.DATA / "source_samples.csv", newline="", encoding="utf-8-sig") as fh:
    rows = list(csv.DictReader(fh))
print("=" * 30, "a. cot Data Year: gia tri tho")
print(sorted(Counter(r["Data Year"] for r in rows).items()))
print("AST Approved:", dict(Counter(r["AST Approved"] for r in rows)), "| WGS Approved:", dict(Counter(r["WGS Approved"] for r in rows)),
      "| Serotype:", dict(Counter(r["Serotype"] for r in rows)))

X = D["X"][:, D["band"]].astype(np.float64)
F = D["F"].astype(np.float64)
ERA = {"cu": old, "moi": ~old}
OKM = {d: ~np.isnan(D["Y"][d]) for d in L.PRIMARY}
YI = {d: np.where(OKM[d], D["Y"][d], 0).astype(int) for d in L.PRIMARY}
print("=" * 30, "b. nhanh khac thoi ky, L2 C=1: hoi tu va do nhay voi tol cua lbfgs")
for fname, Xm in (("accessory 4.073 cot", X), ("ho gene 30 cot", F)):
    for tol, mi in ((1e-4, 3000), (1e-8, 20000)):
        tot = {"cu": [0, 0, 0], "moi": [0, 0, 0]}; iters = []; caught = 0
        for d in L.PRIMARY:
            for e in ("cu", "moi"):
                te = np.where(OKM[d] & ERA[e])[0]; tr = np.where(OKM[d] & ~ERA[e])[0]
                m = LogisticRegression(C=1.0, max_iter=mi, tol=tol).fit(Xm[tr], YI[d][tr])
                iters.append(int(m.n_iter_[0]))
                p = m.predict_proba(Xm[te])[:, 1]; t = YI[d][te] == 1
                tot[e][0] += int((t & (p < 0.5)).sum()); tot[e][1] += int((~t & (p >= 0.5)).sum()); tot[e][2] += int(t.sum())
                if e == "cu":
                    caught += int((t & (p < 0.5) & L.rule_call(D, d)[te]).sum())
        print(f"  {fname}, tol {tol:g}, max_iter {mi}: so vong lap tu {min(iters)} toi {max(iters)} | cu FN {tot['cu'][0]} FP {tot['cu'][1]} R {tot['cu'][2]} "
              f"| moi FN {tot['moi'][0]} FP {tot['moi'][1]} R {tot['moi'][2]} | trong so o cu bi bo sot, luat bat duoc {caught}")

print("=" * 30, "c. 109 o bi bo sot nam trong bao nhieu bo gen (cac o cua mot bo gen khong doc lap)")
src = L.OUT / "era_pu_02_cross_era_old_cells.csv"
if src.exists():
    cells = list(csv.DictReader(open(src, encoding="utf-8")))
    R = [r for r in cells if r["y"] == "1"]
    miss = [r for r in R if float(r["p_khac_thoi_ky_L2_accessory"]) < 0.5]
    caught = [r for r in miss if r["luat_goi_khang"] == "1"]
    g_R = Counter(r["genome_id"] for r in R); g_miss = Counter(r["genome_id"] for r in miss); g_caught = Counter(r["genome_id"] for r in caught)
    print(f"  o khang thoi ky cu: {len(R)} o trong {len(g_R)} bo gen | o bi mo hinh bo sot: {len(miss)} o trong {len(g_miss)} bo gen "
          f"| o luat bat duoc: {len(caught)} o trong {len(g_caught)} bo gen")
    print("  phan bo so o bi bo sot moi bo gen:", sorted(Counter(g_miss.values()).items()))
    print(f"  so bo gen ma MOI o khang cua no deu bi bo sot: {sum(1 for g in g_miss if g_miss[g] == g_R[g])} tren {len(g_miss)}")
    print("  theo nam:", dict(Counter(r["nam"] for r in miss)))
else:
    print("  thieu tep", src, "- chay buoc 02 truoc")
