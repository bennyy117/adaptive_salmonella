"""Dot DG: gop bang TONG thay vi trung binh co chua duoc cho cat ngoai cohort khong (dem thu hai muoi hai).

  /c/Python313/python.exe code/gr1_era/part_dg.py > results/gr1_era_20261209/part_dg_console.txt

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_DG.md. Ngan sach va danh muc chep tu part_da.py,
tuong quan pha loang chep tu part_de_pha_loang.py.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
Xe, Ye, sv = K.load_external()
Xi, Yi, _, _ = K.load_internal()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)          # nhu part_da.py
CAT_noi = K.revise(K.audit(Xi, Yi, K.CN.FAM_DRUG), K.CN.FAM_DRUG)      # ngoai mau, nhu part_da2.py
NOI = {"CX trung binh": OUT / "cx_ho_gene", "CX hat 7": OUT / "cx_ho_gene_s7", "CX hat 2026": OUT / "cx_ho_gene_s2026",
       "DG tong": OUT / "dg_tong", "DG tong hat 7": OUT / "dg_tong_s7", "DG tong hat 2026": OUT / "dg_tong_s2026"}


def fn_q(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum())
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    return float(t.sum() - (t & above).sum() - (k - above.sum()) / tie.sum() * (t & tie).sum())


rows = []
for nm, p in NOI.items():
    for d in GD:
        f = p / f"{d}_test_predictions.csv"
        if not f.exists():
            print("thieu", nm, d); continue
        g = pd.read_csv(f, dtype={"genome_id": str})
        rows.append(dict(mo_hinh=nm, thuoc=d, auc=roc_auc_score(g.y.to_numpy().astype(int), g.probability.to_numpy())))
T = pd.DataFrame(rows)
pd.set_option("display.width", 220)
P = T.pivot_table(index="thuoc", columns="mo_hinh", values="auc")
print("tap kiem noi bo:\n" + P.round(4).to_string())
m = P.mean()
print("\ntrung binh nam thuoc:", {k: round(v, 4) for k, v in m.items()})

ng = []
for d in GD:
    f = OUT / f"dg_tong/{d}_external_predictions.csv"
    if not f.exists():
        print("thieu ngoai", d); continue
    g = pd.read_csv(f, dtype={"key": str}); g = g[g.y.notna()]
    y = g.y.to_numpy() > 0; pr = g.probability.to_numpy()
    k_ho = (Xe.loc[g.key].to_numpy() > 0).sum(axis=1)
    r = spearmanr(k_ho[y], pr[y])
    row = dict(thuoc=d, n=len(g), R=int(y.sum()), auc=roc_auc_score(y, pr),
               spearman=float(r[0]), p=float(r[1]))
    for ten, C_ in (("ngoai", CAT), ("noi bo", CAT_noi)):
        lu = K.rule_pred(Xe.loc[g.key], C_, d); kk = int(lu.sum())
        row[f"k {ten}"] = kk; row[f"FN luat {ten}"] = int((y & ~lu).sum()); row[f"FN DG {ten}"] = fn_q(pr, y, kk)
    ng.append(row)
N = pd.DataFrame(ng)
T.round(4).to_csv(OUT / "dg_tong_ket_qua.csv", index=False)
N.round(4).to_csv(OUT / "dg_ngoai_cohort.csv", index=False)
print("\nngoai cohort, ban gop tong:\n" + N.round(3).to_string(index=False))
print(f"\ngop: dien tich ROC trung binh {N.auc.mean():.4f} (CX 0,9834); bo sot ky vong {N['FN DG ngoai'].sum():.2f} "
      f"(CX 87,96) voi danh muc trong mau, {N['FN DG noi bo'].sum():.2f} (CX 85,00) ngoai mau; "
      f"luat {int(N['FN luat ngoai'].sum())} va {int(N['FN luat noi bo'].sum())}")

print("\n" + "=" * 30, "cham du doan")
nd = int((N.spearman > 0).sum())
print(f"DG1 du doan (da co thong tin): Spearman duong o it nhat 4 tren 5 -> {nd}/5 "
      f"({dict(zip(N.thuoc, N.spearman.round(3)))}) -> {'dat' if nd >= 4 else 'TRUOT'}")
fn = N["FN DG ngoai"].sum()
print(f"DG2 du doan: bo sot ky vong ngoai cohort duoi 40 -> {fn:.2f} -> {'dat' if fn < 40 else 'TRUOT'}")
if "DG tong" in m:
    print(f"DG3 du doan: noi bo trong vong 0,02 cua 0,9609 -> {m['DG tong']:.4f}, lech {m['DG tong']-0.9609:+.4f} -> "
          f"{'dat' if abs(m['DG tong']-0.9609) <= 0.02 else 'TRUOT'}")
a = float(N.auc.mean())
print(f"DG4 du doan: dien tich ROC ngoai cohort cao hon 0,9834 -> {a:.4f} -> {'dat' if a > 0.9834 else 'TRUOT'}")
print(f"DG5 du doan: van bo sot nhieu hon 24 cua luat -> {fn:.2f} -> {'dat' if fn > 24 else 'TRUOT'}")
