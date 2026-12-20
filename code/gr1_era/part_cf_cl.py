"""Cham dot CF va CL: GCN cua GR1 co dinh danh nut, va co them ho gene lam nut (dem thu hai muoi).

  /c/Python313/python.exe code/gr1_era/part_cf_cl.py > results/gr1_era_20261208/part_cf_cl_console.txt

Moi dinh nghia chep tu PREREGISTRATION_CF.md va PREREGISTRATION_CL.md. Doc du doan tap kiem cua hai lan huan luyen
(train_identity.py, train_identity_amr.py), so voi GCN goc da cong bo va cac doi chung cua dot BW, BZ.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
k150 = s.k150
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
BW = pd.read_csv(OUT / "bw_nguon_thu_tu.csv").set_index("thuoc")
NGUON = {"GCN goc": ROOT / "results/gr1_gcn/classification_{}_test_predictions.csv",
         "CF dinh danh": OUT / "cf_identity/{}_test_predictions.csv",
         "CL dinh danh cong ho gene": OUT / "cl_identity_amr/{}_test_predictions.csv",
         "chuan hoa readout (thang 11)": ROOT / "results/gr1_gcn/readout_20261114/test_predictions_M1_norm_{}.csv"}   # them dem 20, chi de mo ta


def trong_cum(y, sc, cl):
    hon = cap = 0.0
    for k in np.unique(cl):
        m = cl == k; r = sc[m & (y == 1)]; n_ = sc[m & (y == 0)]
        if len(r) and len(n_):
            d = r[:, None] - n_[None, :]; hon += (d > 0).sum() + 0.5 * (d == 0).sum(); cap += d.size
    return hon, cap


rows = []; tc = {}
for nm, pat in NGUON.items():
    for d in GD:
        p = Path(str(pat).format(d))
        if not p.exists():
            print("thieu", nm, d); continue
        g = pd.read_csv(p)
        y = g.y.to_numpy().astype(int); sc = g.probability.to_numpy()
        h, c_ = trong_cum(y, sc, k150.reindex(g.genome_id).to_numpy())
        t = tc.setdefault(nm, [0.0, 0.0]); t[0] += h; t[1] += c_
        pr05 = sc >= 0.5   # F1 o 0,5 tinh thang tu du doan, cung mot cach cho moi nguon (sua dem 20)
        tp_, fp_, fn_ = int((pr05 & (y == 1)).sum()), int((pr05 & (y == 0)).sum()), int((~pr05 & (y == 1)).sum())
        f1 = 2 * tp_ / max(2 * tp_ + fp_ + fn_, 1)
        rows.append(dict(mo_hinh=nm, thuoc=d, auc=roc_auc_score(y, sc), f1_05=f1, goi_05=int((sc >= .5).sum()), R=int(y.sum())))
T = pd.DataFrame(rows); T.round(4).to_csv(OUT / "cf_cl_ket_qua.csv", index=False)
pd.set_option("display.width", 200)
P = T.pivot_table(index="thuoc", columns="mo_hinh", values="auc")
P["L1 nut dinh danh (BW)"] = BW["nut_dinh_danh"]; P["L1 accessory (BW)"] = BW["accessory"]
print(P.round(4).to_string())
print("\ntrung binh nam thuoc:", P.mean().round(4).to_dict())
print("F1 o 0,5 va so lan goi khang:\n" + T.pivot_table(index="thuoc", columns="mo_hinh", values=["f1_05", "goi_05"]).round(3).to_string())
w = {nm: h / c_ for nm, (h, c_) in tc.items()}
print("\ndien tich ROC trong cum k150:", {k: round(v, 4) for k, v in w.items()})
m = P.mean()
print("\n" + "=" * 30, "cham du doan")
if "CF dinh danh" in P and P["CF dinh danh"].notna().sum() == 5:
    print(f"CF1 du doan: trung binh it nhat 0,85 -> {m['CF dinh danh']:.4f} -> {'dat' if m['CF dinh danh'] >= 0.85 else 'TRUOT'}")
    n2 = int((P["CF dinh danh"] > P["GCN goc"]).sum())
    print(f"CF2 du doan: hon GCN goc o it nhat 4 tren 5 -> {n2}/5 -> {'dat' if n2 >= 4 else 'TRUOT'}")
    print(f"CF3 du doan: trong cum it nhat 0,60 -> {w['CF dinh danh']:.4f} -> {'dat' if w['CF dinh danh'] >= 0.60 else 'TRUOT'}")
    print(f"CF4 du doan: van thap hon 0,886 -> {m['CF dinh danh']:.4f} -> {'dat' if m['CF dinh danh'] < 0.886 else 'TRUOT'}")
if "CL dinh danh cong ho gene" in P and P["CL dinh danh cong ho gene"].notna().sum() == 5 and P["CF dinh danh"].notna().sum() == 5:
    cl = "CL dinh danh cong ho gene"
    print(f"CL1 du doan: trung binh it nhat 0,95 -> {m[cl]:.4f} -> {'dat' if m[cl] >= 0.95 else 'TRUOT'}")
    n2 = int((P[cl] > P["CF dinh danh"]).sum()) if "CF dinh danh" in P else -1
    print(f"CL2 du doan: hon CF o it nhat 4 tren 5 -> {n2}/5 -> {'dat' if n2 >= 4 else 'TRUOT'}")
    print(f"CL3 du doan: trong cum it nhat 0,85 -> {w[cl]:.4f} -> {'dat' if w[cl] >= 0.85 else 'TRUOT'}")

# ------------------------------------------------------------------ mo ta them, viet truoc khi co ket qua, khong phai du doan
# Khoang tin cay bootstrap 95 phan tram cho chenh trung binh dien tich ROC nam thuoc, ghep cap tren cung bo gen tap kiem
# (rut lai bo gen trong tung thuoc, 2.000 lan, hat 20261222).
print("\n" + "=" * 30, "mo ta: chenh ghep cap, bootstrap")
dd = {}
for nm, pat in NGUON.items():
    for d in GD:
        p = Path(str(pat).format(d))
        if p.exists():
            g = pd.read_csv(p).set_index("genome_id")
            dd[(nm, d)] = g
rngb = np.random.default_rng(20261222)


def auc_rank(y, sc):
    r = pd.Series(sc).rank(method="average").to_numpy(); n1 = int(y.sum()); n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


for a_, b_ in (("CF dinh danh", "GCN goc"), ("CL dinh danh cong ho gene", "CF dinh danh"), ("CL dinh danh cong ho gene", "GCN goc"),
               ("CF dinh danh", "chuan hoa readout (thang 11)"), ("CL dinh danh cong ho gene", "chuan hoa readout (thang 11)")):
    if not all((a_, d) in dd and (b_, d) in dd for d in GD):
        continue
    diffs = []
    base = []
    for d in GD:
        ga, gb = dd[(a_, d)], dd[(b_, d)].reindex(dd[(a_, d)].index)
        assert (ga.y.to_numpy() == gb.y.to_numpy()).all()
        base.append((ga.y.to_numpy().astype(int), ga.probability.to_numpy(), gb.probability.to_numpy()))
    obs = np.mean([auc_rank(y, pa) - auc_rank(y, pb) for y, pa, pb in base])
    for _ in range(2000):
        vals = []
        for y, pa, pb in base:
            ix = rngb.integers(0, len(y), len(y))
            while y[ix].min() == y[ix].max():
                ix = rngb.integers(0, len(y), len(y))
            vals.append(auc_rank(y[ix], pa[ix]) - auc_rank(y[ix], pb[ix]))
        diffs.append(np.mean(vals))
    lo, hi = np.quantile(diffs, [0.025, 0.975])
    print(f"{a_} tru {b_}: chenh trung binh {obs:.4f}, khoang 95 phan tram {lo:.4f} toi {hi:.4f}")
