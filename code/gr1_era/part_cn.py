"""Dot CN: GCN cua GR1 sau khi chua dau ra (ban chuan hoa cua thang 11) co con xep nguoc trong dong khong (dem thu hai muoi).

  /c/Python313/python.exe code/gr1_era/part_cn.py > results/gr1_era_20261208/part_cn_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CN.md. Trong dong va eta binh phuong chep tu part_bz.py.
Doc du doan tap kiem da luu cua ban chuan hoa (readout_20261114, M1_norm) va cua ban da cong bo.
"""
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
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
DA_BAO = {"AMP": 0.8937, "AUG": 0.9003, "AXO": 0.9435, "CHL": 0.9163, "FOX": 0.8305}   # readout_20261114/SUMMARY_VI.md muc 4
NGUON = {"ban da cong bo": ROOT / "results/gr1_gcn/classification_{}_test_predictions.csv",
         "ban chuan hoa": ROOT / "results/gr1_gcn/readout_20261114/test_predictions_M1_norm_{}.csv",
         "CF dinh danh": OUT / "cf_identity/{}_test_predictions.csv",
         "CL dinh danh cong ho gene": OUT / "cl_identity_amr/{}_test_predictions.csv"}


def trong_cum(y, sc, cl):
    hon = cap = 0.0
    for k in np.unique(cl):
        m = cl == k
        r = sc[m & (y == 1)]; n_ = sc[m & (y == 0)]
        if len(r) and len(n_):
            d = r[:, None] - n_[None, :]
            hon += (d > 0).sum() + 0.5 * (d == 0).sum(); cap += d.size
    return hon, cap


def eta2(sc, cl):
    keep = np.isin(cl, [k for k in np.unique(cl) if (cl == k).sum() >= 2])
    sst = ((sc[keep] - sc[keep].mean()) ** 2).sum()
    ssb = sum((cl[keep] == k).sum() * (sc[keep][cl[keep] == k].mean() - sc[keep].mean()) ** 2 for k in np.unique(cl[keep]))
    return ssb / sst


rows = []; tong = {}; ids = {}
for nm, pat in NGUON.items():
    for d in GD:
        p = Path(str(pat).format(d))
        if not p.exists():
            continue
        g = pd.read_csv(p)
        y = g.y.to_numpy().astype(int); sc = g.probability.to_numpy(); cl = s.k150.reindex(g.genome_id).to_numpy()
        assert not pd.isna(cl).any()
        ids.setdefault(d, set(g.genome_id)); assert set(g.genome_id) == ids[d], (nm, d)
        auc = roc_auc_score(y, sc)
        if nm == "ban chuan hoa":
            assert abs(auc - DA_BAO[d]) < 5.1e-5, (d, auc)
        h, c_ = trong_cum(y, sc, cl)
        t = tong.setdefault(nm, [0.0, 0.0, []]); t[0] += h; t[1] += c_; t[2].append(eta2(sc, cl))
        rows.append(dict(mo_hinh=nm, thuoc=d, auc=auc, auc_trong_dong=h / c_ if c_ else np.nan, cap=c_, eta2=eta2(sc, cl)))
T = pd.DataFrame(rows); T.round(4).to_csv(OUT / "cn_ban_chuan_hoa.csv", index=False)
pd.set_option("display.width", 200)
print("kiem nhat quan: dien tich ROC cua ban chuan hoa khop so da bao o ca nam thuoc; bon nguon cung bo gen tap kiem")
print(T.pivot_table(index="thuoc", columns="mo_hinh", values="auc").round(4).to_string())
print("trung binh nam thuoc (chi nguon du nam thuoc):", {nm: round(float(q.auc.mean()), 4) for nm, q in T.groupby("mo_hinh") if len(q) == 5})
print("\ntrong dong k150 theo thuoc:\n" + T.pivot_table(index="thuoc", columns="mo_hinh", values="auc_trong_dong").round(4).to_string())
W = {nm: (h / c_, float(np.mean(e)), len(e)) for nm, (h, c_, e) in tong.items()}
print("\ngop nam thuoc (trong dong, eta binh phuong trung binh, so thuoc):")
for nm, (w, e, n) in W.items():
    print(f"   {nm:28s} {w:.4f}  {e:.4f}  {n}")
assert abs(W["ban da cong bo"][0] - 0.3972) < 5.1e-5 and abs(W["ban da cong bo"][1] - 0.6044) < 5.1e-5, W["ban da cong bo"]   # khop dot BZ

print("\n" + "=" * 30, "cham du doan")
w1, e1 = W["ban chuan hoa"][0], W["ban chuan hoa"][1]
print(f"CN1 du doan: ban chuan hoa trong dong it nhat 0,60 -> {w1:.4f} -> {'dat' if w1 >= 0.60 else 'TRUOT'}")
print(f"CN2 du doan: eta binh phuong cua ban chuan hoa duoi 0,604 -> {e1:.4f} -> {'dat' if e1 < 0.604 else 'TRUOT'}")
if W.get("CL dinh danh cong ho gene", (0, 0, 0))[2] == 5:
    mc = T[T.mo_hinh == "CL dinh danh cong ho gene"].auc.mean(); mn = T[T.mo_hinh == "ban chuan hoa"].auc.mean()
    print(f"CN3 du doan: CL hon ban chuan hoa it nhat 0,03 -> {mc:.4f} so voi {mn:.4f}, chenh {mc - mn:+.4f} -> "
          f"{'dat' if mc - mn >= 0.03 else 'TRUOT'}")
else:
    print("CN3: CL chua xong du nam thuoc, chua cham")
