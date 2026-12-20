"""Dot CX: bo het 810 nut protein va moi canh STRING thi mo hinh CL con lai gi (dem thu hai muoi hai).

  /c/Python313/python.exe code/gr1_era/part_cx.py > results/gr1_era_20261209/part_cx_console.txt

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_CX.md. Cach do trong cum chep tu part_cf_cl.py,
cach dem bo sot o ngan sach chep tu part_cq.py.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
E8 = ROOT / "results/gr1_era_20261208"
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
k150 = s.k150
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
LUAT = {d: pd.Series(K.rule_pred(Xfam, CAT, d), index=s.index) for d in GD}
NGUON = {"CL (co nut protein)": E8 / "cl_identity_amr/{}_test_predictions.csv",
         "CF (khong ho gene)": E8 / "cf_identity/{}_test_predictions.csv",
         "CX hat 42": OUT / "cx_ho_gene/{}_test_predictions.csv",
         "CX hat 7": OUT / "cx_ho_gene_s7/{}_test_predictions.csv",
         "CX hat 2026": OUT / "cx_ho_gene_s2026/{}_test_predictions.csv"}


def trong_cum(y, sc, cl):
    hon = cap = 0.0
    for k in np.unique(cl):
        m = cl == k; r = sc[m & (y == 1)]; n_ = sc[m & (y == 0)]
        if len(r) and len(n_):
            d = r[:, None] - n_[None, :]; hon += (d > 0).sum() + 0.5 * (d == 0).sum(); cap += d.size
    return hon, cap


def fn_q(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum())
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    return float(t.sum() - (t & above).sum() - (k - above.sum()) / tie.sum() * (t & tie).sum())


rows = []; tc = {}
for nm, pat in NGUON.items():
    for d in GD:
        p = Path(str(pat).format(d))
        if not p.exists():
            print("thieu", nm, d); continue
        g = pd.read_csv(p, dtype={"genome_id": str})
        y = g.y.to_numpy().astype(int); sc = g.probability.to_numpy()
        h, c_ = trong_cum(y, sc, k150.reindex(g.genome_id).to_numpy())
        t_ = tc.setdefault(nm, [0.0, 0.0]); t_[0] += h; t_[1] += c_
        lab = Y[d].reindex(g.genome_id); keep = lab.notna().to_numpy()
        t = lab.to_numpy()[keep] == 1
        lu = LUAT[d].reindex(g.genome_id[keep]).to_numpy()
        rows.append(dict(mo_hinh=nm, thuoc=d, auc=roc_auc_score(y, sc), R=int(t.sum()), ngan_sach=int(lu.sum()),
                         FN_ns=fn_q(sc[keep], t, int(lu.sum()))))
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "cx_ho_gene_ket_qua.csv", index=False)
pd.set_option("display.width", 220)
P = T.pivot_table(index="thuoc", columns="mo_hinh", values="auc")
print(P.round(4).to_string())
m = P.mean()
print("\ntrung binh nam thuoc:", {k: round(v, 4) for k, v in m.items()})
w = {nm: h / c_ for nm, (h, c_) in tc.items()}
print("dien tich ROC trong cum k150:", {k: round(v, 4) for k, v in w.items()})
F = T.pivot_table(index="mo_hinh", values="FN_ns", aggfunc="sum")
print("bo sot ky vong gop o ngan sach cua luat:", {k: round(v, 2) for k, v in F.FN_ns.items()})
print("luat bo sot gop: 5 tren 103 (dot CQ)")

print("\n" + "=" * 30, "cham du doan")
du = [c for c in ("CX hat 42", "CX hat 7", "CX hat 2026") if c in P and P[c].notna().sum() == 5]
if "CX hat 42" in du:
    v = m["CX hat 42"]
    print(f"CX1 du doan (da co thong tin): trung binh it nhat 0,95 -> {v:.4f} -> {'dat' if v >= 0.95 else 'TRUOT'}")
    print(f"CX2 du doan: trong vong 0,02 cua CL 0,969 -> lech {v - m['CL (co nut protein)']:+.4f} -> "
          f"{'dat' if abs(v - m['CL (co nut protein)']) <= 0.02 else 'TRUOT'}")
    print(f"CX3 du doan: trong cum it nhat 0,85 -> {w['CX hat 42']:.4f} -> {'dat' if w['CX hat 42'] >= 0.85 else 'TRUOT'}")
    print(f"CX4 du doan: lon hon han CL -> {v:.4f} so {m['CL (co nut protein)']:.4f} -> "
          f"{'dat' if v > m['CL (co nut protein)'] else 'TRUOT'}")
    f42 = F.at["CX hat 42", "FN_ns"]
    print(f"CX5 du doan: bo sot ky vong gop nhieu nhat 10 -> {f42:.2f} -> {'dat' if f42 <= 10 else 'TRUOT'}")
if len(du) == 3:
    bien = max(m[c] for c in du) - min(m[c] for c in du)
    print(f"CX6 du doan: bien do ba hat nhieu nhat 0,02 -> {bien:.4f} -> {'dat' if bien <= 0.02 else 'TRUOT'}")
else:
    print(f"CX6: chi co {len(du)} hat du nam thuoc, chua cham")
