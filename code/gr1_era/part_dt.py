"""Dot DT: bo cac o bi co ra thi so sanh cua hai muoi ba dem co doi khong (dem thu hai muoi tu).

  /c/Python313/python.exe code/gr1_era/part_dt.py > results/gr1_era_20261211/part_dt_console.txt

Moi dinh nghia chep tu results/gr1_era_20261211/PREREGISTRATION_DT.md. Co lay dung tu part_ds.py.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261211"
E9 = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")
d = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def tap(x):
    if not isinstance(x, str):
        return frozenset()
    return frozenset({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO)


ALS = dict(zip(d.key.astype(str), d.AMR_genotypes.map(tap)))
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, sv = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
COH = {"noi bo": (Xi, Yi, pd.Series("Typhimurium", index=Yi.index)), "ngoai cohort": (Xe, Ye, sv)}


def co_flag(ids, yv, serovar):
    g = {}
    for i, k in enumerate(ids):
        g.setdefault((serovar.get(k, "?"), ALS.get(str(k), frozenset())), []).append(i)
    fl = np.zeros(len(ids), bool)
    for v in g.values():
        yy = yv[v]
        if yy.any() and (~yy).any():
            fl[v] = True
    return fl


rows = []
for ten, (X, Y, serovar) in COH.items():
    truoc = dict(R=0, FN=0, FP=0, n=0); sau = dict(R=0, FN=0, FP=0, n=0)
    for d_ in K.PRIMARY:
        y = Y[d_].dropna(); ids = list(y.index)
        yv = y.to_numpy() > 0
        lu = K.rule_pred(X.loc[ids], CAT, d_)
        fl = co_flag(ids, yv, serovar)
        for nhom, m in (("truoc", np.ones(len(ids), bool)), ("sau", ~fl)):
            t = truoc if nhom == "truoc" else sau
            t["n"] += int(m.sum()); t["R"] += int((yv & m).sum())
            t["FN"] += int((yv & ~lu & m).sum()); t["FP"] += int(((~yv) & lu & m).sum())
    for nhom, t in (("truoc khi loc", truoc), ("sau khi loc", sau)):
        rows.append(dict(cohort=ten, buoc=nhom, n_o=t["n"], R=t["R"], FN=t["FN"], FP=t["FP"],
                         ti_le_bo_sot=t["FN"] / max(t["R"], 1)))
T = pd.DataFrame(rows)
T.round(5).to_csv(OUT / "dt_sau_khi_loc.csv", index=False)
pd.set_option("display.width", 220)
print(T.round(4).to_string(index=False))

# ngan sach goi khang tren tap kiem noi bo, nam thuoc GCN, mo hinh CX hat 42
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def fn_q(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum())
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    return float(t.sum() - (t & above).sum() - (k - above.sum()) / tie.sum() * (t & tie).sum())


r2 = []
for nhom in ("truoc khi loc", "sau khi loc"):
    fl_tot = fm_tot = 0.0; R = 0
    for d_ in GD:
        g = pd.read_csv(E9 / f"cx_ho_gene/{d_}_test_predictions.csv", dtype={"genome_id": str})
        lab = Yi[d_].reindex(g.genome_id); keep = lab.notna().to_numpy()
        ids = list(g.genome_id[keep]); yv = lab.to_numpy()[keep] > 0
        p = g.probability.to_numpy()[keep]
        lu = K.rule_pred(Xi.loc[ids], CAT, d_)
        fl = co_flag(ids, yv, pd.Series("Typhimurium", index=ids))
        m = np.ones(len(ids), bool) if nhom == "truoc khi loc" else ~fl
        yv2 = yv[m]; p2 = p[m]; lu2 = lu[m]
        R += int(yv2.sum()); fl_tot += int((yv2 & ~lu2).sum()); fm_tot += fn_q(p2, yv2, int(lu2.sum()))
    r2.append(dict(buoc=nhom, R_tap_kiem=R, luat_bo_sot=fl_tot, mo_hinh_bo_sot=round(fm_tot, 2)))
T2 = pd.DataFrame(r2)
T2.to_csv(OUT / "dt_ngan_sach.csv", index=False)
print("\ntren tap kiem noi bo, nam thuoc, o ngan sach goi khang:\n" + T2.to_string(index=False))

print("\n" + "=" * 30, "cham du doan")
a = T[(T.cohort == "noi bo") & (T.buoc == "truoc khi loc")].iloc[0]
b = T[(T.cohort == "noi bo") & (T.buoc == "sau khi loc")].iloc[0]
print(f"DT1 du doan: bo sot noi bo giam it nhat mot nua tu 38 -> {int(b.FN)} -> {'dat' if b.FN <= 19 else 'TRUOT'}")
print(f"DT2 du doan: ti le bo sot cung giam -> {a.ti_le_bo_sot:.4f} xuong {b.ti_le_bo_sot:.4f} -> "
      f"{'dat' if b.ti_le_bo_sot < a.ti_le_bo_sot else 'TRUOT'}")
x, z = T2.iloc[0], T2.iloc[1]
print(f"DT3 du doan: luat va mo hinh van bang nhau sau khi loc -> luat {z.luat_bo_sot:.1f} so mo hinh {z.mo_hinh_bo_sot:.2f} -> "
      f"{'dat' if abs(z.luat_bo_sot - z.mo_hinh_bo_sot) < 0.5 else 'TRUOT'}")
print(f"DT4 du doan: con lai it nhat 80 phan tram ca khang noi bo -> {b.R}/{a.R} = {b.R/a.R:.4f} -> "
      f"{'dat' if b.R / a.R >= 0.80 else 'TRUOT'}")
