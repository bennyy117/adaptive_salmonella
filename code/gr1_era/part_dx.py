"""Dot DX: bang diem van hanh cho bao cao, kem khoang va kem ban da loc (dem thu hai muoi lam).

  /c/Python313/python.exe code/gr1_era/part_dx.py > results/gr1_era_20261212/part_dx_console.txt

Moi dinh nghia chep tu results/gr1_era_20261212/PREREGISTRATION_DX.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261212"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
REPS, HAT = 2000, 20261212
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")
d = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


ALS = dict(zip(d.key.astype(str), d.AMR_genotypes.map(tap)))
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, sv = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
COH = {"noi bo": (Xi, Yi, {k: "Typhimurium" for k in Yi.index}),
       "ngoai cohort": (Xe, Ye, dict(zip(sv.index, sv.values)))}
rng = np.random.default_rng(HAT)
rows = []
for ten, (X, Y, ser) in COH.items():
    for d_ in K.PRIMARY:
        y = Y[d_].dropna(); ids = list(y.index)
        yv = y.to_numpy() > 0
        lu = K.rule_pred(X.loc[ids], CAT, d_)
        g = {}
        for i, k in enumerate(ids):
            g.setdefault(f"{ser.get(k, '?')}|{ALS.get(str(k), '')}", []).append(i)
        fl = np.zeros(len(ids), bool)
        for v in g.values():
            if yv[v].any() and (~yv[v]).any():
                fl[v] = True
        for buoc, m in (("truoc khi loc", np.ones(len(ids), bool)), ("sau khi loc", ~fl)):
            yy = yv[m]; ll = lu[m]
            R = int(yy.sum()); S = int((~yy).sum())
            FN = int((yy & ~ll).sum()); FP = int(((~yy) & ll).sum())
            bs = []; bn = []
            idx = np.arange(len(yy))
            for _ in range(REPS):
                b = rng.integers(0, len(yy), len(yy))
                y2 = yy[b]; l2 = ll[b]
                r2 = int(y2.sum()); s2 = int((~y2).sum())
                bs.append(int((y2 & ~l2).sum()) / r2 if r2 else np.nan)
                bn.append(int(((~y2) & l2).sum()) / s2 if s2 else np.nan)
            qs = np.nanpercentile(bs, [2.5, 97.5]); qn = np.nanpercentile(bn, [2.5, 97.5])
            rows.append(dict(cohort=ten, thuoc=d_, buoc=buoc, n=len(yy), R=R, FN=FN, FP=FP,
                             ti_le_bo_sot=FN / R if R else np.nan, lo_bs=qs[0], hi_bs=qs[1],
                             ti_le_bao_nham=FP / S if S else np.nan, lo_bn=qn[0], hi_bn=qn[1],
                             bo_sot_moi_nghin=1000 * FN / len(yy), bao_nham_moi_nghin=1000 * FP / len(yy)))
T = pd.DataFrame(rows)
T.round(5).to_csv(OUT / "dx_diem_van_hanh.csv", index=False)
pd.set_option("display.width", 260)
for ten in COH:
    for buoc in ("truoc khi loc", "sau khi loc"):
        q = T[(T.cohort == ten) & (T.buoc == buoc)]
        print(f"\n{ten}, {buoc}:")
        print(q[["thuoc", "n", "R", "FN", "FP", "ti_le_bo_sot", "lo_bs", "hi_bs", "ti_le_bao_nham",
                 "bo_sot_moi_nghin", "bao_nham_moi_nghin"]].round(4).to_string(index=False))

print("\n" + "=" * 30, "cham du doan")
tr = T[T.buoc == "truoc khi loc"]
n1 = int((tr.lo_bs > 0).sum())
print(f"DX1 du doan: truoc khi loc co it nhat mot thuoc co khoang khong chua 0 -> {n1} o -> {'dat' if n1 >= 1 else 'TRUOT'}")
sa = T[(T.buoc == "sau khi loc") & (T.cohort == "noi bo")]
n2 = int((sa.lo_bs > 0).sum())
print(f"DX2 du doan: sau khi loc, noi bo nhieu nhat mot thuoc con khoang khong chua 0 -> {n2} "
      f"({list(sa[sa.lo_bs > 0].thuoc)}) -> {'dat' if n2 <= 1 else 'TRUOT'}")
cao = {c: tr[tr.cohort == c].sort_values("ti_le_bo_sot", ascending=False).thuoc.iloc[0] for c in COH}
print(f"DX3 du doan: thuoc co ti le bo sot cao nhat giong nhau o hai cohort -> {cao} -> "
      f"{'dat' if len(set(cao.values())) == 1 else 'TRUOT'}")
sn = T[(T.buoc == "sau khi loc") & (T.cohort == "ngoai cohort")]
bs = sn.FN.sum() / sn.R.sum(); bn = sn.FP.sum() / (sn.n.sum() - sn.R.sum())
print(f"DX4 du doan: ngoai cohort sau khi loc, bao nham gop cao hon bo sot gop -> {bn:.4f} so {bs:.4f} -> "
      f"{'dat' if bn > bs else 'TRUOT'}")
