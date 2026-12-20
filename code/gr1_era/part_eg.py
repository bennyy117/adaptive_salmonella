"""Dot EG: chay thu ca quy trinh theo tung nam (dem thu hai muoi bay).

  /c/Python313/python.exe code/gr1_era/part_eg.py > results/gr1_era_20261214/part_eg_console.txt

Moi dinh nghia chep tu results/gr1_era_20261214/PREREGISTRATION_EG.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261214"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
s, _, _ = C.load()
nam = s.year
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
rows = []
for Y in sorted(int(v) for v in nam.unique())[1:]:
    o = sai = do_lai = sai_con = R = 0
    for d in K.PRIMARY:
        y = Yi[d].dropna()
        kho = {}
        for k in y.index:
            if nam[k] < Y:
                kho.setdefault(ALS.get(str(k), ""), set()).add(float(y[k]) > 0)
        ids = [k for k in y.index if nam[k] == Y and ALS.get(str(k), "")]   # ban han che
        if not ids:
            continue
        yv = (y[ids].to_numpy() > 0)
        lu = K.rule_pred(Xi.loc[ids], CAT, d)
        fl = np.array([(ALS.get(str(k), "") in kho) and ((not yv[i]) in kho[ALS.get(str(k), "")])
                       for i, k in enumerate(ids)])
        err = yv != lu
        o += len(ids); R += int(yv.sum()); sai += int(err.sum())
        do_lai += int(fl.sum()); sai_con += int((err & ~fl).sum())
    rows.append(dict(nam=Y, o=o, khang=R, o_sai_truoc=sai, o_do_lai=do_lai, o_sai_con=sai_con))
T = pd.DataFrame(rows)
T.to_csv(OUT / "eg_tung_nam.csv", index=False)
pd.set_option("display.width", 220)
print(T.to_string(index=False))
g = T.sum(numeric_only=True)
print(f"\ngop bay nam: {int(g.o)} o, {int(g.khang)} ca khang, {int(g.o_sai_truoc)} o sai truoc khi do lai, "
      f"{int(g.o_do_lai)} o phai do lai ({g.o_do_lai/g.o:.4f}), {int(g.o_sai_con)} o sai con lai")
giam = 1 - g.o_sai_con / max(g.o_sai_truoc, 1)
sach = int((T.o_sai_con == 0).sum())

print("\n" + "=" * 30, "cham du doan")
print(f"EG1 du doan: o sai con lai giam it nhat 20 phan tram -> giam {giam:.4f} -> {'dat' if giam >= 0.20 else 'TRUOT'}")
print(f"EG2 du doan: o phai do lai duoi 5 phan tram tong so o -> {g.o_do_lai/g.o:.4f} -> "
      f"{'dat' if g.o_do_lai / g.o < 0.05 else 'TRUOT'}")
nmax = int(T.sort_values("o_sai_con", ascending=False).nam.iloc[0])
print(f"EG3 du doan: nam nhieu o sai con lai nhat la 2016 -> {nmax} -> {'dat' if nmax == 2016 else 'TRUOT'}")
print(f"EG4 du doan: it nhat ba nam khong con o sai nao -> {sach} nam -> {'dat' if sach >= 3 else 'TRUOT'}")
