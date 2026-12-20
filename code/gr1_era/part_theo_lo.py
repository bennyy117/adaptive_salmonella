"""Mo ta (dem thu ba muoi sau): o sai cua luat o cohort noi bo theo thoi ky, tach lo 2015 toi 2016 ra.

  /c/Python313/python.exe -P code/gr1_era/part_theo_lo.py > results/doc_tho_20261224/part_theo_lo_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K      # noqa: E402
import common as C   # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
s, _, _ = C.load()
yr = dict(zip(s.index.astype(str), s.year)); lag = dict(zip(s.index.astype(str), s.lag))
rows = []
for d in K.PRIMARY:
    y = Yi[d].dropna(); lu = K.rule_pred(Xi.loc[y.index], cat_ngoai, d)
    for k, a, b in zip(y.index, y.to_numpy() > 0, lu):
        k = str(k)
        rows.append(dict(bo_gen=k, thuoc=d, R=a, luat=b, ky="2015 toi 2016" if yr[k] <= 2016 else "2017 toi 2022", tre=lag[k]))
D = pd.DataFrame(rows)
D["sot"] = D.R & ~D.luat; D["nham"] = ~D.R & D.luat
g = D.groupby("ky").agg(o=("R", "size"), o_khang=("R", "sum"), sot=("sot", "sum"), nham=("nham", "sum"), bo_gen=("bo_gen", "nunique"))
g["ti_le_sot_tren_o_khang"] = (g.sot / g.o_khang).round(4); g["ti_le_sai_tren_o"] = ((g.sot + g.nham) / g.o).round(4)
print(g.to_string())
t = D.agg({"R": "sum", "sot": "sum", "nham": "sum"})
print(f"\nca cohort: o khang {int(t.R)}, bo sot {int(t.sot)} ({t.sot / t.R:.4f} o khang), bao nham {int(t.nham)}")

# cung dinh nghia voi dot FM o cohort ngoai: Z = trong allele va co thuoc chinh mang nhan khang; F = co o bao nham
G = D.groupby("bo_gen").agg(coR=("R", "any"), coF=("nham", "any"))
G["trong"] = [ALS.get(k, "") == "" for k in G.index]
G["Z"] = G.trong & G.coR
G["hoi_cuu"] = [lag[k] >= 2 for k in G.index]
for ket in ("Z", "coF"):
    a = int((G.hoi_cuu & G[ket]).sum()); n1 = int(G.hoi_cuu.sum()); c = int((~G.hoi_cuu & G[ket]).sum()); n0 = int((~G.hoi_cuu).sum())
    print(f"noi bo, dinh nghia nhu FM, {ket}: hoi cuu {a} tren {n1} ({a / n1:.4f}), ngay {c} tren {n0} ({c / n0:.4f})")
