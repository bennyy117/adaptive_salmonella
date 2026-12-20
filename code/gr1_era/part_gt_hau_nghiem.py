"""Mo ta hau nghiem dem 59 (KHONG phai phep thu): GT1 va GT4 co con khi bo bon du an da neu ten khong.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gt_hau_nghiem.py > results/co_them_gi_20270116/part_gt_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/co_them_gi_20270116"
sys.stdout.reconfigure(encoding="utf-8")
D = pd.read_csv(OUT / "gt_du_lieu.csv", dtype={"genome_id": str})
R = pd.read_csv(ROOT / "results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})
bp = R.set_index("genome_id").bioproject.to_dict()
su = R.set_index("genome_id").du_an_su_co.to_dict()
D["bp"] = D.genome_id.map(bp).fillna("(trong)")
D["su_co"] = D.genome_id.map(su).fillna(False).astype(str).str.lower().eq("true")
print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")


def mo_hinh(d, ten):
    X = pd.DataFrame({"trai": d.trai}, index=d.index)
    for m in (1, 2, 3, 4):
        X[f"gene_{m}"] = (d.muc_gene == m).astype(int)
    X = sm.add_constant(X.astype(float))
    m = sm.Logit(d.y, X).fit(disp=0)
    ci = np.exp(m.conf_int().loc["trai"].values)
    print(f"{ten}: n {len(d)} (trai {int(d.trai.sum())}) | ti so chenh hieu chinh {np.exp(m.params['trai']):.2f} "
          f"({ci[0]:.2f} toi {ci[1]:.2f}) | p {m.pvalues['trai']:.4f}")


def gt4(d, ten):
    t = d[(d.so_ho == 0) & (d.trai == 1)]; c = d[(d.so_ho == 0) & (d.trai == 0)]
    a = int((t.so_khang > 0).sum()); b = int((c.so_khang > 0).sum())
    o, p = fisher_exact([[a, len(t) - a], [b, len(c) - b]], alternative="greater")
    print(f"{ten}: bo gen trong gene, ban ghi co it nhat mot thuoc khang: trai {a}/{len(t)} | doi chung {b}/{len(c)} | ti so chenh {o:.2f} | p {p:.4g}")


mo_hinh(D, "GT1 day du")
mo_hinh(D[~D.su_co], "GT1 bo ba du an su co")
mo_hinh(D[~D.su_co & (D.bp != "PRJNA183848")], "GT1 bo them PRJNA183848")
print()
gt4(D, "GT4 day du")
gt4(D[~D.su_co], "GT4 bo ba du an su co")
gt4(D[~D.su_co & (D.bp != "PRJNA183848")], "GT4 bo them PRJNA183848")
print("\nGhi chu: o bo gen trong gene, 'co it nhat mot o bo sot' trung voi 'ban ghi co it nhat mot thuoc khang', vi luat gene noi nhay o moi thuoc.")
