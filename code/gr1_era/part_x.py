"""Sua mot cau sai cua deck 58: tap kiem thoi ky cu CO kho hon, va kho hon vi cai gi.

  python code/gr1_era/part_x.py > results/gr1_era_20261208/part_x_console.txt
"""
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402
K.utf8()
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.values <= 2016
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
t20 = C.genome_table(s)
keep = (t20.nFN.values == 0)
print(f"bo gen co o khang ma trong gene: {int((~keep).sum())} | o thoi ky cu "
      f"{int((~keep & old).sum())} | o thoi ky moi {int((~keep & ~old).sum())}")
rows = []
for name, m_keep in (("tat ca 1.167 bo gen", np.ones(len(s), bool)), ("da bo 20 bo gen khang trong", keep)):
    for e, m_ in (("cu", old), ("moi", ~old)):
        R = FN = 0
        for d in K.PRIMARY:
            yv = Y[d]; ok = yv.notna().to_numpy() & m_ & m_keep
            t = (np.where(yv.notna().to_numpy(), yv.to_numpy(), 0) == 1) & ok
            p = K.rule_pred(Xfam, cat_sua, d)
            R += int(t.sum()); FN += int((t & ~p).sum())
        rows.append(dict(tap=name, thoi_ky=e, R=R, FN=FN, bo_sot=round(FN / max(R, 1), 4)))
X = pd.DataFrame(rows)
print(X.to_string(index=False)); X.to_csv(OUT / "x_rule_difficulty.csv", index=False)
a = X[(X.tap.str.startswith("tat ca"))].set_index("thoi_ky")
b = X[(X.tap.str.startswith("da bo"))].set_index("thoi_ky")
print(f"\nLuat tra gene, tat ca: thoi ky cu {a.at['cu','bo_sot']:.4f} so voi thoi ky moi "
      f"{a.at['moi','bo_sot']:.4f}, gap {a.at['cu','bo_sot']/a.at['moi','bo_sot']:.1f} lan.")
print(f"Luat tra gene, da bo 20 bo gen: {b.at['cu','bo_sot']:.4f} so voi {b.at['moi','bo_sot']:.4f}, "
      f"gap {b.at['cu','bo_sot']/max(b.at['moi','bo_sot'],1e-9):.1f} lan.")
print("\nDoc: neu bo 20 bo gen do lam chenh lech giua hai thoi ky bien mat o LUAT, thi do kho")
print("thua cua tap kiem cu la do chung, trong khi mo hinh thi chi mat 18,5 phan tram khoang cach.")
