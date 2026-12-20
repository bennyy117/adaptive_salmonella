"""Bang 1 cua ban thao (mo ta): dac diem hai cohort va so o sai cua luat, cham tinh (khong theo thoi gian).

  /c/Python313/python.exe -P code/gr1_era/part_bang1.py > results/ban_thao_q1/bang_1_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
rows = []
for coh, X, Y, CAT in (("Internal", Xi, Yi, cat_ngoai), ("External", Xe, Ye, cat_noi)):
    th = [d for d in K.PRIMARY if d in Y.columns]
    n_o = 0; sot = 0; nham = 0; R = 0
    for d in th:
        y = Y[d].dropna(); lu = K.rule_pred(X.loc[y.index], CAT, d); yv = y.to_numpy() > 0
        n_o += len(y); R += int(yv.sum()); sot += int((yv & ~lu).sum()); nham += int((~yv & lu).sum())
    keys = [str(k) for k in Y.index]
    trong = sum(1 for k in keys if ALS.get(k, "") == "")
    if coh == "External":
        yrs = pd.Series([nam.get(k, np.nan) for k in keys]).dropna()
        sv = pd.Series([SV.get(k, "") for k in keys]).value_counts()
        nam_txt = f"{int(yrs.min())} to {int(yrs.max())}"; sv_txt = "; ".join(f"{a} {b}" for a, b in sv.items())
    else:
        nam_txt = "2015 to 2022"; sv_txt = f"Typhimurium {len(keys)}"
    rows.append(dict(cohort=coh, genomes=len(keys), serovars=sv_txt, collection_years=nam_txt, drugs=len(th), labelled_cells=n_o,
                     resistant_cells=R, allele_free_genomes=trong, missed_cells=sot, false_alarm_cells=nham, wrong_cells=sot + nham,
                     error_rate=round((sot + nham) / n_o, 4)))
B = pd.DataFrame(rows)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 200)
print(B.T.to_string())
B.to_csv(ROOT / "results/ban_thao_q1/bang_1.csv", index=False)
