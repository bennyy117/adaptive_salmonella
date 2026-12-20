"""Phan xu co phu thuoc vao cac o nhan ban khong.

`check_label_artifact.py` cho thay CHL o Anatum va Enteritidis co do nhay catalog
0,036 va 0,055 tren toan bo nhan nhung 1,000 tren nhan broth MIC, tuc la phan lon
ca KHANG o hai o do la loi nhan, khong phai lo hong phat hien. FIS thi nguoc lai,
0,000 ca duoi nhan broth, nen la lo hong phat hien that.

Nen phai hoi: ba phan xu chinh co song khi bo cac o nghi ngo khong.

  .venv-string/bin/python code/gr1_scaling/sensitivity.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohort as CO
from summarise import boot_mean, perm_p, cell_means, paired

OUT = CO.OUT
FLAGGED = [("CHL", "Anatum"), ("CHL", "Enteritidis")]


def subsets(curve, ref):
    yield "tat ca 39 o", curve, ref
    mask_c = ~curve.set_index(["drug", "serovar"]).index.isin(FLAGGED)
    mask_r = ~ref.set_index(["drug", "serovar"]).index.isin(FLAGGED)
    yield "bo 2 o nhan ban", curve[mask_c], ref[mask_r]
    yield ("bo het CHL va FIS", curve[~curve.drug.isin(["CHL", "FIS"])],
           ref[~ref.drug.isin(["CHL", "FIS"])])


def main():
    curve = pd.read_csv(OUT / "curve_family.csv")
    ref = pd.read_csv(OUT / "reference_family.csv")
    curve = curve[curve.drug.isin(CO.PRIMARY)]
    ref = ref[ref.drug.isin(CO.PRIMARY)]
    rows = []
    for name, cu, rf in subsets(curve, ref):
        ball = cell_means(cu, "B", "budget", "all")
        b700 = cell_means(cu, "B", "budget", "700")
        a1, a7 = cell_means(cu, "A", "K", 1), cell_means(cu, "A", "K", 7)
        rule = rf[rf.reference == "rule_catalog"].set_index(["drug", "serovar"]).ap
        ceil = rf[rf.reference == "in_serovar_ceiling"].set_index(["drug", "serovar"]).ap
        for label, a, b in (("P1 AP(tat ca) tru AP(700)", ball, b700),
                            ("P2 AP(K=7) tru AP(K=1)", a7, a1),
                            ("hoc tru luat", ball, rule),
                            ("P4 tran tru ngoai serovar", ceil, ball)):
            _, d = paired(a, b)
            m, lo, hi = boot_mean(d)
            rows.append(dict(tap=name, n_cells=len(d), so_sanh=label, delta=m,
                             lo=lo, hi=hi, p=perm_p(d)))
        rows.append(dict(tap=name, n_cells=len(ball), so_sanh="AP cua mo hinh day du",
                         delta=float(ball.mean()), lo=np.nan, hi=np.nan, p=np.nan))
        rows.append(dict(tap=name, n_cells=len(rule), so_sanh="AP cua luat tra catalog",
                         delta=float(rule.mean()), lo=np.nan, hi=np.nan, p=np.nan))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "sensitivity.csv", index=False)
    for name in frame.tap.unique():
        print(f"\n----- {name} -----")
        print(frame[frame.tap == name].drop(columns="tap").round(4).to_string(index=False))


if __name__ == "__main__":
    main()
