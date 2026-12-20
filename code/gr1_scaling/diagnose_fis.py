"""Vi sao mo hinh huan luyen o ngoai xep hang tot tren Typhimurium nhung bo sot
82 phan tram ca FIS khang: lo hong phat hien sul o cohort HUAN LUYEN truyen thanh
VME o cohort DICH.

  .venv-string/bin/python code/gr1_scaling/diagnose_fis.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohort as CO
import canon as C

OUT = CO.OUT


def main():
    X, labels, serovar = CO.load("family")
    determ_int, lab_int = CO.load_internal()
    XI = C.to_family_matrix(determ_int, vocab=list(X.columns))

    rows = []
    for drug in CO.PRIMARY:
        fams = [f for f in C.FAM_DRUG[drug] if f in X.columns]
        ye, yi = labels[drug].dropna(), lab_int[drug].dropna()
        ext_r = X.loc[ye.index[ye == 1], fams].to_numpy().max(axis=1).mean()
        int_r = XI.loc[yi.index[yi == 1], fams].to_numpy().max(axis=1).mean()
        rows.append(dict(drug=drug, n_fams=len(fams),
                         sens_catalog_ngoai=ext_r, sens_catalog_noi_bo=int_r,
                         chenh=int_r - ext_r))
    sens = pd.DataFrame(rows)
    print("Do nhay cua catalog: ti le ca KHANG mang it nhat mot ho nhan qua")
    print(sens.round(4).to_string(index=False))

    # trong so cua ho `sul` khi huan luyen o ngoai so voi khi huan luyen noi bo
    coefs = []
    for drug in CO.PRIMARY:
        ye, yi = labels[drug].dropna(), lab_int[drug].dropna()
        me = LogisticRegression(C=1.0, max_iter=2000).fit(
            X.loc[ye.index].to_numpy(), ye.to_numpy().astype(int))
        mi = LogisticRegression(C=1.0, max_iter=2000).fit(
            XI.loc[yi.index].to_numpy(), yi.to_numpy().astype(int))
        for fam in C.FAM_DRUG[drug]:
            if fam not in X.columns:
                continue
            j = list(X.columns).index(fam)
            coefs.append(dict(drug=drug, family=fam, w_ngoai=me.coef_[0][j],
                              w_noi_bo=mi.coef_[0][j],
                              mang_o_ngoai=float(X[fam].mean()),
                              mang_o_noi_bo=float(XI[fam].mean())))
    cf = pd.DataFrame(coefs)
    print("\nTrong so ho nhan qua, huan luyen ngoai so voi huan luyen noi bo")
    print(cf.round(3).to_string(index=False))
    sens.to_csv(OUT / "catalog_sensitivity.csv", index=False)
    cf.to_csv(OUT / "family_weights.csv", index=False)


if __name__ == "__main__":
    main()
