"""Bo sung A20: tinh lai R8 voi luat pha hoa ngau nhien.

  .venv-string/bin/python code/gr1_reannot/run_a20.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import run_attack as A
import run_a19 as N
CO, C, OUT = E.CO, E.C, E.OUT


def main():
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    cols = list(Xsul.columns)
    rng = np.random.default_rng(20261121)
    cells = CO.eligible_cells(labels, serovar, CO.PRIMARY)
    rows = []
    for _, cell in cells.iterrows():
        drug = cell.drug
        y = labels[drug]
        te = y.index[y.notna() & (serovar == cell.serovar)]
        tr = y.index[y.notna() & (serovar != cell.serovar)]
        truth = y.loc[te].to_numpy().astype(int)
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        m, sel = A.fit("full", Xsul.loc[tr].to_numpy(), y.loc[tr].to_numpy().astype(int), cm)
        Xte = Xsul.loc[te].to_numpy()
        rule = Xte[:, cm].max(axis=1).astype(float)
        rows.append(dict(drug=drug, serovar=cell.serovar,
                         model=A.rates(truth, A.proba(m, sel, Xte))["ap"],
                         rule=A.rates(truth, rule)["ap"], luat_nn=N.ap_nn(truth, rule, rng)))
    f = pd.DataFrame(rows)
    f["d_rule"], f["d_nn"] = f.model - f.rule, f.model - f.luat_nn
    f.to_csv(OUT / "a20_r8.csv", index=False)
    fis = f[f.drug == "FIS"]
    print(fis.round(4).to_string(index=False))
    print(f.groupby("drug")[["model", "rule", "luat_nn", "d_rule", "d_nn"]].mean().round(4).to_string())
    print("tat ca:", f[["d_rule", "d_nn"]].mean().round(4).to_dict(), len(f))
    p = E.exact_signflip(fis.d_nn.to_numpy())
    print("dao dau 6 o FIS:", p)
    v = pd.DataFrame([
        dict(code="A20.1", value=fis.d_nn.mean(), passed=bool(fis.d_nn.mean() <= 0.020),
             rule="<= 0.020"),
        dict(code="A20.2", value=int((fis.d_nn > 0.001).sum()),
             passed=bool((fis.d_nn > 0.001).sum() <= 4), rule="<= 4/6"),
        dict(code="A20_p", value=float(np.atleast_1d(p)[0]), passed=True, rule="mo ta")])
    v.to_csv(OUT / "verdicts_A20.csv", index=False)
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
