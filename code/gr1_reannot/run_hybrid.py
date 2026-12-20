"""Bo sung A6: ghep luat tra catalog voi mo hinh hoc.

  .venv-string/bin/python code/gr1_reannot/run_hybrid.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import run_attack as A
CO, C, OUT = E.CO, E.C, E.OUT
from run_scaling import fit_predict


def both(truth, prob, rule, base):
    hyb = np.maximum(prob, rule)
    out = []
    for kind, s in (("model", prob), ("rule", rule), ("hybrid", hyb)):
        out.append(dict(base, kind=kind, **A.rates(truth, s)))
    return out


def main():
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    rows = []
    verdict = []

    def judge(code, value, ok, rule):
        verdict.append(dict(code=code, value=value, passed=bool(ok), rule=rule))

    for drug in CO.PRIMARY:
        fams = [f for f in C.FAM_DRUG[drug] if f in Xsul.columns]
        y, yi = labels[drug].dropna(), lab_int[drug].dropna()
        yb = broth[drug].dropna()
        yb = yb[yb.index.isin(Xsul.index)]
        # vao Typhimurium
        prob = fit_predict(Xsul.loc[y.index].to_numpy(), y.to_numpy().astype(int),
                           XI.loc[yi.index].to_numpy())
        rule = XI.loc[yi.index, fams].to_numpy().max(axis=1).astype(float)
        rows += both(yi.to_numpy().astype(int), prob, rule,
                     dict(test="vao_Typhimurium", drug=drug, serovar=""))
        # chieu nguoc, nhan broth
        prob = fit_predict(XI.loc[yi.index].to_numpy(), yi.to_numpy().astype(int),
                           Xsul.loc[yb.index].to_numpy())
        rule = Xsul.loc[yb.index, fams].to_numpy().max(axis=1).astype(float)
        truth = yb.to_numpy().astype(int)
        rows += both(truth, prob, rule, dict(test="ra_ngoai_broth", drug=drug, serovar=""))
        if drug == "AXO":
            missed = yb.index[(truth == 1) & (prob < 0.5)]
            prof = Xsul.loc[missed].apply(
                lambda r: "+".join(c for c in Xsul.columns if r[c]), axis=1)
            frac = float(Xsul.loc[missed, "blaCTX-M"].mean()) if len(missed) else np.nan
            print(f"AXO: {len(missed)} ca khang nhan broth bi bo sot, "
                  f"{frac:.3f} mang blaCTX-M; theo serovar "
                  f"{serovar.loc[missed].value_counts().to_dict()}")
            print(prof.value_counts().head(6).to_string())
            print("blaCTX-M o noi bo:", float(XI["blaCTX-M"].mean()))
            judge("A6_AXO_gia_thuyet", frac, frac >= 0.80, ">= 0.80 mang blaCTX-M")
    for _, cell in CO.eligible_cells(labels, serovar, CO.PRIMARY).iterrows():
        drug = cell.drug
        fams = [f for f in C.FAM_DRUG[drug] if f in Xsul.columns]
        y = labels[drug]
        te = y.index[y.notna() & (serovar == cell.serovar)]
        tr = y.index[y.notna() & (serovar != cell.serovar)]
        prob = fit_predict(Xsul.loc[tr].to_numpy(), y.loc[tr].to_numpy().astype(int),
                           Xsul.loc[te].to_numpy())
        rule = Xsul.loc[te, fams].to_numpy().max(axis=1).astype(float)
        rows += both(y.loc[te].to_numpy().astype(int), prob, rule,
                     dict(test="trong_cohort_ngoai", drug=drug, serovar=cell.serovar))
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "hybrid.csv", index=False)
    mean = res.groupby(["test", "kind"])[["ap", "vme", "me"]].mean()
    print("\n===== trung binh =====")
    print(mean.round(4).to_string())
    for test in res.test.unique():
        sub = res[res.test == test].groupby(["drug", "kind"])[["vme", "me"]].mean().unstack()
        print(f"\n{test}")
        print(sub.round(4).to_string())
    g = lambda t, k, m: float(mean.loc[(t, k), m])
    axo = float(res[(res.test == "ra_ngoai_broth") & (res.kind == "hybrid")
                    & (res.drug == "AXO")].vme.iloc[0])
    judge("A6.1_tb", g("ra_ngoai_broth", "hybrid", "vme"),
          g("ra_ngoai_broth", "hybrid", "vme") <= 0.05, "<= 0.05")
    judge("A6.1_AXO", axo, axo <= 0.06, "<= 0.06")
    judge("A6.2", g("vao_Typhimurium", "hybrid", "vme"),
          g("vao_Typhimurium", "hybrid", "vme") <= 0.05, "<= 0.05")
    judge("A6.3", g("trong_cohort_ngoai", "hybrid", "vme"),
          g("trong_cohort_ngoai", "hybrid", "vme") <= 0.09, "<= 0.09")
    for t in ("ra_ngoai_broth", "vao_Typhimurium", "trong_cohort_ngoai"):
        dme = g(t, "hybrid", "me") - g(t, "model", "me")
        dap = g(t, "model", "ap") - g(t, "hybrid", "ap")
        judge(f"A6.4_me_{t}", dme, dme <= 0.015, "<= 0.015")
        judge(f"A6.4_ap_{t}", dap, dap <= 0.01, "<= 0.01")
    v = pd.DataFrame(verdict)
    v.to_csv(OUT / "verdicts_A6.csv", index=False)
    print("\n===== phan xu A6 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
