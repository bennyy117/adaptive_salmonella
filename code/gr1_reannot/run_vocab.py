"""Bo sung A1: loi nguong con lai co phai loi tu vung giua hai pipeline khong.

  .venv-string/bin/python code/gr1_reannot/run_vocab.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
CO, C, OUT = E.CO, E.C, E.OUT
from run_scaling import fit_predict, score

PIPELINE_SPECIFIC = ["aac", "ant", "qac"]          # chot o Bo sung A1


def columns_for(arm, drug, all_cols):
    if arm == "a_full":
        return list(all_cols)
    if arm == "b_drop3":
        return [c for c in all_cols if c not in PIPELINE_SPECIFIC]
    if arm == "c_causal":
        return [c for c in C.FAM_DRUG[drug] if c in all_cols]
    raise ValueError(arm)


def main():
    rng = np.random.default_rng(20261120)
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    arms = ["a_full", "b_drop3", "c_causal"]

    raw, _, _ = CO.load("raw")
    ant, aad = raw["ANT"] > 0, (raw[["aadA", "aadA1"]].max(axis=1) > 0)
    excl = pd.DataFrame({"ANT": ant, "aadA": aad, "either": ant | aad,
                         "both": ant & aad}).groupby(serovar).mean()
    excl.loc["tat_ca"] = [ant.mean(), aad.mean(), (ant | aad).mean(), (ant & aad).mean()]
    excl.to_csv(OUT / "ant_aadA_exclusivity.csv")
    print("===== ANT va aadA o cohort ngoai =====")
    print(excl.round(4).to_string())

    rows = []
    for drug in CO.PRIMARY:
        y, yi = labels[drug].dropna(), lab_int[drug].dropna()
        truth = yi.to_numpy().astype(int)
        for arm in arms:
            cols = columns_for(arm, drug, Xsul.columns)
            prob = fit_predict(Xsul.loc[y.index, cols].to_numpy(),
                               y.to_numpy().astype(int), XI.loc[yi.index, cols].to_numpy())
            lo, hi = E.boot_ci(truth, prob, E.vme, rng)
            rows.append(dict(drug=drug, arm=arm, n_cols=len(cols), **score(truth, prob),
                             vme_lo=lo, vme_hi=hi))
        fams = columns_for("c_causal", drug, XI.columns)
        rule = XI.loc[yi.index, fams].to_numpy().max(axis=1).astype(float)
        rows.append(dict(drug=drug, arm="rule", n_cols=len(fams), **score(truth, rule)))
    tr = pd.DataFrame(rows)
    tr.to_csv(OUT / "vocab_transfer.csv", index=False)
    print("\n===== chuyen vao Typhimurium =====")
    print(tr.pivot(index="drug", columns="arm", values="vme").round(4).to_string())
    print(tr.pivot(index="drug", columns="arm", values="ap").round(4).to_string())
    print(tr.pivot(index="drug", columns="arm", values="f1").round(4).to_string())
    print("trung binh:\n", tr.groupby("arm")[["ap", "f1", "vme"]].mean().round(4))

    cost = []
    for _, cell in CO.eligible_cells(labels, serovar, CO.PRIMARY).iterrows():
        y = labels[cell.drug]
        te = y.index[y.notna() & (serovar == cell.serovar)]
        trn = y.index[y.notna() & (serovar != cell.serovar)]
        truth = y.loc[te].to_numpy().astype(int)
        for arm in arms:
            cols = columns_for(arm, cell.drug, Xsul.columns)
            prob = fit_predict(Xsul.loc[trn, cols].to_numpy(),
                               y.loc[trn].to_numpy().astype(int),
                               Xsul.loc[te, cols].to_numpy())
            cost.append(dict(drug=cell.drug, serovar=cell.serovar, arm=arm,
                             **score(truth, prob)))
    cost = pd.DataFrame(cost)
    cost.to_csv(OUT / "vocab_cost_loso.csv", index=False)
    wide = cost.pivot(index=["drug", "serovar"], columns="arm", values="ap")
    print("\n===== chi phi ben trong cohort ngoai, 39 o =====")
    print(cost.groupby("arm")[["ap", "f1", "vme"]].mean().round(4))
    for arm in ("b_drop3", "c_causal"):
        d = (wide["a_full"] - wide[arm]).to_numpy()
        sign = rng.choice([1, -1], size=(20000, len(d)))
        p = float((np.abs((sign * d).mean(axis=1)) >= abs(d.mean()) - 1e-12).mean())
        print(f"AP (a) - ({arm}) = {d.mean():+.4f}, dao dau p {p:.4f}")
    print(cost.groupby(["drug", "arm"]).ap.mean().unstack().round(4))

    v = []
    def judge(code, value, ok, rule):
        v.append(dict(code=code, value=value, passed=bool(ok), rule=rule))
    g = lambda d, a, m="vme": float(tr[(tr.drug == d) & (tr.arm == a)][m].iloc[0])
    judge("A1.1b", g("FIS", "b_drop3"), g("FIS", "b_drop3") <= 0.15, "<= 0.15")
    judge("A1.1c", g("FIS", "c_causal"), g("FIS", "c_causal") <= 0.10, "<= 0.10")
    judge("A1.2b", g("AMP", "b_drop3"), g("AMP", "b_drop3") <= 0.25, "<= 0.25")
    judge("A1.2c", g("AMP", "c_causal"), g("AMP", "c_causal") <= 0.15, "<= 0.15")
    m = tr.groupby("arm")[["ap", "vme"]].mean()
    judge("A1.3", m.loc["c_causal", "vme"], m.loc["c_causal", "vme"] <= 0.08, "<= 0.08")
    dc = float((wide["a_full"] - wide["c_causal"]).mean())
    db = float((wide["a_full"] - wide["b_drop3"]).mean())
    judge("A1.4c", dc, 0.01 <= dc <= 0.06, "0.01 <= x <= 0.06")
    judge("A1.4b", db, db < 0.01, "< 0.01")
    d5 = float(m.loc["a_full", "ap"] - m.loc["c_causal", "ap"])
    judge("A1.5", d5, d5 <= 0.01, "<= 0.01")
    v = pd.DataFrame(v)
    v.to_csv(OUT / "verdicts_A1.csv", index=False)
    print("\n===== phan xu A1 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
