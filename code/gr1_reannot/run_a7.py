"""Bo sung A7: chieu nguoc bon nhanh, va Typhimurium lam serovar thu chin, tren chu giai thong nhat.

  .venv-string/bin/python code/gr1_reannot/run_a7.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import run_attack as A
import run_unified as U
CO, C, OUT = E.CO, E.C, E.OUT


def main():
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    ext, inn = U.load_unified("amr")
    cols = sorted(set(ext.columns) | set(inn.columns))
    ext, inn = ext.reindex(columns=cols, fill_value=0), inn.reindex(columns=cols, fill_value=0)
    labels, serovar = labels.loc[ext.index], serovar.loc[ext.index]
    verdict = []

    def judge(code, value, ok, rule):
        verdict.append(dict(code=code, value=value, passed=bool(ok), rule=rule))

    rows = []
    for drug in CO.PRIMARY:
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        yi = lab_int[drug].dropna()
        yb = broth[drug].dropna()
        yb = yb[yb.index.isin(ext.index)]
        truth = yb.to_numpy().astype(int)
        Xtr, ytr, Xte = inn.loc[yi.index].to_numpy(), yi.to_numpy().astype(int), \
            ext.loc[yb.index].to_numpy()
        for kind in ("full", "causal", "masked"):
            model, sel = A.fit(kind, Xtr, ytr, cm)
            rows.append(dict(drug=drug, kind=kind, n_pos=int(truth.sum()),
                             **A.rates(truth, A.proba(model, sel, Xte))))
        rows.append(dict(drug=drug, kind="rule", n_pos=int(truth.sum()),
                         **A.rates(truth, Xte[:, cm].max(axis=1).astype(float))))
    rev = pd.DataFrame(rows)
    rev.to_csv(OUT / "a7_reverse.csv", index=False)
    print("===== A7.1 chieu nguoc, nhan broth, chu giai thong nhat =====")
    for m in ("vme", "me", "ap"):
        print(m)
        print(rev.pivot(index="drug", columns="kind", values=m).round(4).to_string())
    mean = rev.groupby("kind")[["ap", "vme", "me"]].mean()
    print(mean.round(4).to_string())
    g = lambda d, k: float(rev[(rev.drug == d) & (rev.kind == k)].vme.iloc[0])
    judge("A7.1a_AMP", g("AMP", "masked"), g("AMP", "masked") <= 0.10, "<= 0.10")
    judge("A7.1a_tb", float(mean.loc["masked", "vme"]), mean.loc["masked", "vme"] <= 0.06,
          "<= 0.06")
    judge("A7.1b", g("AMP", "causal"), g("AMP", "causal") <= 0.08, "<= 0.08")
    worst = min(g("AXO", "masked"), g("AXO", "causal"))
    judge("A7.1c", worst, worst > 0.10, "ca hai > 0.10")

    rows = []
    cells = CO.eligible_cells(labels, serovar, CO.PRIMARY)
    for _, cell in cells.iterrows():
        drug = cell.drug
        y = labels[drug]
        te = y.index[y.notna() & (serovar == cell.serovar)]
        tr = y.index[y.notna() & (serovar != cell.serovar)]
        yi = lab_int[drug].dropna()
        truth = y.loc[te].to_numpy().astype(int)
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        Xa, ya = ext.loc[tr].to_numpy(), y.loc[tr].to_numpy().astype(int)
        Xb = np.vstack([Xa, inn.loc[yi.index].to_numpy()])
        yb_ = np.concatenate([ya, yi.to_numpy().astype(int)])
        for tag, (Xt, yt) in (("ngoai", (Xa, ya)), ("them_Typh", (Xb, yb_))):
            model, sel = A.fit("full", Xt, yt, cm)
            rows.append(dict(drug=drug, serovar=cell.serovar, train=tag,
                             **A.rates(truth, A.proba(model, sel, ext.loc[te].to_numpy()))))
    nine = pd.DataFrame(rows)
    nine.to_csv(OUT / "a7_ninth_serovar.csv", index=False)
    w = nine.pivot(index=["drug", "serovar"], columns="train", values=["ap", "vme"])
    dap = w["ap"]["them_Typh"] - w["ap"]["ngoai"]
    dv = w["vme"]["them_Typh"] - w["vme"]["ngoai"]
    print(f"\n===== A7.2 Typhimurium lam serovar thu chin, {len(dap)} o =====")
    print(nine.groupby("train")[["ap", "vme", "me"]].mean().round(4).to_string())
    print("chenh AP theo thuoc:\n", dap.groupby("drug").mean().round(4).to_string())
    print("chenh VME theo thuoc:\n", dv.groupby("drug").mean().round(4).to_string())
    rng = np.random.default_rng(7)
    for name, d in (("AP", dap.to_numpy()), ("VME", dv.to_numpy())):
        sign = rng.choice([1, -1], size=(20000, len(d)))
        p = float((np.abs((sign * d).mean(axis=1)) >= abs(d.mean()) - 1e-12).mean())
        print(f"chenh {name} {d.mean():+.4f}, dao dau p {p:.4f}, am o {(d < 0).sum()}/{len(d)} o")
    judge("A7.2a", float(dap.mean()), abs(dap.mean()) < 0.01, "|x| < 0.01")
    fis = float(dap.xs("FIS", level="drug").mean())
    judge("A7.2b", fis, fis >= -0.005, ">= -0.005")
    judge("A7.2c", float(dv.mean()), dv.mean() <= 0, "<= 0")
    v = pd.DataFrame(verdict)
    v.to_csv(OUT / "verdicts_A7.csv", index=False)
    print("\n===== phan xu A7 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
