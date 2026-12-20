"""Bo sung A10: giu lai theo ho gene (LOFO) va luat lam dac trung (rf).

  .venv-string/bin/python code/gr1_reannot/run_a10.py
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
MIN_TEST = 15


def load():
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    ext, inn = U.load_unified("amr")
    cols = sorted(set(ext.columns) | set(inn.columns))
    Xu = pd.concat([ext.reindex(columns=cols, fill_value=0),
                    inn.reindex(columns=cols, fill_value=0)])
    lab = pd.concat([labels.loc[ext.index, CO.PRIMARY], lab_int.loc[inn.index, CO.PRIMARY]])
    ser = pd.concat([serovar.loc[ext.index], pd.Series("Typhimurium", index=inn.index)])
    clean = pd.concat([broth.reindex(ext.index)[CO.PRIMARY], lab_int.loc[inn.index, CO.PRIMARY]])
    return Xu, cols, lab, ser, clean


def with_rule(X, cm):
    """Them cot 'co bat ky ho nhan qua nao' vao cuoi ma tran."""
    return np.hstack([X, X[:, cm].max(axis=1, keepdims=True)])


def collapsed(X, cm):
    """Cot bat-ky + cac cot khong nhan qua; bo cot ho rieng."""
    return np.hstack([X[:, ~cm], X[:, cm].max(axis=1, keepdims=True)])


def score_arms(Xtr, ytr, Xte, cm):
    out = {}
    m, s = A.fit("full", Xtr, ytr, cm)
    out["full"] = A.proba(m, s, Xte)
    m, s = A.fit("masked", Xtr, ytr, cm, p=0.5, copies=20)
    out["masked"] = A.proba(m, s, Xte)
    m, s = A.fit("full", with_rule(Xtr, cm), ytr, cm)
    out["rf"] = A.proba(m, s, with_rule(Xte, cm))
    m, s = A.fit("full", collapsed(Xtr, cm), ytr, cm)
    out["collapsed"] = A.proba(m, s, collapsed(Xte, cm))
    return out


def lofo(Xu, cols, lab):
    rows = []
    Xn = Xu.to_numpy()
    for drug in CO.PRIMARY:
        y = lab[drug].to_numpy()
        has = ~np.isnan(y)
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        ncausal = Xn[:, cm].sum(axis=1)
        for j in np.where(cm)[0]:
            carrier = Xn[:, j] > 0
            te = has & carrier & (ncausal == 1) & (y == 1)
            tr = has & ~carrier
            if te.sum() < MIN_TEST:
                continue
            sc = score_arms(Xn[tr], y[tr].astype(int), Xn[te], cm)
            for arm, p in sc.items():
                rows.append(dict(drug=drug, family=cols[j], arm=arm, n_test=int(te.sum()),
                                 n_train=int(tr.sum()), n_train_pos=int(y[tr].sum()),
                                 miss=float((p < 0.5).mean())))
    return pd.DataFrame(rows)


def loso(Xu, cols, lab, ser, clean):
    cells = CO.eligible_cells(lab, ser, CO.PRIMARY)
    rows, pooled = [], []
    for _, cell in cells.iterrows():
        drug = cell.drug
        y = lab[drug]
        te = y.index[y.notna() & (ser == cell.serovar)]
        tr = y.index[y.notna() & (ser != cell.serovar)]
        truth = y.loc[te].to_numpy().astype(int)
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        Xtr, ytr, Xte = Xu.loc[tr].to_numpy(), y.loc[tr].to_numpy().astype(int), \
            Xu.loc[te].to_numpy()
        sc = score_arms(Xtr, ytr, Xte, cm)
        sc["rule"] = Xte[:, cm].max(axis=1).astype(float)
        for arm, p in sc.items():
            rows.append(dict(drug=drug, serovar=cell.serovar, arm=arm, n_pos=int(truth.sum()),
                             n_miss=int(((p < 0.5) & (truth == 1)).sum()), **A.rates(truth, p)))
            pooled.append(pd.DataFrame(dict(key=te, drug=drug, arm=arm, score=p)))
    res = pd.DataFrame(rows)
    pooled = pd.concat(pooled)
    rows = []
    for (drug, arm), sub in pooled.groupby(["drug", "arm"]):
        t = clean.loc[sub.key, drug]
        keep = t.notna().to_numpy()
        truth = t.to_numpy()[keep].astype(int)
        rows.append(dict(drug=drug, arm=arm, n=int(keep.sum()), n_pos=int(truth.sum()),
                         **A.rates(truth, sub.score.to_numpy()[keep])))
    return res, pd.DataFrame(rows)


def main():
    Xu, cols, lab, ser, clean = load()
    lf = lofo(Xu, cols, lab)
    lf.to_csv(OUT / "a10_lofo.csv", index=False)
    print("===== LOFO: ti le bo sot tren bo gen mang don ho bi giu lai =====")
    print(lf.pivot_table(index=["drug", "family", "n_test"], columns="arm",
                         values="miss").round(4).to_string())
    lm = lf.groupby("arm").miss.mean()
    print(lm.round(4).to_string())

    res, cl = loso(Xu, cols, lab, ser, clean)
    res.to_csv(OUT / "a10_loso.csv", index=False)
    cl.to_csv(OUT / "a10_clean.csv", index=False)
    mean = res.groupby("arm")[["ap", "vme", "me"]].mean()
    cmn = cl.groupby("arm")[["ap", "vme", "me"]].mean()
    print("\n===== LOSO 45 o, moi nhan =====")
    print(mean.round(4).to_string())
    print(res.pivot_table(index="drug", columns="arm", values="vme").round(4).to_string())
    print("\n===== nhan sach, gom theo thuoc =====")
    print(cmn.round(4).to_string())
    for m in ("vme", "me", "ap"):
        print(m)
        print(cl.pivot(index="drug", columns="arm", values=m).round(4).to_string())
    inf = res[(res.serovar == "Infantis") & (res.drug == "AXO")].set_index("arm")
    print("\nInfantis AXO, so ca bo sot:", inf.n_miss.to_dict())

    v = []
    def judge(code, value, ok, rule):
        v.append(dict(code=code, value=float(value), passed=bool(ok), rule=rule))
    judge("A10.1", lm["full"], lm["full"] >= 0.50, ">= 0.50")
    judge("A10.2", lm["masked"], lm["masked"] >= 0.40, ">= 0.40")
    judge("A10.3", lm["rf"], lm["rf"] <= 0.15, "<= 0.15")
    d = mean.loc["rf", "vme"] - mean.loc["rule", "vme"]
    judge("A10.4_vme", d, d <= 0.010, "rf - luat <= 0.010")
    d = mean.loc["rf", "ap"] - mean.loc["full", "ap"]
    judge("A10.4_ap", d, d >= -0.005, "rf - full >= -0.005")
    d = mean.loc["rf", "me"] - max(mean.loc["rule", "me"], mean.loc["full", "me"])
    judge("A10.4_me", d, d <= 0.005, "rf - max(luat, full) <= 0.005")
    judge("A10.5", cmn.loc["rf", "vme"], cmn.loc["rf", "vme"] <= 0.040, "<= 0.040")
    d = inf.n_miss["rf"] - inf.n_miss["rule"]
    judge("A10.6", d, d <= 5, "<= 5 ca")
    v = pd.DataFrame(v)
    v.to_csv(OUT / "verdicts_A10.csv", index=False)
    print("\n===== phan xu A10 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
