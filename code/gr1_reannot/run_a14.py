"""Bo sung A14 (doi chung so ca duong) va A15 (cm tren chu giai hai pipeline).

  .venv-string/bin/python code/gr1_reannot/run_a14.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import run_attack as A
import run_vocab as V
import run_a10 as T
import run_a12 as W
import run_a13 as S
CO, C, OUT = T.CO, T.C, T.OUT


def a14(v):
    Xu, cols, lab, ser, clean = T.load()
    rows = []
    for s in range(3):
        rng = np.random.default_rng(2000 + s)
        pooled, short = [], 0
        for drug, sv, tr, trc, te, cm in S.folds(lab, ser, clean, cols):
            pick = []
            ya, yc = lab.loc[tr, drug], clean.loc[trc, drug]
            for name in ser.loc[trc].unique():
                for cls in (0, 1):
                    n = int(((ser.loc[trc] == name) & (yc == cls)).sum())
                    pool = np.asarray(tr[((ser.loc[tr] == name) & (ya == cls)).to_numpy()])
                    short += max(n - len(pool), 0)
                    pick.extend(rng.choice(pool, size=min(n, len(pool)), replace=False))
            pick = np.asarray(pick)
            m, sel = A.fit("full", Xu.loc[pick].to_numpy(),
                           lab.loc[pick, drug].to_numpy().astype(int), cm)
            pooled.append((drug, te, A.proba(m, sel, Xu.loc[te].to_numpy())))
        tab = S.clean_table(pooled, clean)
        rows.append(dict(sample_seed=s, vme=tab.vme.mean(), ap=tab.ap.mean(), me=tab.me.mean(),
                         short=short, **{f"vme_{d}": tab.vme[d] for d in tab.index}))
        print(rows[-1], flush=True)
    f = pd.DataFrame(rows)
    f.to_csv(OUT / "a14_positives.csv", index=False)
    x = f.vme.mean()
    v.append(dict(code="A14.1", value=x, passed=bool(x >= 0.130), rule=">= 0.130"))


def a15(v):
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    def judge(code, value, ok, rule):
        v.append(dict(code=code, value=float(value), passed=bool(ok), rule=rule))

    def into(Xe, seed, p):
        cols = list(Xe.columns)
        Xi = XI.reindex(columns=cols, fill_value=0)
        out = []
        for drug in CO.PRIMARY:
            y, yi = labels[drug].dropna(), lab_int[drug].dropna()
            cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
            m = W.fit_cm(Xe.loc[y.index].to_numpy(), y.to_numpy().astype(int), cm, seed=seed, p=p)
            Xte = Xi.loc[yi.index].to_numpy()
            truth = yi.to_numpy().astype(int)
            out.append(dict(drug=drug, arm="cm", **A.rates(truth, m.predict_proba(
                T.collapsed(Xte, cm))[:, 1])))
            out.append(dict(drug=drug, arm="rule", **A.rates(truth, Xte[:, cm].max(axis=1)
                                                             .astype(float))))
        return pd.DataFrame(out)

    rows = []
    for seed in S.SEEDS:
        for p in (0.5, 0.75):
            t = into(Xsul, seed, p)
            g = t.groupby("arm")[["vme", "ap", "me"]].mean()
            rows.append(dict(seed=seed, p=p, vme=g.loc["cm", "vme"], ap=g.loc["cm", "ap"],
                             me=g.loc["cm", "me"], vme_rule=g.loc["rule", "vme"],
                             ap_rule=g.loc["rule", "ap"], me_rule=g.loc["rule", "me"],
                             **{f"vme_{d}": float(t[(t.arm == "cm") & (t.drug == d)].vme.iloc[0])
                                for d in CO.PRIMARY}))
            print(rows[-1], flush=True)
    sw = pd.DataFrame(rows)
    sw.to_csv(OUT / "a15_into.csv", index=False)
    ok = int(((sw.vme <= 0.0488) & (sw.ap >= 0.9609)).sum())
    judge("A15.1_so_dat", ok, ok == 10, "10/10")
    judge("A15.1_vme_xau_nhat", sw.vme.max(), sw.vme.max() <= 0.0488, "<= 0.0488")
    judge("A15.1_ap_xau_nhat", sw.ap.min(), sw.ap.min() >= 0.9609, ">= 0.9609")

    # A15.2 loai bo ba cot trong LOSO cohort ngoai
    cols = list(Xsul.columns)
    ko = [cols.index(f) for f in V.PIPELINE_SPECIFIC]
    cells = CO.eligible_cells(labels, serovar, CO.PRIMARY)
    rows = []
    for _, cell in cells.iterrows():
        drug = cell.drug
        y = labels[drug]
        te = y.index[y.notna() & (serovar == cell.serovar)]
        trn = y.index[y.notna() & (serovar != cell.serovar)]
        truth = y.loc[te].to_numpy().astype(int)
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        m = W.fit_cm(Xsul.loc[trn].to_numpy(), y.loc[trn].to_numpy().astype(int), cm)
        f, sel = A.fit("full", Xsul.loc[trn].to_numpy(), y.loc[trn].to_numpy().astype(int), cm)
        Xte = Xsul.loc[te].to_numpy()
        Xko = Xte.copy()
        Xko[:, ko] = 0
        for cond, M in (("sach", Xte), ("loai_bo", Xko)):
            rows.append(dict(drug=drug, serovar=cell.serovar, arm="cm", condition=cond,
                             **A.rates(truth, m.predict_proba(T.collapsed(M, cm))[:, 1])))
            rows.append(dict(drug=drug, serovar=cell.serovar, arm="full", condition=cond,
                             **A.rates(truth, A.proba(f, sel, M))))
    kof = pd.DataFrame(rows)
    kof.to_csv(OUT / "a15_knockout.csv", index=False)
    km = kof.groupby(["arm", "condition"])[["vme", "ap", "me"]].mean()
    print(km.round(4).to_string())
    d = km.loc[("cm", "loai_bo"), "vme"] - km.loc[("cm", "sach"), "vme"]
    judge("A15.2", d, abs(d) <= 0.010, "|doi| <= 0.010")

    # A15.3 sul chua va
    t = into(X, S.SEEDS[0], 0.5)
    t.to_csv(OUT / "a15_old_sul.csv", index=False)
    print(t.pivot(index="drug", columns="arm", values="vme").round(4).to_string())
    x = float(t[(t.arm == "cm") & (t.drug == "FIS")].vme.iloc[0])
    judge("A15.3", x, x <= 0.10, "<= 0.10")

    # A15.4 chieu nguoc
    cols = list(Xsul.columns)
    Xi = XI.reindex(columns=cols, fill_value=0)
    rows = []
    for drug in CO.PRIMARY:
        yi, yb = lab_int[drug].dropna(), broth[drug].dropna()
        yb = yb[yb.index.isin(Xsul.index)]
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        m = W.fit_cm(Xi.loc[yi.index].to_numpy(), yi.to_numpy().astype(int), cm)
        f, sel = A.fit("full", Xi.loc[yi.index].to_numpy(), yi.to_numpy().astype(int), cm)
        Xte, truth = Xsul.loc[yb.index].to_numpy(), yb.to_numpy().astype(int)
        for arm, sc in (("cm", m.predict_proba(T.collapsed(Xte, cm))[:, 1]),
                        ("full", A.proba(f, sel, Xte)),
                        ("rule", Xte[:, cm].max(axis=1).astype(float))):
            rows.append(dict(drug=drug, arm=arm, **A.rates(truth, sc)))
    rv = pd.DataFrame(rows)
    rv.to_csv(OUT / "a15_reverse.csv", index=False)
    rm = rv.groupby("arm")[["vme", "ap", "me"]].mean()
    print(rm.round(4).to_string())
    print(rv.pivot(index="drug", columns="arm", values="vme").round(4).to_string())
    d = rm.loc["cm", "vme"] - rm.loc["rule", "vme"]
    judge("A15.4", d, d <= 0.015, "cm - luat <= 0.015")


if __name__ == "__main__":
    v = []
    a15(v)
    a14(v)
    v = pd.DataFrame(v)
    v.to_csv(OUT / "verdicts_A14_A15.csv", index=False)
    print("\n===== phan xu A14, A15 =====")
    print(v.round(4).to_string(index=False))
