"""Hai nhanh duong cong cua ke hoach 18/11, cong ba moc tham chieu.

  .venv-string/bin/python code/gr1_scaling/run_scaling.py family
  .venv-string/bin/python code/gr1_scaling/run_scaling.py raw
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, f1_score
from sklearn.model_selection import StratifiedKFold

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohort as CO
import canon as C

OUT = CO.OUT
SEEDS = [0, 1, 2, 3, 4]
ARM_A_BUDGET = 200
ARM_A_K = [1, 2, 4, 7]
ARM_B_N = [175, 350, 700, 1400, None]      # None = tat ca


def fit_predict(Xtr, ytr, Xte):
    model = LogisticRegression(C=1.0, max_iter=2000)
    model.fit(Xtr, ytr)
    return model.predict_proba(Xte)[:, 1]


def score(truth, prob, threshold=0.5):
    pred = prob >= threshold
    tp = int((pred & (truth == 1)).sum())
    fn = int((~pred & (truth == 1)).sum())
    return dict(ap=float(average_precision_score(truth, prob)),
                f1=float(f1_score(truth, pred, zero_division=0)),
                vme=float(fn / max(tp + fn, 1)))


def draw(rng, pool_serovar, donors, quota):
    """Boc `quota` bo gen o moi serovar cho, khong lap."""
    taken = []
    for s in donors:
        ids = pool_serovar.index[pool_serovar == s].to_numpy()
        k = min(quota, len(ids))
        taken.append(rng.choice(ids, size=k, replace=False))
    return np.concatenate(taken) if taken else np.array([])


def run(space):
    X, labels, serovar = CO.load(space)
    # Moc luat tra catalog PHAI doc tu khong gian ho, vi `FAM_DRUG` dinh nghia
    # tren dung khong gian do. Doc no tu 59 cot tho thi khong ten nao khop va
    # luat se du doan toan 0, mot con so nhan tao chu khong phai ket qua.
    XF = X if space == "family" else CO.load("family")[0]
    drugs = CO.PRIMARY + CO.SECONDARY
    cells = pd.concat([CO.eligible_cells(labels, serovar, CO.PRIMARY),
                       CO.eligible_cells(labels, serovar, CO.SECONDARY)])
    rows, refs = [], []

    for _, cell in cells.iterrows():
        drug, held = cell.drug, cell.serovar
        y_all = labels[drug]
        keep = y_all.notna()
        te_idx = y_all.index[keep & (serovar == held)]
        tr_pool = y_all.index[keep & (serovar != held)]
        yte = y_all.loc[te_idx].to_numpy().astype(int)
        Xte = X.loc[te_idx].to_numpy()
        pool_serovar = serovar.loc[tr_pool]
        donors_all = sorted(pool_serovar.unique())

        # --- moc 1: luat tra catalog, khong huan luyen ---
        fams = [f for f in C.FAM_DRUG.get(drug, []) if f in XF.columns]
        assert fams, f"khong co ho nao cho {drug}"
        rule = XF.loc[te_idx, fams].to_numpy().max(axis=1)
        refs.append(dict(space=space, reference="rule_catalog", drug=drug, serovar=held,
                         n_test=len(yte), n_pos=int(yte.sum()), n_fams=len(fams),
                         **score(yte, rule.astype(float))))
        # --- moc 2: chung am theo ti le nen ---
        refs.append(dict(space=space, reference="prevalence", drug=drug, serovar=held,
                         n_test=len(yte), n_pos=int(yte.sum()), n_fams=0,
                         **score(yte, np.full(len(yte), yte.mean()))))
        # --- moc 3: tran trong serovar, CV 5 fold ---
        prob = np.zeros(len(yte))
        folds = StratifiedKFold(n_splits=5, shuffle=True, random_state=0)
        for tr, te in folds.split(Xte, yte):
            if len(np.unique(yte[tr])) < 2:
                prob[te] = yte[tr].mean()
                continue
            prob[te] = fit_predict(Xte[tr], yte[tr], Xte[te])
        refs.append(dict(space=space, reference="in_serovar_ceiling", drug=drug,
                         serovar=held, n_test=len(yte), n_pos=int(yte.sum()), n_fams=0,
                         **score(yte, prob)))

        for seed in SEEDS:
            rng = np.random.default_rng(seed)
            # --- nhanh A: ngan sach co dinh, doi so serovar cho ---
            for K in ARM_A_K:
                donors = list(rng.choice(donors_all, size=min(K, len(donors_all)),
                                         replace=False))
                ids = draw(rng, pool_serovar, donors, ARM_A_BUDGET // K)
                rows.append(record(space, "A", drug, held, K, len(ids), seed,
                                   X, y_all, ids, Xte, yte, len(donors)))
            # --- nhanh B: moi serovar cho deu co mat, doi so bo gen ---
            for N in ARM_B_N:
                quota = len(tr_pool) if N is None else max(N // len(donors_all), 1)
                ids = draw(rng, pool_serovar, donors_all, quota)
                rows.append(record(space, "B", drug, held, len(donors_all), len(ids),
                                   seed, X, y_all, ids, Xte, yte, len(donors_all),
                                   budget=("all" if N is None else N)))
    curve = pd.DataFrame(rows)
    ref = pd.DataFrame(refs)
    curve.to_csv(OUT / f"curve_{space}.csv", index=False)
    ref.to_csv(OUT / f"reference_{space}.csv", index=False)
    print(f"{space}: {len(curve)} luot khop, {len(ref)} dong tham chieu")
    return curve, ref


def record(space, arm, drug, held, K, n_train, seed, X, y_all, ids, Xte, yte,
           n_donors, budget=None):
    ytr = y_all.loc[ids].to_numpy().astype(int)
    base = dict(space=space, arm=arm, drug=drug, serovar=held, K=K, budget=budget,
                n_train=int(n_train), n_train_pos=int(ytr.sum()), seed=seed,
                n_donors=n_donors, n_test=len(yte), n_pos=int(yte.sum()))
    if len(np.unique(ytr)) < 2:
        return dict(base, ap=np.nan, f1=np.nan, vme=np.nan, skipped="one_class_train")
    prob = fit_predict(X.loc[ids].to_numpy(), ytr, Xte)
    return dict(base, **score(yte, prob), skipped="")


if __name__ == "__main__":
    space = sys.argv[1] if len(sys.argv) > 1 else "family"
    run(space)
