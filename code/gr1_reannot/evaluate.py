"""Phan xu R1 toi R8 va ba phep thu phu cua PREREGISTRATION.md ngay 20/11.

  .venv-string/bin/python code/gr1_reannot/evaluate.py
"""
from itertools import product
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gr1_scaling"))
import cohort as CO
import canon as C
from run_scaling import fit_predict, score

OUT = CO.ROOT / "results/gr1_reannot_20261120"
N_BOOT = 2000


def load_all():
    X, labels, serovar = CO.load("family")
    R = CO.read_keyed(OUT / "reannot_family.csv").reindex(X.index)
    assert R.notna().all().all(), "co bo gen thieu chu giai lai"
    R = R.astype(np.uint8)
    Xsul = X.copy()
    Xsul["sul"] = R["sul"]                       # can thiep chinh: chi doi cot sul
    Xall = X.copy()
    for fam in R.columns:                        # phep thu phu: doi moi ho goi duoc
        if fam in Xall.columns:
            Xall[fam] = R[fam]
    determ_int, lab_int = CO.load_internal()
    XI = C.to_family_matrix(determ_int, vocab=list(X.columns))
    broth = CO.read_keyed(CO.ROOT / "results/external_labels_brothMIC.csv")
    return X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth


def exact_signflip(diff):
    """p hai phia cua phep dao dau ghep cap, liet ke du; tra ve (p, san p)."""
    diff = np.asarray(diff, float)
    n = len(diff)
    obs = abs(diff.mean())
    signs = np.array(list(product([1, -1], repeat=n)))
    null = np.abs((signs * diff).mean(axis=1))
    return float((null >= obs - 1e-12).mean()), 2.0 / 2 ** n


def boot_ci(truth, prob, fn, rng):
    vals = []
    n = len(truth)
    for _ in range(N_BOOT):
        i = rng.integers(0, n, n)
        if truth[i].sum() in (0, n):
            continue
        vals.append(fn(truth[i], prob[i]))
    return np.percentile(vals, [2.5, 97.5])


def vme(truth, prob):
    return float(((prob < 0.5) & (truth == 1)).sum() / max((truth == 1).sum(), 1))


def concordance(X, R):
    rows = []
    for fam in R.columns:
        if fam not in X.columns:
            rows.append(dict(family=fam, old=np.nan, new=float(R[fam].mean()),
                             agree=np.nan, new_only=np.nan, old_only=np.nan))
            continue
        a, b = X[fam].to_numpy(), R[fam].to_numpy()
        rows.append(dict(family=fam, old=float(a.mean()), new=float(b.mean()),
                         agree=float((a == b).mean()),
                         new_only=float(((a == 0) & (b == 1)).mean()),
                         old_only=float(((a == 1) & (b == 0)).mean())))
    return pd.DataFrame(rows)


def sensitivity(Xs, labels, broth, drug):
    fams = [f for f in C.FAM_DRUG[drug] if f in Xs.columns]
    y = labels[drug].dropna()
    yb = broth[drug].dropna()
    yb = yb[yb.index.isin(Xs.index)]
    out = {}
    for tag, yy in (("all", y), ("broth", yb)):
        carrier = Xs.loc[yy.index, fams].to_numpy().max(axis=1)
        truth = yy.to_numpy().astype(int)
        out[f"n_R_{tag}"] = int(truth.sum())
        out[f"sens_{tag}"] = float(carrier[truth == 1].mean())
        out[f"spec_{tag}"] = float(1 - carrier[truth == 0].mean())
    return out


def transfer(Xs, labels, XI, lab_int, drug, rng):
    y = labels[drug].dropna()
    yi = lab_int[drug].dropna()
    model = LogisticRegression(C=1.0, max_iter=2000).fit(
        Xs.loc[y.index].to_numpy(), y.to_numpy().astype(int))
    truth = yi.to_numpy().astype(int)
    prob = model.predict_proba(XI.loc[yi.index].to_numpy())[:, 1]
    res = score(truth, prob)
    lo, hi = boot_ci(truth, prob, vme, rng)
    alo, ahi = boot_ci(truth, prob, average_precision_score, rng)
    weights = dict(zip(Xs.columns, model.coef_[0]))
    return dict(res, vme_lo=lo, vme_hi=hi, ap_lo=alo, ap_hi=ahi,
                intercept=float(model.intercept_[0]),
                **{f"w_{f}": weights[f] for f in C.FAM_DRUG[drug] if f in weights}), prob, truth


def loso(Xs, labels, serovar, drug):
    rows = []
    cells = CO.eligible_cells(labels, serovar, [drug])
    fams = [f for f in C.FAM_DRUG[drug] if f in Xs.columns]
    for _, cell in cells.iterrows():
        y = labels[drug]
        te = y.index[y.notna() & (serovar == cell.serovar)]
        tr = y.index[y.notna() & (serovar != cell.serovar)]
        truth = y.loc[te].to_numpy().astype(int)
        prob = fit_predict(Xs.loc[tr].to_numpy(), y.loc[tr].to_numpy().astype(int),
                           Xs.loc[te].to_numpy())
        rule = Xs.loc[te, fams].to_numpy().max(axis=1).astype(float)
        a, b = score(truth, prob), score(truth, rule)
        rows.append(dict(drug=drug, serovar=cell.serovar, n_pos=int(truth.sum()),
                         ap_model=a["ap"], f1_model=a["f1"], vme_model=a["vme"],
                         ap_rule=b["ap"], f1_rule=b["f1"], vme_rule=b["vme"]))
    return pd.DataFrame(rows)


def platt_fewshot(prob, truth, sizes, reps, rng):
    """Khop lai he so chan va he so ti le tren n bo gen dich, danh gia phan con lai."""
    logit = np.log(np.clip(prob, 1e-6, 1 - 1e-6) / np.clip(1 - prob, 1e-6, 1))
    rows = []
    for n in sizes:
        vals, skipped = [], 0
        for _ in range(reps):
            pick = rng.choice(len(truth), n, replace=False)
            rest = np.setdiff1d(np.arange(len(truth)), pick)
            if len(np.unique(truth[pick])) < 2:
                skipped += 1                     # mot lop: khong khop duoc, giu nguong cu
                vals.append(vme(truth[rest], prob[rest]))
                continue
            cal = LogisticRegression(C=1e6, max_iter=1000).fit(
                logit[pick].reshape(-1, 1), truth[pick])
            p2 = cal.predict_proba(logit[rest].reshape(-1, 1))[:, 1]
            vals.append(vme(truth[rest], p2))
        rows.append(dict(n_target=n, vme_median=float(np.median(vals)),
                         vme_q25=float(np.percentile(vals, 25)),
                         vme_q75=float(np.percentile(vals, 75)),
                         frac_below_020=float(np.mean(np.array(vals) < 0.20)),
                         one_class_draws=skipped))
    return pd.DataFrame(rows)


def main():
    rng = np.random.default_rng(20261120)
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = load_all()
    verdict = []

    def judge(code, value, ok, rule):
        verdict.append(dict(code=code, value=value, passed=bool(ok), rule=rule))

    print("===== dong thuan NDARO cu so voi AMRFinderPlus moi, theo bo gen =====")
    conc = concordance(X, R)
    conc.to_csv(OUT / "concordance.csv", index=False)
    print(conc.round(4).to_string(index=False))
    sul_new = float(R["sul"].mean())
    judge("R1", sul_new, sul_new >= 0.12, ">= 0.12")

    print("\n===== M1 do nhay catalog =====")
    sens_rows = []
    for drug in CO.PRIMARY:
        for tag, Xs in (("cu", X), ("va_sul", Xsul), ("va_moi_ho", Xall)):
            sens_rows.append(dict(drug=drug, features=tag,
                                  **sensitivity(Xs, labels, broth, drug)))
    sens = pd.DataFrame(sens_rows)
    sens.to_csv(OUT / "sensitivity_reannot.csv", index=False)
    print(sens.round(4).to_string(index=False))
    fis = sens[(sens.drug == "FIS") & (sens.features == "va_sul")].iloc[0]
    judge("R2", fis.sens_broth, fis.sens_broth >= 0.85, ">= 0.85")
    judge("R3", fis.sens_all, 0.60 <= fis.sens_all < 0.90, "0.60 <= x < 0.90")

    print("\n===== M2 chuyen vao Typhimurium =====")
    tr_rows, probs = [], {}
    for drug in CO.PRIMARY:
        for tag, Xs in (("cu", X), ("va_sul", Xsul), ("va_moi_ho", Xall)):
            res, prob, truth = transfer(Xs, labels, XI, lab_int, drug, rng)
            probs[(drug, tag)] = (prob, truth)
            tr_rows.append(dict(drug=drug, features=tag, n=len(truth),
                                n_pos=int(truth.sum()), **res))
    tr = pd.DataFrame(tr_rows)
    tr.to_csv(OUT / "transfer_reannot.csv", index=False)
    show = ["drug", "features", "ap", "ap_lo", "ap_hi", "f1", "vme", "vme_lo", "vme_hi",
            "intercept"]
    print(tr[show].round(4).to_string(index=False))
    f_old = tr[(tr.drug == "FIS") & (tr.features == "cu")].iloc[0]
    f_new = tr[(tr.drug == "FIS") & (tr.features == "va_sul")].iloc[0]
    print(f"\ntrong so sul: cu {f_old.w_sul:.3f}, va {f_new.w_sul:.3f}")
    judge("R4", f_new.vme, f_new.vme <= 0.20, "<= 0.20")
    judge("R5", f_new.w_sul, f_new.w_sul >= 3.0, ">= 3.0")
    judge("R6", f_new.ap - f_old.ap, abs(f_new.ap - f_old.ap) <= 0.02, "|x| <= 0.02")

    print("\n===== M3 giu lai mot serovar, cac o FIS =====")
    a = loso(X, labels, serovar, "FIS").set_index("serovar")
    b = loso(Xsul, labels, serovar, "FIS").set_index("serovar")
    both = a.join(b, lsuffix="_cu", rsuffix="_va")
    both.to_csv(OUT / "loso_fis.csv")
    print(both[["n_pos_cu", "ap_model_cu", "ap_model_va", "vme_model_cu", "vme_model_va",
                "ap_rule_cu", "ap_rule_va", "vme_rule_cu", "vme_rule_va"]]
          .round(4).to_string())
    gap_old = (both.ap_model_cu - both.ap_rule_cu)
    gap_new = (both.ap_model_va - both.ap_rule_va)
    p7, floor = exact_signflip(gap_new - gap_old)
    print(f"khoang cach hoc - luat: cu {gap_old.mean():.4f}, va {gap_new.mean():.4f}; "
          f"dao dau p {p7:.4f}, san {floor:.4f}, {len(both)} o")
    judge("R7", gap_new.mean(), gap_new.mean() < 0.10, "< 0.10")
    dv = both.vme_model_cu - both.vme_model_va
    p8, _ = exact_signflip(dv)
    print(f"VME mo hinh hoc giam trung binh {dv.mean():.4f}; dao dau p {p8:.4f}, "
          f"san {floor:.4f}")
    print(f"AP mo hinh hoc: cu {both.ap_model_cu.mean():.4f}, va "
          f"{both.ap_model_va.mean():.4f}")
    judge("R8", dv.mean(), dv.mean() >= 0.10, ">= 0.10")
    pd.DataFrame([dict(test="R7", p=p7, p_floor=floor, n_cells=len(both)),
                  dict(test="R8", p=p8, p_floor=floor, n_cells=len(both))]
                 ).to_csv(OUT / "loso_fis_tests.csv", index=False)

    print("\n===== P3 hieu chinh nguong bang it bo gen dich, FIS =====")
    few = []
    for tag in ("cu", "va_sul"):
        prob, truth = probs[("FIS", tag)]
        frame = platt_fewshot(prob, truth, [10, 20, 50, 100], 200, rng)
        frame.insert(0, "features", tag)
        frame.insert(1, "vme_no_calibration", vme(truth, prob))
        few.append(frame)
    few = pd.concat(few)
    few.to_csv(OUT / "fewshot_platt.csv", index=False)
    print(few.round(4).to_string(index=False))

    v = pd.DataFrame(verdict)
    v.to_csv(OUT / "verdicts.csv", index=False)
    print("\n===== phan xu =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
