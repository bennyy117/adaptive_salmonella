"""Doc duong cong, dung khoang tin cay bootstrap ghep cap, phan xu P1 toi P4.

  .venv-string/bin/python code/gr1_scaling/summarise.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohort as CO

OUT = CO.OUT
B = 1000
RNG = np.random.default_rng(20261118)


def boot_mean(values, n=B):
    """Khoang tin cay 95 phan tram cua trung binh, bootstrap ghep cap theo o."""
    values = np.asarray(values, dtype=float)
    draws = RNG.choice(values, size=(n, len(values)), replace=True).mean(axis=1)
    return float(values.mean()), float(np.quantile(draws, .025)), float(np.quantile(draws, .975))


def holm(pvals):
    order = np.argsort(pvals)
    m = len(pvals)
    adj = np.empty(m)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (m - rank) * pvals[i])
        adj[i] = min(running, 1.0)
    return adj


def perm_p(values, n=20000, exact_upto=20):
    """p hai phia cho gia thuyet trung binh chenh bang 0, phep dao dau ghep cap.

    Voi so o nho, va o day moi thuoc chi co 4 toi 8 o, phai liet ke DU moi to hop
    dau thay vi boc ngau nhien: boc ngau nhien lam p dao quanh gia tri dung va co
    the tut xuong duoi san 2 chia 2**n, tuc la bao mot muc y nghia khong ton tai.
    """
    values = np.asarray(values, dtype=float)
    k = len(values)
    observed = abs(values.mean())
    if k <= exact_upto:
        grid = ((np.arange(2 ** k)[:, None] >> np.arange(k)) & 1) * 2.0 - 1.0
        null = np.abs((grid * values).mean(axis=1))
        return float((null >= observed - 1e-12).mean())
    signs = RNG.choice([-1.0, 1.0], size=(n, k))
    null = np.abs((signs * values).mean(axis=1))
    return float((null >= observed - 1e-12).mean())


def cell_means(curve, arm, column, value):
    sub = curve[(curve.arm == arm) & (curve[column].astype(str) == str(value))]
    return sub.groupby(["drug", "serovar"]).ap.mean()


def paired(a, b):
    joined = pd.concat([a.rename("a"), b.rename("b")], axis=1).dropna()
    return joined, (joined.a - joined.b).to_numpy()


def p_floor(n):
    """San cua p trong phep dao dau: voi n o thi p khong the nho hon 2 chia 2**n."""
    return 2.0 / (2 ** n)


def report(space, out_lines):
    curve = pd.read_csv(OUT / f"curve_{space}.csv")
    ref = pd.read_csv(OUT / f"reference_{space}.csv")
    curve = curve[curve.drug.isin(CO.PRIMARY)]
    ref_p = ref[ref.drug.isin(CO.PRIMARY)]
    rows = []

    # ----- duong cong nhanh B theo so bo gen -----
    for budget in ["175", "350", "700", "1400", "all"]:
        means = cell_means(curve, "B", "budget", budget)
        n_train = curve[(curve.arm == "B") & (curve.budget.astype(str) == budget)].n_train.mean()
        m, lo, hi = boot_mean(means.to_numpy())
        rows.append(dict(space=space, arm="B", level=budget, n_train=round(n_train, 1),
                         n_cells=len(means), ap=m, lo=lo, hi=hi))
    # ----- duong cong nhanh A theo so serovar cho -----
    for K in [1, 2, 4, 7]:
        means = cell_means(curve, "A", "K", K)
        n_train = curve[(curve.arm == "A") & (curve.K == K)].n_train.mean()
        m, lo, hi = boot_mean(means.to_numpy())
        rows.append(dict(space=space, arm="A", level=f"K={K}", n_train=round(n_train, 1),
                         n_cells=len(means), ap=m, lo=lo, hi=hi))
    # ----- ba moc -----
    for name in ["rule_catalog", "prevalence", "in_serovar_ceiling"]:
        sub = ref_p[ref_p.reference == name].set_index(["drug", "serovar"]).ap
        m, lo, hi = boot_mean(sub.to_numpy())
        rows.append(dict(space=space, arm="ref", level=name, n_train=np.nan,
                         n_cells=len(sub), ap=m, lo=lo, hi=hi))
    table = pd.DataFrame(rows)
    out_lines.append(f"\n===== khong gian {space}: AP trung binh tren {len(cell_means(curve,'B','budget','all'))} o =====")
    out_lines.append(table.round(4).to_string(index=False))

    # ----- phan xu -----
    verdicts = []
    b700, ball = cell_means(curve, "B", "budget", "700"), cell_means(curve, "B", "budget", "all")
    _, d = paired(ball, b700)
    m, lo, hi = boot_mean(d)
    verdicts.append(dict(space=space, hypothesis="P1 bao hoa",
                         claim="AP(tat ca) tru AP(700) < 0.02", delta=m, lo=lo, hi=hi,
                         p=perm_p(d), passed=bool(m < 0.02)))
    a1, a7 = cell_means(curve, "A", "K", 1), cell_means(curve, "A", "K", 7)
    _, d = paired(a7, a1)
    m, lo, hi = boot_mean(d)
    verdicts.append(dict(space=space, hypothesis="P2 da dang",
                         claim="AP(K=7) tru AP(K=1) >= 0.05 o N=200", delta=m, lo=lo, hi=hi,
                         p=perm_p(d), passed=bool(m >= 0.05)))
    rule = ref_p[ref_p.reference == "rule_catalog"].set_index(["drug", "serovar"]).ap
    _, d = paired(ball, rule)
    m, lo, hi = boot_mean(d)
    verdicts.append(dict(space=space, hypothesis="hoc tru luat",
                         claim="mo hinh hoc tru luat tra catalog, 39 o", delta=m, lo=lo, hi=hi,
                         p=perm_p(d), passed=bool(lo > 0)))
    ceil = ref_p[ref_p.reference == "in_serovar_ceiling"].set_index(["drug", "serovar"]).ap
    _, d = paired(ceil, ball)
    m, lo, hi = boot_mean(d)
    verdicts.append(dict(space=space, hypothesis="P4 mat mat ra ngoai serovar",
                         claim="tran trong serovar tru AP ngoai serovar < 0.10", delta=m,
                         lo=lo, hi=hi, p=perm_p(d), passed=bool(m < 0.10)))
    vframe = pd.DataFrame(verdicts)
    out_lines.append(f"\n----- phan xu, khong gian {space} -----")
    out_lines.append(vframe.round(4).to_string(index=False))

    # ----- tung thuoc: hoc so voi luat, hieu chinh Holm tren 7 thuoc -----
    per_drug = []
    for drug in CO.PRIMARY:
        la = ball[ball.index.get_level_values("drug") == drug]
        ru = rule[rule.index.get_level_values("drug") == drug]
        _, d = paired(la, ru)
        if not len(d):
            continue
        m, lo, hi = boot_mean(d)
        per_drug.append(dict(space=space, drug=drug, n_cells=len(d), ap_learned=la.mean(),
                             ap_rule=ru.mean(), delta=m, lo=lo, hi=hi, p=perm_p(d),
                             p_floor=p_floor(len(d))))
    pframe = pd.DataFrame(per_drug)
    pframe["p_holm"] = holm(pframe.p.to_numpy())
    pframe["verdict"] = np.where(pframe.p_holm >= .05, "khong khac biet",
                                 np.where(pframe.delta > 0, "hoc thang", "luat thang"))
    out_lines.append(f"\n----- tung thuoc, hoc so voi luat, khong gian {space} -----")
    out_lines.append(pframe.round(4).to_string(index=False))
    return table, vframe, pframe


def main():
    lines, tables, verdicts, drugs = [], [], [], []
    for space in ["family", "raw"]:
        t, v, p = report(space, lines)
        tables.append(t); verdicts.append(v); drugs.append(p)
    pd.concat(tables).to_csv(OUT / "curve_summary.csv", index=False)
    pd.concat(verdicts).to_csv(OUT / "verdicts.csv", index=False)
    pd.concat(drugs).to_csv(OUT / "per_drug_rule.csv", index=False)
    text = "\n".join(lines)
    (OUT / "summary_console.txt").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
