"""Bo sung A5: chu giai thong nhat hai cohort tu AMRFinderPlus cua NCBI.

  .venv-string/bin/python code/gr1_reannot/run_unified.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import run_attack as A
CO, C, OUT = E.CO, E.C, E.OUT


def load_unified(tag):
    M = pd.read_csv(OUT / f"unified_family_{tag}.csv", dtype={"key": str})
    ext = M[M.cohort == "external"].drop(columns="cohort").set_index("key")
    inn = M[M.cohort == "internal"].drop(columns="cohort").set_index("key")
    return ext.astype(float), inn.astype(float)


def transfer(Xtr, ytr, Xte, yte):
    model = LogisticRegression(C=1.0, max_iter=3000).fit(Xtr.to_numpy(), ytr)
    prob = model.predict_proba(Xte.to_numpy())[:, 1]
    return A.rates(yte, prob), model


def main():
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    verdict = []

    def judge(code, value, ok, rule):
        verdict.append(dict(code=code, value=value, passed=bool(ok), rule=rule))

    ext_a, int_a = load_unified("amr")
    ext_s, int_s = load_unified("amr_stress")
    cov_i, cov_e = len(int_a) / len(XI), len(ext_a) / len(X)
    print(f"U1 noi duoc: noi bo {len(int_a)}/{len(XI)} = {cov_i:.4f}, "
          f"ngoai {len(ext_a)}/{len(X)} = {cov_e:.4f}")
    judge("U1_noi_bo", cov_i, cov_i >= 0.95, ">= 0.95")
    judge("U1_ngoai", cov_e, cov_e >= 0.90, ">= 0.90")
    lost = serovar.loc[X.index.difference(ext_a.index)].value_counts()
    print("bo gen ngoai khong noi duoc, theo serovar:", lost.to_dict())
    q = float(int_s["qac"].mean()) if "qac" in int_s else 0.0
    print(f"U2 qac o noi bo: U-AMR {float(int_a['qac'].mean()) if 'qac' in int_a else 0:.4f}, "
          f"U-AMR+stress {q:.4f}; o ngoai U-AMR+stress "
          f"{float(ext_s['qac'].mean()) if 'qac' in ext_s else 0:.4f}")
    judge("U2", q, q >= 0.10, ">= 0.10")

    both = ext_a.index.intersection(R.index)
    agree = pd.DataFrame({"family": [f for f in R.columns if f in ext_a.columns]})
    agree["ncbi"] = [float(ext_a.loc[both, f].mean()) for f in agree.family]
    agree["reannot_product"] = [float(R.loc[both, f].mean()) for f in agree.family]
    agree["agree"] = [float((ext_a.loc[both, f] == R.loc[both, f]).mean())
                      for f in agree.family]
    agree["ndaro_old"] = [float(X.loc[both, f].mean()) if f in X else np.nan
                          for f in agree.family]
    agree.to_csv(OUT / "unified_vs_reannot.csv", index=False)
    print("\nU5 NCBI so voi chu giai lai theo ten product, bo gen ngoai noi duoc:")
    print(agree.round(4).to_string(index=False))
    s = float(agree.set_index("family").loc["sul", "agree"])
    judge("U5", s, s >= 0.97, ">= 0.97")

    rows, weights = [], []
    for tag, ext, inn in (("U-AMR", ext_a, int_a), ("U-AMR+stress", ext_s, int_s)):
        cols = sorted(set(ext.columns) | set(inn.columns))
        ext, inn = ext.reindex(columns=cols, fill_value=0), inn.reindex(columns=cols,
                                                                         fill_value=0)
        for drug in CO.PRIMARY:
            y = labels[drug].dropna()
            y = y[y.index.isin(ext.index)]
            yi = lab_int[drug].dropna()
            yi = yi[yi.index.isin(inn.index)]
            res, model = transfer(ext.loc[y.index], y.to_numpy().astype(int),
                                  inn.loc[yi.index], yi.to_numpy().astype(int))
            rows.append(dict(space=tag, direction="vao_Typhimurium", labels="all",
                             drug=drug, n=len(yi), n_pos=int(yi.sum()), **res))
            w = pd.Series(model.coef_[0], index=cols)
            weights.append(dict(space=tag, drug=drug, intercept=float(model.intercept_[0]),
                                top=", ".join(f"{f} {w[f]:+.2f}" for f in
                                              w.abs().sort_values(ascending=False).index[:6])))
            # chieu nguoc, nhan all va broth
            yb = broth[drug].dropna()
            yb = yb[yb.index.isin(ext.index)]
            for lab, yy in (("all", y), ("broth", yb)):
                res, _ = transfer(inn.loc[yi.index], yi.to_numpy().astype(int),
                                  ext.loc[yy.index], yy.to_numpy().astype(int))
                rows.append(dict(space=tag, direction="ra_ngoai", labels=lab, drug=drug,
                                 n=len(yy), n_pos=int(yy.sum()), **res))
    # moc: dac trung cu (sul va, du 31 ho) tren DUNG tap bo gen noi duoc
    for drug in CO.PRIMARY:
        y = labels[drug].dropna()
        y = y[y.index.isin(ext_a.index)]
        yi = lab_int[drug].dropna()
        yi = yi[yi.index.isin(int_a.index)]
        res, _ = transfer(Xsul.loc[y.index], y.to_numpy().astype(int), XI.loc[yi.index],
                          yi.to_numpy().astype(int))
        rows.append(dict(space="hai_pipeline_sul_va", direction="vao_Typhimurium",
                         labels="all", drug=drug, n=len(yi), n_pos=int(yi.sum()), **res))
        yb = broth[drug].dropna()
        yb = yb[yb.index.isin(ext_a.index)]
        for lab, yy in (("all", y), ("broth", yb)):
            res, _ = transfer(XI.loc[yi.index], yi.to_numpy().astype(int),
                              Xsul.loc[yy.index], yy.to_numpy().astype(int))
            rows.append(dict(space="hai_pipeline_sul_va", direction="ra_ngoai", labels=lab,
                             drug=drug, n=len(yy), n_pos=int(yy.sum()), **res))
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "unified_transfer.csv", index=False)
    into = res[res.direction == "vao_Typhimurium"]
    print("\n===== U3 chuyen vao Typhimurium, du moi ho, khong bo khong che =====")
    for m in ("vme", "me", "ap"):
        print(m)
        print(into.pivot(index="drug", columns="space", values=m).round(4).to_string())
    mean = into.groupby("space")[["ap", "vme", "me"]].mean()
    print(mean.round(4).to_string())
    g = lambda d: float(into[(into.space == "U-AMR") & (into.drug == d)].vme.iloc[0])
    ok = mean.loc["U-AMR", "vme"] <= 0.08 and g("FIS") <= 0.10 and g("AMP") <= 0.15
    judge("U3_trung_binh", float(mean.loc["U-AMR", "vme"]), mean.loc["U-AMR", "vme"] <= 0.08,
          "<= 0.08")
    judge("U3_FIS", g("FIS"), g("FIS") <= 0.10, "<= 0.10")
    judge("U3_AMP", g("AMP"), g("AMP") <= 0.15, "<= 0.15")
    judge("U3", float(ok), ok, "ca ba")
    judge("U4", float(mean.loc["U-AMR", "ap"]), mean.loc["U-AMR", "ap"] >= 0.955, ">= 0.955")
    print("\ntrong so, chuyen vao Typhimurium:")
    wf = pd.DataFrame(weights)
    wf.to_csv(OUT / "unified_weights.csv", index=False)
    pd.set_option("display.width", 250, "display.max_colwidth", 120)
    print(wf[wf.drug.isin(["FIS", "AMP"])].round(3).to_string(index=False))

    out = res[(res.direction == "ra_ngoai")]
    print("\n===== U6 chieu nguoc =====")
    for lab in ("broth", "all"):
        sub = out[out["labels"] == lab]
        print(f"nhan {lab}: VME")
        print(sub.pivot(index="drug", columns="space", values="vme").round(4).to_string())
        print(sub.groupby("space")[["ap", "vme", "me"]].mean().round(4).to_string())
    u6 = float(out[(out["labels"] == "broth") & (out.space == "U-AMR")].vme.mean())
    judge("U6", u6, u6 <= 0.08, "<= 0.08")

    v = pd.DataFrame(verdict)
    v.to_csv(OUT / "verdicts_A5.csv", index=False)
    print("\n===== phan xu A5 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
