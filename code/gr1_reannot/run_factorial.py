"""Bo sung A2: giai thua 2x2, chieu nguoc, va hieu chinh it mau cho AMP.

  .venv-string/bin/python code/gr1_reannot/run_factorial.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import run_vocab as V
CO, C, OUT = E.CO, E.C, E.OUT
from run_scaling import fit_predict, score


def main():
    rng = np.random.default_rng(20261121)
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    verdict = []

    def judge(code, value, ok, rule):
        verdict.append(dict(code=code, value=value, passed=bool(ok), rule=rule))

    # ---- A2.1 giai thua, moi thuoc (chi FIS doi theo cot sul) ----
    rows = []
    for drug in CO.PRIMARY:
        y, yi = labels[drug].dropna(), lab_int[drug].dropna()
        truth = yi.to_numpy().astype(int)
        for ann, Xs in (("sul_cu", X), ("sul_va", Xsul)):
            for arm in ("a_full", "b_drop3"):
                cols = V.columns_for(arm, drug, Xs.columns)
                prob = fit_predict(Xs.loc[y.index, cols].to_numpy(),
                                   y.to_numpy().astype(int),
                                   XI.loc[yi.index, cols].to_numpy())
                lo, hi = E.boot_ci(truth, prob, E.vme, rng)
                rows.append(dict(drug=drug, annotation=ann, vocab=arm,
                                 **score(truth, prob), vme_lo=lo, vme_hi=hi))
    fac = pd.DataFrame(rows)
    fac.to_csv(OUT / "factorial_transfer.csv", index=False)
    fis = fac[fac.drug == "FIS"]
    print("===== A2.1 FIS, chuyen vao Typhimurium =====")
    print(fis.round(4).to_string(index=False))
    cell = float(fis[(fis.annotation == "sul_cu") & (fis.vocab == "b_drop3")].vme.iloc[0])
    judge("A2.1", cell, cell >= 0.50, ">= 0.50")
    print("\nVME trung binh 7 thuoc theo o:")
    print(fac.groupby(["annotation", "vocab"])[["ap", "f1", "vme"]].mean().round(4))

    # ---- A2.2 chieu nguoc ----
    rows = []
    for drug in CO.PRIMARY:
        yi = lab_int[drug].dropna()
        y = labels[drug].dropna()
        yb = broth[drug].dropna()
        yb = yb[yb.index.isin(X.index)]
        for tgt, Xs in (("sul_cu", X), ("sul_va", Xsul)):
            for arm in ("a_full", "b_drop3"):
                cols = V.columns_for(arm, drug, Xs.columns)
                Xtr = XI.loc[yi.index, cols].to_numpy()
                ytr = yi.to_numpy().astype(int)
                for tag, yy in (("all", y), ("broth", yb)):
                    truth = yy.to_numpy().astype(int)
                    prob = fit_predict(Xtr, ytr, Xs.loc[yy.index, cols].to_numpy())
                    rows.append(dict(drug=drug, target_annotation=tgt, vocab=arm,
                                     labels=tag, n=len(truth), n_pos=int(truth.sum()),
                                     **score(truth, prob)))
    rev = pd.DataFrame(rows)
    rev.to_csv(OUT / "reverse_transfer.csv", index=False)
    print("\n===== A2.2 chieu nguoc: Typhimurium -> 8 serovar ngoai =====")
    for tag in ("all", "broth"):
        sub = rev[(rev["labels"] == tag) & (rev.vocab == "a_full")]
        print(f"-- nhan {tag}, du 31 ho --")
        print(sub.pivot(index="drug", columns="target_annotation",
                        values="vme").round(4).to_string())
        print(sub.pivot(index="drug", columns="target_annotation",
                        values="ap").round(4).to_string())
    g = lambda d, t, a="a_full", lab="all", m="vme": float(
        rev[(rev.drug == d) & (rev.target_annotation == t) & (rev.vocab == a)
            & (rev["labels"] == lab)][m].iloc[0])
    judge("A2.2_FIS_truoc", g("FIS", "sul_cu"), g("FIS", "sul_cu") > 0.70, "> 0.70")
    judge("A2.2_FIS_sau", g("FIS", "sul_va"), g("FIS", "sul_va") <= 0.10, "<= 0.10")
    other = max(abs(g(d, "sul_va") - g(d, "sul_cu")) for d in CO.PRIMARY if d != "FIS")
    judge("A2.2_thuoc_khac", other, other <= 0.01, "<= 0.01")
    m = rev[(rev["labels"] == "all") & (rev.target_annotation == "sul_va")
            ].groupby("vocab").vme.mean()
    dv = float(abs(m["a_full"] - m["b_drop3"]))
    judge("A2.2_bo_ba_cot", dv, dv < 0.01, "< 0.01")
    print("trung binh 7 thuoc, nhan all:")
    print(rev[rev["labels"] == "all"].groupby(["target_annotation", "vocab"])
          [["ap", "f1", "vme"]].mean().round(4))
    print("trung binh 7 thuoc, nhan broth:")
    print(rev[rev["labels"] == "broth"].groupby(["target_annotation", "vocab"])
          [["ap", "f1", "vme"]].mean().round(4))

    # ---- A2.3 hieu chinh it mau cho moi thuoc, sul va, du 31 ho ----
    few = []
    for drug in CO.PRIMARY:
        y, yi = labels[drug].dropna(), lab_int[drug].dropna()
        truth = yi.to_numpy().astype(int)
        prob = fit_predict(Xsul.loc[y.index].to_numpy(), y.to_numpy().astype(int),
                           XI.loc[yi.index].to_numpy())
        frame = E.platt_fewshot(prob, truth, [10, 20, 50, 100], 200, rng)
        frame.insert(0, "drug", drug)
        frame.insert(1, "vme_no_calibration", E.vme(truth, prob))
        few.append(frame)
    few = pd.concat(few)
    few.to_csv(OUT / "fewshot_platt_all_drugs.csv", index=False)
    print("\n===== A2.3 hieu chinh it mau =====")
    print(few.round(4).to_string(index=False))
    amp20 = float(few[(few.drug == "AMP") & (few.n_target == 20)].vme_median.iloc[0])
    judge("A2.3", amp20, amp20 <= 0.15, "<= 0.15")

    v = pd.DataFrame(verdict)
    v.to_csv(OUT / "verdicts_A2.csv", index=False)
    print("\n===== phan xu A2 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
