"""Mo ta: trong so va logit trong bon o cua giai thua A2.1, de hieu vi sao A2.1 sai.

  .venv-string/bin/python code/gr1_reannot/weights_factorial.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import run_vocab as V
CO, C, OUT = E.CO, E.C, E.OUT


def main():
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    rows = []
    for drug in ["FIS", "AMP"]:
        y, yi = labels[drug].dropna(), lab_int[drug].dropna()
        truth = yi.to_numpy().astype(int)
        for ann, Xs in (("sul_cu", X), ("sul_va", Xsul)):
            for arm in ("a_full", "b_drop3", "c_causal"):
                cols = V.columns_for(arm, drug, Xs.columns)
                m = LogisticRegression(C=1.0, max_iter=2000).fit(
                    Xs.loc[y.index, cols].to_numpy(), y.to_numpy().astype(int))
                w = pd.Series(m.coef_[0], index=cols)
                b = float(m.intercept_[0])
                top = w.abs().sort_values(ascending=False).index[:5]
                causal = [f for f in C.FAM_DRUG[drug] if f in cols]
                logit = XI.loc[yi.index, cols].to_numpy() @ w.to_numpy() + b
                ext_logit = Xs.loc[y.index, cols].to_numpy() @ w.to_numpy() + b
                rows.append(dict(
                    drug=drug, annotation=ann, vocab=arm, intercept=b,
                    w_causal_max=float(w[causal].max()),
                    causal_alone_logit=float(w[causal].max() + b),
                    median_logit_R_target=float(np.median(logit[truth == 1])),
                    median_logit_S_target=float(np.median(logit[truth == 0])),
                    median_logit_R_source=float(np.median(ext_logit[y.to_numpy() == 1])),
                    top5=", ".join(f"{f} {w[f]:+.2f}" for f in top)))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "factorial_weights.csv", index=False)
    pd.set_option("display.width", 250, "display.max_colwidth", 90)
    print(frame.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
