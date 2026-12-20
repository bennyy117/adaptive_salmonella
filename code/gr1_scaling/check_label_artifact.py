"""Lo hong phat hien that, hay artifact nhan tron phuong phap?

Du an da bat mot artifact nhu vay mot lan (Anatum NAL). Truoc khi goi do nhay
catalog thap la "lo hong phat hien", phai tach theo serovar va theo tap con co
nhan broth MIC.

  .venv-string/bin/python code/gr1_scaling/check_label_artifact.py
"""
from pathlib import Path
import sys
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohort as CO
import canon as C

OUT = CO.OUT


def main():
    X, labels, serovar = CO.load("family")
    broth = CO.read_keyed(CO.ROOT / "results/external_labels_brothMIC.csv")
    rows = []
    for drug in ["CHL", "FIS", "AMP", "TET", "AXO", "AUG", "FOX"]:
        fams = [f for f in C.FAM_DRUG[drug] if f in X.columns]
        y = labels[drug].dropna()
        yb = broth[drug].dropna() if drug in broth else pd.Series(dtype=float)
        for s in sorted(serovar.unique()):
            ids = y.index[(y == 1) & (serovar.loc[y.index] == s)]
            if not len(ids):
                continue
            carrier = X.loc[ids, fams].to_numpy().max(axis=1)
            bids = yb.index[(yb == 1)].intersection(ids)
            bcar = X.loc[bids, fams].to_numpy().max(axis=1) if len(bids) else []
            rows.append(dict(drug=drug, serovar=s, n_R=len(ids),
                             sens_all=float(carrier.mean()),
                             n_R_broth=len(bids),
                             sens_broth=float(bcar.mean()) if len(bids) else float("nan")))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "label_artifact_check.csv", index=False)
    for drug in frame.drug.unique():
        sub = frame[frame.drug == drug]
        print(f"\n--- {drug}: do nhay catalog tren ca KHANG ---")
        print(sub[["serovar", "n_R", "sens_all", "n_R_broth", "sens_broth"]]
              .round(3).to_string(index=False))
    print("\nTong hop: do nhay tren toan bo nhan so voi chi nhan broth MIC")
    agg = frame.groupby("drug").apply(
        lambda g: pd.Series({
            "n_R_all": g.n_R.sum(),
            "sens_all": (g.sens_all * g.n_R).sum() / g.n_R.sum(),
            "n_R_broth": g.n_R_broth.sum(),
            "sens_broth": (g.sens_broth.fillna(0) * g.n_R_broth).sum()
                          / max(g.n_R_broth.sum(), 1)}), include_groups=False)
    print(agg.round(4).to_string())


if __name__ == "__main__":
    main()
