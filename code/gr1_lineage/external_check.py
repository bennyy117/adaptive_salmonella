"""Test the AmpC hypothesis on 2675 genomes of eight other serovars.

The hypotheses and the committed thresholds are in
`results/gr1_gcn/lineage_20261116/PREREGISTRATION_external.md`, written before
any label of this cohort was read. Nothing here is tuned: the rule is the plain
presence of one determinant column, with no threshold to pick.

  .venv-string/bin/python code/gr1_lineage/external_check.py
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SEQ = ROOT / "results/seqgraph_data"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def score(truth, predicted):
    tp = int((predicted & (truth == 1)).sum())
    fp = int((predicted & (truth == 0)).sum())
    fn = int((~predicted & (truth == 1)).sum())
    tn = int((~predicted & (truth == 0)).sum())
    return dict(n=len(truth), n_pos=int((truth == 1).sum()), tp=tp, fp=fp, fn=fn, tn=tn,
                precision=tp / max(tp + fp, 1), recall=tp / max(tp + fn, 1),
                f1=2 * tp / max(2 * tp + fp + fn, 1),
                prevalence=float((truth == 1).mean()))


def main():
    determ = pd.read_csv(SEQ / "external_determ.csv", index_col=0)
    labels = pd.read_csv(SEQ / "external_labels.csv", index_col=0)
    meta = pd.read_csv(SEQ / "external_meta.csv", index_col=0)
    common = determ.index.intersection(labels.index).intersection(meta.index)
    determ, labels, meta = determ.loc[common], labels.loc[common], meta.loc[common]
    print(f"external cohort: {len(common)} genomes, "
          f"{meta.serovar.nunique()} serovars\n")
    print(meta.serovar.value_counts().to_string())

    cmy = determ["CMY"].fillna(0).astype(bool).to_numpy()
    flor = determ["FloR"].fillna(0).astype(bool).to_numpy()
    ctxm = determ["CTX-M"].fillna(0).astype(bool).to_numpy()
    print(f"\ncarriers: CMY {int(cmy.sum())}, FloR {int(flor.sum())}, "
          f"CTX-M {int(ctxm.sum())}")

    rows = []
    for drug in DRUGS:
        if drug not in labels:
            continue
        y = labels[drug]
        keep = y.notna().to_numpy()
        truth = y[keep].to_numpy().astype(int)
        for name, flag in (("CMY", cmy), ("FloR", flor), ("CTX-M", ctxm)):
            rows.append(dict(determinant=name, drug=drug, **score(truth, flag[keep])))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "external_rule_check.csv", index=False)

    pd.set_option("display.width", 200)
    print("\n===== determinant presence as the whole predictor =====")
    print(frame.round(4).to_string(index=False))

    # the pre-registered checks, evaluated mechanically
    def get(det, drug, field):
        row = frame[(frame.determinant == det) & (frame.drug == drug)]
        return float(row[field].iloc[0]) if len(row) else float("nan")

    ctxm_only = ctxm & ~cmy
    fox = labels["FOX"]
    keep = fox.notna().to_numpy() & ctxm_only
    fox_rate_ctxm_only = float(fox[keep].mean()) if keep.sum() else float("nan")

    checks = [
        ("H1a precision CMY on FOX >= 0.85", get("CMY", "FOX", "precision"), 0.85, "ge"),
        ("H1b recall CMY on FOX >= 0.60", get("CMY", "FOX", "recall"), 0.60, "ge"),
        ("H2a precision CMY on AXO >= 0.85", get("CMY", "AXO", "precision"), 0.85, "ge"),
        ("H2b recall AXO < recall FOX", get("CMY", "AXO", "recall"),
         get("CMY", "FOX", "recall"), "lt"),
        ("H3a precision CMY on AMP >= 0.85", get("CMY", "AMP", "precision"), 0.85, "ge"),
        ("H3a precision CMY on AUG >= 0.85", get("CMY", "AUG", "precision"), 0.85, "ge"),
        ("H3b recall AMP < recall FOX", get("CMY", "AMP", "recall"),
         get("CMY", "FOX", "recall"), "lt"),
        ("H3b recall AUG < recall FOX", get("CMY", "AUG", "recall"),
         get("CMY", "FOX", "recall"), "lt"),
        ("H4 precision FloR on CHL >= 0.85", get("FloR", "CHL", "precision"), 0.85, "ge"),
        ("H5a precision CTX-M on AXO >= 0.85", get("CTX-M", "AXO", "precision"), 0.85, "ge"),
        ("H5b FOX resistance among CTX-M without CMY < 0.50", fox_rate_ctxm_only, 0.50, "lt"),
    ]
    print("\n===== pre-registered checks =====")
    verdicts = []
    for label, value, target, how in checks:
        ok = (value >= target) if how == "ge" else (value < target)
        verdicts.append(ok)
        print(f"  {'PASS' if ok else 'FAIL'}  {label:<52} value {value:.4f}  target {target:.4f}")
    print(f"\n{sum(verdicts)} of {len(verdicts)} pre-registered checks passed")
    pd.DataFrame(dict(check=[c[0] for c in checks],
                      value=[c[1] for c in checks],
                      target=[c[2] for c in checks],
                      passed=verdicts)).to_csv(OUT / "external_prereg_verdicts.csv", index=False)

    # per serovar, so no single serovar can carry the conclusion alone
    per = []
    for serovar, idx in meta.groupby("serovar").groups.items():
        mask = meta.index.isin(idx)
        for drug, det, flag in (("FOX", "CMY", cmy), ("AXO", "CMY", cmy), ("CHL", "FloR", flor)):
            if drug not in labels:
                continue
            y = labels[drug]
            keep = y.notna().to_numpy() & mask
            if keep.sum() < 20 or int((y[keep] == 1).sum()) < 3:
                continue
            per.append(dict(serovar=serovar, drug=drug, determinant=det,
                            **score(y[keep].to_numpy().astype(int), flag[keep])))
    per_frame = pd.DataFrame(per)
    per_frame.to_csv(OUT / "external_per_serovar.csv", index=False)
    print("\n===== per serovar, where there are at least 20 genomes and 3 positives =====")
    print(per_frame.round(3).to_string(index=False))
    print(f"\nwrote external_rule_check.csv, external_prereg_verdicts.csv, "
          f"external_per_serovar.csv")


if __name__ == "__main__":
    main()
