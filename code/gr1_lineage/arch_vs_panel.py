"""Does the gene-set architecture beat 71 columns of annotation? A12.

The question a critical reader asks after A7, and the project has to answer it
about its own headline contribution. No model is refitted here: both sides
already predicted every genome on the same folds, so this file pairs the two
prediction tables and runs the paired tests.

The architecture side uses `readout = best`, the readout stage 1 pre-registered
and the one section 3 of SUMMARY_VI reports. `final` is carried as a robustness
check only, see rule 51.

  .venv-string/bin/python code/gr1_lineage/arch_vs_panel.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from metrics import (average_precision, curve_metrics, at_threshold,   # noqa: E402
                     mcnemar_exact, paired_bootstrap, holm, BOOTSTRAP, BOOTSTRAP_SEED)

OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
ARCH = "G3_wide_attn"                    # the rung stage 1 selected on validation
READOUT = "best"                         # frozen in A12, `final` is a robustness check
SCHEMES = ["L150v", "L150", "R150"]


def load_architecture():
    frames = []
    for name in ["predictions_L150v.csv", "predictions_L150_R150.csv"]:
        path = OUT / name
        if path.exists():
            frames.append(pd.read_csv(path))
    if not frames:
        raise SystemExit("no architecture predictions on disk")
    return pd.concat(frames, ignore_index=True)


def compare(arch, panel, scheme, readout, config="G3_wide_attn"):
    a_all = arch[(arch.scheme == scheme) & (arch.config == config)
                 & (arch.readout == readout)]
    p_all = panel[(panel.scheme == scheme) & (panel.config == "P0_panel")]
    if not len(a_all) or not len(p_all):
        return None, None
    rows, pooled = [], []
    for drug in DRUGS:
        a = a_all[a_all.drug == drug].sort_values("genome_id")
        b = p_all[p_all.drug == drug].sort_values("genome_id")
        if list(a.genome_id) != list(b.genome_id):
            raise AssertionError(f"{scheme}/{drug}: the two tables do not pair")
        if not np.array_equal(a.y.to_numpy(), b.y.to_numpy()):
            raise AssertionError(f"{scheme}/{drug}: the two tables disagree on a label")
        truth = a.y.to_numpy().astype(int)
        pa, pb = a.probability.to_numpy(), b.probability.to_numpy()
        boot = paired_bootstrap(truth, pa, pb, n=BOOTSTRAP, seed=BOOTSTRAP_SEED)
        mc = mcnemar_exact(truth, pa, pb, tau=.5)
        rows.append(dict(scheme=scheme, readout=readout, config=config, drug=drug,
                         n=len(truth), n_pos=int(truth.sum()),
                         delta_ap=float(average_precision(truth, pa)
                                        - average_precision(truth, pb)),
                         **boot, **mc))
        for side, prob in [("architecture", pa), ("panel", pb)]:
            auc, ap = curve_metrics(truth, prob)
            point = at_threshold(truth, prob, .5)
            pooled.append(dict(scheme=scheme, readout=readout, config=config,
                               drug=drug, side=side, auroc=auc,
                               average_precision=ap, f1=point["f1"],
                               precision=point["precision"], recall=point["recall"],
                               tp=point["tp"], fn=point["fn"]))
    tests = pd.DataFrame(rows)
    tests["p_holm"] = holm(tests.p.to_numpy())
    return tests, pd.DataFrame(pooled)


def main():
    arch = load_architecture()
    panel = pd.read_csv(OUT / "panel_predictions.csv")
    all_tests, all_pooled = [], []
    for scheme in SCHEMES:
        for readout in ["best", "final"]:
            tests, pooled = compare(arch, panel, scheme, readout)
            if tests is None:
                print(f"skipping {scheme}/{readout}, one side is missing")
                continue
            all_tests.append(tests)
            all_pooled.append(pooled)
    tests = pd.concat(all_tests, ignore_index=True)
    pooled = pd.concat(all_pooled, ignore_index=True)
    tests.to_csv(OUT / "arch_vs_panel_tests.csv", index=False)
    pooled.to_csv(OUT / "arch_vs_panel_pooled.csv", index=False)

    pd.set_option("display.width", 250)
    primary = tests[(tests.scheme == "L150v") & (tests.readout == READOUT)]
    print(f"===== the pre-declared comparison: {ARCH} readout={READOUT} on L150v =====")
    print("positive delta means the architecture wins")
    print(primary[["drug", "n", "n_pos", "delta_ap", "delta_ap_lo", "delta_ap_hi",
                   "model_only_correct", "bar_only_correct", "p", "p_holm"]]
          .round(4).to_string(index=False))
    mean = float(primary.delta_ap.mean())
    wins = int(((primary.delta_ap > 0) & (primary.delta_ap_lo > 0)).sum())
    losses = int(((primary.delta_ap < 0) & (primary.delta_ap_hi < 0)).sum())
    print(f"\nmean delta AP {mean:+.4f}; drugs where the architecture wins with the "
          f"interval clear of zero: {wins}; drugs where it loses that way: {losses}")
    print("the A12 prediction, written before the run, was that the panel wins; "
          + ("that prediction HOLDS" if mean < 0 else "that prediction FAILED"))

    print("\n===== average precision, both sides, every scheme and readout =====")
    print(pooled.pivot_table(index=["scheme", "readout", "side"], columns="drug",
                             values="average_precision").round(4).to_string())
    print("\n===== resistant cases caught at 0.50 =====")
    print(pooled.pivot_table(index=["scheme", "readout", "side"], columns="drug",
                             values="tp").to_string())
    print("\n===== mean delta AP by scheme and readout =====")
    print(tests.groupby(["scheme", "readout"]).delta_ap.mean().round(4).to_string())
    print("\nwrote arch_vs_panel_tests.csv arch_vs_panel_pooled.csv")


if __name__ == "__main__":
    main()
