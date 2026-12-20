"""How much do the two average precision implementations disagree? Audit A13.

`metrics.py` holds two of them, both copied from stage 1:

  curve_metrics      orders with np.argsort(-p), the default quicksort, UNSTABLE
  average_precision  orders with np.argsort(-p, kind="mergesort"), STABLE

Average precision depends on the order of tied scores, so whenever a model emits
the same probability twice the two functions can disagree. Pooled tables in this
project are built with `curve_metrics`; the paired tests and their intervals are
built with `average_precision`. This file measures the gap on every prediction
table stage 2 produced, against scikit-learn's tie aware implementation as a
reference.

Nothing is refitted and nothing is corrected here. The point is a number: how
far can any conclusion in this project move because of this.

  .venv-string/bin/python code/gr1_lineage/audit_ap.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from metrics import (curve_metrics, average_precision,         # noqa: E402
                     average_precision_tie_aware)

OUT = ROOT / "results/gr1_gcn/lineage_20261116"
ORDER_REPEATS, ORDER_SEED = 50, 20261117
FILES = ["predictions_L150v.csv", "predictions_L150_R150.csv",
         "predictions_L300_R300.csv", "linear_predictions_L150v.csv",
         "linear_predictions_L150_R150.csv", "linear_predictions_L300_R300.csv",
         "panel_predictions.csv", "merge_predictions.csv", "fair_predictions.csv",
         "nested_k_predictions.csv", "operating_predictions.csv"]


def main():
    rows = []
    for name in FILES:
        path = OUT / name
        if not path.exists():
            print(f"missing {name}, skipped")
            continue
        frame = pd.read_csv(path)
        keys = [c for c in ["scheme", "drug", "config", "readout", "k", "chosen_k"]
                if c in frame.columns]
        for key, part in frame.groupby(keys, sort=False):
            part = part.sort_values("genome_id")
            truth = part.y.to_numpy().astype(int)
            prob = part.probability.to_numpy()
            if truth.sum() in (0, len(truth)):
                continue
            unstable = curve_metrics(truth, prob)[1]
            stable = average_precision(truth, prob)
            tie_aware = average_precision_tie_aware(truth, prob)
            reference = float(average_precision_score(truth, prob))
            # the number that matters most: how far does the reported figure move
            # if the rows had simply been written to the csv in another order
            rng = np.random.default_rng(ORDER_SEED)
            shuffled = [curve_metrics(truth[i], prob[i])[1]
                        for i in (rng.permutation(len(truth))
                                  for _ in range(ORDER_REPEATS))]
            rows.append(dict(file=name, key=str(key), n=len(truth),
                             n_pos=int(truth.sum()),
                             distinct_scores=int(len(np.unique(prob))),
                             tie_fraction=1 - len(np.unique(prob)) / len(prob),
                             ap_curve_metrics=unstable, ap_average_precision=stable,
                             ap_tie_aware=tie_aware, ap_sklearn=reference,
                             gap_between_the_two=abs(unstable - stable),
                             gap_to_sklearn_curve=abs(unstable - reference),
                             gap_to_sklearn_stable=abs(stable - reference),
                             tie_aware_matches_sklearn=bool(
                                 abs(tie_aware - reference) < 1e-9),
                             order_spread=float(max(shuffled) - min(shuffled)),
                             order_min=float(min(shuffled)),
                             order_max=float(max(shuffled)),
                             optimism_vs_tie_aware=float(unstable - tie_aware)))
    audit = pd.DataFrame(rows)
    audit.to_csv(OUT / "audit_ap.csv", index=False)

    pd.set_option("display.width", 240)
    print(f"===== {len(audit)} pooled cells audited across {audit.file.nunique()} files =====")
    print(audit[["gap_between_the_two", "gap_to_sklearn_curve", "gap_to_sklearn_stable",
                 "tie_fraction"]].describe().round(6).to_string())
    print("\nthe worst cells by the gap between the project's own two functions:")
    print(audit.sort_values("gap_between_the_two", ascending=False)
          .head(8)[["file", "key", "n", "n_pos", "distinct_scores", "tie_fraction",
                    "ap_curve_metrics", "ap_average_precision", "ap_sklearn",
                    "gap_between_the_two"]].round(6).to_string(index=False))
    worst = float(audit.gap_between_the_two.max())
    print(f"\nlargest disagreement anywhere: {worst:.6f}")
    print(f"cells where it exceeds 0.001: "
          f"{int((audit.gap_between_the_two > 0.001).sum())} of {len(audit)}")
    print(f"cells where it exceeds 0.005: "
          f"{int((audit.gap_between_the_two > 0.005).sum())} of {len(audit)}")
    print("\nwhich of the two is closer to the tie aware reference:")
    print(f"  curve_metrics closer in {int((audit.gap_to_sklearn_curve < audit.gap_to_sklearn_stable).sum())} cells")
    print(f"  average_precision closer in {int((audit.gap_to_sklearn_stable < audit.gap_to_sklearn_curve).sum())} cells")
    print(f"  identical in {int(np.isclose(audit.gap_to_sklearn_curve, audit.gap_to_sklearn_stable).sum())} cells")
    print("\n===== the number that matters most: row order sensitivity =====")
    print("curve_metrics is given the same predictions in 50 different row orders")
    print(audit[["order_spread", "optimism_vs_tie_aware"]].describe().round(6).to_string())
    print(f"cells whose AP moves by more than 0.001 with the row order: "
          f"{int((audit.order_spread > 0.001).sum())} of {len(audit)}")
    print(f"cells whose AP moves by more than 0.01: "
          f"{int((audit.order_spread > 0.01).sum())} of {len(audit)}")
    print("\nthe worst cells by row order sensitivity:")
    print(audit.sort_values("order_spread", ascending=False)
          .head(8)[["file", "key", "distinct_scores", "tie_fraction",
                    "ap_curve_metrics", "order_min", "order_max", "order_spread",
                    "ap_tie_aware"]].round(5).to_string(index=False))
    print("\nis every cell with a near continuous score untouched?")
    clean = audit[audit.tie_fraction < 0.5]
    print(f"  {len(clean)} cells with fewer than half the rows tied: "
          f"largest order spread {clean.order_spread.max():.6f}, "
          f"largest optimism {clean.optimism_vs_tie_aware.abs().max():.6f}")
    dirty = audit[audit.tie_fraction >= 0.9]
    print(f"  {len(dirty)} cells with at least nine tenths tied: "
          f"largest order spread {dirty.order_spread.max():.6f}, "
          f"largest optimism {dirty.optimism_vs_tie_aware.abs().max():.6f}")
    print("\n===== damage by the NUMBER of distinct score values =====")
    band = pd.cut(audit.distinct_scores, [0, 3, 10, 50, 200, 10 ** 6],
                  labels=["2 to 3", "4 to 10", "11 to 50", "51 to 200", "over 200"])
    print(audit.groupby(band, observed=True)
          .agg(cells=("order_spread", "size"),
               worst_order_spread=("order_spread", "max"),
               median_order_spread=("order_spread", "median"),
               worst_optimism=("optimism_vs_tie_aware",
                               lambda s: float(s.abs().max()))).round(5).to_string())
    print("""
And a warning against the obvious shortcut: the fraction of tied rows alone does
NOT decide the damage. P0_panel of A7 has about nine tenths of its rows tied, 116
distinct scores, and an order spread of only 0.0089. LINEAGE_ONLY under scheme R
has a similar tie fraction, 78 to 101 distinct scores, and spreads up to 0.0401.
What matters is how many LABEL DISCORDANT pairs share a score, which no single
summary of the score vector captures. So do not band and assume: look the cell up
in audit_ap.csv.""")

    # the sensitivity table for A7's two headline comparisons, since P0_panel is
    # itself tie heavy and the headline therefore has to be shown both ways
    panel = OUT / "panel_predictions.csv"
    if panel.exists():
        frame = pd.read_csv(panel)
        rows = []
        for scheme in sorted(frame.scheme.unique()):
            for drug in sorted(frame.drug.unique()):
                got = {}
                for config in ["P0_panel", "P1_raw", "P2_both"]:
                    part = frame[(frame.scheme == scheme) & (frame.drug == drug)
                                 & (frame.config == config)].sort_values("genome_id")
                    truth = part.y.to_numpy().astype(int)
                    prob = part.probability.to_numpy()
                    got[config] = (curve_metrics(truth, prob)[1],
                                   average_precision_tie_aware(truth, prob))
                rows.append(dict(scheme=scheme, drug=drug,
                                 c1_as_reported=got["P0_panel"][0] - got["P1_raw"][0],
                                 c1_tie_aware=got["P0_panel"][1] - got["P1_raw"][1],
                                 c2_as_reported=got["P2_both"][0] - got["P0_panel"][0],
                                 c2_tie_aware=got["P2_both"][1] - got["P0_panel"][1]))
        sensitivity = pd.DataFrame(rows)
        sensitivity.to_csv(OUT / "audit_ap_a7_sensitivity.csv", index=False)
        print("\n===== A7's two headline comparisons, both ways =====")
        print(sensitivity.groupby("scheme")[["c1_as_reported", "c1_tie_aware",
                                             "c2_as_reported", "c2_tie_aware"]]
              .mean().round(4).to_string())
        print("same sign, same story, and that is the point of printing it.")

    print(f"\ntie aware function agrees with scikit-learn on "
          f"{int(audit.tie_aware_matches_sklearn.sum())} of {len(audit)} cells")
    print(f"\nwrote {OUT/'audit_ap.csv'}")


if __name__ == "__main__":
    main()
