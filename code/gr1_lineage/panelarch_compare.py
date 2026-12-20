"""The four comparisons A15 declared, once the panel architecture has run.

  E1  G3_wide_attn against P0_panel      the architecture question A12 left open
  E2  G1_attn against G0_mean            does attention beat mean pooling at all
  E3  G2_wide against P0_panel           rule 61: optimiser, not architecture
  E4  A1_shuffle against G3_wide_attn    rule 59: capacity, or allele identity

Average precision is reported both ways, per audit A13.

  .venv-string/bin/python code/gr1_lineage/panelarch_compare.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from metrics import (average_precision, average_precision_tie_aware,   # noqa: E402
                     curve_metrics, at_threshold, mcnemar_exact,
                     paired_bootstrap, holm, BOOTSTRAP, BOOTSTRAP_SEED)

OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
SCHEME, READOUT = "L150v", "best"
RUNGS = ["G0_mean", "G1_attn", "G2_wide", "G3_wide_attn", "A1_shuffle"]
COMPARISONS = [("E1", "G3_wide_attn", "P0_panel"),
               ("E2", "G1_attn", "G0_mean"),
               ("E3", "G2_wide", "P0_panel"),
               ("E4", "A1_shuffle", "G3_wide_attn")]


def series(arch, panel, name, readout=READOUT):
    if name == "P0_panel":
        part = panel[(panel.scheme == SCHEME) & (panel.config == "P0_panel")]
    else:
        part = arch[(arch.scheme == SCHEME) & (arch.config == name)
                    & (arch.readout == readout)]
    return part


def main():
    arch = pd.read_csv(OUT / "panelarch_predictions.csv")
    panel = pd.read_csv(OUT / "panel_predictions.csv")

    pooled = []
    for readout in ["best", "final"]:
        for name in RUNGS + ["P0_panel"]:
            if name == "P0_panel" and readout == "final":
                continue
            part = series(arch, panel, name, readout)
            if not len(part):
                continue
            for drug in DRUGS:
                one = part[part.drug == drug].sort_values("genome_id")
                truth = one.y.to_numpy().astype(int)
                prob = one.probability.to_numpy()
                auc, ap_old = curve_metrics(truth, prob)
                point = at_threshold(truth, prob, .5)
                pooled.append(dict(
                    config=name, readout=readout if name != "P0_panel" else "fit",
                    drug=drug, n=len(truth), n_pos=int(truth.sum()), auroc=auc,
                    average_precision=average_precision_tie_aware(truth, prob),
                    ap_curve_metrics=ap_old,
                    distinct_scores=int(len(np.unique(prob))),
                    f1=point["f1"], precision=point["precision"],
                    recall=point["recall"], tp=point["tp"], fp=point["fp"]))
    pooled = pd.DataFrame(pooled)
    pooled.to_csv(OUT / "panelarch_pooled.csv", index=False)

    tests, verdicts = [], []
    for label, model, against in COMPARISONS:
        a_all, b_all = series(arch, panel, model), series(arch, panel, against)
        if not len(a_all) or not len(b_all):
            print(f"skipping {label}, a side is missing")
            continue
        rows = []
        for drug in DRUGS:
            a = a_all[a_all.drug == drug].sort_values("genome_id")
            b = b_all[b_all.drug == drug].sort_values("genome_id")
            if list(a.genome_id) != list(b.genome_id):
                raise AssertionError(f"{label}/{drug}: the two sides do not pair")
            if not np.array_equal(a.y.to_numpy(), b.y.to_numpy()):
                raise AssertionError(f"{label}/{drug}: the two sides disagree on a label")
            truth = a.y.to_numpy().astype(int)
            pa, pb = a.probability.to_numpy(), b.probability.to_numpy()
            boot = paired_bootstrap(truth, pa, pb, n=BOOTSTRAP, seed=BOOTSTRAP_SEED)
            mc = mcnemar_exact(truth, pa, pb, tau=.5)
            rows.append(dict(comparison=label, model=model, against=against, drug=drug,
                             delta_ap_tie_aware=float(
                                 average_precision_tie_aware(truth, pa)
                                 - average_precision_tie_aware(truth, pb)),
                             delta_ap=float(average_precision(truth, pa)
                                            - average_precision(truth, pb)),
                             **boot, **mc))
        part = pd.DataFrame(rows)
        part["p_holm"] = holm(part.p.to_numpy())
        tests.append(part)
        key = part.set_index("drug")
        this = pooled[(pooled.config == model)
                      & (pooled.readout.isin([READOUT, "fit"]))].set_index("drug")
        base = pooled[(pooled.config == against)
                      & (pooled.readout.isin([READOUT, "fit"]))].set_index("drug")
        clear = int(((key.delta_ap_tie_aware > 0) & (key.delta_ap_lo > 0)).sum())
        tp_down = int((this.tp < base.tp).sum())
        verdicts.append(dict(comparison=label, model=model, against=against,
                             mean_delta_ap_tie_aware=float(key.delta_ap_tie_aware.mean()),
                             drugs_clear_of_zero=clear,
                             drugs_with_fewer_true_positives=tp_down,
                             total_tp=int(this.tp.sum()),
                             total_tp_against=int(base.tp.sum()),
                             passes_rule_57=bool(clear >= 3 and tp_down == 0
                                                 and key.delta_ap_tie_aware.mean() > 0)))
    tests = pd.concat(tests, ignore_index=True)
    tests.to_csv(OUT / "panelarch_tests.csv", index=False)
    verdicts = pd.DataFrame(verdicts)
    verdicts.to_csv(OUT / "panelarch_verdicts.csv", index=False)

    pd.set_option("display.width", 250)
    print("===== all five rungs on the panel, plus the linear bar, rule 58 =====")
    print(pooled[pooled.readout.isin([READOUT, "fit"])]
          .pivot_table(index="config", columns="drug",
                       values="average_precision").round(4).to_string())
    print("\nresistant cases caught at 0.50:")
    print(pooled[pooled.readout.isin([READOUT, "fit"])]
          .pivot_table(index="config", columns="drug", values="tp").to_string())
    print("\nthe other readout, for robustness only:")
    print(pooled[pooled.readout == "final"]
          .pivot_table(index="config", columns="drug",
                       values="average_precision").round(4).to_string())
    print("\n===== the four declared comparisons =====")
    print(tests[["comparison", "model", "against", "drug", "delta_ap_tie_aware",
                 "delta_ap_lo", "delta_ap_hi", "p", "p_holm"]].round(4).to_string(index=False))
    print("\n===== verdicts =====")
    print(verdicts.round(4).to_string(index=False))
    print("\nwrote panelarch_pooled.csv panelarch_tests.csv panelarch_verdicts.csv")


if __name__ == "__main__":
    main()
