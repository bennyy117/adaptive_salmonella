"""Stage 2 summary: pooled metrics, the random minus lineage gap, paired tests.

Predictions from every fold are pooled before any metric is computed, because
the folds differ by a factor of two and a half in size and far more in positive
count, so averaging per fold would weight a 161 genome fold like a 411 one.

Runs under .venv-string.

  .venv-string/bin/python code/gr1_lineage/summarize.py --schemes L150 R150
"""
from pathlib import Path
import argparse
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from metrics import (curve_metrics, at_threshold, average_precision,       # noqa: E402
                     mcnemar_exact, paired_bootstrap, holm)
from folds import scheme_spec                                              # noqa: E402

OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def load(schemes):
    """Read every prediction file in the directory, then keep the asked schemes.

    Schemes are run in different batches and land in differently named files, so
    selecting by content rather than by filename lets a later run be compared
    against an earlier one without re running anything.
    """
    frames = []
    for path in sorted(OUT.glob("predictions_*.csv")) + sorted(OUT.glob("linear_predictions_*.csv")):
        frames.append(pd.read_csv(path))
    if not frames:
        raise SystemExit("no prediction files found")
    frame = pd.concat(frames, ignore_index=True).drop_duplicates(
        subset=["scheme", "fold", "drug", "config", "readout", "genome_id"])
    frame = frame[frame.scheme.isin(schemes)]
    missing = set(schemes) - set(frame.scheme.unique())
    if missing:
        print(f"note: no predictions found for {sorted(missing)}")
    if frame.empty:
        raise SystemExit(
            f"no predictions match {schemes}. Pass each scheme as its own argument, "
            f"for example --schemes L150v R150, not one quoted string.")
    return frame


def pooled(frame):
    rows = []
    keys = ["scheme", "drug", "config", "readout"]
    for (scheme, drug, config, readout), part in frame.groupby(keys, sort=False):
        if len(part) != part.genome_id.nunique():
            raise ValueError(f"{scheme}/{drug}/{config}/{readout}: a genome appears twice")
        y = part.y.to_numpy().astype(int)
        p = part.probability.to_numpy()
        auc, ap = curve_metrics(y, p)
        point = at_threshold(y, p, .5)
        rows.append(dict(scheme=scheme, drug=drug, config=config, readout=readout,
                         n=len(y), n_pos=int(y.sum()),
                         floor=1 - y.mean(), auroc=auc, average_precision=ap,
                         **{k: v for k, v in point.items() if k != "threshold"}))
    return pd.DataFrame(rows)


def gap_table(summary, levels):
    """Random minus lineage, the direct measure of population structure leakage.

    The random partner of a lineage scheme is the one with the same outer fold
    sizes, so L150 and L150v both pair with R150.
    """
    rows = []
    for level in levels:
        lineage = level
        random_scheme = "R" + scheme_spec(level)["level"][1:]
        a = summary[summary.scheme == random_scheme].set_index(["drug", "config", "readout"])
        b = summary[summary.scheme == lineage].set_index(["drug", "config", "readout"])
        for key in sorted(set(a.index) & set(b.index)):
            drug, config, readout = key
            rows.append(dict(level=level, drug=drug, config=config, readout=readout,
                             ap_random=a.loc[key, "average_precision"],
                             ap_lineage=b.loc[key, "average_precision"],
                             ap_gap=a.loc[key, "average_precision"] - b.loc[key, "average_precision"],
                             f1_random=a.loc[key, "f1"], f1_lineage=b.loc[key, "f1"],
                             f1_gap=a.loc[key, "f1"] - b.loc[key, "f1"],
                             recall_random=a.loc[key, "recall"], recall_lineage=b.loc[key, "recall"],
                             tp_random=a.loc[key, "tp"], tp_lineage=b.loc[key, "tp"]))
    return pd.DataFrame(rows)


def per_fold(frame, folds):
    """Which held-out lineages the models handle and which they lose entirely."""
    sizes = {}
    for level in ("L150", "L300"):
        counts = folds[f"cluster_{level}"].value_counts()
        sizes[level] = counts
    rows = []
    for (scheme, drug, config, readout, fold), part in frame.groupby(
            ["scheme", "drug", "config", "readout", "fold"], sort=False):
        y = part.y.to_numpy().astype(int)
        p = part.probability.to_numpy()
        _, ap = curve_metrics(y, p)
        point = at_threshold(y, p, .5)
        spec = scheme_spec(scheme)
        level = spec["level"]
        held_clusters = folds.loc[folds[spec["fold_column"]] == fold, spec["cluster_column"]]
        rows.append(dict(scheme=scheme, drug=drug, config=config, readout=readout,
                         fold=fold, n=len(y), n_pos=int(y.sum()),
                         n_clusters=int(held_clusters.nunique()),
                         largest_cluster=int(sizes[level].reindex(
                             held_clusters.unique()).max()),
                         average_precision=ap, f1=point["f1"], recall=point["recall"],
                         tp=point["tp"], fn=point["fn"]))
    return pd.DataFrame(rows)


def lineage_only_by_cluster_size(frame, folds, level="L150"):
    """Is the random-split lineage signal just a few tiny clusters?"""
    counts = folds[f"cluster_{level}"].value_counts()
    scheme = "R" + level[1:]
    part = frame[(frame.scheme == scheme) & (frame.config == "LINEAGE_ONLY")]
    if part.empty:
        return pd.DataFrame()
    size_of = folds.set_index("genome_id")[f"cluster_{level}"].map(counts)
    rows = []
    for floor_size in (1, 5, 20, 50):
        keep = part.genome_id.map(size_of) >= floor_size
        sub = part[keep]
        for drug, chunk in sub.groupby("drug"):
            y = chunk.y.to_numpy().astype(int)
            if y.sum() == 0:
                continue
            _, ap = curve_metrics(y, chunk.probability.to_numpy())
            rows.append(dict(level=level, min_cluster_size=floor_size, drug=drug,
                             n=len(y), n_pos=int(y.sum()), prevalence=y.mean(),
                             average_precision=ap))
    return pd.DataFrame(rows)


def paired(frame, scheme, model, model_readout, bar, bar_readout):
    rows = []
    for drug in DRUGS:
        def pick(config, readout):
            part = frame[(frame.scheme == scheme) & (frame.drug == drug)
                         & (frame.config == config) & (frame.readout == readout)]
            return part.sort_values("genome_id")
        a, b = pick(model, model_readout), pick(bar, bar_readout)
        if a.empty or b.empty:
            continue
        if not (a.genome_id.to_numpy() == b.genome_id.to_numpy()).all():
            raise ValueError("genome order differs between the two models")
        y = a.y.to_numpy().astype(int)
        pa, pb = a.probability.to_numpy(), b.probability.to_numpy()
        mc = mcnemar_exact(y, pa, pb)
        boot = paired_bootstrap(y, pa, pb)
        rows.append(dict(scheme=scheme, drug=drug, model=model, bar=bar,
                         n=len(y), n_pos=int(y.sum()),
                         model_ap=average_precision(y, pa), bar_ap=average_precision(y, pb),
                         delta_ap=average_precision(y, pa) - average_precision(y, pb),
                         **boot, **mc))
    out = pd.DataFrame(rows)
    if not out.empty:
        out["mcnemar_p_holm"] = holm(out.p.to_numpy())
    return out


def main(args):
    suffix = "_".join(args.schemes)
    frame = load(args.schemes)
    summary = pooled(frame)
    summary.to_csv(OUT / f"pooled_metrics_{suffix}.csv", index=False)

    levels = [s for s in args.schemes if s.startswith("L")]
    levels = [lv for lv in levels
              if ("R" + scheme_spec(lv)["level"][1:]) in set(frame.scheme)]
    gaps = gap_table(summary, levels)
    gaps.to_csv(OUT / f"random_minus_lineage_{suffix}.csv", index=False)

    comparisons = []
    for level in levels:
        for model, bar in (("G3_wide_attn", "LR18125_matched"),
                           ("G3_wide_attn", "G2_wide"),
                           ("LR18125_full", "LINEAGE_ONLY")):
            m_read = "best" if model.startswith("G") else "fit"
            b_read = "best" if bar.startswith("G") else "fit"
            for scheme in (level, "R" + level[1:]):
                comparisons.append(paired(frame, scheme, model, m_read, bar, b_read))
    comparison = pd.concat([c for c in comparisons if not c.empty], ignore_index=True)
    comparison.to_csv(OUT / f"paired_tests_{suffix}.csv", index=False)

    pd.set_option("display.width", 200)
    show = ["scheme", "drug", "config", "readout", "n_pos", "average_precision",
            "f1", "recall", "tp", "vme", "accuracy", "floor"]
    print("\n===== pooled metrics, readout best or fit =====")
    main_rows = summary[summary.readout.isin(["best", "fit"])]
    print(main_rows[show].sort_values(["config", "drug", "scheme"]).to_string(index=False))

    print("\n===== random minus lineage, AP =====")
    piv = gaps[gaps.readout.isin(["best", "fit"])].pivot_table(
        index=["level", "config"], columns="drug", values="ap_gap")
    print(piv.round(4).to_string())
    print("\nmean AP gap by model:")
    print(gaps[gaps.readout.isin(["best", "fit"])].groupby(["level", "config"])
          [["ap_random", "ap_lineage", "ap_gap"]].mean().round(4).to_string())

    print("\n===== paired tests =====")
    cols = ["scheme", "drug", "model", "bar", "delta_ap", "delta_ap_lo", "delta_ap_hi",
            "model_only_correct", "bar_only_correct", "p", "mcnemar_p_holm"]
    print(comparison[cols].round(4).to_string(index=False))
    folds = pd.read_csv(OUT / "folds.csv")
    byfold = per_fold(frame, folds)
    byfold.to_csv(OUT / f"per_fold_{suffix}.csv", index=False)
    print("\n===== per held-out fold, scheme L, readout best or fit =====")
    sub = byfold[byfold.scheme.str.startswith("L") & byfold.readout.isin(["best", "fit"])]
    print(sub.pivot_table(index=["scheme", "fold", "n", "n_pos"], columns="config",
                          values="average_precision").round(3).to_string())

    sizes = lineage_only_by_cluster_size(frame, folds)
    if not sizes.empty:
        sizes.to_csv(OUT / f"lineage_only_by_cluster_size_{suffix}.csv", index=False)
        print("\n===== LINEAGE_ONLY under random folds, by minimum cluster size =====")
        print(sizes.pivot_table(index="min_cluster_size", columns="drug",
                                values="average_precision").round(4).to_string())
        print("(rows restrict to genomes whose cluster has at least that many members)")

    print(f"\nwrote pooled_metrics_{suffix}.csv, random_minus_lineage_{suffix}.csv, "
          f"paired_tests_{suffix}.csv, per_fold_{suffix}.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--schemes", nargs="+", default=["L150", "R150"])
    main(p.parse_args())
