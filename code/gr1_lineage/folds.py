"""Build the lineage-grouped and size-matched random folds of stage 2.

Deterministic, label-blind, and drug-independent: folds come from lineage
clusters only, so one fold table serves all five antibiotics.

Two schemes per clustering level, differing in exactly one thing, whether the
split respects lineage boundaries:

  L   outer folds are whole clusters; inner validation is whole clusters too
  R   outer folds are random with the SAME sizes; inner validation is random

Keeping the inner split consistent with the outer one matters: if R selected its
checkpoint on a lineage-disjoint inner set while its outer folds were random,
the R minus L difference would mix two causes instead of one.

  .venv-string/bin/python code/gr1_lineage/folds.py
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
LINEAGE = ROOT / "results/seqgraph_data/lineage_clusters.csv"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"

N_FOLDS = 5
LEVELS = {"L150": "cluster_K150", "L300": "cluster_K300"}
INNER_VAL_SHARE = 0.15          # frozen in PLAN.md section 3.2
SEED = 42
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def greedy_pack(sizes, n_bins):
    """Largest cluster first into the currently smallest bin. Ties: lower index."""
    order = sorted(sizes, key=lambda c: (-sizes[c], c))
    load = [0] * n_bins
    assign = {}
    for cluster in order:
        target = min(range(n_bins), key=lambda b: (load[b], b))
        assign[cluster] = target
        load[target] += sizes[cluster]
    return assign


def lineage_folds(clusters, n_folds=N_FOLDS):
    sizes = pd.Series(clusters).value_counts().to_dict()
    assign = greedy_pack(sizes, n_folds)
    return np.asarray([assign[c] for c in clusters], dtype=int)


def matched_random_folds(fold_sizes, n, seed=SEED):
    """Random folds with exactly the sizes given, so only grouping differs."""
    rng = np.random.default_rng(seed)
    order = rng.permutation(n)
    out = np.empty(n, dtype=int)
    start = 0
    for f, size in enumerate(fold_sizes):
        out[order[start:start + size]] = f
        start += size
    assert start == n, "fold sizes do not cover the cohort"
    return out


def inner_split_grouped(clusters, train_mask, seed=SEED, share=INNER_VAL_SHARE):
    """Hold out whole clusters from the training part, about `share` of genomes."""
    present = sorted({int(c) for c, keep in zip(clusters, train_mask) if keep})
    present = [int(c) for c in np.random.default_rng(seed).permutation(present)]
    sizes = {c: int(np.sum((clusters == c) & train_mask)) for c in present}
    budget = share * sum(sizes.values())
    chosen, total = set(), 0
    for cluster in present:
        if total + sizes[cluster] <= budget:
            chosen.add(cluster)
            total += sizes[cluster]
    if not chosen:                      # every remaining cluster overshoots
        chosen = {min(present, key=lambda c: sizes[c])}
    is_val = np.asarray([c in chosen for c in clusters]) & train_mask
    return train_mask & ~is_val, is_val


def inner_split_random(train_mask, seed=SEED, share=INNER_VAL_SHARE):
    """Hold out a random `share` of the training genomes, ignoring lineage."""
    pool = np.flatnonzero(train_mask)
    take = int(round(share * len(pool)))
    picked = np.random.default_rng(seed).permutation(pool)[:take]
    is_val = np.zeros(len(train_mask), dtype=bool)
    is_val[picked] = True
    return train_mask & ~is_val, is_val


def scheme_spec(scheme):
    """Decode a scheme name into the fold column, cluster column, and inner mode.

      L150   lineage outer folds, cluster disjoint inner validation
      R150   size matched random outer folds, random inner validation
      L150v  lineage outer folds, RANDOM inner validation (amendment A1)

    L150v exists because holding whole clusters out for inner validation strips
    most positives from training, since resistance is lineage concentrated. The
    held-out fold is still a set of clusters absent from all training data, so
    the evaluation is still leave lineage out; only checkpoint selection changes.
    """
    base = scheme[:-1] if scheme.endswith("v") else scheme
    level = "L" + base[1:]
    inner = "random" if (base.startswith("R") or scheme.endswith("v")) else "grouped"
    return dict(fold_column=f"fold_{base}", cluster_column=f"cluster_{level}",
                inner=inner, level=level)


def inner_split(scheme, clusters, train_mask, seed=SEED):
    """Dispatch on the scheme so the inner split matches what the scheme declares."""
    if scheme_spec(scheme)["inner"] == "grouped":
        return inner_split_grouped(clusters, train_mask, seed=seed)
    return inner_split_random(train_mask, seed=seed)


def one_hot(clusters, train_idx):
    """Columns are the clusters seen in training; an unseen cluster gives a zero row.

    Lives here rather than beside the linear models so the checks can import it
    without scikit-learn.
    """
    seen = sorted(set(np.asarray(clusters)[train_idx].tolist()))
    index = {c: j for j, c in enumerate(seen)}
    out = np.zeros((len(clusters), len(seen)), dtype=np.float64)
    for i, c in enumerate(clusters):
        j = index.get(int(c))
        if j is not None:
            out[i, j] = 1.0
    return out


def load_folds():
    """Read the fold table back, as the runners do."""
    return pd.read_csv(OUT / "folds.csv")


def build():
    OUT.mkdir(parents=True, exist_ok=True)
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    genomes = list(graphs["genomes"])
    y, drug_order = graphs["y"], list(graphs["drugs"])

    lineage = pd.read_csv(LINEAGE).set_index("genome_id").reindex(genomes)
    if lineage.isna().any().any():
        raise ValueError("lineage table does not cover every cohort genome")

    frame = pd.DataFrame({"genome_id": genomes})
    report, lines = {}, []
    for level, column in LEVELS.items():
        clusters = lineage[column].astype(int).to_numpy()
        folds = lineage_folds(clusters)
        sizes = [int((folds == f).sum()) for f in range(N_FOLDS)]
        frame[f"cluster_{level}"] = clusters
        frame[f"fold_{level}"] = folds
        frame[f"fold_R{level[1:]}"] = matched_random_folds(sizes, len(genomes))
        report[level] = dict(column=column, fold_sizes=sizes,
                             n_clusters=int(len(set(clusters))))

        lines.append(f"\n=== {level} ({column}, {len(set(clusters))} clusters) ===")
        lines.append(f"{'fold':>5} {'n':>6} " + " ".join(f"{d:>5}" for d in DRUGS)
                     + f" {'clusters':>9}")
        for f in range(N_FOLDS):
            m = folds == f
            pos = [int(y[m, drug_order.index(d)].sum()) for d in DRUGS]
            lines.append(f"{f:>5} {int(m.sum()):>6} " + " ".join(f"{p:>5}" for p in pos)
                         + f" {len(set(clusters[m])):>9}")
        for scheme in (level, f"R{level[1:]}"):
            assignment = frame[f"fold_{scheme}"].to_numpy()
            for f in range(N_FOLDS):
                _, ival = inner_split(scheme, clusters, assignment != f)
                pos = [int(y[ival, drug_order.index(d)].sum()) for d in DRUGS]
                flag = "  <-- a drug has no positive here" if min(pos) == 0 else ""
                lines.append(f"  inner val {scheme} fold {f}: n={int(ival.sum()):>4} "
                             f"clusters={len(set(clusters[ival])):>3} positives={pos}{flag}")

    frame.to_csv(OUT / "folds.csv", index=False)
    text = "\n".join(lines)
    (OUT / "fold_report.txt").write_text(text)
    (OUT / "folds_meta.json").write_text(json.dumps(report, indent=2))
    print(text)
    print(f"\nwrote {OUT/'folds.csv'} with columns {list(frame.columns)}")


if __name__ == "__main__":
    build()
