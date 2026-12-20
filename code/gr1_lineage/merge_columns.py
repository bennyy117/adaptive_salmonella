"""Does giving the model a gene-level feature undo Roary's fragmentation? A6.

Amendment A6 in results/gr1_gcn/lineage_20261116/PLAN.md, written before this
file existed. Five feature sets, one linear model, the same folds as everything
else in stage 2:

  F0  every usable column, the published linear bar
  F1  the out-of-band columns, plus K PPMI merged features replacing the band
  F2  F0 plus the K PPMI merged features
  F3  F0 plus one union feature per named allele          <- the ceiling, not a method
  F4  F0 plus K merged features from a size-matched random grouping   <- the control

K is chosen on a second split inside the inner training genomes, never on the
held-out fold and never off the result table. That is the lesson of A2 and A4.

What touches what, stated plainly: the held-out fold takes part in nothing. The
PPMI embedding and the clustering are label-free and are fitted on the inner
training genomes, so the selection-validation rows take part in the embedding
exactly as inner validation rows do in the published model, and in no fit.

  .venv-string/bin/python code/gr1_lineage/merge_columns.py --schemes L150v R150
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.linear_model import LogisticRegression

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from folds import inner_split, inner_split_random, scheme_spec, N_FOLDS   # noqa: E402
from metrics import (average_precision, curve_metrics, at_threshold,      # noqa: E402
                     mcnemar_exact, paired_bootstrap, holm, BOOTSTRAP, BOOTSTRAP_SEED)
import colmerge                                                            # noqa: E402

DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
CACHE = OUT / "cache"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
SEED = 42
KS = [100, 250, 500, 1000, 2000]        # frozen in A6
SELECT_SEED, SELECT_SHARE = 7, 0.15     # frozen in A4, reused by A6
CONFIGS = ["F0_raw", "F1_merged_band", "F2_raw_plus_merged",
           "F3_raw_plus_oracle", "F4_raw_plus_random"]


def fit_predict(xtr, ytr, xte):
    """Exactly the settings of run_linear.py, so only the features differ."""
    if len(np.unique(ytr)) < 2:
        return np.full(len(xte), float(ytr.mean()))
    model = LogisticRegression(penalty="l2", C=1.0, solver="liblinear",
                               random_state=SEED, max_iter=1000)
    model.fit(xtr, ytr)
    return model.predict_proba(xte)[:, 1]


def embedding_for(x, itrain, band, tag):
    """PPMI embedding of the band columns over the inner training genomes.

    Cached under a hash of the exact training index and the exact band, so a
    cache hit can never be a different split wearing the same file name.
    """
    key = hashlib.sha256(np.concatenate([itrain, band]).tobytes()).hexdigest()[:16]
    path = CACHE / f"merge_ppmi_{tag}_{key}.npy"
    if path.exists():
        return np.load(path)
    t0 = time.time()
    emb = colmerge.ppmi_embedding(x[np.ix_(itrain, band)].astype(np.float64))
    CACHE.mkdir(parents=True, exist_ok=True)
    np.save(path, emb)
    print(f"    ppmi {emb.shape} in {time.time() - t0:.0f}s -> {path.name}", flush=True)
    return emb


def group_labels(embedding, k):
    model = KMeans(n_clusters=k, n_init=10, random_state=SEED)
    return model.fit_predict(embedding).astype(np.int64)


def run(args):
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=True)
    x = archive["X"].astype(np.float64)
    genomes = [str(g) for g in archive["genomes"]]
    gene_names = [str(g) for g in archive["genes"]]
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drug_order = graphs["y"], list(graphs["drugs"])
    if [str(g) for g in graphs["genomes"]] != genomes:
        raise ValueError("accessory and graph genome order differ")

    allele_frame = pd.read_csv(ROOT / "results/seqgraph_data/determ_allele.csv", index_col=0)
    if list(allele_frame.index) != genomes:
        raise ValueError("allele table and cohort order differ")
    allele = allele_frame.to_numpy().astype(bool)
    allele_names = list(allele_frame.columns)

    table = pd.read_csv(OUT / "folds.csv")
    if list(table.genome_id) != genomes:
        raise ValueError("fold table and cohort order differ")

    predictions, choices, curve, groups, records = [], [], [], [], []
    for scheme in args.schemes:
        spec = scheme_spec(scheme)
        clusters = table[spec["cluster_column"]].to_numpy()
        assignment = table[spec["fold_column"]].to_numpy()
        for fold in range(N_FOLDS):
            held = np.flatnonzero(assignment == fold)
            itrain_mask, _ = inner_split(scheme, clusters, assignment != fold, seed=SEED)
            itrain = np.flatnonzero(itrain_mask)
            sel_train_mask, sel_val_mask = inner_split_random(
                itrain_mask, seed=SELECT_SEED, share=SELECT_SHARE)
            sel_train = np.flatnonzero(sel_train_mask)
            sel_val = np.flatnonzero(sel_val_mask)
            if set(sel_val) & set(held) or set(sel_train) & set(held):
                raise AssertionError("the selection split touches the held fold")

            usable = np.flatnonzero(x[itrain].std(axis=0) > 0)
            band = np.intersect1d(colmerge.band_columns(x, itrain), usable)
            out_of_band = np.setdiff1d(usable, band)
            print(f"[{scheme} fold {fold}] held {len(held)} inner_train {len(itrain)} "
                  f"select_train {len(sel_train)} select_val {len(sel_val)} "
                  f"usable {len(usable)} band {len(band)} out_of_band {len(out_of_band)}",
                  flush=True)

            emb = embedding_for(x, itrain, band, f"{scheme}_f{fold}")
            ppmi_labels = {}
            for k in args.ks:
                t0 = time.time()
                ppmi_labels[k] = group_labels(emb, k)
                sizes = np.bincount(ppmi_labels[k], minlength=k)
                groups.append(dict(scheme=scheme, fold=fold, grouping="ppmi", k=k,
                                   n_groups=k, n_columns=len(band),
                                   n_nonempty=int((sizes > 0).sum()),
                                   max_group=int(sizes.max()),
                                   median_group=float(np.median(sizes[sizes > 0])),
                                   n_groups_over_one=int((sizes > 1).sum()),
                                   seconds=time.time() - t0))
                print(f"    kmeans k={k} max group {sizes.max()} "
                      f"groups with 2+ members {(sizes > 1).sum()} in {time.time() - t0:.0f}s",
                      flush=True)

            oracle_labels, n_oracle, oracle_keep = colmerge.oracle_groups(
                x, itrain, band, allele)
            osizes = np.bincount(oracle_labels[oracle_labels >= 0], minlength=max(n_oracle, 1))
            groups.append(dict(scheme=scheme, fold=fold, grouping="oracle", k=n_oracle,
                               n_groups=n_oracle, n_columns=len(band),
                               n_nonempty=int((osizes > 0).sum()),
                               max_group=int(osizes.max()) if n_oracle else 0,
                               median_group=float(np.median(osizes[osizes > 0])) if (osizes > 0).any() else 0.0,
                               n_groups_over_one=int((osizes > 1).sum()), seconds=0.0))
            print(f"    oracle: {n_oracle} alleles with 20+ carriers, "
                  f"{int((oracle_labels >= 0).sum())} of {len(band)} band columns assigned",
                  flush=True)
            for g in range(n_oracle):
                members = band[oracle_labels == g]
                groups.append(dict(scheme=scheme, fold=fold, grouping="oracle_detail",
                                   k=g, n_groups=n_oracle, n_columns=len(members),
                                   n_nonempty=1, max_group=len(members),
                                   median_group=0.0, n_groups_over_one=0, seconds=0.0,
                                   allele=allele_names[oracle_keep[g]]))

            oracle_block = {"itrain": colmerge.merge_union(x, band, oracle_labels, n_oracle)}
            merged_cache, random_cache = {}, {}

            def block(kind, k):
                if kind == "ppmi":
                    if k not in merged_cache:
                        merged_cache[k] = colmerge.merge_union(x, band, ppmi_labels[k], k)
                    return merged_cache[k]
                if k not in random_cache:
                    rl, _ = colmerge.random_control_labels(ppmi_labels[k], k)
                    random_cache[k] = colmerge.merge_union(x, band, rl, k)
                return random_cache[k]

            def features(config, k):
                if config == "F0_raw":
                    return x[:, usable]
                if config == "F1_merged_band":
                    if k == "none":
                        return x[:, usable]
                    return np.hstack([x[:, out_of_band], block("ppmi", k)])
                if config == "F2_raw_plus_merged":
                    if k == "none":
                        return x[:, usable]
                    return np.hstack([x[:, usable], block("ppmi", k)])
                if config == "F3_raw_plus_oracle":
                    return np.hstack([x[:, usable], oracle_block["itrain"]])
                if config == "F4_raw_plus_random":
                    if k == "none":
                        return x[:, usable]
                    return np.hstack([x[:, usable], block("random", k)])
                raise ValueError(config)

            for drug in DRUGS:
                y = y_all[:, drug_order.index(drug)].astype(int)
                chosen = {}
                for config in ["F1_merged_band", "F2_raw_plus_merged"]:
                    scored = {}
                    if len(np.unique(y[sel_val])) < 2:
                        chosen[config] = "none"
                        continue
                    for k in ["none"] + list(args.ks):
                        feat = features(config, k)
                        prob = fit_predict(feat[sel_train], y[sel_train], feat[sel_val])
                        scored[k] = float(average_precision(y[sel_val], prob))
                        curve.append(dict(scheme=scheme, fold=fold, drug=drug,
                                          config=config, k=k,
                                          select_val_ap=scored[k],
                                          n_select_val=len(sel_val),
                                          n_select_val_pos=int(y[sel_val].sum())))
                    # ties prefer no merging, then the larger k: the least intervention
                    rank = {k: i for i, k in enumerate(["none"] + sorted(args.ks, reverse=True))}
                    chosen[config] = min(scored.items(),
                                         key=lambda kv: (-kv[1], rank[kv[0]]))[0]
                    choices.append(dict(scheme=scheme, fold=fold, drug=drug, config=config,
                                        chosen_k=chosen[config],
                                        ap_at_choice=scored[chosen[config]],
                                        ap_at_none=scored["none"]))
                chosen["F4_raw_plus_random"] = chosen["F2_raw_plus_merged"]

                for config in CONFIGS:
                    k = chosen.get(config, None)
                    t0 = time.time()
                    feat = features(config, k)
                    prob = fit_predict(feat[itrain], y[itrain], feat[held])
                    predictions.append(pd.DataFrame(dict(
                        scheme=scheme, fold=fold, drug=drug, config=config,
                        chosen_k=str(k), genome_id=[genomes[i] for i in held],
                        y=y[held], probability=prob)))
                    records.append(dict(scheme=scheme, fold=fold, drug=drug, config=config,
                                        chosen_k=str(k), n_features=feat.shape[1],
                                        n_train=len(itrain), n_held=len(held),
                                        n_held_pos=int(y[held].sum()),
                                        seconds=time.time() - t0))
                print(f"    {drug} done, F1 k={chosen['F1_merged_band']} "
                      f"F2 k={chosen['F2_raw_plus_merged']}", flush=True)

    frame = pd.concat(predictions, ignore_index=True)
    frame.to_csv(OUT / "merge_predictions.csv", index=False)
    pd.DataFrame(choices).to_csv(OUT / "merge_choices.csv", index=False)
    pd.DataFrame(curve).to_csv(OUT / "merge_select_curve.csv", index=False)
    pd.DataFrame(groups).to_csv(OUT / "merge_groups.csv", index=False)
    pd.DataFrame(records).to_csv(OUT / "merge_runs.csv", index=False)

    pooled = []
    for (scheme, drug, config), part in frame.groupby(["scheme", "drug", "config"]):
        part = part.sort_values("genome_id")
        truth = part.y.to_numpy().astype(int)
        prob = part.probability.to_numpy()
        auc, ap = curve_metrics(truth, prob)
        point = at_threshold(truth, prob, .5)
        pooled.append(dict(scheme=scheme, drug=drug, config=config, n=len(truth),
                           n_pos=int(truth.sum()), auroc=auc, average_precision=ap,
                           f1=point["f1"], precision=point["precision"],
                           recall=point["recall"], tp=point["tp"], fp=point["fp"],
                           fn=point["fn"]))
    pooled = pd.DataFrame(pooled)
    pooled.to_csv(OUT / "merge_pooled.csv", index=False)

    tests = []
    for scheme in frame.scheme.unique():
        for config in CONFIGS[1:]:
            rows = []
            for drug in DRUGS:
                base = frame[(frame.scheme == scheme) & (frame.drug == drug)
                             & (frame.config == "F0_raw")].sort_values("genome_id")
                other = frame[(frame.scheme == scheme) & (frame.drug == drug)
                              & (frame.config == config)].sort_values("genome_id")
                if list(base.genome_id) != list(other.genome_id):
                    raise AssertionError("prediction rows are not paired")
                truth = base.y.to_numpy().astype(int)
                pb, po = base.probability.to_numpy(), other.probability.to_numpy()
                boot = paired_bootstrap(truth, po, pb, n=BOOTSTRAP, seed=BOOTSTRAP_SEED)
                mc = mcnemar_exact(truth, po, pb, tau=.5)
                rows.append(dict(scheme=scheme, config=config, drug=drug,
                                 delta_ap=float(average_precision(truth, po)
                                                - average_precision(truth, pb)),
                                 **boot, **mc))
            frame_rows = pd.DataFrame(rows)
            frame_rows["p_holm"] = holm(frame_rows.p.to_numpy())
            tests.append(frame_rows)
    tests = pd.concat(tests, ignore_index=True)
    tests.to_csv(OUT / "merge_tests.csv", index=False)

    pd.set_option("display.width", 240)
    print("\n===== pooled average precision =====")
    print(pooled.pivot_table(index=["scheme", "config"], columns="drug",
                             values="average_precision").round(4).to_string())
    print("\n===== delta AP against F0_raw, with the bootstrap interval =====")
    print(tests[["scheme", "config", "drug", "delta_ap", "delta_ap_lo", "delta_ap_hi",
                 "p", "p_holm"]].round(4).to_string(index=False))
    print("\nmean delta AP over the five drugs:")
    print(tests.groupby(["scheme", "config"]).delta_ap.mean().round(4).to_string())
    print("\nchosen k:")
    print(pd.DataFrame(choices).pivot_table(index=["scheme", "config", "drug"],
                                            columns="fold", values="chosen_k",
                                            aggfunc="first").to_string())
    print("\nwrote merge_predictions.csv merge_pooled.csv merge_tests.csv "
          "merge_choices.csv merge_select_curve.csv merge_groups.csv merge_runs.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--schemes", nargs="+", default=["L150v", "R150"])
    p.add_argument("--ks", nargs="+", type=int, default=KS)
    run(p.parse_args())
