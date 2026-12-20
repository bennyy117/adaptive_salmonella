"""Frozen linear probes of the existing GR1 inputs; original train samples only."""
from pathlib import Path
import argparse
import hashlib
import json
import platform
import time
import warnings

import numpy as np
import pandas as pd
import scipy
from scipy import sparse
import sklearn
from sklearn.exceptions import ConvergenceWarning
from sklearn.feature_selection import VarianceThreshold
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, balanced_accuracy_score,
                             confusion_matrix, f1_score, log_loss,
                             precision_score, recall_score, roc_auc_score)
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/input_probe_20261107"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
REPRESENTATIONS = ["graph_summary_7", "mapped_protein_presence",
                   "unmapped_gene_presence", "all_gene_presence"]
CONTROL_REPRESENTATIONS = ["mapped_protein_presence", "all_gene_presence"]


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def protein_presence(matrix, genes, mapping):
    """Return label-blind OR membership, in the same STRING ID order as GR1."""
    genes = np.asarray(genes).astype(str)
    if len(set(genes)) != len(genes):
        raise ValueError("Duplicate source gene columns")
    accepted = mapping.loc[mapping.status == "accepted"].copy()
    if not accepted.feature.isin(genes).all() or accepted.string_id.isna().any():
        raise ValueError("Accepted mapping does not align with source genes")
    nodes = np.asarray(sorted(accepted.string_id.unique()))
    lookup = {gene: i for i, gene in enumerate(genes)}
    presence = np.column_stack([
        np.asarray(matrix[:, [lookup[g] for g in accepted.loc[
            accepted.string_id == node, "feature"]]]).max(axis=1)
        for node in nodes
    ]).astype(bool)
    mapped_mask = np.isin(genes, accepted.feature.unique())
    return presence, nodes, mapped_mask


def graph_summary(features, node_ptr):
    features = np.asarray(features)
    node_ptr = np.asarray(node_ptr)
    if features.ndim != 2 or features.shape[1] != 3:
        raise ValueError("Expected exactly three raw node features")
    if node_ptr[0] != 0 or node_ptr[-1] != len(features) or np.any(np.diff(node_ptr) <= 0):
        raise ValueError("Invalid or empty graph bounds")
    rows = []
    for start, end in zip(node_ptr[:-1], node_ptr[1:]):
        block = features[start:end].astype(np.float64)
        rows.append(np.r_[len(block), block.mean(axis=0), block.std(axis=0)])
    return np.asarray(rows)


def grouped_folds(train_indices, labels, groups):
    train_indices = np.asarray(train_indices, dtype=int)
    if len(np.unique(train_indices)) != len(train_indices):
        raise ValueError("Repeated original train index")
    local_y = np.asarray(labels)[train_indices]
    local_groups = np.asarray(groups)[train_indices]
    splitter = StratifiedGroupKFold(n_splits=3, shuffle=True, random_state=42)
    result, counts = [], np.zeros(len(train_indices), dtype=int)
    for fit_local, eval_local in splitter.split(np.zeros(len(local_y)), local_y, local_groups):
        fit, evaluate = train_indices[fit_local], train_indices[eval_local]
        if set(groups[fit]) & set(groups[evaluate]):
            raise ValueError("Graph group crossed folds")
        if len(np.unique(local_y[fit_local])) != 2 or len(np.unique(local_y[eval_local])) != 2:
            raise ValueError("Single-class observed fold; frozen plan cannot run as specified")
        counts[eval_local] += 1
        result.append((fit, evaluate))
    if not np.all(counts == 1):
        raise ValueError("Not exactly one OOF prediction per train sample")
    return result


def make_probe(representation):
    steps = [VarianceThreshold(threshold=0.0)]
    if representation == "graph_summary_7":
        steps.append(StandardScaler())
    steps.append(LogisticRegression(C=1.0, l1_ratio=0.0, solver="liblinear",
                                   class_weight="balanced", max_iter=2000,
                                   tol=1e-4, random_state=42))
    return make_pipeline(*steps)


def metrics(y, probability):
    y = np.asarray(y, dtype=int)
    probability = np.asarray(probability, dtype=float)
    pred = probability >= .5
    tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
    return dict(n=len(y), n_positive=int(y.sum()), prevalence=float(y.mean()),
                average_precision=float(average_precision_score(y, probability)),
                auroc=float(roc_auc_score(y, probability)),
                f1=float(f1_score(y, pred, zero_division=0)),
                recall=float(recall_score(y, pred, zero_division=0)),
                precision=float(precision_score(y, pred, zero_division=0)),
                balanced_accuracy=float(balanced_accuracy_score(y, pred)),
                bce=float(log_loss(y, probability, labels=[0, 1])),
                tn=int(tn), fp=int(fp), fn=int(fn), tp=int(tp), threshold=.5)


def protected_sources():
    paths = list(DATA.glob("*.npz")) + list(DATA.glob("*.csv")) + [DATA / "splits.json"]
    base = ROOT / "results/gr1_gcn"
    paths += list(base.glob("classification_*")) + list((base / "models").glob("*.pt"))
    paths += [base / "graph_audit.csv", base / "manifest.json"]
    paths += [Path(__file__), OUT / "PLAN.md"]
    return {str(p.relative_to(ROOT)): sha256(p) for p in sorted(set(paths)) if p.is_file()}


def mapping_inventory(matrix, genes, mapping):
    if len(mapping) != len(genes) or mapping.feature.duplicated().any():
        raise ValueError("Mapping audit should have one row per original gene")
    frame = pd.DataFrame({"feature": np.asarray(genes).astype(str),
                          "n_present_genomes": np.asarray(matrix).sum(axis=0)})
    frame = frame.merge(mapping[["feature", "status", "n_query_sequences", "string_id"]],
                        on="feature", validate="one_to_one", how="left")
    if frame.status.isna().any():
        raise ValueError("Missing mapping decision")
    frame["name_kind"] = np.where(frame.feature.str.match(r"^group_"), "roary_group", "other_name")
    counts = frame.groupby(["name_kind", "status"], observed=True).size().rename("n_genes").reset_index()
    return frame, counts


def load_inputs():
    with np.load(DATA / "accessory_original.npz", allow_pickle=False) as a:
        matrix, genes, ids = a["X"], a["genes"].astype(str), a["genomes"].astype(str)
    if not np.isin(matrix, [0, 1]).all():
        raise ValueError("Source accessory features are not binary")
    mapping = pd.read_csv(DATA / "gene_protein_mapping.csv")
    presence, nodes, mapped_mask = protein_presence(matrix, genes, mapping)
    audit = pd.read_csv(ROOT / "results/gr1_gcn/graph_audit.csv").set_index("genome_id").reindex(ids)
    signatures = np.array([hashlib.sha256(row.tobytes()).hexdigest() for row in presence])
    if not np.array_equal(signatures, audit.graph_sha256.to_numpy()):
        raise ValueError("Reconstructed protein membership does not match original graph signatures")
    if not np.array_equal(presence.sum(axis=1), audit.n_nodes.to_numpy()):
        raise ValueError("Protein counts differ from archived graphs")
    with np.load(DATA / "graphs.npz", allow_pickle=False) as g:
        if not np.array_equal(ids, g["genomes"].astype(str)):
            raise ValueError("Graph and accessory accessions are not aligned")
        summary = graph_summary(g["x"], g["node_ptr"])
    labels = pd.DataFrame(index=ids)
    for drug in DRUGS:
        source = pd.read_csv(DATA / f"{drug}_label.csv", index_col=0)
        labels[drug] = source.iloc[:, 0].reindex(ids)
    if labels.isna().any().any() or not np.isin(labels.to_numpy(), [0, 1]).all():
        raise ValueError("Original labels are missing or nonbinary")
    label_copy = pd.read_csv(ROOT / "results/gr1_gcn/labels.csv", index_col=0).reindex(ids)[DRUGS]
    if not np.array_equal(labels.to_numpy(), label_copy.to_numpy()):
        raise ValueError("Original label files disagree with archived labels")
    full = sparse.csr_matrix(matrix, dtype=np.float64)
    blocks = {"graph_summary_7": summary,
              "mapped_protein_presence": sparse.csr_matrix(presence, dtype=np.float64),
              "unmapped_gene_presence": full[:, ~mapped_mask],
              "all_gene_presence": full}
    inventory, counts = mapping_inventory(matrix, genes, mapping)
    splits = json.loads((DATA / "splits.json").read_text())
    return blocks, labels, ids, signatures, splits, inventory, counts, nodes


def run():
    if not (OUT / "PLAN.md").exists():
        raise ValueError("Frozen plan is required before execution")
    if (OUT / "config.json").exists():
        raise FileExistsError("Run already started; preserve results and use a separately planned directory")
    started = time.time()
    before = protected_sources()
    blocks, labels, ids, groups, splits, inventory, counts, nodes = load_inputs()
    inventory.to_csv(OUT / "mapping_inventory.csv", index=False)
    counts.to_csv(OUT / "mapping_status_by_name.csv", index=False)
    pd.DataFrame({"string_id": nodes}).to_csv(OUT / "protein_columns.csv", index=False)
    config = dict(created_local_date="2026-11-07", scope="Exploratory OOF on original train only",
                  seed=42, n_splits=3, threshold=.5,
                  model=dict(type="LogisticRegression", penalty="L2", C=1, solver="liblinear",
                             class_weight="balanced", max_iter=2000, tol=1e-4),
                  representations={k: int(v.shape[1]) for k, v in blocks.items()},
                  negative_control_seed_base=20261107, original_validation_used=False,
                  original_test_used=False, threads=1, python=platform.python_version(),
                  versions={"numpy": np.__version__, "pandas": pd.__version__,
                            "scipy": scipy.__version__, "sklearn": sklearn.__version__},
                  source_sha256=before)
    (OUT / "config.json").write_text(json.dumps(config, indent=2))
    fold_rows, predictions, fit_rows, aggregate, warnings_rows = [], [], [], [], []
    with threadpool_limits(limits=1):
        for drug_index, drug in enumerate(DRUGS):
            source_y = labels[drug].to_numpy(dtype=int)
            original_train = np.asarray(splits[drug]["train"], dtype=int)
            held_out = set(splits[drug]["val"]) | set(splits[drug]["test"])
            if len(original_train) != 816 or set(original_train) & held_out:
                raise ValueError("Original partition bounds changed")
            folds = grouped_folds(original_train, source_y, groups)
            permuted_y = np.full(len(source_y), -1, dtype=int)
            permuted_y[original_train] = np.random.default_rng(20261107 + drug_index).permutation(
                source_y[original_train])
            for fold, (fit, evaluate) in enumerate(folds):
                if (set(fit) | set(evaluate)) & held_out:
                    raise ValueError("Original validation/test entered probe")
                for role, indices in [("fit", fit), ("evaluate", evaluate)]:
                    fold_rows.extend(dict(drug=drug, fold=fold, role=role, original_index=int(i),
                                          genome_id=ids[i], graph_signature=groups[i],
                                          y=int(source_y[i])) for i in indices)
            jobs = [("observed", k) for k in REPRESENTATIONS + ["constant_prior"]]
            jobs += [("permuted", k) for k in CONTROL_REPRESENTATIONS]
            for label_scheme, representation in jobs:
                outcome = source_y if label_scheme == "observed" else permuted_y
                oof = np.full(len(source_y), np.nan)
                for fold, (fit, evaluate) in enumerate(folds):
                    started_fit = time.time()
                    if representation == "constant_prior":
                        probability = np.full(len(evaluate), outcome[fit].mean())
                        kept, n_iter = 0, 0
                    else:
                        model = make_probe(representation)
                        with warnings.catch_warnings(record=True) as caught:
                            warnings.simplefilter("always")
                            model.fit(blocks[representation][fit], outcome[fit])
                        for warning in caught:
                            warnings_rows.append(dict(drug=drug, representation=representation,
                                                      label_scheme=label_scheme, fold=fold,
                                                      category=warning.category.__name__, message=str(warning.message)))
                            if issubclass(warning.category, ConvergenceWarning):
                                raise RuntimeError("Frozen LR did not converge; no adaptive tuning permitted")
                        probability = model.predict_proba(blocks[representation][evaluate])[:, 1]
                        kept = int(model.named_steps["variancethreshold"].get_support().sum())
                        n_iter = int(model.named_steps["logisticregression"].n_iter_.max())
                    if np.isfinite(oof[evaluate]).any():
                        raise ValueError("Repeated evaluation prediction")
                    oof[evaluate] = probability
                    fold_metric = metrics(outcome[evaluate], probability)
                    fit_rows.append(dict(drug=drug, representation=representation,
                                         label_scheme=label_scheme, fold=fold, n_fit=len(fit),
                                         n_feature_kept=kept, n_iter=n_iter,
                                         elapsed_seconds=time.time()-started_fit, **fold_metric))
                    predictions.extend(dict(drug=drug, representation=representation,
                                            label_scheme=label_scheme, fold=fold,
                                            original_index=int(i), genome_id=ids[i],
                                            graph_signature=groups[i], y=int(outcome[i]),
                                            probability=float(prob))
                                       for i, prob in zip(evaluate, probability))
                if not np.isfinite(oof[original_train]).all() or np.isfinite(oof[list(held_out)]).any():
                    raise ValueError("OOF coverage/holdout isolation failed")
                result = dict(drug=drug, representation=representation,
                              label_scheme=label_scheme, **metrics(outcome[original_train], oof[original_train]))
                aggregate.append(result)
                pd.DataFrame(aggregate).to_csv(OUT / "metrics.csv", index=False)
                print(json.dumps(result), flush=True)
    pd.DataFrame(fold_rows).to_csv(OUT / "fold_assignments.csv", index=False)
    pd.DataFrame(predictions).to_csv(OUT / "oof_predictions.csv.gz", index=False, compression="gzip")
    pd.DataFrame(fit_rows).to_csv(OUT / "fold_metrics.csv", index=False)
    pd.DataFrame(warnings_rows, columns=["drug", "representation", "label_scheme", "fold",
                                       "category", "message"]).to_csv(OUT / "warnings.csv", index=False)
    after = protected_sources()
    if before != after:
        raise ValueError("Protected source files changed during execution")
    result = dict(status="complete", elapsed_seconds=time.time()-started,
                  n_predictions=len(predictions), n_model_evaluations=len(fit_rows),
                  warnings=len(warnings_rows), original_validation_used=False,
                  original_test_used=False, source_files_unchanged=True,
                  output_sha256={p.name: sha256(p) for p in OUT.iterdir()
                                 if p.is_file() and p.suffix in ["csv", ".csv", ".gz", ".json"]})
    (OUT / "run_validation.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    run()
