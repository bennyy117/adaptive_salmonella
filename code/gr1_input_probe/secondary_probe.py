"""Post-hoc input partitions, frozen in SECONDARY_PLAN before these fits."""
from pathlib import Path
import hashlib
import json
import re
import time
import warnings

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.exceptions import ConvergenceWarning
from threadpoolctl import threadpool_limits

from probe import ROOT, DATA, OUT, DRUGS, sha256, make_probe, metrics


def partition_masks(genes, inventory):
    status = inventory.set_index("feature").status.reindex(np.asarray(genes).astype(str))
    if status.isna().any():
        raise ValueError("Missing original gene status")
    no_query = status.to_numpy() == "no_query_sequence"
    queried_unmapped = np.isin(status, ["no_confident_hit", "ambiguous_homology"])
    accepted = status.to_numpy() == "accepted"
    if np.any(no_query & queried_unmapped) or not np.all(no_query | queried_unmapped | accepted):
        raise ValueError("Mapping partitions are not exhaustive and disjoint")
    return {"no_query_gene_presence": no_query,
            "queried_unmapped_gene_presence": queried_unmapped}


def representative_audit(matrix, genes, ids, inventory):
    query_path = ROOT / "results/string_pilot/query_provenance.csv"
    q = pd.read_csv(query_path)
    selected_accessions = set(q.accession)
    accessions = np.array([re.search(r"GCA_\d+\.\d+", i).group() for i in ids])
    selected = np.flatnonzero(np.isin(accessions, list(selected_accessions)))
    if len(selected) != len(selected_accessions):
        raise ValueError("Representative source accessions do not align")
    present = np.asarray(matrix[selected]).any(axis=0)
    status = inventory.set_index("feature").status.reindex(genes).to_numpy()
    no_query = status == "no_query_sequence"
    return dict(n_source_representatives=len(selected),
                n_genes_present_in_representatives=int(present.sum()),
                n_no_query_present_in_representatives=int((present & no_query).sum()),
                n_no_query_absent_in_representatives=int((~present & no_query).sum()),
                accessions=sorted(selected_accessions),
                provenance_sha256=sha256(query_path),
                limitation="Presence is not a validated Roary cluster to CDS sequence mapping")


def run():
    dest = OUT / "secondary"
    plan = OUT / "SECONDARY_PLAN.md"
    if not plan.exists() or dest.exists():
        raise ValueError("Secondary plan required and output must be new")
    dest.mkdir()
    primary_config = json.loads((OUT / "config.json").read_text())
    for path, expected in primary_config["source_sha256"].items():
        if sha256(ROOT / path) != expected:
            raise ValueError("Primary source changed: " + path)
    with np.load(DATA / "accessory_original.npz", allow_pickle=False) as a:
        matrix, genes, ids = a["X"], a["genes"].astype(str), a["genomes"].astype(str)
    inventory = pd.read_csv(OUT / "mapping_inventory.csv")
    masks = partition_masks(genes, inventory)
    blocks = {name: sparse.csr_matrix(matrix[:, mask], dtype=np.float64)
              for name, mask in masks.items()}
    folds = pd.read_csv(OUT / "fold_assignments.csv")
    splits = json.loads((DATA / "splits.json").read_text())
    audit = representative_audit(matrix, genes, ids, inventory)
    (dest / "representative_audit.json").write_text(json.dumps(audit, indent=2))
    config = dict(scope="Post-hoc partition followup after primary results",
                  plan_sha256=sha256(plan), script_sha256=sha256(__file__),
                  primary_config_sha256=sha256(OUT / "config.json"),
                  primary_folds_sha256=sha256(OUT / "fold_assignments.csv"),
                  representations={name: int(mask.sum()) for name, mask in masks.items()},
                  inherited_model=primary_config["model"], threshold=.5,
                  original_validation_used=False, original_test_used=False)
    (dest / "config.json").write_text(json.dumps(config, indent=2))
    predictions, scores, by_fold, warning_records = [], [], [], []
    started = time.time()
    with threadpool_limits(limits=1):
        for drug_index, drug in enumerate(DRUGS):
            label_frame = pd.read_csv(DATA / f"{drug}_label.csv", index_col=0).reindex(ids)
            y = label_frame.iloc[:, 0].to_numpy(dtype=int)
            original_train = np.asarray(splits[drug]["train"], dtype=int)
            heldout = set(splits[drug]["val"]) | set(splits[drug]["test"])
            permuted = np.full(len(y), -1, dtype=int)
            permuted[original_train] = np.random.default_rng(20261107+drug_index).permutation(y[original_train])
            for label_scheme, target in [("observed", y), ("permuted", permuted)]:
                for name, block in blocks.items():
                    oof = np.full(len(y), np.nan)
                    for fold in range(3):
                        assignment = folds[(folds.drug == drug) & (folds.fold == fold)]
                        fit = assignment.loc[assignment.role == "fit", "original_index"].to_numpy(dtype=int)
                        evaluate = assignment.loc[assignment.role == "evaluate", "original_index"].to_numpy(dtype=int)
                        if (set(fit) | set(evaluate)) & heldout:
                            raise ValueError("Original holdout entered secondary probe")
                        model = make_probe(name)
                        with warnings.catch_warnings(record=True) as caught:
                            warnings.simplefilter("always")
                            model.fit(block[fit], target[fit])
                        for warning in caught:
                            warning_records.append(dict(drug=drug, representation=name, fold=fold,
                                                        label_scheme=label_scheme,
                                                        category=warning.category.__name__, message=str(warning.message)))
                            if issubclass(warning.category, ConvergenceWarning):
                                raise RuntimeError("Frozen secondary probe did not converge")
                        probability = model.predict_proba(block[evaluate])[:, 1]
                        if np.isfinite(oof[evaluate]).any():
                            raise ValueError("Repeated secondary OOF sample")
                        oof[evaluate] = probability
                        by_fold.append(dict(drug=drug, representation=name, label_scheme=label_scheme,
                                            fold=fold, n_fit=len(fit),
                                            n_feature_kept=int(model.named_steps['variancethreshold'].get_support().sum()),
                                            **metrics(target[evaluate], probability)))
                        predictions.extend(dict(drug=drug, representation=name, label_scheme=label_scheme,
                                                fold=fold, original_index=int(i), genome_id=ids[i],
                                                y=int(target[i]), probability=float(p))
                                           for i, p in zip(evaluate, probability))
                    if not np.isfinite(oof[original_train]).all() or np.isfinite(oof[list(heldout)]).any():
                        raise ValueError("Secondary OOF coverage failed")
                    result = dict(drug=drug, representation=name, label_scheme=label_scheme,
                                  **metrics(target[original_train], oof[original_train]))
                    scores.append(result)
                    pd.DataFrame(scores).to_csv(dest / "metrics.csv", index=False)
                    print(json.dumps(result), flush=True)
    pd.DataFrame(predictions).to_csv(dest / "oof_predictions.csv.gz", index=False, compression="gzip")
    pd.DataFrame(by_fold).to_csv(dest / "fold_metrics.csv", index=False)
    pd.DataFrame(warning_records, columns=["drug", "representation", "fold", "label_scheme", "category", "message"]).to_csv(dest / "warnings.csv", index=False)
    for path, expected in primary_config["source_sha256"].items():
        if sha256(ROOT / path) != expected:
            raise ValueError("Protected input changed during secondary followup")
    result = dict(status="complete", n_predictions=len(predictions), n_model_evaluations=len(by_fold),
                  elapsed_seconds=time.time()-started, warnings=len(warning_records),
                  original_validation_used=False, original_test_used=False,
                  output_sha256={p.name: sha256(p) for p in dest.iterdir() if p.is_file()})
    (dest / "run_validation.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    run()
