"""Read-only source/fold checks and independent replay of saved OOF metrics."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from probe import ROOT, DATA, OUT, DRUGS, sha256


def verify():
    config = json.loads((OUT / "config.json").read_text())
    splits = json.loads((DATA / "splits.json").read_text())
    with np.load(DATA / "accessory_original.npz", allow_pickle=False) as a:
        ids = a["genomes"].astype(str)
    original_graphs = pd.read_csv(ROOT / "results/gr1_gcn/graph_audit.csv").set_index("genome_id")
    assignments = pd.read_csv(OUT / "fold_assignments.csv")
    for drug in DRUGS:
        train = set(splits[drug]["train"])
        seen = []
        for fold in range(3):
            frame = assignments[(assignments.drug == drug) & (assignments.fold == fold)]
            fit, evaluate = [frame[frame.role == role] for role in ["fit", "evaluate"]]
            fit_ids, eval_ids = set(fit.original_index), set(evaluate.original_index)
            assert fit_ids.isdisjoint(eval_ids)
            assert fit_ids | eval_ids == train
            assert set(fit.graph_signature).isdisjoint(evaluate.graph_signature)
            assert evaluate.y.nunique() == fit.y.nunique() == 2
            seen.extend(evaluate.original_index)
        assert sorted(seen) == sorted(train)
    total_predictions, total_cases = 0, 0
    for directory in [OUT, OUT / "secondary"]:
        validation = json.loads((directory / "run_validation.json").read_text())
        for name, expected in validation["output_sha256"].items():
            assert sha256(directory / name) == expected, name
        predictions = pd.read_csv(directory / "oof_predictions.csv.gz")
        summary = pd.read_csv(directory / "metrics.csv")
        assert predictions.probability.between(0, 1).all()
        for (drug, representation, scheme), pred in predictions.groupby(
                ["drug", "representation", "label_scheme"], observed=True):
            original_train = np.asarray(splits[drug]["train"], dtype=int)
            assert len(pred) == 816 and pred.original_index.nunique() == 816
            assert set(pred.original_index) == set(original_train)
            assert np.array_equal(ids[pred.original_index.to_numpy()], pred.genome_id.to_numpy())
            labels = pd.read_csv(DATA / f"{drug}_label.csv", index_col=0).reindex(ids).iloc[:, 0].to_numpy(dtype=int)
            expected_y = labels.copy()
            if scheme == "permuted":
                expected_y[original_train] = np.random.default_rng(20261107+DRUGS.index(drug)).permutation(
                    labels[original_train])
            np.testing.assert_array_equal(pred.y, expected_y[pred.original_index])
            for fold, part in pred.groupby("fold"):
                expected = assignments[(assignments.drug == drug) & (assignments.fold == fold)
                                       & (assignments.role == "evaluate")]
                assert set(part.original_index) == set(expected.original_index)
                signatures = original_graphs.loc[part.genome_id, "graph_sha256"].to_numpy()
                assert set(signatures) == set(expected.graph_signature)
            row = summary[(summary.drug == drug) & (summary.representation == representation)
                          & (summary.label_scheme == scheme)]
            assert len(row) == 1
            row = row.iloc[0]
            y, p = pred.y.to_numpy(), pred.probability.to_numpy()
            called = p >= .5
            tp = int(((y == 1) & called).sum()); fp = int(((y == 0) & called).sum())
            fn = int(((y == 1) & ~called).sum()); tn = int(((y == 0) & ~called).sum())
            expected = dict(tp=tp, fp=fp, fn=fn, tn=tn,
                            f1=2*tp/max(2*tp+fp+fn, 1), recall=tp/max(tp+fn, 1),
                            precision=tp/max(tp+fp, 1), n=len(y), n_positive=int(y.sum()),
                            average_precision=average_precision_score(y, p), auroc=roc_auc_score(y, p))
            for metric, value in expected.items():
                assert abs(float(row[metric])-value) < 1e-12, (drug, representation, scheme, metric)
            total_cases += 1
        total_predictions += len(predictions)
    for path, expected in config["source_sha256"].items():
        assert sha256(ROOT / path) == expected, path
    secondary = json.loads((OUT / "secondary/config.json").read_text())
    assert secondary["plan_sha256"] == sha256(OUT / "SECONDARY_PLAN.md")
    assert secondary["script_sha256"] == sha256(Path(__file__).with_name("secondary_probe.py"))
    assert secondary["primary_folds_sha256"] == sha256(OUT / "fold_assignments.csv")
    assert sum(secondary["representations"].values()) == config["representations"]["unmapped_gene_presence"]
    assert total_predictions == 44880 and total_cases == 55
    result = dict(status="passed", metric_cases_recomputed=total_cases,
                  oof_prediction_instances=total_predictions, observed_drug_train_samples=816,
                  group_overlap_across_folds=0, original_holdout_evaluations=0,
                  protected_source_files_unchanged=True, verifier_sha256=sha256(__file__))
    (OUT / "independent_verification.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    verify()
