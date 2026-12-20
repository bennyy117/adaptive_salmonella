"""Frozen train-only readouts of all phenotype-blind AMR families."""
from pathlib import Path
import json
import sys
import warnings
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.exceptions import ConvergenceWarning
from threadpoolctl import threadpool_limits

from annotate import ROOT, DATA, OUT as CATALOG, RAW, sha256
sys.path.insert(0, str(ROOT / 'code/gr1_input_probe'))
from probe import protein_presence, make_probe, metrics, DRUGS

DEST = CATALOG
PRIMARY = ROOT / 'results/gr1_gcn/input_probe_20261107'



def block_permutations(n_fit, n_evaluate, drug_index, fold):
    rng = np.random.default_rng(20261107+drug_index*10+fold)
    return rng.permutation(n_fit), rng.permutation(n_evaluate)


def run():
    if not (DEST / 'PLAN.md').exists() or (DEST / 'config.json').exists():
        raise ValueError('Frozen plan required and existing runs must be retained')
    primary_run = json.loads((PRIMARY / 'run_validation.json').read_text())
    for name in ['config.json', 'fold_assignments.csv', 'oof_predictions.csv.gz', 'metrics.csv']:
        if sha256(PRIMARY / name) != primary_run['output_sha256'][name]:
            raise ValueError('Prior baseline changed: '+name)
    with np.load(DATA / 'accessory_original.npz', allow_pickle=False) as a:
        matrix, genes, ids = a['X'], a['genes'].astype(str), a['genomes'].astype(str)
    mapping = pd.read_csv(DATA / 'gene_protein_mapping.csv')
    old, _, _ = protein_presence(matrix, genes, mapping)
    old = sparse.csr_matrix(old, dtype=np.float64)
    validation = json.loads((CATALOG / 'annotation_validation.json').read_text())
    for name, expected in validation['output_sha256'].items():
        if sha256(CATALOG / name) != expected:
            raise ValueError('Catalog annotation changed: '+name)
    if sha256(RAW / 'family_presence.npz') != validation['family_matrix_sha256']:
        raise ValueError('Family matrix changed')
    with np.load(RAW / 'family_presence.npz', allow_pickle=False) as a:
        if not np.array_equal(a['genomes'], ids):
            raise ValueError('Family matrix genome order differs')
        mask = a['types'] == 'AMR'
        new = a['X'][:, mask].astype(float)
        family_keys = a['family_keys'][mask].tolist()
    if not family_keys:
        raise ValueError('No AMR family available for planned readout')
    assignments = pd.read_csv(PRIMARY / 'fold_assignments.csv')
    splits = json.loads((DATA / 'splits.json').read_text())
    baseline_all = pd.read_csv(PRIMARY / 'oof_predictions.csv.gz')
    baseline = baseline_all[(baseline_all.representation == 'mapped_protein_presence')
                            & (baseline_all.label_scheme == 'observed')].copy()
    baseline['representation'] = 'mapped_protein_presence_baseline'
    config = dict(plan_sha256=sha256(DEST / 'PLAN.md'), script_sha256=sha256(__file__),
                  family_keys=family_keys, annotation_sha256=sha256(CATALOG / 'feature_annotations.csv'),
                  family_matrix_sha256=sha256(RAW / 'family_presence.npz'),
                  helper_sha256=sha256(ROOT / 'code/gr1_input_probe/probe.py'),
                  baseline_prediction_sha256=sha256(PRIMARY / 'oof_predictions.csv.gz'),
                  fold_assignment_sha256=sha256(PRIMARY / 'fold_assignments.csv'),
                  phenotype_used_for_annotation=False, probe_training_labels_used=True,
                  original_validation_used=False, original_test_used=False,
                  settings=json.loads((PRIMARY / 'config.json').read_text())['model'],
                  threshold=.5, permutation_seed_base=20261107)
    (DEST / 'config.json').write_text(json.dumps(config, indent=2))
    pd.DataFrame(dict(family_key=family_keys, n_present_source_cohort=new.sum(axis=0).astype(int))).to_csv(DEST / 'feature_inventory.csv', index=False)
    records, by_fold, permutations, scores = [], [], [], []
    variants = ['amr_family_only', 'mapped_plus_amr_families', 'mapped_plus_shuffled_amr_families']
    with threadpool_limits(limits=1):
        for drug_index, drug in enumerate(DRUGS):
            labels = pd.read_csv(DATA / f'{drug}_label.csv', index_col=0).reindex(ids).iloc[:, 0].to_numpy(dtype=int)
            train = np.asarray(splits[drug]['train'], dtype=int)
            heldout = set(splits[drug]['val']) | set(splits[drug]['test'])
            cached = baseline[baseline.drug == drug]
            if set(cached.original_index) != set(train):
                raise ValueError('Cached baseline does not cover exactly original train')
            scores.append(dict(drug=drug, representation='mapped_protein_presence_baseline',
                               **metrics(cached.y, cached.probability)))
            for variant in variants:
                oof = np.full(len(ids), np.nan)
                for fold in range(3):
                    frame = assignments[(assignments.drug == drug) & (assignments.fold == fold)]
                    fit = frame.loc[frame.role == 'fit', 'original_index'].to_numpy(dtype=int)
                    evaluate = frame.loc[frame.role == 'evaluate', 'original_index'].to_numpy(dtype=int)
                    if (set(fit) | set(evaluate)) != set(train) or (set(fit) | set(evaluate)) & heldout or set(fit) & set(evaluate) or set(frame.loc[frame.role == 'fit', 'graph_signature']) & set(frame.loc[frame.role == 'evaluate', 'graph_signature']):
                        raise ValueError('Original holdout entered AMR family readout')
                    add_fit, add_eval = new[fit], new[evaluate]
                    if variant == 'mapped_plus_shuffled_amr_families':
                        pfit, peval = block_permutations(len(fit), len(evaluate), drug_index, fold)
                        add_fit, add_eval = add_fit[pfit], add_eval[peval]
                        for role, rows, order in [('fit', fit, pfit), ('evaluate', evaluate, peval)]:
                            permutations.extend(dict(drug=drug, fold=fold, role=role, original_index=int(i),
                                                     feature_source_index=int(j)) for i, j in zip(rows, rows[order]))
                    if variant == 'amr_family_only':
                        xfit, xeval = add_fit, add_eval
                    else:
                        xfit = sparse.hstack([old[fit], sparse.csr_matrix(add_fit)], format='csr')
                        xeval = sparse.hstack([old[evaluate], sparse.csr_matrix(add_eval)], format='csr')
                    # Check fit-only variance before the planned prior fallback.
                    if sparse.issparse(xfit):
                        variable = np.asarray(xfit.multiply(xfit).mean(axis=0)-np.square(xfit.mean(axis=0))).ravel() > 0
                    else:
                        variable = xfit.var(axis=0) > 0
                    if not variable.any():
                        probability = np.full(len(evaluate), labels[fit].mean())
                        kept, fallback = 0, True
                    else:
                        model = make_probe('mapped_protein_presence')
                        with warnings.catch_warnings(record=True) as caught:
                            warnings.simplefilter('always')
                            model.fit(xfit, labels[fit])
                        if any(issubclass(w.category, ConvergenceWarning) for w in caught):
                            raise ValueError('Frozen AMR family readout did not converge')
                        probability = model.predict_proba(xeval)[:, 1]
                        kept, fallback = int(model.named_steps['variancethreshold'].get_support().sum()), False
                    if np.isfinite(oof[evaluate]).any():
                        raise ValueError('Repeated OOF prediction')
                    oof[evaluate] = probability
                    by_fold.append(dict(drug=drug, representation=variant, fold=fold, n_features_kept=kept,
                                        prior_fallback=fallback, **metrics(labels[evaluate], probability)))
                    records.extend(dict(drug=drug, representation=variant, fold=fold, original_index=int(i),
                                        genome_id=ids[i], y=int(labels[i]), probability=float(p))
                                   for i, p in zip(evaluate, probability))
                if not np.isfinite(oof[train]).all() or np.isfinite(oof[list(heldout)]).any():
                    raise ValueError('OOF holdout isolation failed')
                result = dict(drug=drug, representation=variant, **metrics(labels[train], oof[train]))
                scores.append(result)
                pd.DataFrame(scores).to_csv(DEST / 'metrics.csv', index=False)
                print(json.dumps(result), flush=True)
    prediction_frame = pd.concat([baseline[['drug','representation','fold','original_index','genome_id','y','probability']],
                                  pd.DataFrame(records)], ignore_index=True)
    prediction_frame.to_csv(DEST / 'oof_predictions.csv.gz', index=False, compression='gzip')
    pd.DataFrame(by_fold).to_csv(DEST / 'fold_metrics.csv', index=False)
    pd.DataFrame(permutations).to_csv(DEST / 'shuffle_provenance.csv', index=False)
    results = pd.DataFrame(scores).set_index(['drug', 'representation'])
    comparisons = []
    for drug in DRUGS:
        for metric in ['average_precision', 'f1', 'recall', 'auroc']:
            base = float(results.loc[(drug, 'mapped_protein_presence_baseline'), metric])
            genuine = float(results.loc[(drug, 'mapped_plus_amr_families'), metric])
            shuffled = float(results.loc[(drug, 'mapped_plus_shuffled_amr_families'), metric])
            comparisons.append(dict(drug=drug, metric=metric, baseline=base, genuine=genuine,
                                    shuffled=shuffled, delta_vs_baseline=genuine-base,
                                    delta_vs_shuffled=genuine-shuffled))
    pd.DataFrame(comparisons).to_csv(DEST / 'comparison.csv', index=False)
    validation = dict(status='complete', n_new_fold_evaluations=len(by_fold), n_prediction_instances=len(prediction_frame),
                      original_validation_used=False, original_test_used=False,
                      output_sha256={p.name: sha256(p) for p in DEST.iterdir()
                                     if p.is_file() and p.suffix in ['.csv','.gz','.json','.md']})
    (DEST / 'validation.json').write_text(json.dumps(validation, indent=2))
    print(json.dumps(validation), flush=True)


if __name__ == '__main__':
    run()
