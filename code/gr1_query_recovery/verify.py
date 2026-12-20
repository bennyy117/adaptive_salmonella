"""Independent checks of source ownership, sequence evidence and saved OOF scores."""
import hashlib
import json
import re
from urllib.parse import unquote
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score
from source_lookup import ROOT, DATA, RAW, OUT, sha256
from gff import read_archive
from catalog_match import fasta


def check_manifest(directory, manifest, mutable=()):
    snapshots = []
    for name, expected in manifest.items():
        if sha256(directory / name) != expected:
            if name in mutable:
                snapshots.append(name)
            else:
                raise ValueError('Output changed: '+str(directory / name))
    return snapshots


def run():
    previous = json.loads((ROOT / 'results/gr1_gcn/input_probe_20261107/config.json').read_text())
    for name, expected in previous['source_sha256'].items():
        assert sha256(ROOT / name) == expected, name
    config = json.loads((OUT / 'recovery_config.json').read_text())
    for name, expected in config['source_sha256'].items():
        assert sha256(ROOT / name) == expected, name
    legacy_receipt = json.loads((OUT / 'recovery_validation.json').read_text())
    log_snapshots = check_manifest(OUT, legacy_receipt['outputs_sha256'], mutable=['recovery.log'])
    with np.load(DATA / 'accessory_original.npz', allow_pickle=False) as a:
        matrix, genes, ids = a['X'], a['genes'].astype(str), a['genomes'].astype(str)
    source_rows = {re.search(r'GCA_\d+\.\d+', value).group(): i for i, value in enumerate(ids)}
    assert len(source_rows) == len(ids)
    gene_index = {gene: i for i, gene in enumerate(genes)}
    lookup = pd.read_csv(OUT / 'locus_lookup.csv')
    attempted = json.loads((OUT / 'lookup_config.json').read_text())['targets']
    assert list(zip(lookup.role, lookup.feature)) == [(r['role'], r['feature']) for r in attempted]
    verified_owners = 0
    for row in lookup.itertuples():
        if row.status != 'literal_source_verified':
            continue
        assert row.accession in source_rows
        assert matrix[source_rows[row.accession], gene_index[row.feature]] == 1
        path = RAW / 'isolates' / (row.accession+'.zip')
        assert sha256(path) == row.archive_sha256
        gff, proteins = read_archive(path, row.accession)
        matches = []
        for line in gff.splitlines():
            fields = line.split('\t')
            if len(fields) != 9 or fields[2] != 'CDS':
                continue
            attrs = dict(v.split('=', 1) for v in fields[8].split(';') if '=' in v)
            if unquote(attrs.get('locus_tag', '')) == row.feature:
                matches.append(attrs.get('protein_id'))
        assert matches == [row.protein_id]
        assert hashlib.sha256(proteins[row.protein_id].encode()).hexdigest() == row.sequence_sha256
        verified_owners += 1
    queries = pd.read_csv(OUT / 'query_catalog.csv')
    sequences = fasta(RAW / 'queries.faa')
    old_mapping = pd.read_csv(DATA / 'gene_protein_mapping.csv').set_index('feature')
    for row in queries.itertuples():
        assert old_mapping.loc[row.feature, 'status'] == 'no_query_sequence'
        assert hashlib.sha256(sequences[row.query_id].encode()).hexdigest() == row.sequence_sha256
    download = json.loads((OUT / 'catalog_download.json').read_text())
    catalog_path = RAW / 'catalog' / download['version']
    for name, metadata in download['files'].items():
        assert sha256(catalog_path / name) == metadata['sha256']
    cat_config = json.loads((OUT / 'catalog/config.json').read_text())
    assert cat_config['script_sha256'] == sha256(ROOT / 'code/gr1_query_recovery/catalog_match.py')
    check_manifest(OUT / 'catalog', json.loads((OUT / 'catalog/validation.json').read_text())['outputs_sha256'])
    raw_catalog_refs = fasta(RAW / 'catalog_search/references.faa')
    hits = pd.read_csv(RAW / 'catalog_search/hits.tsv', sep='\t', names=[
        'query_id','string_id','identity','length','qlen','slen','evalue','bitscore','qcov','scov'])
    annotations = pd.read_csv(OUT / 'catalog/feature_annotations.csv')
    exact_features = annotations[(annotations.status == 'homolog_candidate')
                                & annotations.all_sequences_exact_protein_matches.fillna(False).astype(bool)]
    for feature in exact_features.feature:
        for query in queries[queries.feature == feature].itertuples():
            passing = hits[(hits.query_id == query.query_id) & (hits.identity >= 95)
                           & (hits.qcov >= 90) & (hits.scov >= 90) & (hits.evalue <= 1e-10)]
            passing = passing[passing.bitscore >= .95*passing.bitscore.max()]
            assert any(sequences[query.query_id] == raw_catalog_refs[sid] for sid in passing.string_id)
    probe = ROOT / 'results/gr1_gcn/recovered_amr_probe_20261107'
    check_manifest(probe, json.loads((probe / 'validation.json').read_text())['output_sha256'])
    pconfig = json.loads((probe / 'config.json').read_text())
    assert pconfig['script_sha256'] == sha256(ROOT / 'code/gr1_query_recovery/amr_probe.py')
    prediction = pd.read_csv(probe / 'oof_predictions.csv.gz')
    metric_table = pd.read_csv(probe / 'metrics.csv')
    folds = pd.read_csv(ROOT / 'results/gr1_gcn/input_probe_20261107/fold_assignments.csv')
    splits = json.loads((DATA / 'splits.json').read_text())
    metric_cases = 0
    for (drug, representation), part in prediction.groupby(['drug','representation']):
        assert len(part) == part.original_index.nunique() == 816
        assert set(part.original_index) == set(splits[drug]['train'])
        labels = pd.read_csv(DATA / f'{drug}_label.csv', index_col=0).reindex(ids).iloc[:,0].to_numpy(dtype=int)
        np.testing.assert_array_equal(part.y, labels[part.original_index])
        np.testing.assert_array_equal(part.genome_id, ids[part.original_index])
        for fold, rows in part.groupby('fold'):
            expected = folds[(folds.drug == drug) & (folds.fold == fold) & (folds.role == 'evaluate')]
            assert set(rows.original_index) == set(expected.original_index)
        expected_metric = metric_table[(metric_table.drug == drug) & (metric_table.representation == representation)].iloc[0]
        called = part.probability.to_numpy() >= .5
        y = part.y.to_numpy()
        tp = int(((y == 1) & called).sum()); fp = int(((y == 0) & called).sum())
        fn = int(((y == 1) & ~called).sum())
        for name, value in dict(f1=2*tp/max(2*tp+fp+fn,1), recall=tp/max(tp+fn,1),
                                average_precision=average_precision_score(y,part.probability),
                                auroc=roc_auc_score(y,part.probability)).items():
            assert abs(float(expected_metric[name])-value) < 1e-12
        metric_cases += 1
    permutations = pd.read_csv(probe / 'shuffle_provenance.csv')
    for (drug, fold, role), part in permutations.groupby(['drug','fold','role']):
        expected = set(folds[(folds.drug == drug) & (folds.fold == fold) & (folds.role == role)].original_index)
        assert set(part.original_index) == set(part.feature_source_index) == expected
        assert part.feature_source_index.nunique() == len(part)
    result = dict(status='passed', exact_source_owners_verified=verified_owners,
                  new_feature_sequence_pairs_verified=len(queries), exact_catalog_features_checked=len(exact_features),
                  readout_metric_cases_recomputed=metric_cases, original_holdout_predictions=0,
                  original_sources_and_results_unchanged=True,
                  immutable_output_checks_passed=True,
                  mutable_stdout_snapshot_files=log_snapshots,
                  snapshot_note='recovery.log had a progress snapshot before its final stdout print; scientific files were checked against final hashes',
                  verifier_sha256=sha256(__file__))
    (OUT / 'independent_verification.json').write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    run()
