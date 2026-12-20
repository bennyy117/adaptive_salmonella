"""Reconstruct family blocks and independently recompute saved OOF metrics."""
import hashlib
import json
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score, log_loss
from annotate import ROOT, DATA, OUT, RAW, OLD, RAWOLD, sha256, fasta, HIT_COLUMNS


def verify():
    config = json.loads((OUT / 'annotation_config.json').read_text())
    primary = ROOT / 'results/gr1_gcn/input_probe_20261107'
    protected = json.loads((primary / 'config.json').read_text())['source_sha256']
    protected.update(config['source_sha256'])
    for relative, expected in protected.items():
        assert sha256(ROOT / relative) == expected, relative
    for receipt_name in ['annotation_validation.json', 'validation.json']:
        receipt = json.loads((OUT / receipt_name).read_text())
        for name, expected in receipt['output_sha256'].items():
            assert sha256(OUT / name) == expected, name
    receipt = json.loads((OUT / 'annotation_validation.json').read_text())
    assert sha256(RAW / 'family_presence.npz') == receipt['family_matrix_sha256']
    assert sha256(RAW / 'hits.tsv') == receipt['hits_sha256']
    readout = json.loads((OUT / 'config.json').read_text())
    assert readout['script_sha256'] == sha256(ROOT / 'code/gr1_full_catalog/readout.py')
    assert readout['helper_sha256'] == sha256(ROOT / 'code/gr1_input_probe/probe.py')
    sequences = fasta(ROOT / 'data/string_pilot/queries.faa') | fasta(RAWOLD / 'queries.faa')
    search = fasta(RAW / 'queries_and_controls.faa')
    meta = pd.read_csv(OUT / 'query_inventory.csv')
    assert set(meta.query_id) == set(sequences) and len(meta) == 3183 and meta.feature.nunique() == 2352
    for row in meta.itertuples():
        assert hashlib.sha256(sequences[row.query_id].encode()).hexdigest() == row.sequence_sha256
        assert search[row.query_id] == sequences[row.query_id]
        assert sorted(search['negative_'+row.query_id]) == sorted(sequences[row.query_id])
    refs = pd.read_csv(OLD / 'catalog/reference_metadata.csv',keep_default_na=False).set_index('reference_id')
    refseq = fasta(RAWOLD / 'catalog_search/references.faa')
    assert search['positive_control'] == refseq[config['positive_reference_id']]
    hits = pd.read_csv(RAW / 'hits.tsv', sep='\t', names=HIT_COLUMNS)
    passing = hits[(hits.identity >=95) & (hits.query_coverage >=90) & (hits.subject_coverage >=90)
                   & (hits.evalue <=1e-10)]
    assert not passing.query_id.str.startswith('negative_').any()
    annotations = pd.read_csv(OUT / 'sequence_annotations.csv').set_index('query_id')
    assert set(annotations.index) == set(search)
    for query_id, rows in passing.groupby('query_id'):
        assert int(annotations.loc[query_id,'n_threshold_hits']) == len(rows)
    features = pd.read_csv(OUT / 'feature_annotations.csv')
    accepted = features[features.status == 'homolog_candidate']
    n_exact = 0
    for feature in accepted.itertuples():
        qids = meta.loc[meta.feature == feature.feature, 'query_id']
        for qid in qids:
            valid = passing[passing.query_id == qid]
            near = valid[valid.bitscore >= .95*valid.bitscore.max()]
            context = refs.loc[near.string_id]
            assert len(near) > 0 and (context.reference_status == 'eligible').all()
            assert set(zip(context.type,context.gene_family)) == {(feature.type,feature.gene_family)}
            if feature.all_sequences_exact:
                assert any(sequences[qid] == refseq[rid] for rid in near.string_id)
                n_exact += 1
    with np.load(DATA / 'accessory_original.npz',allow_pickle=False) as a:
        matrix, genes, ids = a['X'],a['genes'].astype(str),a['genomes'].astype(str)
    positions = {g:i for i,g in enumerate(genes)}
    mapping = pd.read_csv(DATA / 'gene_protein_mapping.csv').set_index('feature')
    inventory = pd.read_csv(OUT / 'family_inventory.csv')
    with np.load(RAW / 'family_presence.npz',allow_pickle=False) as a:
        family_matrix = a['X']
        np.testing.assert_array_equal(a['genomes'],ids)
        np.testing.assert_array_equal(a['family_keys'],inventory.family_key)
        np.testing.assert_array_equal(a['types'],inventory.type)
        assert family_matrix.shape == (1167,len(inventory))
        for j,row in enumerate(inventory.itertuples()):
            members = accepted[(accepted.type == row.type) & (accepted.gene_family == row.gene_family)].feature.tolist()
            assert set(members) == set(row.members.split('|'))
            actual = np.bitwise_or.reduce(matrix[:,[positions[g] for g in members]],axis=1)
            np.testing.assert_array_equal(actual,family_matrix[:,j])
            assert int(actual.sum()) == row.n_present_genomes
            covered = [g for g in members if mapping.loc[g,'status'] == 'accepted']
            old = (np.bitwise_or.reduce(matrix[:,[positions[g] for g in covered]],axis=1)
                   if covered else np.zeros(len(matrix),dtype=np.uint8))
            assert len(covered) == row.n_clusters_mapped_original
            assert ((actual == 1) & (old == 0)).sum() == row.n_genomes_only_unmapped_cluster
    folds = pd.read_csv(primary / 'fold_assignments.csv')
    splits = json.loads((DATA / 'splits.json').read_text())
    predictions = pd.read_csv(OUT / 'oof_predictions.csv.gz')
    table = pd.read_csv(OUT / 'metrics.csv').set_index(['drug','representation'])
    metric_cases = 0
    for (drug,representation),part in predictions.groupby(['drug','representation']):
        assert len(part) == part.original_index.nunique() == 816
        assert set(part.original_index) == set(splits[drug]['train'])
        labels = pd.read_csv(DATA / f'{drug}_label.csv',index_col=0).reindex(ids).iloc[:,0].to_numpy(dtype=int)
        np.testing.assert_array_equal(part.y,labels[part.original_index])
        np.testing.assert_array_equal(part.genome_id,ids[part.original_index])
        for fold,rows in part.groupby('fold'):
            selected = folds[(folds.drug==drug) & (folds.fold==fold)]
            expected = selected[selected.role=='evaluate']
            fit = selected[selected.role=='fit']
            assert set(rows.original_index) == set(expected.original_index)
            assert not set(fit.graph_signature) & set(expected.graph_signature)
            assert not set(fit.original_index) & set(expected.original_index)
        y,p = part.y.to_numpy(),part.probability.to_numpy()
        called = p >= .5
        tp,fp,fn,tn = [int(v.sum()) for v in [(called & (y==1)),(called & (y==0)),(~called & (y==1)),(~called & (y==0))]]
        expected = dict(tp=tp,fp=fp,fn=fn,tn=tn,f1=2*tp/max(2*tp+fp+fn,1),recall=tp/max(tp+fn,1),
                        precision=tp/max(tp+fp,1),average_precision=average_precision_score(y,p),
                        auroc=roc_auc_score(y,p),bce=log_loss(y,p,labels=[0,1]))
        for name,value in expected.items():
            assert abs(table.loc[(drug,representation),name]-value) < 1e-12, (drug,representation,name)
        metric_cases += 1
    assert metric_cases == 20 and len(predictions)==16320
    permutation = pd.read_csv(OUT / 'shuffle_provenance.csv')
    for (drug,fold,role),part in permutation.groupby(['drug','fold','role']):
        expected = set(folds[(folds.drug==drug)&(folds.fold==fold)&(folds.role==role)].original_index)
        assert set(part.original_index)==set(part.feature_source_index)==expected
        assert len(part)==part.feature_source_index.nunique()
    result = dict(status='passed',query_pairs_checked=len(meta),consensus_feature_calls_checked=len(accepted),
                  exact_sequence_matches_checked=n_exact,family_or_blocks_reconstructed=len(inventory),
                  readout_metric_cases_recomputed=metric_cases,original_holdout_prediction_instances=0,
                  original_sources_and_results_unchanged=True,shuffles_partition_isolated=True,
                  verifier_sha256=sha256(__file__))
    (OUT / 'independent_verification.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    verify()
