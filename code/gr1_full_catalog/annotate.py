"""Phenotype-blind annotation of all available cluster representative proteins."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'code/gr1_query_recovery'))
from catalog_match import fasta, classify_query, HIT_COLUMNS
from source_lookup import sha256

DATA = ROOT / 'data/gr1_gcn'
OLD = ROOT / 'results/gr1_gcn/query_recovery_20261107'
RAWOLD = DATA / 'query_recovery_20261107'
OUT = ROOT / 'results/gr1_gcn/full_catalog_20261107'
RAW = DATA / 'full_catalog_20261107'


def feature_consensus(meta, annotations):
    observed = annotations.set_index('query_id')
    result = []
    for feature, part in meta.groupby('feature', sort=True):
        rows = observed.loc[part.query_id]
        row = dict(feature=feature, n_query_sequences=len(part), origin='|'.join(sorted(set(part.origin))))
        if (rows.status == 'homolog_candidate').all() and len(set(zip(rows.type, rows.gene_family))) == 1:
            first = rows.iloc[0]
            row.update(status='homolog_candidate', type=first.type, gene_family=first.gene_family,
                       class_name=first.class_name, subclass=first.subclass,
                       all_sequences_exact=bool(rows.exact_protein_match.all()),
                       min_identity=float(rows.best_identity.min()))
        elif (rows.status == 'no_catalog_hit').all():
            row.update(status='no_catalog_hit')
        else:
            row.update(status='incomplete_or_ambiguous_catalog_evidence',
                       sequence_statuses='|'.join(sorted(set(rows.status))))
        result.append(row)
    return pd.DataFrame(result)


def family_presence(matrix, genes, features):
    """OR cluster membership, grouped only by literal catalog type and family."""
    lookup = {g: i for i, g in enumerate(genes)}
    eligible = features[features.status == 'homolog_candidate']
    blocks, inventory, members = [], [], []
    for (kind, family), rows in eligible.groupby(['type', 'gene_family'], sort=True):
        names = sorted(rows.feature)
        block = matrix[:, [lookup[g] for g in names]].max(axis=1).astype(np.uint8)
        key = kind + '::' + family
        blocks.append(block)
        mapped = rows.loc[rows.string_mapping_status == 'accepted', 'feature'].tolist()
        covered = (matrix[:, [lookup[g] for g in mapped]].max(axis=1)
                   if mapped else np.zeros(len(matrix), dtype=np.uint8))
        inventory.append(dict(family_key=key, type=kind, gene_family=family, n_clusters=len(rows),
                              n_clusters_mapped_original=len(mapped), n_present_genomes=int(block.sum()),
                              n_genomes_with_mapped_cluster=int(covered.sum()),
                              n_genomes_only_unmapped_cluster=int(((block == 1) & (covered == 0)).sum()),
                              members='|'.join(names)))
        members.extend(dict(family_key=key, type=kind, gene_family=family, feature=g) for g in names)
    return (np.column_stack(blocks) if blocks else np.zeros((len(matrix), 0), dtype=np.uint8),
            pd.DataFrame(inventory), pd.DataFrame(members))


def run():
    if not (OUT / 'PLAN.md').exists() or (OUT / 'annotation_config.json').exists():
        raise ValueError('Frozen plan required; retain existing run')
    RAW.mkdir(parents=True, exist_ok=True)
    receipt = json.loads((OLD / 'catalog/validation.json').read_text())
    for name, expected in receipt['outputs_sha256'].items():
        if sha256(OLD / 'catalog' / name) != expected:
            raise ValueError('Pinned prior catalog result changed: ' + name)
    download = json.loads((OLD / 'catalog_download.json').read_text())
    for name, info in download['files'].items():
        if sha256(RAWOLD / 'catalog/2026-10-29.1' / name) != info['sha256']:
            raise ValueError('Catalog download changed: ' + name)
    sources = [ROOT / 'data/string_pilot/queries.faa', ROOT / 'results/string_pilot/query_provenance.csv',
               RAWOLD / 'queries.faa', OLD / 'query_catalog.csv', DATA / 'accessory_original.npz',
               DATA / 'gene_protein_mapping.csv', RAWOLD / 'catalog_search/references.faa',
               RAWOLD / 'catalog_search/reference.dmnd', OLD / 'catalog/reference_metadata.csv',
               OLD / 'catalog/config.json', OLD / 'catalog_download.json',
               ROOT / 'code/gr1_query_recovery/catalog_match.py',
               ROOT / 'code/gr1_query_recovery/recover.py', ROOT / 'code/gr1_query_recovery/source_lookup.py',
               Path(__file__), OUT / 'PLAN.md']
    hashes = {str(p.relative_to(ROOT)): sha256(p) for p in sources}
    oldmeta = pd.read_csv(sources[1])[['query_id', 'feature', 'sequence_sha256']].assign(origin='original_six')
    newmeta = pd.read_csv(sources[3])[['query_id', 'feature', 'sequence_sha256']].assign(origin='recovered_13')
    meta = pd.concat([oldmeta, newmeta], ignore_index=True)
    queries = fasta(sources[0]) | fasta(sources[2])
    if len(meta) != 3183 or meta.feature.nunique() != 2352 or meta.query_id.duplicated().any():
        raise ValueError('Unexpected representative query inventory')
    if set(meta.query_id) != set(queries) or meta[['feature', 'sequence_sha256']].duplicated().any():
        raise ValueError('Duplicate or missing feature-sequence pairs')
    for row in meta.itertuples():
        if hashlib.sha256(queries[row.query_id].encode()).hexdigest() != row.sequence_sha256:
            raise ValueError('Query sequence hash mismatch')
    with np.load(DATA / 'accessory_original.npz', allow_pickle=False) as a:
        matrix, genes, genomes = a['X'], a['genes'].astype(str), a['genomes'].astype(str)
    if not set(meta.feature) <= set(genes) or not np.isin(matrix, [0, 1]).all():
        raise ValueError('Query-to-original-matrix alignment failed')
    refs = pd.read_csv(sources[8], keep_default_na=False).set_index('reference_id')
    refseq = fasta(sources[6])
    if set(refs.index) != set(refseq):
        raise ValueError('Reference IDs changed')
    for rid, seq in refseq.items():
        if hashlib.sha256(seq.encode()).hexdigest() != refs.loc[rid, 'sequence_sha256']:
            raise ValueError('Reference hash mismatch')
    positive_id = json.loads(sources[9].read_text())['positive_reference_id']
    search = dict(queries)
    rng = np.random.default_rng(20261107)
    unchanged = []
    for qid, sequence in sorted(queries.items()):
        shuffled = ''.join(rng.permutation(list(sequence)))
        search['negative_' + qid] = shuffled
        if shuffled == sequence:
            unchanged.append(qid)
    search['positive_control'] = refseq[positive_id]
    with (RAW / 'queries_and_controls.faa').open('w') as handle:
        for qid, sequence in search.items():
            handle.write('>' + qid + '\n' + sequence + '\n')
    diamond = ROOT / 'data/string_pilot/bin/diamond'
    command = [str(diamond), 'blastp', '--query', str(RAW / 'queries_and_controls.faa'),
               '--db', str(RAWOLD / 'catalog_search/reference'), '--out', str(RAW / 'hits.tsv'),
               '--outfmt', '6', 'qseqid', 'sseqid', 'pident', 'length', 'qlen', 'slen', 'evalue',
               'bitscore', 'qcovhsp', 'scovhsp', '--very-sensitive', '--evalue', '1e-10',
               '--max-target-seqs', '25', '--max-hsps', '1', '--threads', '2']
    config = dict(database_version='2026-10-29.1', source_sha256=hashes,
                  identity=95, query_coverage=90, subject_coverage=90, evalue=1e-10,
                  near_bitscore_fraction=.95, negative_seed=20261107, positive_reference_id=positive_id,
                  diamond_sha256=sha256(diamond), diamond_version=subprocess.check_output([str(diamond), 'version'], text=True).strip(),
                  search_fasta_sha256=sha256(RAW / 'queries_and_controls.faa'), command=command,
                  negative_sequences_unchanged=unchanged, labels_used=False, executable_amrfinder_run=False)
    (OUT / 'annotation_config.json').write_text(json.dumps(config, indent=2))
    meta.to_csv(OUT / 'query_inventory.csv', index=False)
    with (OUT / 'diamond.log').open('w') as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    hits = pd.read_csv(RAW / 'hits.tsv', sep='\t', names=HIT_COLUMNS)
    pos = hits[hits.query_id == 'positive_control']
    if not ((pos.string_id == positive_id) & (pos.identity == 100) & (pos.query_coverage == 100)
            & (pos.subject_coverage == 100)).any():
        raise ValueError('Positive self-hit failed')
    annotations = pd.DataFrame([classify_query(qid, sequence, hits, refs, refseq)
                                for qid, sequence in search.items()])
    annotations.to_csv(OUT / 'sequence_annotations.csv', index=False)
    features = feature_consensus(meta, annotations)
    mapping = pd.read_csv(DATA / 'gene_protein_mapping.csv')
    features = features.merge(mapping[['feature', 'status']].rename(columns={'status':'string_mapping_status'}),
                              on='feature', validate='one_to_one')
    features.to_csv(OUT / 'feature_annotations.csv', index=False)
    presence, inventory, members = family_presence(matrix, genes, features)
    inventory.to_csv(OUT / 'family_inventory.csv', index=False)
    members.to_csv(OUT / 'family_members.csv', index=False)
    np.savez_compressed(RAW / 'family_presence.npz', X=presence, family_keys=inventory.family_key.to_numpy(dtype=str),
                        types=inventory.type.to_numpy(dtype=str), genomes=genomes)
    negatives = annotations[annotations.query_id.str.startswith('negative_')]
    summary = dict(status='complete', n_query_sequences=len(queries), n_query_features=len(features),
                   feature_status_counts=features.status.value_counts().to_dict(),
                   homolog_feature_types=features.loc[features.status == 'homolog_candidate', 'type'].value_counts().to_dict(),
                   family_types=inventory.type.value_counts().to_dict(),
                   n_negative_queries=len(negatives), n_negative_threshold_hits=int((negatives.n_threshold_hits > 0).sum()),
                   positive_control_passed=True, labels_used=False, executable_amrfinder_run=False)
    for relative, expected in hashes.items():
        if sha256(ROOT / relative) != expected:
            raise ValueError('Protected source changed: ' + relative)
    (OUT / 'annotation_summary.json').write_text(json.dumps(summary, indent=2))
    receipt = dict(status='passed', source_files_unchanged=True, hits_sha256=sha256(RAW / 'hits.tsv'),
                   family_matrix_sha256=sha256(RAW / 'family_presence.npz'),
                   output_sha256={p.name:sha256(p) for p in OUT.iterdir() if p.is_file()})
    (OUT / 'annotation_validation.json').write_text(json.dumps(receipt, indent=2))
    print(json.dumps(summary), flush=True)


if __name__ == '__main__':
    run()
