"""Audit and recover candidate representative sequences without phenotype data."""
from collections import defaultdict
from pathlib import Path
import hashlib
import json
import re
import subprocess
import time
from urllib.parse import unquote

import numpy as np
import pandas as pd

from gff import read_archive, parse_records
from source_lookup import ROOT, DATA, RAW, OUT, sha256

HIT_COLUMNS = ['query_id', 'string_id', 'identity', 'alignment_length', 'query_length',
               'subject_length', 'evalue', 'bitscore', 'query_coverage', 'subject_coverage']


def legacy_pairs(gff, proteins, feature_index, presence):
    candidates = defaultdict(set)
    for line in gff.splitlines():
        if line.startswith('#'):
            continue
        fields = line.split('\t')
        if len(fields) != 9 or fields[2] != 'CDS':
            continue
        attrs = dict(value.split('=', 1) for value in fields[8].split(';') if '=' in value)
        pid = attrs.get('protein_id')
        if pid not in proteins:
            continue
        for key in ['gene', 'locus_tag']:
            feature = unquote(attrs.get(key, ''))
            if feature in feature_index:
                candidates[feature].add(pid)
    found = set()
    for feature, pids in candidates.items():
        if len(pids) == 1 and presence[feature_index[feature]]:
            seq = proteins[next(iter(pids))]
            if len(seq) >= 30:
                found.add((feature, hashlib.sha256(seq.encode()).hexdigest()))
    return found


def select_support(records, alias_loci, genes, presence, targets, accession):
    """Retain literal, unique, present loci; report collisions before using hits."""
    present = {gene for gene, value in zip(genes, presence) if value}
    by_feature, occupancy = defaultdict(set), defaultdict(set)
    for index, record in enumerate(records):
        for feature in set(record['aliases']) & present:
            by_feature[feature].add(index)
            occupancy[index].add(feature)
    blocked, collisions = set(), []
    for index, features in occupancy.items():
        if len(features) > 1 and features & targets:
            blocked |= features & targets
            collisions.append(dict(accession=accession, cds_key=records[index]['cds_key'],
                                   protein_id=records[index]['protein_id'],
                                   co_present_features='|'.join(sorted(features))))
    support, audit = [], []
    all_aliases = {alias for record in records for alias in record['aliases']}
    for feature in sorted((present | all_aliases) & targets):
        indices = sorted(by_feature.get(feature, []))
        row = dict(accession=accession, feature=feature, n_cds_candidates=len(indices),
                   n_identifier_loci=len(alias_loci.get(feature, [])))
        if feature not in present:
            row['status'] = 'literal_identifier_but_absent_in_source_matrix'
        elif not indices:
            row['status'] = 'no_literal_identifier_match'
        elif feature in blocked:
            row['status'] = 'co_present_feature_collision'
        elif len(indices) != 1 or len(alias_loci.get(feature, [])) != 1:
            row['status'] = 'ambiguous_cds_or_gene_locus'
        else:
            record = records[indices[0]]
            if record['issues']:
                row['status'] = 'unusable_cds:'+'|'.join(record['issues'])
            else:
                row['status'] = 'candidate_support'
                support.append(dict(accession=accession, feature=feature,
                                    cds_key=record['cds_key'], protein_id=record['protein_id'],
                                    sequence=record['sequence'], sequence_sha256=record['sequence_sha256'],
                                    protein_length=len(record['sequence']), partial=record['partial'],
                                    alias_evidence='|'.join(record['aliases'][feature])))
        audit.append(row)
    return support, audit, blocked, collisions


def classify_feature_hits(query_ids, hits):
    decisions, chosen = [], []
    for query_id in query_ids:
        rows = hits[hits.query_id == query_id]
        valid = rows[(rows.identity >= 90) & (rows.query_coverage >= 80)
                     & (rows.subject_coverage >= 80) & (rows.evalue <= 1e-10)]
        valid = valid.sort_values(['bitscore', 'identity'], ascending=False).drop_duplicates('string_id')
        if valid.empty:
            decisions.append('no_confident_hit')
        elif len(valid) > 1 and valid.iloc[1].bitscore >= .95*valid.iloc[0].bitscore:
            decisions.append('ambiguous_homology')
        else:
            decisions.append('accepted')
            chosen.append(valid.iloc[0])
    targets = {row.string_id for row in chosen}
    if all(d == 'accepted' for d in decisions) and len(targets) == 1:
        return dict(status='accepted_candidate', string_id=next(iter(targets)),
                    min_identity=min(float(row.identity) for row in chosen),
                    min_query_coverage=min(float(row.query_coverage) for row in chosen),
                    min_subject_coverage=min(float(row.subject_coverage) for row in chosen))
    if 'ambiguous_homology' in decisions:
        status = 'ambiguous_homology'
    elif len(targets) > 1:
        status = 'discordant_targets_across_sequences'
    elif chosen:
        status = 'incomplete_sequence_consistency'
    else:
        status = 'no_confident_hit'
    return dict(status=status, string_id='')


def presence_from_mapping(matrix, genes, mapping):
    feature_index = {gene: i for i, gene in enumerate(genes)}
    nodes = sorted(mapping.string_id.unique())
    p = np.column_stack([matrix[:, [feature_index[g] for g in mapping.loc[mapping.string_id == node, 'feature']]].max(axis=1)
                         for node in nodes]).astype(bool)
    return p, np.asarray(nodes)


def identifier_audit(matrix, genes, old_mapping, six_indices):
    packed = np.packbits(matrix.astype(bool), axis=0).T.copy()
    profiles = defaultdict(list)
    for i, row in enumerate(packed):
        profiles[row.tobytes()].append(i)
    sizes = np.empty(len(genes), dtype=int)
    hashes = np.empty(len(genes), dtype=object)
    for pattern, indices in profiles.items():
        sizes[indices] = len(indices)
        hashes[indices] = hashlib.sha256(pattern).hexdigest()
    frame = old_mapping.set_index('feature').reindex(genes).reset_index()
    frame['identifier_kind'] = ['roary_group' if re.fullmatch(r'group_\d+', g) else
                                'locus_tag_like' if re.fullmatch(r'[A-Z][A-Z0-9]{1,}_[0-9]+', g) else
                                'other_name' for g in genes]
    frame['present_in_original_six'] = matrix[six_indices].any(axis=0)
    frame['presence_profile_sha256'] = hashes
    frame['n_genes_same_presence_profile'] = sizes
    frame[['feature', 'status', 'identifier_kind', 'present_in_original_six',
           'presence_profile_sha256', 'n_genes_same_presence_profile']].to_csv(OUT / 'identifier_inventory.csv', index=False)
    noquery = frame.status == 'no_query_sequence'
    scoped = noquery & frame.present_in_original_six
    return dict(total_presence_profiles=len(profiles),
                n_genes_nonunique_presence_profile=int((sizes > 1).sum()),
                n_noquery_nonunique_profile=int((noquery & (sizes > 1)).sum()),
                n_noquery_in_six=int(scoped.sum()),
                n_noquery_in_six_nonunique_profile=int((scoped & (sizes > 1)).sum()),
                identifier_status_counts=frame.groupby(['identifier_kind', 'status']).size().to_dict())


def run():
    if (OUT / 'recovery_config.json').exists():
        raise FileExistsError('Preserve existing recovery run')
    lookup = json.loads((OUT / 'lookup_validation.json').read_text())
    if lookup['status'] != 'complete':
        raise ValueError('Source lookup must finish before recovery')
    previous = json.loads((ROOT / 'results/gr1_gcn/input_probe_20261107/config.json').read_text())
    for name, expected in previous['source_sha256'].items():
        if sha256(ROOT / name) != expected:
            raise ValueError('Original inputs/results changed: '+name)
    with np.load(DATA / 'accessory_original.npz', allow_pickle=False) as a:
        matrix, genes, ids = a['X'], a['genes'].astype(str), a['genomes'].astype(str)
    old_mapping = pd.read_csv(DATA / 'gene_protein_mapping.csv')
    old_meta = pd.read_csv(ROOT / 'results/string_pilot/query_provenance.csv')
    six = sorted(old_meta.accession.unique())
    source_rows = {re.search(r'GCA_\d+\.\d+', value).group(): i for i, value in enumerate(ids)}
    sources = {accession: ROOT / 'data/string_pilot/isolates' / (accession+'.zip') for accession in six}
    sources.update({accession: RAW / 'isolates' / (accession+'.zip')
                    for accession in lookup['verified_source_accessions'] if accession not in sources})
    input_paths = [DATA / 'accessory_original.npz', DATA / 'gene_protein_mapping.csv',
                   ROOT / 'results/string_pilot/query_provenance.csv',
                   ROOT / 'data/string_pilot/string.dmnd', ROOT / 'data/string_pilot/bin/diamond',
                   DATA / 'string_protein_info.txt.gz', OUT / 'PLAN.md', OUT / 'LOCUS_LOOKUP_PLAN.md',
                   Path(__file__), Path(__file__).with_name('gff.py'), *sources.values()]
    source_hashes = {str(path.relative_to(ROOT)): sha256(path) for path in input_paths}
    config = dict(scope='Phenotype-blind candidate representative sequence recovery',
                  source_sha256=source_hashes, n_original_sources=len(six), n_all_sources=len(sources),
                  source_accessions=sorted(sources), labels_used=False, model_trained=False,
                  min_identity=90, min_query_coverage=80, min_subject_coverage=80,
                  max_evalue=1e-10, ambiguity_ratio=.95,
                  consistency='Every recovered sequence must have same unambiguous target',
                  original_mapping_modified=False)
    (OUT / 'recovery_config.json').write_text(json.dumps(config, indent=2))
    started = time.time()
    targets = set(old_mapping.loc[old_mapping.status == 'no_query_sequence', 'feature'])
    feature_index = {gene: i for i, gene in enumerate(genes)}
    supports, source_audits, collisions, blocked, recreated = [], [], [], set(), set()
    for accession, path in sorted(sources.items()):
        gff, proteins = read_archive(path, accession)
        presence = matrix[source_rows[accession]]
        if accession in six:
            recreated |= legacy_pairs(gff, proteins, feature_index, presence)
        records, aliases, _ = parse_records(gff, proteins)
        support, audit, rejected_features, duplicate_sources = select_support(records, aliases, genes, presence, targets, accession)
        for row in support:
            row['original_six_source'] = accession in six
        supports.extend(support); source_audits.extend(audit); collisions.extend(duplicate_sources)
        blocked |= rejected_features
        print(accession, 'candidate supports', len(support), 'global collision candidates', len(rejected_features), flush=True)
    expected = set(zip(old_meta.feature, old_meta.sequence_sha256))
    if recreated != expected:
        raise ValueError('Legacy query reproduction failed: missing '+str(len(expected-recreated))+
                         ', extra '+str(len(recreated-expected)))
    (OUT / 'legacy_reproduction.json').write_text(json.dumps(dict(status='passed', n_feature_sequence_pairs=len(expected),
                                                               n_features=old_meta.feature.nunique()), indent=2))
    pd.DataFrame(source_audits).to_csv(OUT / 'source_feature_audit.csv', index=False)
    pd.DataFrame(collisions, columns=['accession', 'cds_key', 'protein_id', 'co_present_features']).to_csv(OUT / 'feature_collisions.csv', index=False)
    kept = [row for row in supports if row['feature'] not in blocked]
    removed = [dict(feature=row['feature'], accession=row['accession'], reason='collision_observed_in_another_source')
               for row in supports if row['feature'] in blocked]
    pd.DataFrame(removed, columns=['feature', 'accession', 'reason']).to_csv(OUT / 'global_collision_rejections.csv', index=False)
    by_pair = defaultdict(list)
    for row in kept:
        by_pair[(row['feature'], row['sequence_sha256'])].append(row)
    queries, provenance = [], []
    RAW.mkdir(parents=True, exist_ok=True)
    fasta_path = RAW / 'queries.faa'
    with fasta_path.open('w') as fasta:
        for i, ((feature, digest), support) in enumerate(sorted(by_pair.items())):
            query_id = f'qr{i:06d}'
            fasta.write('>'+query_id+'\n'+support[0]['sequence']+'\n')
            queries.append(dict(query_id=query_id, feature=feature, sequence_sha256=digest,
                                protein_length=support[0]['protein_length'],
                                n_supporting_genomes=len(set(row['accession'] for row in support)),
                                supported_in_original_six=any(row['original_six_source'] for row in support)))
            for row in support:
                provenance.append({k: v for k, v in row.items() if k != 'sequence'} | dict(query_id=query_id))
    meta = pd.DataFrame(queries, columns=['query_id', 'feature', 'sequence_sha256', 'protein_length',
                                         'n_supporting_genomes', 'supported_in_original_six'])
    meta.to_csv(OUT / 'query_catalog.csv', index=False)
    pd.DataFrame(provenance, columns=['accession', 'feature', 'cds_key', 'protein_id', 'sequence_sha256',
                                     'protein_length', 'partial', 'alias_evidence', 'original_six_source', 'query_id']).to_csv(OUT / 'query_support.csv', index=False)
    if not meta.empty:
        diamond = ROOT / 'data/string_pilot/bin/diamond'
        command = [str(diamond), 'blastp', '--query', str(fasta_path), '--db', str(ROOT / 'data/string_pilot/string'),
                   '--out', str(RAW / 'sequence_hits.tsv'), '--outfmt', '6', 'qseqid', 'sseqid', 'pident', 'length',
                   'qlen', 'slen', 'evalue', 'bitscore', 'qcovhsp', 'scovhsp', '--very-sensitive',
                   '--evalue', '1e-10', '--max-target-seqs', '10', '--max-hsps', '1', '--threads', '2']
        version = subprocess.check_output([str(diamond), 'version'], text=True).strip()
        (OUT / 'diamond_command.json').write_text(json.dumps(dict(version=version, command=command), indent=2))
        with (OUT / 'diamond.log').open('w') as log:
            subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
        hits = pd.read_csv(RAW / 'sequence_hits.tsv', sep='\t', names=HIT_COLUMNS)
    else:
        hits = pd.DataFrame(columns=HIT_COLUMNS)
    decisions = []
    for feature, feature_rows in meta.groupby('feature'):
        decisions.append(dict(feature=feature, n_query_sequences=len(feature_rows),
                              **classify_feature_hits(feature_rows.query_id.tolist(), hits)))
    candidate_mapping = pd.DataFrame(decisions, columns=['feature', 'n_query_sequences', 'status', 'string_id',
                                                        'min_identity', 'min_query_coverage', 'min_subject_coverage'])
    info = pd.read_csv(DATA / 'string_protein_info.txt.gz', sep='\t')
    info = info.rename(columns={info.columns[0]: 'string_id'})
    candidate_mapping = candidate_mapping.merge(info[['string_id', 'preferred_name', 'annotation']], on='string_id', how='left')
    candidate_mapping.to_csv(OUT / 'candidate_mapping.csv', index=False)
    accepted = candidate_mapping[candidate_mapping.status == 'accepted_candidate'].copy()
    old_accepted = old_mapping[old_mapping.status == 'accepted'][['feature', 'string_id']].copy()
    old_accepted['origin'] = 'original'
    extra = accepted[['feature', 'string_id']].copy(); extra['origin'] = 'recovered_candidate'
    union = pd.concat([old_accepted, extra], ignore_index=True)
    if union.feature.duplicated().any() or not set(extra.feature) <= targets:
        raise ValueError('New candidate mapping changed an old gene decision')
    union.to_csv(OUT / 'combined_candidate_mapping.csv', index=False)
    old_presence, old_nodes = presence_from_mapping(matrix, genes, old_accepted)
    new_presence, new_nodes = presence_from_mapping(matrix, genes, union)
    old_audit = pd.read_csv(ROOT / 'results/gr1_gcn/graph_audit.csv').set_index('genome_id').reindex(ids)
    old_signatures = np.array([hashlib.sha256(row.tobytes()).hexdigest() for row in old_presence])
    if not np.array_equal(old_signatures, old_audit.graph_sha256.to_numpy()):
        raise ValueError('Original membership reconstruction failed')
    node_index = {node: i for i, node in enumerate(new_nodes)}
    padded = np.zeros_like(new_presence)
    padded[:, [node_index[node] for node in old_nodes]] = old_presence
    if np.any(padded & ~new_presence):
        raise ValueError('Candidate mapping removed an old node')
    added = (new_presence & ~padded).sum(axis=1)
    coverage = pd.DataFrame(dict(genome_id=ids, old_n_nodes=old_presence.sum(axis=1),
                                candidate_n_nodes=new_presence.sum(axis=1), n_added_nodes=added,
                                n_present_genes=matrix.sum(axis=1),
                                old_n_present_mapped_genes=matrix[:, np.isin(genes, old_accepted.feature)].sum(axis=1),
                                candidate_n_present_mapped_genes=matrix[:, np.isin(genes, union.feature)].sum(axis=1)))
    coverage.to_csv(OUT / 'candidate_membership_changes.csv', index=False)
    audit = identifier_audit(matrix, genes, old_mapping, [source_rows[a] for a in six])
    audit['identifier_status_counts'] = [{'identifier_kind': key[0], 'status': key[1], 'n_genes': int(value)}
                                         for key, value in audit['identifier_status_counts'].items()]
    (OUT / 'identifier_audit.json').write_text(json.dumps(audit, indent=2))
    summary = dict(status='complete', original_query_features=int(old_meta.feature.nunique()),
                   n_original_sources=len(six), n_added_sources=len(sources)-len(six),
                   new_query_features=int(meta.feature.nunique()), new_feature_sequence_pairs=len(meta),
                   n_globally_blocked_features=len(blocked), n_new_mapping_candidates=len(accepted),
                   original_mapped_features=len(old_accepted), combined_candidate_mapped_features=len(union),
                   original_string_proteins=len(old_nodes), combined_candidate_string_proteins=len(new_nodes),
                   genomes_with_added_nodes=int((added > 0).sum()), mean_nodes_added=float(added.mean()),
                   original_median_present_gene_coverage=float((coverage.old_n_present_mapped_genes/coverage.n_present_genes).median()),
                   candidate_median_present_gene_coverage=float((coverage.candidate_n_present_mapped_genes/coverage.n_present_genes).median()),
                   original_unique_memberships=int(old_audit.graph_sha256.nunique()),
                   candidate_unique_memberships=len(set(row.tobytes() for row in new_presence)),
                   n_new_query_features_supported_in_original_six=int(meta.loc[meta.supported_in_original_six, 'feature'].nunique()),
                   elapsed_seconds=time.time()-started, labels_used=False, model_trained=False)
    (OUT / 'recovery_summary.json').write_text(json.dumps(summary, indent=2))
    for name, expected in source_hashes.items():
        if sha256(ROOT / name) != expected:
            raise ValueError('Recovery source changed: '+name)
    for name, expected in previous['source_sha256'].items():
        if sha256(ROOT / name) != expected:
            raise ValueError('Protected legacy result changed: '+name)
    validation = dict(status='passed', phenotype_labels_used=False, gcns_trained=0,
                      original_sources_and_results_unchanged=True, legacy_query_reproduction=True,
                      outputs_sha256={path.name: sha256(path) for path in OUT.iterdir() if path.is_file()})
    (OUT / 'recovery_validation.json').write_text(json.dumps(validation, indent=2))
    print(json.dumps(summary), flush=True)


if __name__ == '__main__':
    run()
