"""Conservative family-level homology to a pinned NCBI protein catalog."""
from collections import defaultdict
from pathlib import Path
import hashlib
import json
import subprocess
import numpy as np
import pandas as pd
from source_lookup import ROOT, RAW, OUT, sha256
from recover import HIT_COLUMNS

VERSION = '2026-10-29.1'


def fasta(path):
    records, name, parts = {}, None, []
    for line in Path(path).read_text().splitlines()+['>']:
        if line.startswith('>'):
            if name is not None:
                if name in records:
                    raise ValueError('Duplicate full FASTA identifier')
                records[name] = ''.join(parts).rstrip('*').upper()
            name = line[1:].split()[0] if line[1:].strip() else None
            parts = []
        else:
            parts.append(line.strip())
    return records


def special_rows(path):
    return [line.split('\t') for line in Path(path).read_text().splitlines()
            if line and not line.startswith('#')]


def reference_classification(header, rows, susceptible, suppressed):
    accession = header.split('|')[0].split(':')[0]
    if ':' in header.split('|')[0] or accession in susceptible:
        return dict(reference_status='point_or_disruption_reference')
    if rows.empty:
        return dict(reference_status='metadata_unresolved')
    nonpoint = rows[~rows.subtype.str.startswith('POINT')]
    if nonpoint.empty:
        return dict(reference_status='point_only_reference')
    if accession in suppressed or nonpoint.blacklisted_taxa.str.contains('Salmonella', case=False).any():
        return dict(reference_status='suppressed_for_salmonella')
    keys = set(zip(nonpoint.type, nonpoint.gene_family))
    if len(keys) != 1 or next(iter(keys))[0] not in ['AMR', 'STRESS', 'VIRULENCE']:
        return dict(reference_status='metadata_ambiguous')
    row = nonpoint.iloc[0]
    return dict(reference_status='eligible', type=row.type, gene_family=row.gene_family,
                subtype=row.subtype, class_name=row['class'], subclass=row.subclass,
                product_name=row.product_name)


def classify_query(query_id, sequence, hits, refs, ref_sequences):
    rows = hits[hits.query_id == query_id]
    valid = rows[(rows.identity >= 95) & (rows.query_coverage >= 90)
                 & (rows.subject_coverage >= 90) & (rows.evalue <= 1e-10)]
    result = dict(query_id=query_id, n_threshold_hits=len(valid), exact_protein_match=False)
    if valid.empty:
        return result | dict(status='no_catalog_hit')
    near = valid[valid.bitscore >= .95*valid.bitscore.max()]
    metadata = refs.loc[near.string_id]
    exact = any(sequence == ref_sequences[sid] for sid in near.string_id)
    result.update(exact_protein_match=exact, max_identity=float(valid.identity.max()),
                  reference_accessions='|'.join(sorted(set(metadata.accession))))
    if not (metadata.reference_status == 'eligible').all():
        return result | dict(status='excluded_or_mixed_reference_context',
                             reference_context='|'.join(sorted(set(metadata.reference_status))))
    families = set(zip(metadata.type, metadata.gene_family))
    if len(families) != 1:
        return result | dict(status='ambiguous_family')
    row = metadata.iloc[0]
    best = near.sort_values('bitscore', ascending=False).iloc[0]
    return result | dict(status='homolog_candidate', type=row.type, gene_family=row.gene_family,
                         subtype=row.subtype, class_name=row.class_name, subclass=row.subclass,
                         best_identity=float(best.identity), query_coverage=float(best.query_coverage),
                         subject_coverage=float(best.subject_coverage))


def run():
    dest = OUT / 'catalog'
    if dest.exists():
        raise FileExistsError('Catalog comparison already started; preserve it')
    plan = OUT / 'CATALOG_PLAN.md'
    download = json.loads((OUT / 'catalog_download.json').read_text())
    if sha256(plan) != download['plan_sha256']:
        raise ValueError('Catalog plan changed after download')
    raw_catalog = RAW / 'catalog' / VERSION
    for name, metadata in download['files'].items():
        if sha256(raw_catalog / name) != metadata['sha256']:
            raise ValueError('Catalog snapshot changed')
    dest.mkdir()
    raw = RAW / 'catalog_search'
    raw.mkdir(exist_ok=True)
    table = pd.read_csv(raw_catalog / 'ReferenceGeneCatalog.txt', sep='\t', dtype=str, keep_default_na=False)
    required = ['refseq_protein_accession', 'genbank_protein_accession', 'type', 'subtype',
                'gene_family', 'blacklisted_taxa', 'class', 'subclass', 'product_name']
    if not set(required) <= set(table.columns):
        raise ValueError('Unrecognized catalog schema')
    by_accession = defaultdict(list)
    for index, row in table.iterrows():
        for key in ['refseq_protein_accession', 'genbank_protein_accession']:
            if row[key]:
                by_accession[row[key]].append(index)
    susceptible = {row[2] for row in special_rows(raw_catalog / 'AMRProt-susceptible.tsv')}
    suppressed = {row[1] for row in special_rows(raw_catalog / 'AMRProt-suppress.tsv') if 'salmonella' in row[0].lower()}
    reference_input = fasta(raw_catalog / 'AMRProt.fa')
    references, ref_sequences = [], {}
    with (raw / 'references.faa').open('w') as out:
        for i, (header, sequence) in enumerate(reference_input.items()):
            rid = f'ref{i:06d}'
            accession = header.split('|')[0].split(':')[0]
            rows = table.loc[sorted(set(by_accession.get(accession, [])))].copy()
            annotation = reference_classification(header, rows, susceptible, suppressed)
            references.append(dict(reference_id=rid, original_header=header, accession=accession,
                                   protein_length=len(sequence), sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                                   **annotation))
            ref_sequences[rid] = sequence
            out.write('>'+rid+'\n'+sequence+'\n')
    refs = pd.DataFrame(references).set_index('reference_id')
    refs.to_csv(dest / 'reference_metadata.csv')
    query_sequences = fasta(RAW / 'queries.faa')
    query_meta = pd.read_csv(OUT / 'query_catalog.csv')
    if set(query_meta.query_id) != set(query_sequences):
        raise ValueError('Recovered query identifiers changed')
    eligible = refs[(refs.reference_status == 'eligible') & (refs.type == 'AMR') & (refs.protein_length >= 30)]
    positive_id = eligible.sort_values(['accession', 'original_header']).index[0]
    search_sequences = dict(query_sequences)
    rng = np.random.default_rng(20261107)
    unchanged = []
    for query_id, sequence in sorted(query_sequences.items()):
        shuffled = ''.join(rng.permutation(list(sequence)))
        search_sequences['negative_'+query_id] = shuffled
        if shuffled == sequence:
            unchanged.append(query_id)
    search_sequences['positive_control'] = ref_sequences[positive_id]
    with (raw / 'search_queries.faa').open('w') as out:
        for query_id, sequence in search_sequences.items():
            out.write('>'+query_id+'\n'+sequence+'\n')
    diamond = ROOT / 'data/string_pilot/bin/diamond'
    config = dict(plan_sha256=sha256(plan), script_sha256=sha256(__file__), database_version=VERSION,
                  diamond_version=subprocess.check_output([str(diamond), 'version'], text=True).strip(),
                  diamond_sha256=sha256(diamond), input_query_sha256=sha256(RAW / 'queries.faa'),
                  query_catalog_sha256=sha256(OUT / 'query_catalog.csv'),
                  database_download_sha256=sha256(OUT / 'catalog_download.json'),
                  search_fasta_sha256=sha256(raw / 'search_queries.faa'),
                  identity=95, query_coverage=90, subject_coverage=90, evalue=1e-10,
                  seed=20261107, positive_reference_id=positive_id,
                  positive_reference_accession=refs.loc[positive_id, 'accession'],
                  negative_sequences_unchanged=unchanged, labels_used=False,
                  executable_amrfinder_run=False)
    (dest / 'config.json').write_text(json.dumps(config, indent=2))
    make = [str(diamond), 'makedb', '--in', str(raw / 'references.faa'), '-d', str(raw / 'reference'), '--threads', '2']
    blast = [str(diamond), 'blastp', '--query', str(raw / 'search_queries.faa'), '--db', str(raw / 'reference'),
             '--out', str(raw / 'hits.tsv'), '--outfmt', '6', 'qseqid', 'sseqid', 'pident', 'length', 'qlen', 'slen',
             'evalue', 'bitscore', 'qcovhsp', 'scovhsp', '--very-sensitive', '--evalue', '1e-10',
             '--max-target-seqs', '25', '--max-hsps', '1', '--threads', '2']
    (dest / 'commands.json').write_text(json.dumps([make, blast], indent=2))
    with (dest / 'diamond.log').open('w') as log:
        subprocess.run(make, check=True, stdout=log, stderr=subprocess.STDOUT)
        subprocess.run(blast, check=True, stdout=log, stderr=subprocess.STDOUT)
    hits = pd.read_csv(raw / 'hits.tsv', sep='\t', names=HIT_COLUMNS)
    positive = hits[hits.query_id == 'positive_control']
    if not ((positive.string_id == positive_id) & (positive.identity == 100)
            & (positive.query_coverage == 100) & (positive.subject_coverage == 100)).any():
        raise ValueError('Positive control did not recover its own reference')
    annotations = pd.DataFrame([classify_query(q, seq, hits, refs, ref_sequences) for q, seq in search_sequences.items()])
    annotations.to_csv(dest / 'sequence_annotations.csv', index=False)
    observed = annotations[annotations.query_id.isin(query_sequences)].set_index('query_id')
    feature_rows = []
    for feature, part in query_meta.groupby('feature'):
        rows = observed.loc[part.query_id]
        result = dict(feature=feature, n_query_sequences=len(part))
        if (rows.status == 'homolog_candidate').all() and len(set(zip(rows.type, rows.gene_family))) == 1:
            first = rows.iloc[0]
            result.update(status='homolog_candidate', type=first.type, gene_family=first.gene_family,
                          subtype=first.subtype, class_name=first.class_name, subclass=first.subclass,
                          all_sequences_exact_protein_matches=bool(rows.exact_protein_match.all()),
                          min_identity=float(rows.best_identity.min()))
        elif (rows.status == 'no_catalog_hit').all():
            result.update(status='no_catalog_hit')
        else:
            result.update(status='incomplete_or_ambiguous_catalog_evidence',
                          sequence_statuses='|'.join(sorted(set(rows.status))))
        feature_rows.append(result)
    features = pd.DataFrame(feature_rows).merge(pd.read_csv(OUT / 'candidate_mapping.csv')[['feature', 'status']].rename(
        columns={'status': 'string_mapping_status'}), on='feature', validate='one_to_one')
    features.to_csv(dest / 'feature_annotations.csv', index=False)
    negatives = annotations[annotations.query_id.str.startswith('negative_')]
    candidates = features[features.status == 'homolog_candidate']
    summary = dict(status='complete', database_version=VERSION, n_query_features=len(features),
                   n_query_sequences=len(query_sequences), n_reference_sequences=len(refs),
                   candidate_feature_types=candidates.type.value_counts().to_dict() if 'type' in candidates else {},
                   n_negative_queries=len(negatives),
                   n_negative_queries_with_threshold_hits=int((negatives.n_threshold_hits > 0).sum()),
                   n_negative_homolog_candidates=int((negatives.status == 'homolog_candidate').sum()),
                   positive_control_passed=True, executable_amrfinder_run=False,
                   labels_used=False, phenotype_resistance_inferred=False,
                   feature_status_counts=features.status.value_counts().to_dict())
    (dest / 'summary.json').write_text(json.dumps(summary, indent=2))
    (dest / 'validation.json').write_text(json.dumps(dict(status='passed', positive_control_passed=True,
        negative_control_specificity_warning=bool((negatives.n_threshold_hits > 0).any()),
        outputs_sha256={path.name: sha256(path) for path in dest.iterdir() if path.is_file()}), indent=2))
    print(json.dumps(summary), flush=True)


if __name__ == '__main__':
    run()
