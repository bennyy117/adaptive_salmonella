"""Export one existing training isolate for an academic report; no model fitting."""
from pathlib import Path
import gzip
import hashlib
import json
import zipfile
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
DATA = ROOT / 'data/gr1_gcn'
ACCESSION = 'GCA_003737005.1'
STRAIN = 'PNUSAS057436'
GENOME = ACCESSION + '_PDT000397393.1'
COMMIT = 'e32c4d159772c954339731a35130d67629238d22'
SAMPLE = OUT / ('mau_Salmonella_' + STRAIN)
SAMPLE.mkdir(exist_ok=True)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def fasta_lengths(content):
    result = {}
    current = None
    for line in content.splitlines():
        if line.startswith('>'):
            current = line[1:].split()[0]
            assert current not in result
            result[current] = 0
        elif line.strip():
            assert current is not None
            result[current] += len(line.strip())
    return result


source_zip = ROOT / 'data/string_pilot/isolates' / (ACCESSION + '.zip')
genome_zip = ROOT / 'tmp/slides39_protein_source_20261108/genome_fasta.zip'
reference_fasta = ROOT / 'data/string_pilot/99287.protein.sequences.v12.0.fa.gz'
inputs = [DATA / f for f in ['graphs.npz', 'accessory_original.npz', 'gene_protein_mapping.csv',
          'string_protein_info.txt.gz', 'string_edges.csv', 'splits.json', 'source_samples.csv', 'SAMN2GCA.txt']]
inputs += [source_zip, genome_zip, reference_fasta, ROOT / 'results/gr1_gcn/graph_audit.csv']
source_hashes = {str(f.relative_to(ROOT)): sha(f) for f in inputs}

z = np.load(DATA / 'graphs.npz', allow_pickle=False)
a = np.load(DATA / 'accessory_original.npz', allow_pickle=False)
i = list(z['genomes']).index(GENOME)
assert str(a['genomes'][i]) == GENOME
splits = json.loads((DATA / 'splits.json').read_text())
assert i in splits['AMP']['train']
# This fixed example is the lexicographically first AMP-train accession among
# the six original annotation archives, without using phenotype/predictions.
train_ids = [str(z['genomes'][j]) for j in splits['AMP']['train']]
available = sorted(f.stem for f in source_zip.parent.glob('*.zip')
                   if any(g.startswith(f.stem + '_') or g == f.stem for g in train_ids))
assert available[0] == ACCESSION

pairs = pd.read_csv(DATA / 'SAMN2GCA.txt', sep='\t', dtype=str)
pair = pairs[pairs.GenBank.eq(GENOME)]
assert len(pair) == 1
biosample = pair.iloc[0].BioSample
samples = pd.read_csv(DATA / 'source_samples.csv')
source_row = samples[samples['NCBI Accession Number'].eq(biosample)]
assert len(source_row) == 1
record = source_row.iloc[0]
assert record['WGS ID'] == STRAIN

mapping = pd.read_csv(DATA / 'gene_protein_mapping.csv')
mapping = mapping[mapping.status.eq('accepted')]
proteins = np.asarray(sorted(mapping.string_id.unique()), dtype=str)
gene_positions = {g: j for j, g in enumerate(a['genes'].astype(str))}
presence = np.asarray([a['X'][i, [gene_positions[g] for g in mapping.loc[mapping.string_id.eq(p), 'feature']]].max()
                       for p in proteins], dtype=bool)
selected = np.flatnonzero(presence)
node_ids = proteins[selected]
n = len(selected)
info = pd.read_csv(DATA / 'string_protein_info.txt.gz', sep='\t', index_col=0)
with gzip.open(reference_fasta, 'rt') as f:
    reference_lengths = fasta_lengths(f.read())
assert all(int(info.loc[p, 'protein_size']) == reference_lengths[p] for p in proteins)

audit = pd.read_csv(ROOT / 'results/gr1_gcn/graph_audit.csv').set_index('genome_id').loc[GENOME]
assert hashlib.sha256(presence.tobytes()).hexdigest() == audit.graph_sha256
start, end = map(int, z['node_ptr'][i:i+2])
x = z['x'][start:end].copy()
assert n == int(audit.n_nodes) == end - start
assert np.array_equal(x[:, 2], info.loc[node_ids, 'protein_size'].to_numpy(dtype=np.float32))

all_edges = pd.read_csv(DATA / 'string_edges.csv')
edges = all_edges[all_edges.protein1.isin(node_ids) & all_edges.protein2.isin(node_ids)
                  & all_edges.protein1.ne(all_edges.protein2)].copy()
assert len(edges) == int(audit.n_edges)
local = {p: j for j, p in enumerate(node_ids)}
u, v = edges.protein1.map(local).to_numpy(), edges.protein2.map(local).to_numpy()
degree = np.bincount(np.r_[u, v], minlength=n)
scores = edges.combined_score.to_numpy(dtype=np.float32)
totals = np.bincount(np.r_[u, v], weights=np.r_[scores, scores], minlength=n)
mean_scores = np.divide(totals, degree, out=np.zeros(n), where=degree > 0)
assert np.array_equal(x[:, 0], degree.astype(np.float32))
assert np.array_equal(x[:, 1], mean_scores.astype(np.float32))
assert int((degree == 0).sum()) == int(audit.n_isolated)

with zipfile.ZipFile(source_zip) as f:
    for target, suffix in [('protein.faa', '/protein.faa'), ('genomic.gff', '/genomic.gff'),
                           ('assembly_data_report.jsonl', '/assembly_data_report.jsonl')]:
        member = next(p for p in f.namelist() if p.endswith(suffix))
        raw = f.read(member)
        (SAMPLE / target).write_bytes(raw)
        assert sha(SAMPLE / target) == hashlib.sha256(raw).hexdigest()
with zipfile.ZipFile(genome_zip) as f:
    member = next(p for p in f.namelist() if p.endswith('_genomic.fna'))
    raw = f.read(member)
    (SAMPLE / 'genomic.fna').write_bytes(raw)
    assert sha(SAMPLE / 'genomic.fna') == hashlib.sha256(raw).hexdigest()
genome_records = fasta_lengths((SAMPLE / 'genomic.fna').read_text())
protein_records = fasta_lengths((SAMPLE / 'protein.faa').read_text())
assembly = json.loads((SAMPLE / 'assembly_data_report.jsonl').read_text().splitlines()[0])
assert assembly['accession'] == ACCESSION
assert assembly['assemblyInfo']['biosample']['accession'] == biosample
assert assembly['organism']['infraspecificNames']['strain'] == STRAIN
assert len(genome_records) == int(assembly['assemblyStats']['numberOfContigs'])
assert sum(genome_records.values()) == int(assembly['assemblyStats']['totalSequenceLength'])

node_table = pd.DataFrame(dict(node_index=np.arange(n), string_protein_id=node_ids,
    preferred_name=info.loc[node_ids, 'preferred_name'].to_numpy(),
    degree=x[:, 0].astype(int), mean_incident_string_combined_score=x[:, 1],
    reference_protein_length_aa=x[:, 2].astype(int)))
node_table.to_csv(SAMPLE / 'node_features.csv', index=False)
edges.insert(0, 'node_u', u)
edges.insert(1, 'node_v', v)
edges.to_csv(SAMPLE / 'edges.csv', index=False)
present_genes = a['genes'].astype(str)[a['X'][i].astype(bool)]
pd.DataFrame({'feature': present_genes, 'presence': 1}).to_csv(SAMPLE / 'present_accessory_genes.csv', index=False)
mapping[mapping.feature.isin(present_genes)][['feature', 'string_id', 'preferred_name']].to_csv(SAMPLE / 'gene_protein_mapping.csv', index=False)
examples = node_table[node_table.preferred_name.isin(['yaaH', 'ileS', 'rihC'])]
assert len(examples) == 3
examples.to_csv(SAMPLE / 'protein_length_examples.csv', index=False)

indptr_offset = int(z['node_ptr'][i]) + i
edge_start, edge_end = map(int, z['edge_ptr'][i:i+2])
adj_indptr = z['indptr'][indptr_offset:indptr_offset+n+1]
adj_indices = z['columns'][edge_start:edge_end]
adj_values = z['values'][edge_start:edge_end]
assert len(adj_values) == len(edges)*2+n
assert int(adj_indptr[-1]) == len(adj_values)
np.savez_compressed(SAMPLE / 'graph.npz', x_raw=x, string_protein_ids=node_ids,
    adj_indptr=adj_indptr, adj_indices=adj_indices, adj_values=adj_values,
    edge_index=np.asarray([u, v]), edge_combined_score=scores)

meta = dict(strain=STRAIN, organism='Salmonella enterica', serotype=record['Serotype'],
    serotype_source='original source_samples.csv', cohort_genome_id=GENOME,
    assembly_accession=ACCESSION, biosample_accession=biosample, collection_year=int(record['Data Year']),
    demonstration_split='AMP train', selection_rule='first available original annotation accession in AMP train, lexical order',
    n_genome_contigs=len(genome_records), genome_length_bp=sum(genome_records.values()),
    n_protein_fasta_records=len(protein_records), n_present_accessory_columns=len(present_genes),
    n_graph_nodes=n, n_graph_edges=len(edges), n_isolated_nodes=int(audit.n_isolated),
    n_all_mapped_reference_proteins=len(proteins),
    features=['degree', 'mean incident STRING combined score', 'STRING reference protein length (aa)'],
    protein_length_field='protein_size', protein_length_reference='STRING v12.0, taxon 99287, LT2',
    per_isolate_protein_lengths_used_by_current_model=False,
    node_feature_scaling='raw values exported; current training uses z-score fitted only on train nodes',
    assembly_url=f'https://www.ncbi.nlm.nih.gov/datasets/genome/{ACCESSION}/',
    biosample_url=f'https://www.ncbi.nlm.nih.gov/biosample/{biosample}/',
    string_info_url='https://stringdb-downloads.org/download/protein.info.v12.0/99287.protein.info.v12.0.txt.gz',
    string_field_documentation='https://string-db.org/help/database/',
    source_commit=COMMIT)
(SAMPLE / 'metadata.json').write_text(json.dumps(meta, ensure_ascii=False, indent=2)+'\n')

readme = f'''# Một mẫu dữ liệu Salmonella để đối chiếu báo cáo

Mẫu **{STRAIN}**, assembly **{ACCESSION}**, BioSample **{biosample}**.
Serotype theo bảng dữ liệu bài báo: **{record['Serotype']}**, năm **{meta['collection_year']}**.
ID trong cohort: `{GENOME}`. Mẫu thuộc **train AMP**.
Mẫu được chọn theo accession, không chọn theo kháng thuốc hoặc kết quả dự đoán.

## Các tệp

- `genomic.fna`: FASTA genome NCBI, {len(genome_records)} contig, {sum(genome_records.values()):,} bp.
- `protein.faa`: FASTA protein NCBI của mẫu, {len(protein_records):,} bản ghi.
- `genomic.gff`: chú giải genome từ cùng archive NCBI đã dùng trong dự án.
- `assembly_data_report.jsonl`: metadata NCBI nguồn, giữ nguyên nội dung.
- `node_features.csv`: {n} node với đúng ba feature thô của graph đã lưu.
- `edges.csv`: {len(edges):,} cạnh STRING giữa các node hiện diện, mỗi cạnh một dòng như dữ liệu nguồn. Điểm cạnh là STRING combined score.
- `graph.npz`: feature thô và adjacency đã chuẩn hóa đối xứng có self-loop, đọc bằng NumPy với `allow_pickle=False`.
- `present_accessory_genes.csv`: {len(present_genes):,} cột accessory hiện diện trong ma trận gốc.
- `gene_protein_mapping.csv`: các gene hiện diện đã có ánh xạ chấp nhận vào STRING.
- `protein_length_examples.csv`: ba ví dụ yaaH, ileS, rihC.
- `metadata.json`, `manifest.json`: nguồn, cách xuất và hash kiểm chứng.

## Chiều dài protein trong mô hình lấy ở đâu?

Code đọc cột `protein_size` từ tệp `99287.protein.info.v12.0.txt.gz`, thuộc STRING v12.0 của Salmonella enterica serovar Typhimurium LT2, taxon 99287. Trường này là số axit amin, theo [tài liệu STRING](https://string-db.org/help/database/).

Gene được ánh xạ vào STRING protein ID, rồi tra chiều dài protein tham chiếu tương ứng. Vì vậy cùng một STRING ID dùng cùng chiều dài giữa các mẫu. Mô hình hiện tại **chưa dùng chiều dài allele/protein đo riêng trên từng chủng**, dù gói này có kèm FASTA protein của mẫu để thầy đối chiếu. Giá trị trong `node_features.csv` là trước chuẩn hóa. Khi huấn luyện, mô hình z-score theo mean/std của node trong train.

Ví dụ trong chính graph của mẫu: yaaH (`99287.STM0009`) dài 188 aa, ileS (`99287.STM0046`) dài 944 aa và rihC (`99287.STM0051`) dài 306 aa, đều là chiều dài tham chiếu STRING.

## Nguồn

- [NCBI assembly {ACCESSION}]({meta['assembly_url']})
- [NCBI BioSample {biosample}]({meta['biosample_url']})
- [Tệp protein info STRING v12.0]({meta['string_info_url']})
- [Dữ liệu bài báo tại commit cố định](https://github.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/tree/{COMMIT})

Gói này minh họa một mẫu đã có trong dữ liệu. Không huấn luyện, dự đoán hoặc đánh giá mô hình mới khi xuất gói.
'''
(SAMPLE / 'README_VI.md').write_text(readme)

assert all(sha(ROOT / f) == value for f, value in source_hashes.items())
manifest = dict(status='verified',source_sha256=source_hashes,
    checks=dict(amp_training_membership=True,metadata_accessions_and_strain=True,
        genome_contig_count_and_length=True,reference_lengths_match_string_fasta=810,
        sample_membership_signature=True,raw_node_features_replayed=n,raw_edges_replayed=len(edges),
        normalized_adjacency_entries=len(adj_values),source_files_unchanged=True,
        new_training_runs=0,new_prediction_instances=0),
    files={f.name: dict(bytes=f.stat().st_size, sha256=sha(f)) for f in sorted(SAMPLE.iterdir()) if f.is_file() and f.name != 'manifest.json'})
(SAMPLE / 'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
zip_path = OUT / (SAMPLE.name+'.zip')
with zipfile.ZipFile(zip_path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as f:
    for source in sorted(SAMPLE.iterdir()):
        if source.is_file(): f.write(source,arcname=SAMPLE.name+'/'+source.name)
with zipfile.ZipFile(zip_path) as f:
    assert f.testzip() is None
    for name, details in manifest['files'].items():
        assert hashlib.sha256(f.read(SAMPLE.name+'/'+name)).hexdigest() == details['sha256']
(OUT / 'sample_summary.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(dict(status='verified',sample=GENOME,n_nodes=n,n_edges=len(edges),
    reference_lengths_verified=810,genome_bp=sum(genome_records.values()),
    protein_fasta_records=len(protein_records),zip=str(zip_path),zip_bytes=zip_path.stat().st_size),ensure_ascii=False))
