"""Bounded, phenotype-blind exact-locus owner lookup into the original cohort."""
from pathlib import Path
import hashlib
import json
import re
import time
from datetime import datetime, timezone
from urllib.parse import urlencode
from urllib.request import Request, urlopen
import numpy as np
import pandas as pd
from gff import read_archive, parse_records

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
RAW = DATA / "query_recovery_20261107"
OUT = ROOT / "results/gr1_gcn/query_recovery_20261107"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


class Cache:
    def __init__(self):
        (RAW / "http").mkdir(parents=True, exist_ok=True)
        self.last = 0.0
        self.log = []

    def get(self, url, binary_path=None):
        key = hashlib.sha256(url.encode()).hexdigest()
        path = binary_path or RAW / "http" / (key+".json")
        if path.exists():
            self.log.append(dict(url=url, path=str(path.relative_to(ROOT)), cached=True,
                                 bytes=path.stat().st_size, sha256=sha256(path)))
            return path.read_bytes()
        path.parent.mkdir(parents=True, exist_ok=True)
        for attempt in range(2):
            if url.startswith(EUTILS):
                time.sleep(max(0, .55-(time.monotonic()-self.last)))
                self.last = time.monotonic()
            try:
                req = Request(url, headers={"User-Agent": "salmonella-query-recovery/1.0"})
                with urlopen(req, timeout=20) as response:
                    content = response.read(25_000_001)
                    if len(content) > 25_000_000:
                        raise ValueError("Response exceeds bounded pilot size")
                temporary = path.with_suffix(path.suffix+".part")
                temporary.write_bytes(content)
                temporary.replace(path)
                self.log.append(dict(url=url, path=str(path.relative_to(ROOT)), cached=False,
                                     retrieved_utc=datetime.now(timezone.utc).isoformat(),
                                     bytes=len(content), sha256=sha256(path)))
                return content
            except Exception as error:
                self.log.append(dict(url=url, attempt=attempt+1, error=type(error).__name__+": "+str(error)))
                if attempt == 1:
                    raise
                time.sleep(1)

    def eutils(self, method, parameters):
        return json.loads(self.get(EUTILS+method+"?"+urlencode({**parameters, 'retmode': 'json',
                                                            'tool': 'salmonella_query_recovery'})))


def choose_source(summary, feature, source_rows, matrix, gene_column):
    accepted, all_assemblies = set(), set()
    for uid in summary.get("result", {}).get("uids", []):
        row = summary["result"][str(uid)]
        accession = row.get("synonym", {}).get("genbank") or row.get("assemblyaccession", "")
        if not accession.startswith("GCA_"):
            continue
        all_assemblies.add(accession)
        if accession in source_rows and matrix[source_rows[accession], gene_column]:
            accepted.add(accession)
    if len(accepted) != 1:
        return None, sorted(all_assemblies)
    return next(iter(accepted)), sorted(all_assemblies)


def run():
    if not (OUT / "LOCUS_LOOKUP_PLAN.md").exists() or (OUT / "lookup_config.json").exists():
        raise ValueError("Frozen lookup plan required; do not overwrite a run")
    with np.load(DATA / "accessory_original.npz", allow_pickle=False) as a:
        x, genes, ids = a['X'], a['genes'].astype(str), a['genomes'].astype(str)
    mapping = pd.read_csv(DATA / "gene_protein_mapping.csv").set_index('feature').reindex(genes)
    q = pd.read_csv(ROOT / "results/string_pilot/query_provenance.csv")
    source_rows = {re.search(r'GCA_\d+\.\d+', value).group(): i for i, value in enumerate(ids)}
    six = [source_rows[s] for s in sorted(q.accession.unique())]
    present = x[six].any(axis=0)
    locus_like = np.array([bool(re.fullmatch(r'[A-Z][A-Z0-9]{1,}_[0-9]+', gene)) for gene in genes])
    candidates = sorted(genes[(mapping.status.to_numpy() == 'no_query_sequence') & present & locus_like])
    prefix_first = {}
    for feature in candidates:
        prefix_first.setdefault(feature.rsplit('_', 1)[0], feature)
    targets = sorted(prefix_first.values())[:12]
    jobs = [('preflight_control', 'GXP82_000609')]+[('fixed_pilot', feature) for feature in targets]
    config = dict(plan_sha256=sha256(OUT / 'LOCUS_LOOKUP_PLAN.md'),
                  script_sha256=sha256(__file__), gff_parser_sha256=sha256(Path(__file__).with_name('gff.py')),
                  targets=[dict(role=role, feature=feature) for role, feature in jobs],
                  selection_uses_phenotype=False, source_cohort_genomes=len(ids))
    (OUT / 'lookup_config.json').write_text(json.dumps(config, indent=2))
    cache, audit, valid_sources = Cache(), [], []
    gene_index = {gene: i for i, gene in enumerate(genes)}
    for role, feature in jobs:
        record = dict(role=role, feature=feature)
        try:
            search = cache.eutils('esearch.fcgi', dict(db='nuccore', term=feature+'[All Fields]', retmax=5))
            result = search.get('esearchresult', {})
            record['n_nuccore_results'] = int(result.get('count', 0))
            if not 0 < record['n_nuccore_results'] <= 5:
                record['status'] = 'no_or_excess_search_results'
                continue
            link = cache.eutils('elink.fcgi', dict(dbfrom='nuccore', db='assembly',
                                                  id=','.join(map(str, result['idlist']))))
            assembly_uids = sorted({str(uid) for entry in link.get('linksets', [])
                                    for db in entry.get('linksetdbs', []) if db.get('dbto') == 'assembly'
                                    for uid in db.get('links', [])})
            if not assembly_uids:
                record['status'] = 'no_assembly_link'
                continue
            summary = cache.eutils('esummary.fcgi', dict(db='assembly', id=','.join(assembly_uids)))
            accession, assemblies = choose_source(summary, feature, source_rows, x, gene_index[feature])
            record['linked_assemblies'] = '|'.join(assemblies)
            if accession is None:
                record['status'] = 'no_unique_present_source_cohort_assembly'
                continue
            record['accession'] = accession
            path = RAW / 'isolates' / (accession+'.zip')
            query = urlencode([('include_annotation_type', 'PROT_FASTA'), ('include_annotation_type', 'GENOME_GFF')])
            url = 'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+accession+'/download?'+query
            cache.get(url, path)
            gff, proteins = read_archive(path, accession)
            records, _, _ = parse_records(gff, proteins)
            matches = [row for row in records if feature in row['literal_locus_tags']]
            if len(matches) != 1 or matches[0]['issues']:
                record['status'] = 'literal_locus_missing_ambiguous_or_unusable'
                record['n_literal_cds_matches'] = len(matches)
                continue
            record.update(status='literal_source_verified', protein_id=matches[0]['protein_id'],
                          protein_length=len(matches[0]['sequence']),
                          sequence_sha256=matches[0]['sequence_sha256'], archive_sha256=sha256(path))
            valid_sources.append(accession)
        except Exception as error:
            record.update(status='lookup_error', error=type(error).__name__+': '+str(error))
        finally:
            audit.append(record)
            pd.DataFrame(audit).to_csv(OUT / 'locus_lookup.csv', index=False)
            (OUT / 'http_provenance.json').write_text(json.dumps(cache.log, indent=2))
            print(json.dumps(record), flush=True)
    result = dict(status='complete', verified_source_accessions=sorted(set(valid_sources)),
                  n_attempted=len(audit), n_verified=sum(row.get('status') == 'literal_source_verified' for row in audit),
                  locus_lookup_sha256=sha256(OUT / 'locus_lookup.csv'),
                  public_lookup_zero_is_not_absence=True)
    (OUT / 'lookup_validation.json').write_text(json.dumps(result, indent=2))
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    run()
