"""Audit metadata and saved predictions; no sequence processing or model fitting."""
import csv
import hashlib
import json
import math
import urllib.parse
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'data/gr1_gcn'
RESULTS = ROOT / 'results/gr1_gcn'
OUT = Path(__file__).resolve().parent
TMP = ROOT / 'tmp/label_audit_20261110'
COMMIT = 'e32c4d159772c954339731a35130d67629238d22'
BASE = 'https://raw.githubusercontent.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/' + COMMIT + '/'
DRUGS = ('AMP', 'AUG', 'AXO', 'CHL', 'FOX')


def read(path, delimiter=','):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def verify_source(item):
    local, remote = item
    url = BASE + urllib.parse.quote(remote)
    remote_bytes = urllib.request.urlopen(url, timeout=25).read()
    local_bytes = local.read_bytes()
    assert remote_bytes == local_bytes, ('Pinned source differs', remote)
    return dict(path=str(local.relative_to(ROOT)), url=url,
                sha256=hashlib.sha256(local_bytes).hexdigest(), remote_byte_match=True)


files = [(DATA / 'source_samples.csv', 'data/data acquisition/Salmonella_resistance_data_samples.csv'),
         (DATA / 'SAMN2GCA.txt', 'data/data acquisition/SAMN2GCA.txt')]
files += [(DATA / f'{drug}_label.csv', f'data/csv/{drug}/{drug}_label.csv') for drug in DRUGS]
with ThreadPoolExecutor(max_workers=4) as pool:
    sources = list(pool.map(verify_source, files))

pairs = read(DATA / 'SAMN2GCA.txt', '\t')
mapping = {r['BioSample']: r['GenBank'] for r in pairs}
assert len(mapping) == len(set(mapping.values())) == len(pairs) == 1167
samples = read(DATA / 'source_samples.csv')
assert len(samples) == 1167
assert len({r['NCBI Accession Number'] for r in samples}) == 1167
assert set(r['NCBI Accession Number'] for r in samples) == set(mapping)
source_by_genome = {mapping[r['NCBI Accession Number']]: r for r in samples}

criteria = {'AMP': (8, 32), 'AUG': (8, 32), 'AXO': (1, 4), 'CHL': (8, 32), 'FOX': (8, 32)}
summary, mic_audit = [], []
for drug in DRUGS:
    labels = read(DATA / f'{drug}_label.csv')
    assert len(labels) == len({r[''] for r in labels}) == 1167
    assert set(r[''] for r in labels) == set(source_by_genome)
    labels_by_genome = {r['']: int(float(r['label'])) for r in labels}
    cross = Counter()
    source_categories = Counter()
    for genome, label in labels_by_genome.items():
        category = source_by_genome[genome][drug + ' Concl']
        assert category in ('S', 'I', 'R') and label in (0, 1)
        source_categories[category] += 1
        cross[f'{label}_{category}'] += 1
        assert label == int(category != 'S'), (drug, 'binary target mismatch')
    smax, rmin = criteria[drug]
    mismatches = 0
    for row in samples:
        value = float(row[drug + ' Rslt'])
        candidate = 'S' if value <= smax else 'R' if value >= rmin else 'I'
        mismatches += candidate != row[drug + ' Concl']
    assert mismatches == 0

    pred_path = RESULTS / f'classification_{drug}_test_predictions.csv'
    pred = read(pred_path)
    assert len(pred) == len({r['genome_id'] for r in pred}) == 234
    cells = {f'{c}_{p}': 0 for c in ('S', 'I', 'R') for p in (0, 1)}
    for row in pred:
        genome = row['genome_id']
        assert float(row['y']) == labels_by_genome[genome]
        predicted = int(row['prediction'])
        assert predicted == int(float(row['probability']) >= .5)
        cells[f'{source_by_genome[genome][drug + " Concl"]}_{predicted}'] += 1
    totals = {c: cells[f'{c}_0'] + cells[f'{c}_1'] for c in ('S', 'I', 'R')}
    npos = totals['I'] + totals['R']
    summary.append(dict(drug=drug, source_S=source_categories['S'], source_I=source_categories['I'],
                        source_R=source_categories['R'], source_binary_positive=source_categories['I']+source_categories['R'],
                        matched_labels=len(labels), label_mismatches=0, label_crosstab=dict(cross),
                        n=234, test_S=totals['S'], test_I=totals['I'], test_R=totals['R'], **cells,
                        fnr_nonS=(cells['I_0']+cells['R_0'])/npos,
                        fpr_S=cells['S_1']/totals['S'],
                        R_to_pred0_rate=cells['R_0']/totals['R'],
                        VME_RS_protocol=cells['R_0']/totals['R'],
                        ME_RS_protocol=cells['S_1']/totals['S'],
                        ME_unresolved_lower=0, ME_unresolved_upper=cells['S_1']/totals['S'],
                        RS_evaluated_n=totals['R']+totals['S'], excluded_I=totals['I'],
                        cdc_rule_source_mismatches=mismatches))
    sources.append(dict(path=str(pred_path.relative_to(ROOT)), sha256=hashlib.sha256(pred_path.read_bytes()).hexdigest()))

    reg_path = RESULTS / f'regression_{drug}_test_predictions.csv'
    reg = read(reg_path)
    assert len(reg) == len({r['genome_id'] for r in reg}) == 234
    assert {r['genome_id'] for r in reg} == {r['genome_id'] for r in pred}
    invalid = Counter()
    values = []
    for row in reg:
        genome = row['genome_id']
        assert float(row['MIC']) == float(source_by_genome[genome][drug+' Rslt'])
        value = float(row['prediction_MIC'])
        values.append(value)
        if not math.isfinite(value) or value <= 0:
            invalid[source_by_genome[genome][drug+' Concl']] += 1
    mic_audit.append(dict(drug=drug,n=234,invalid_total=sum(invalid.values()),
                          invalid_S=invalid['S'],invalid_I=invalid['I'],invalid_R=invalid['R'],
                          min_prediction=min(values),max_prediction=max(values),
                          raw_MEs_VMEs='Not calculated: retain continuous-MIC interpretation and censoring issues'))
    sources.append(dict(path=str(reg_path.relative_to(ROOT)), sha256=hashlib.sha256(reg_path.read_bytes()).hexdigest()))

result = dict(as_of='2026-11-10',source_commit=COMMIT,
              scope='Metadata and saved prediction audit only. No embedding or model training.',
              matched_genomes=1167, label_comparisons=5835, label_mismatches=0,
              verified_mapping='0=S; 1=I or R. AMP and AXO contain no source I in this cohort.',
              conditional_RS_protocol='Decode saved 0 as S and 1 as R only for R/S-subset evaluation; exclude reference I. This does not recover a native S/I/R output.',
              unresolved_ME='Under the original 1=I/R output, exact S-to-R errors are not identified; S-to-1 is an upper bound.',
              original_breakpoint_edition='Not established. Agreement with a current public table is not proof of the historical edition.',
              cdc_reference=dict(url='https://www.cdc.gov/narms/about/antibiotics-tested.html',page_date='2025-02-27',
                                 criteria=criteria,AUG_scalar_assumption='Amoxicillin component of the 2:1 combination; not independently established by the scalar CSV.'),
              summary=summary,mic_audit=mic_audit,sources=sources)
(OUT / 'LABEL_AUDIT.json').write_text(json.dumps(result,ensure_ascii=False,indent=2))
print(json.dumps(dict(matched_labels=5835,source_files_byte_verified=7,
                     test=[{k:r[k] for k in ('drug','test_R','test_I','R_0','I_0','I_1','VME_RS_protocol','ME_RS_protocol')} for r in summary],
                     invalid_MIC_predictions=mic_audit),ensure_ascii=False,indent=2))
