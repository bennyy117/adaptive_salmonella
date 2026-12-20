"""Reconcile saved aggregate metrics with saved per-sample predictions and AST labels."""
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
BASE = ROOT / 'results/gr1_gcn'
OLD = json.loads((ROOT/'tmp/research_embeddings_20261110/analysis.json').read_text())
LABEL_AUDIT = json.loads((ROOT/'reports/44_label_audit_20261110/LABEL_AUDIT.json').read_text())
for s in LABEL_AUDIT['sources']:
    assert hashlib.sha256((ROOT/s['path']).read_bytes()).hexdigest() == s['sha256'], s['path']


@lru_cache(None)
def read(relative):
    path = ROOT / relative
    opener = gzip.open if relative.endswith('.gz') else open
    with opener(path, 'rt', newline='') as f:
        return list(csv.DictReader(f))


pairs = {}
with (ROOT/'data/gr1_gcn/SAMN2GCA.txt').open() as f:
    for row in csv.DictReader(f, delimiter='\t'):
        pairs[row['BioSample']] = row['GenBank']
source = {pairs[r['NCBI Accession Number']]: r for r in read('data/gr1_gcn/source_samples.csv')}
signatures = {r['genome_id']:r['graph_sha256'] for r in read('results/gr1_gcn/graph_audit.csv')}
splits = read('results/gr1_gcn/splits.csv')
train_sigs = {drug:{signatures[r['genome_id']] for r in splits if r['drug']==drug and r['split']=='train'} for drug in ('AMP','AUG','AXO','CHL','FOX')}
paths_used = set()


def load(path):
    paths_used.add(path)
    return read(path)


def matches(rows, fields):
    return [r for r in rows if all(str(r.get(k,'')) == str(v) for k,v in fields.items())]


def get_predictions(path, metric):
    parent = str(Path(path).parent)
    fields = {}
    if path.endswith('/classification_audit.csv'):
        return load(f'results/gr1_gcn/classification_{metric["drug"]}_test_predictions.csv')
    if '/diagnostics/' in path:
        rows = matches(load('results/gr1_gcn/diagnostics/diagnostic_predictions.csv'), {'drug':metric['drug'],'split':metric.get('split','test')})
        if 'stratum' in metric:
            seen = metric['stratum'] == 'seen_in_train'
            rows = [r for r in rows if (signatures[r['genome_id']] in train_sigs[metric['drug']]) == seen]
        return rows
    if any(x in path for x in ('input_probe_20261107','full_catalog_20261107','recovered_amr_probe_20261107')):
        fields = {k:metric[k] for k in ('drug','representation','label_scheme','fold') if metric.get(k) is not None and metric.get(k)!=''}
        return matches(load(parent+'/oof_predictions.csv.gz'), fields)
    if '/identity_pilot_20261108/' in path:
        fields = {k:metric[k] for k in ('variant','split','rule') if metric.get(k)}
        raw = parent + ('/threshold_predictions.csv.gz' if 'rule' in fields else '/predictions_train_val.csv')
        return matches(load(raw),fields)
    if '/identity_presence_control_20261108/' in path:
        return matches(load(parent+'/predictions_train_val.csv'),{'split':metric['split']})
    if '/loss_pilot/' in path:
        return matches(load(parent+'/predictions_train_val.csv'),{k:metric[k] for k in ('variant','split')})
    if '/loss_followup_20261107/' in path:
        raw=f'results/gr1_gcn/loss_followup_20261107/{metric["drug"]}/predictions.csv.gz'
        return matches(load(raw),{k:metric[k] for k in ('drug','split','rule')})
    if '/loss_seed_recheck_20261107/' in path:
        seed=metric.get('model_seed','7')
        folder='loss_followup_20261107' if seed=='42' else 'loss_seed_recheck_20261107'
        return matches(load(f'results/gr1_gcn/{folder}/{metric["drug"]}/predictions.csv.gz'),{k:metric[k] for k in ('drug','split','rule')})
    if '/validation_graph_audit_20261107/' in path:
        fields={k:metric[k] for k in ('drug','model_seed','rule')}
        if metric['subgroup'] != 'all_validation':
            fields['subgroup']=metric['subgroup']
        return matches(load(parent+'/predictions.csv.gz'),fields)
    raise ValueError(('Unknown metric source',path))


cases=[]
for s in OLD['sources']:
    if not s['id'].startswith('S'):
        continue
    assert hashlib.sha256((ROOT/s['path']).read_bytes()).hexdigest()==s['sha256'],s['path']
    metrics=read(s['path'])
    for i,m in enumerate(metrics,2):
        old=next(r for r in OLD['saved_metrics'] if r['source_id']==s['id'] and r['source_row']==i)
        result={**old,'metric_path':s['path']}
        rows=get_predictions(s['path'],m)
        assert len(rows)==int(float(m['n'])),(s['path'],i,'n',len(rows),m['n'])
        assert len({r['genome_id'] for r in rows})==len(rows),(s['path'],i,'duplicate IDs')
        if m.get('label_scheme')=='permuted':
            control=dict(tp=0,fp=0,fn=0,tn=0)
            for row in rows:
                y=int(float(row['y']));prediction=int(float(row['probability'])>=float(m['threshold']))
                control[{(1,1):'tp',(0,1):'fp',(1,0):'fn',(0,0):'tn'}[y,prediction]]+=1
            assert all(control[k]==int(float(m[k])) for k in control),(s['path'],i,'permuted confusion')
            result.update(status='label_permuted_not_clinical',n_S=None,n_I=None,n_R=None,
                          VME_RS=None,ME_RS=None,excluded_I=None,n_RS=None,permuted_confusion_verified=True)
            cases.append(result)
            continue
        drug=old['drug']
        threshold=float(m['threshold'])
        cells={f'{c}_{p}':0 for c in ('S','I','R') for p in (0,1)}
        binary=dict(tp=0,fp=0,fn=0,tn=0)
        for row in rows:
            category=source[row['genome_id']][drug+' Concl']
            y=int(float(row['y']))
            assert y==int(category!='S'),(s['path'],i,'source label')
            prediction=int(float(row['probability'])>=threshold)
            if row.get('threshold'):
                assert abs(float(row['threshold'])-threshold)<1e-12
            if row.get('prediction') is not None:
                assert prediction==int(row['prediction']),(s['path'],i,'stored decision')
            cells[f'{category}_{prediction}']+=1
            binary[{(1,1):'tp',(0,1):'fp',(1,0):'fn',(0,0):'tn'}[y,prediction]]+=1
        assert all(binary[k]==int(float(m[k])) for k in binary),(s['path'],i,'confusion matrix',binary)
        nS=cells['S_0']+cells['S_1'];nI=cells['I_0']+cells['I_1'];nR=cells['R_0']+cells['R_1']
        result.update(status='matched_individual_predictions',n_S=nS,n_I=nI,n_R=nR,**cells,
                      VME_RS=cells['R_0']/nR if nR else None,
                      ME_RS=cells['S_1']/nS if nS else None,excluded_I=nI,n_RS=nS+nR)
        cases.append(result)

assert len(cases)==486
source_counts=Counter(r['status'] for r in cases)

# Study only the equality of saved input signatures, not genetic distances.
groups=defaultdict(list)
for genome,sig in signatures.items():
    groups[sig].append(genome)
collision=[]
for drug in ('AMP','AUG','AXO','CHL','FOX'):
    for split in ('all','train','val','test'):
        ids=set(signatures) if split=='all' else {r['genome_id'] for r in splits if r['drug']==drug and r['split']==split}
        g=defaultdict(list)
        for genome in ids:
            g[signatures[genome]].append(source[genome][drug+' Concl'])
        binary_conflicts=0;binary_min_errors=0;sir_conflicts=0;sir_min_errors=0
        for labels in g.values():
            c=Counter(labels);neg=c['S'];pos=c['I']+c['R']
            binary_conflicts+=bool(neg and pos);binary_min_errors+=min(neg,pos)
            sir_conflicts+=len(c)>1;sir_min_errors+=len(labels)-max(c.values())
        collision.append(dict(drug=drug,split=split,n=len(ids),unique_memberships=len(g),
                              duplicate_memberships=sum(len(x)>1 for x in g.values()),
                              conflicting_binary_groups=binary_conflicts,min_binary_errors=binary_min_errors,
                              conflicting_SIR_groups=sir_conflicts,min_SIR_errors=sir_min_errors))

sources=[]
metric_paths={s['path'] for s in OLD['sources'] if s['id'].startswith('S')}
references={'results/gr1_gcn/graph_audit.csv','results/gr1_gcn/splits.csv',
            'data/gr1_gcn/source_samples.csv','data/gr1_gcn/SAMN2GCA.txt',
            'tmp/research_embeddings_20261110/analysis.json',
            'reports/44_label_audit_20261110/LABEL_AUDIT.json'}
for path in sorted(paths_used | metric_paths | references):
    sources.append(dict(path=path,sha256=hashlib.sha256((ROOT/path).read_bytes()).hexdigest()))
data=dict(as_of='2026-11-10',scope='Reanalysis of saved predictions, no training or sequence encoding.',
          convention='R/S protocol: decode 0=S,1=R for evaluation and exclude reference I. Original target remains S versus I/R.',
          metric_records=486,status_counts=dict(source_counts),
          cases=cases,collision=collision,
          input_signature_summary=dict(n=len(signatures),unique=len(groups),duplicate_groups=sum(len(g)>1 for g in groups.values()),
                                       samples_in_duplicate_groups=sum(len(g) for g in groups.values() if len(g)>1)),
          sources=sources)
(OUT/'ALL_CASES_AUDIT.json').write_text(json.dumps(data,ensure_ascii=False,indent=2))
print(json.dumps(dict(status_counts=source_counts,zero_R_cases=sum(r.get('n_R')==0 for r in cases),
                     input_signatures=data['input_signature_summary'],
                     collision_all=[r for r in collision if r['split']=='all']),ensure_ascii=False,indent=2))
