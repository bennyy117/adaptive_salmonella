"""Saved validation scores grouped by original train membership signatures."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score,roc_auc_score,log_loss
from audit_thresholds import ROOT,DATA,sha256

OUT=ROOT/'results/gr1_gcn/validation_graph_audit_20261107'
STUDIES=[('AMP',42,'loss_followup_20261107/AMP'),('AMP',7,'loss_seed_recheck_20261107/AMP'),
         ('AUG',42,'loss_followup_20261107/AUG')]


def lookup(train_signature,train_y,evaluate_signature):
    tr=pd.DataFrame(dict(signature=train_signature,y=train_y))
    if not len(tr) or not np.isin(tr.y,[0,1]).all():raise ValueError('Binary training labels required')
    grouped=tr.groupby('signature').y.agg(['sum','count'])
    prior=float(tr.y.mean())
    result=[]
    for signature in evaluate_signature:
        if signature in grouped.index:
            n,pos=int(grouped.loc[signature,'count']),int(grouped.loc[signature,'sum'])
        else:n,pos=0,0
        result.append(dict(n_train_support=n,n_train_positive=pos,probability=pos/n if n else prior,
                           subgroup='seen_in_train' if n else 'not_seen_in_train'))
    return pd.DataFrame(result)


def metrics(y,p,t):
    y,p=np.asarray(y,dtype=int),np.asarray(p,dtype=float)
    called=p>=t
    tp,fp,fn,tn=[int(v.sum()) for v in [(called&(y==1)),(called&(y==0)),(~called&(y==1)),(~called&(y==0))]]
    both=len(np.unique(y))==2
    return dict(n=len(y),n_positive=int(y.sum()),tp=tp,fp=fp,fn=fn,tn=tn,
                f1=2*tp/max(2*tp+fp+fn,1) if len(y) else None,
                precision=tp/max(tp+fp,1) if len(y) else None,recall=tp/(tp+fn) if tp+fn else None,
                average_precision=float(average_precision_score(y,p)) if both else None,
                auroc=float(roc_auc_score(y,p)) if both else None,
                bce=float(log_loss(y,p,labels=[0,1])) if len(y) else None)


def run():
    if (OUT/'config.json').exists() or not (OUT/'PLAN.md').exists():raise ValueError('New output and frozen plan required')
    graph=pd.read_csv(ROOT/'results/gr1_gcn/graph_audit.csv').set_index('genome_id')
    with np.load(DATA/'graphs.npz',allow_pickle=False) as a:ids=a['genomes'].astype(str)
    assert graph.index.is_unique and set(graph.index)==set(ids)
    signature=graph.reindex(ids).graph_sha256.to_numpy(dtype=str)
    splits=json.loads((DATA/'splits.json').read_text())
    sources=[OUT/'PLAN.md',Path(__file__),DATA/'splits.json',ROOT/'results/gr1_gcn/graph_audit.csv']
    predictions=[]
    for drug,seed,relative in STUDIES:
        directory=ROOT/'results/gr1_gcn'/relative
        proof=json.loads((directory/'independent_verification.json').read_text())
        assert proof['status']=='passed' and proof['test_prediction_instances']==0
        receipt=json.loads((directory/'validation.json').read_text())
        assert sha256(directory/'predictions.csv.gz')==receipt['output_sha256']['predictions.csv.gz']
        sources += [directory/'predictions.csv.gz',directory/'config.json',directory/'independent_verification.json',DATA/f'{drug}_label.csv']
        y=pd.read_csv(DATA/f'{drug}_label.csv',index_col=0).iloc[:,0].reindex(ids).to_numpy(dtype=int)
        tr,val=[np.asarray(splits[drug][role],dtype=int) for role in ['train','val']]
        evidence=lookup(signature[tr],y[tr],signature[val])
        evidence['genome_id']=ids[val]
        evidence['graph_signature']=signature[val]
        evidence['y']=y[val]
        evidence=evidence.set_index('genome_id')
        source=pd.read_csv(directory/'predictions.csv.gz')
        part=source[source.split=='val'].copy()
        assert set(part.genome_id)==set(ids[val]) and len(part)==3*len(val)
        for rule,rows in part.groupby('rule'):
            rows=rows.set_index('genome_id').loc[ids[val]]
            np.testing.assert_array_equal(rows.y,y[val])
            block=evidence.copy()
            block['probability']=rows.probability
            block['threshold']=rows.threshold
            block['rule']=rule
            predictions.append(block.reset_index().assign(drug=drug,model_seed=seed))
        evidence['threshold']=.5;evidence['rule']='lookup_train_signature'
        predictions.append(evidence.reset_index().assign(drug=drug,model_seed=seed))
    hashes={str(p.relative_to(ROOT)):sha256(p) for p in sorted(set(sources))}
    (OUT/'config.json').write_text(json.dumps(dict(studies=STUDIES,source_sha256=hashes,test_evaluation=False,
          subgroup_definition='original graph membership signature found in original train of same drug',
          lookup_threshold=.5,lookup_fallback='original train prevalence',single_class_ap_auroc=None),indent=2))
    frame=pd.concat(predictions,ignore_index=True)
    frame['prediction']=(frame.probability>=frame.threshold).astype(int)
    frame.to_csv(OUT/'predictions.csv.gz',index=False,compression='gzip')
    records=[]
    for (drug,seed,rule),part in frame.groupby(['drug','model_seed','rule']):
        for group in ['all_validation','seen_in_train','not_seen_in_train']:
            rows=part if group=='all_validation' else part[part.subgroup==group]
            t=float(part.threshold.iloc[0])
            records.append(dict(drug=drug,model_seed=seed,rule=rule,subgroup=group,threshold=t,
                                **metrics(rows.y,rows.probability,t)))
    pd.DataFrame(records).to_csv(OUT/'metrics.csv',index=False)
    for path,expected in hashes.items():assert sha256(ROOT/path)==expected,path
    (OUT/'validation.json').write_text(json.dumps(dict(status='complete',metric_cases=len(records),
         prediction_instances=len(frame),test_prediction_instances=0,
         output_sha256={p.name:sha256(p) for p in OUT.iterdir() if p.is_file()}),indent=2))
    print(pd.DataFrame(records).to_string(index=False),flush=True)


if __name__=='__main__':run()
