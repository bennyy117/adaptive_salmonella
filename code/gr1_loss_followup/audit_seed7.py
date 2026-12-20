"""Same frozen threshold controls for the paired AMP model-seed7 experiment."""
from pathlib import Path
import argparse
import hashlib
import json

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score, log_loss

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'data/gr1_gcn'
OUT = ROOT / 'results/gr1_gcn/loss_seed_recheck_20261107'
DRUGS = ['AMP']


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1048576),b''):
            h.update(block)
    return h.hexdigest()


def thresholds(train_labels):
    labels = np.asarray(train_labels,dtype=float)
    if not len(labels) or not np.isin(labels,[0,1]).all() or not 0<labels.mean()<1:
        raise ValueError('Train labels must be nonconstant binary labels')
    return {'native_050':.5,'native_train_prior':float(labels.mean()),'weighted_050':.5}


def validate_rows(prediction,ids,splits,labels):
    if set(prediction.split) != {'train','val'} or set(prediction.variant) != {'native_seed7','weighted_seed7'}:
        raise ValueError('Exactly native/weighted train/validation predictions are required')
    if prediction[['variant','split','genome_id']].duplicated().any():
        raise ValueError('Repeated prediction')
    p = prediction.probability.to_numpy()
    if not np.isfinite(p).all() or not ((p>=0)&(p<=1)).all():
        raise ValueError('Invalid probability')
    for (_,split),part in prediction.groupby(['variant','split']):
        expected = ids[np.asarray(splits[split],dtype=int)]
        if set(part.genome_id) != set(expected) or len(part)!=len(expected):
            raise ValueError('Prediction IDs differ from permitted split')
        if set(part.genome_id)&set(ids[np.asarray(splits['test'],dtype=int)]):
            raise ValueError('Test prediction is forbidden')
        np.testing.assert_array_equal(part.y,labels.reindex(part.genome_id).to_numpy(dtype=int))


def score(y,p,threshold):
    y,p = np.asarray(y,dtype=int),np.asarray(p,dtype=float)
    called = p>=threshold
    tp,fp,fn,tn = [int(a.sum()) for a in [(called&(y==1)),(called&(y==0)),(~called&(y==1)),(~called&(y==0))]]
    return dict(threshold=float(threshold),n=len(y),n_positive=int(y.sum()),n_predicted_positive=int(called.sum()),
                tp=tp,fp=fp,fn=fn,tn=tn,f1=2*tp/max(2*tp+fp+fn,1),precision=tp/max(tp+fp,1),
                recall=tp/max(tp+fn,1),average_precision=float(average_precision_score(y,p)),
                auroc=float(roc_auc_score(y,p)),bce_from_probabilities=float(log_loss(y,p,labels=[0,1])))


def run(drug):
    dest = OUT / drug
    if drug not in DRUGS or not (OUT/'PLAN.md').exists() or dest.exists():
        raise ValueError('Frozen plan and new drug output directory required')
    pilot = ROOT / f'results/gr1_gcn/loss_pilot/{drug}_posweight_seed7'
    proof = json.loads((pilot/'independent_verification.json').read_text())
    if proof['status']!='passed' or proof['test_prediction_instances']!=0:
        raise ValueError('Verified train/val-only pilot required')
    receipt = json.loads((pilot/'validation.json').read_text())
    for name in ['config.json','metrics.json','predictions_train_val.csv']:
        if sha256(pilot/name)!=receipt['output_sha256'][name]:
            raise ValueError('Pilot output changed: '+name)
    sources = [pilot/'config.json',pilot/'metrics.json',pilot/'predictions_train_val.csv',
               pilot/'independent_verification.json',DATA/'splits.json',DATA/f'{drug}_label.csv',
               OUT/'PLAN.md',Path(__file__)]
    source_hashes = {str(p.relative_to(ROOT)):sha256(p) for p in sources}
    with np.load(DATA/'graphs.npz',allow_pickle=False) as a:
        ids = a['genomes'].astype(str)
    splits = json.loads((DATA/'splits.json').read_text())[drug]
    labels = pd.read_csv(DATA/f'{drug}_label.csv',index_col=0).iloc[:,0].reindex(ids)
    prediction = pd.read_csv(pilot/'predictions_train_val.csv')
    validate_rows(prediction,ids,splits,labels)
    train_labels = labels.iloc[splits['train']].to_numpy(dtype=int)
    selected = thresholds(train_labels)
    config = json.loads((pilot/'config.json').read_text())
    if config['drug']!=drug or config['model_seed']!=7 or abs(1/(1+config['pos_weight'])-selected['native_train_prior'])>1e-12:
        raise ValueError('Train-prior and weight relationship changed')
    dest.mkdir()
    (dest/'config.json').write_text(json.dumps(dict(drug=drug,model_seed=7,thresholds=selected,source_sha256=source_hashes,
          threshold_fit='original train class prevalence only',validation_threshold_search=False,
          original_test_evaluation=False),indent=2))
    rows,predictions,disagreements = [],[],[]
    for split in ['train','val']:
        ordered = ids[np.asarray(splits[split],dtype=int)]
        blocks = {}
        for rule,t in selected.items():
            variant = 'weighted_seed7' if rule=='weighted_050' else 'native_seed7'
            part = prediction[(prediction.split==split)&(prediction.variant==variant)].set_index('genome_id').loc[ordered]
            y,p = part.y.to_numpy(dtype=int),part.probability.to_numpy(dtype=float)
            called = p>=t
            blocks[rule] = called
            rows.append(dict(drug=drug,split=split,rule=rule,**score(y,p,t)))
            predictions.extend(dict(drug=drug,split=split,rule=rule,genome_id=g,y=int(a),probability=float(b),
                                    threshold=float(t),prediction=int(c)) for g,a,b,c in zip(ordered,y,p,called))
        for reference in ['native_050','native_train_prior']:
            for genome,native,weighted in zip(ordered,blocks[reference],blocks['weighted_050']):
                if native!=weighted:
                    disagreements.append(dict(drug=drug,split=split,reference=reference,genome_id=genome,
                                              native_prediction=int(native),weighted_prediction=int(weighted)))
    pd.DataFrame(rows).to_csv(dest/'metrics.csv',index=False)
    pd.DataFrame(predictions).to_csv(dest/'predictions.csv.gz',index=False,compression='gzip')
    pd.DataFrame(disagreements,columns=['drug','split','reference','genome_id','native_prediction','weighted_prediction']).to_csv(dest/'disagreements.csv',index=False)
    for relative,expected in source_hashes.items():
        if sha256(ROOT/relative)!=expected:
            raise ValueError('Protected source changed: '+relative)
    (dest/'validation.json').write_text(json.dumps(dict(status='complete',metric_cases=len(rows),
          prediction_instances=len(predictions),test_prediction_instances=0,source_files_unchanged=True,
          output_sha256={p.name:sha256(p) for p in dest.iterdir() if p.is_file()}),indent=2))
    print(pd.DataFrame(rows).to_string(index=False),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--drug',choices=DRUGS,required=True)
    run(parser.parse_args().drug)
