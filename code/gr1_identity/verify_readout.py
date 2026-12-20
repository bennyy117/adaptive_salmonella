"""Independently recompute the two-threshold readout from unchanged saved scores."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
from sklearn.metrics import confusion_matrix,precision_score,recall_score,f1_score,average_precision_score,roc_auc_score,log_loss
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'code/gr1_loss_followup'))
from audit_thresholds import sha256
OUT=ROOT/'results/gr1_gcn/identity_pilot_20261108'
DATA=ROOT/'data/gr1_gcn'


def run():
    config=json.loads((OUT/'threshold_config.json').read_text())
    for relative,expected in config['source_sha256'].items():assert sha256(ROOT/relative)==expected,relative
    receipt=json.loads((OUT/'threshold_validation.json').read_text())
    for name,expected in receipt['output_sha256'].items():assert sha256(OUT/name)==expected,name
    with np.load(DATA/'graphs.npz',allow_pickle=False) as z:ids=z['genomes'].astype(str)
    splits=json.loads((DATA/'splits.json').read_text())['AMP']
    labels=pd.read_csv(DATA/'AMP_label.csv',index_col=0).reindex(ids).iloc[:,0]
    prior=float(labels.iloc[splits['train']].mean())
    assert config['thresholds']==[.5,prior] and config['validation_threshold_search'] is False
    source=pd.read_csv(OUT/'predictions_train_val.csv').set_index(['variant','split','genome_id'])
    prediction=pd.read_csv(OUT/'threshold_predictions.csv.gz')
    metric=pd.read_csv(OUT/'threshold_metrics.csv').set_index(['variant','split','rule'])
    assert len(prediction)==3732 and len(metric)==8
    assert not prediction[['variant','split','rule','genome_id']].duplicated().any()
    cases=0
    for (variant,split,rule),part in prediction.groupby(['variant','split','rule']):
        assert variant in ['native_seed42','identity_seed42'] and split in ['train','val'] and rule in ['050','train_prior']
        t=.5 if rule=='050' else prior
        expected=ids[np.asarray(splits[split],dtype=int)]
        assert set(part.genome_id)==set(expected) and len(part)==len(expected)
        assert not set(part.genome_id)&set(ids[np.asarray(splits['test'],dtype=int)])
        raw=source.loc[[(variant,split,g) for g in part.genome_id]]
        np.testing.assert_allclose(part.probability,raw.probability,rtol=0,atol=1e-15)
        np.testing.assert_array_equal(part.y,labels.reindex(part.genome_id))
        np.testing.assert_allclose(part.threshold,t,rtol=0,atol=1e-15)
        called=part.probability.to_numpy()>=t
        np.testing.assert_array_equal(called.astype(int),part.prediction)
        y=part.y.to_numpy(dtype=int)
        tn,fp,fn,tp=confusion_matrix(y,called,labels=[0,1]).ravel()
        values=dict(tp=tp,fp=fp,fn=fn,tn=tn,n=len(y),n_positive=int(y.sum()),threshold=t,
                    n_predicted_positive=int(called.sum()),precision=precision_score(y,called,zero_division=0),
                    recall=recall_score(y,called,zero_division=0),f1=f1_score(y,called,zero_division=0),
                    average_precision=average_precision_score(y,part.probability),auroc=roc_auc_score(y,part.probability),
                    bce_from_probabilities=log_loss(y,part.probability,labels=[0,1]))
        for name,value in values.items():assert abs(metric.loc[(variant,split,rule),name]-value)<1e-12,(variant,split,rule,name)
        cases+=1
    assert cases==8
    for variant in ['native_seed42','identity_seed42']:
        for split in ['train','val']:
            for name in ['average_precision','auroc','bce_from_probabilities']:
                assert metric.loc[(variant,split,'050'),name]==metric.loc[(variant,split,'train_prior'),name]
    proof=dict(status='passed',metric_cases_recomputed=cases,prediction_instances_checked=len(prediction),
               threshold_fit_only_from_train=True,source_probabilities_unchanged=True,test_prediction_instances=0,
               verifier_sha256=sha256(__file__))
    (OUT/'threshold_independent_verification.json').write_text(json.dumps(proof,indent=2))
    print(json.dumps(proof,indent=2))


if __name__=='__main__':run()
