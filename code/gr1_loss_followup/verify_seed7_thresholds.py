"""Independently check thresholds, source scores, split isolation and all metrics."""
import argparse
import json
import numpy as np
import pandas as pd
from sklearn.metrics import (average_precision_score,roc_auc_score,log_loss,confusion_matrix,
                             precision_score,recall_score,f1_score)
from audit_seed7 import ROOT,DATA,OUT,DRUGS,sha256


def verify(drug):
    dest=OUT/drug
    config=json.loads((dest/'config.json').read_text())
    assert config['model_seed']==7
    receipt=json.loads((dest/'validation.json').read_text())
    for relative,expected in config['source_sha256'].items():
        assert sha256(ROOT/relative)==expected,relative
    for name,expected in receipt['output_sha256'].items():
        assert sha256(dest/name)==expected,name
    splits=json.loads((DATA/'splits.json').read_text())[drug]
    with np.load(DATA/'graphs.npz',allow_pickle=False) as a: ids=a['genomes'].astype(str)
    labels=pd.read_csv(DATA/f'{drug}_label.csv',index_col=0).iloc[:,0].reindex(ids)
    pi=float(labels.iloc[splits['train']].mean())
    expected_thresholds={'native_050':.5,'native_train_prior':pi,'weighted_050':.5}
    assert config['thresholds']==expected_thresholds
    assert config['validation_threshold_search'] is False and config['original_test_evaluation'] is False
    source=pd.read_csv(ROOT/f'results/gr1_gcn/loss_pilot/{drug}_posweight_seed7/predictions_train_val.csv')
    prediction=pd.read_csv(dest/'predictions.csv.gz')
    metric=pd.read_csv(dest/'metrics.csv').set_index(['split','rule'])
    assert set(prediction.split)=={'train','val'} and set(prediction.rule)==set(expected_thresholds)
    assert len(prediction)==3*(len(splits['train'])+len(splits['val']))==2799
    assert not prediction[['split','rule','genome_id']].duplicated().any()
    cases=0
    for (split,rule),part in prediction.groupby(['split','rule']):
        ix=np.asarray(splits[split],dtype=int)
        expected_ids=ids[ix]
        assert set(part.genome_id)==set(expected_ids) and len(part)==len(expected_ids)
        assert not set(part.genome_id)&set(ids[np.asarray(splits['test'],dtype=int)])
        np.testing.assert_array_equal(part.y,labels.reindex(part.genome_id))
        variant='weighted_seed7' if rule=='weighted_050' else 'native_seed7'
        original=source[(source.split==split)&(source.variant==variant)].set_index('genome_id').loc[part.genome_id]
        np.testing.assert_allclose(part.probability,original.probability,rtol=0,atol=1e-15)
        threshold=expected_thresholds[rule]
        np.testing.assert_allclose(part.threshold,threshold,rtol=0,atol=1e-15)
        called=part.probability.to_numpy()>=threshold
        np.testing.assert_array_equal(part.prediction,called.astype(int))
        y=part.y.to_numpy()
        tn,fp,fn,tp=confusion_matrix(y,called,labels=[0,1]).ravel()
        values=dict(tn=tn,fp=fp,fn=fn,tp=tp,n=len(part),n_positive=int(y.sum()),
                    n_predicted_positive=int(called.sum()),threshold=threshold,
                    f1=f1_score(y,called,zero_division=0),precision=precision_score(y,called,zero_division=0),
                    recall=recall_score(y,called,zero_division=0),average_precision=average_precision_score(y,part.probability),
                    auroc=roc_auc_score(y,part.probability),bce_from_probabilities=log_loss(y,part.probability,labels=[0,1]))
        for name,value in values.items(): assert abs(metric.loc[(split,rule),name]-value)<1e-12,(split,rule,name)
        cases+=1
    assert cases==6
    for split in ['train','val']:
        for name in ['average_precision','auroc','bce_from_probabilities']:
            assert metric.loc[(split,'native_050'),name]==metric.loc[(split,'native_train_prior'),name]
    actual=pd.read_csv(dest/'disagreements.csv')
    expected=[]
    for split in ['train','val']:
        rows=prediction[prediction.split==split].pivot(index='genome_id',columns='rule',values='prediction')
        for reference in ['native_050','native_train_prior']:
            for genome,row in rows[rows[reference]!=rows.weighted_050].iterrows():
                expected.append((drug,split,reference,genome,int(row[reference]),int(row.weighted_050)))
    assert sorted(map(tuple,actual.to_numpy()))==sorted(expected)
    proof=dict(status='passed',drug=drug,metric_cases_recomputed=cases,prediction_instances_checked=len(prediction),
               train_prior_threshold_independently_verified=True,source_probabilities_unchanged=True,
               source_files_unchanged=True,test_prediction_instances=0,verifier_sha256=sha256(__file__))
    (dest/'independent_verification.json').write_text(json.dumps(proof,indent=2))
    print(json.dumps(proof,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--drug',choices=DRUGS,required=True)
    verify(parser.parse_args().drug)
