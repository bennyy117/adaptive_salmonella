"""Two fixed decision thresholds for verified native/identity checkpoints."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'code/gr1_loss_followup'))
from audit_thresholds import score,sha256
OUT=ROOT/'results/gr1_gcn/identity_pilot_20261108'
DATA=ROOT/'data/gr1_gcn'


def run():
    if (OUT/'threshold_config.json').exists():raise ValueError('Preserve completed/partial readout')
    proof=json.loads((OUT/'independent_verification.json').read_text())
    assert proof['status']=='passed' and proof['test_prediction_instances']==0
    receipt=json.loads((OUT/'validation.json').read_text())
    for name in ['config.json','metrics.json','predictions_train_val.csv']:
        assert sha256(OUT/name)==receipt['output_sha256'][name]
    with np.load(DATA/'graphs.npz',allow_pickle=False) as a:ids=a['genomes'].astype(str)
    splits=json.loads((DATA/'splits.json').read_text())['AMP']
    labels=pd.read_csv(DATA/'AMP_label.csv',index_col=0).reindex(ids).iloc[:,0]
    prior=float(labels.iloc[splits['train']].mean())
    assert abs(prior-139/816)<1e-15
    source=pd.read_csv(OUT/'predictions_train_val.csv')
    assert set(source.variant)=={'native_seed42','identity_seed42'} and set(source.split)=={'train','val'}
    paths=[OUT/'PLAN.md',OUT/'config.json',OUT/'metrics.json',OUT/'predictions_train_val.csv',
           OUT/'independent_verification.json',DATA/'splits.json',DATA/'AMP_label.csv',Path(__file__),
           ROOT/'code/gr1_loss_followup/audit_thresholds.py']
    hashes={str(p.relative_to(ROOT)):sha256(p) for p in paths}
    (OUT/'threshold_config.json').write_text(json.dumps(dict(thresholds=[.5,prior],source_sha256=hashes,
         validation_threshold_search=False,original_test_evaluation=False),indent=2))
    rows,predictions=[],[]
    for variant in ['native_seed42','identity_seed42']:
        for split in ['train','val']:
            part=source[(source.variant==variant)&(source.split==split)].set_index('genome_id')
            expected=ids[np.asarray(splits[split],dtype=int)]
            assert set(part.index)==set(expected) and len(part)==len(expected)
            part=part.loc[expected]
            np.testing.assert_array_equal(part.y,labels.reindex(expected))
            assert not set(part.index)&set(ids[np.asarray(splits['test'],dtype=int)])
            for rule,t in [('050',.5),('train_prior',prior)]:
                rows.append(dict(variant=variant,split=split,rule=rule,**score(part.y,part.probability,t)))
                predictions.extend(dict(variant=variant,split=split,rule=rule,genome_id=g,y=int(y),probability=float(p),
                       threshold=t,prediction=int(p>=t)) for g,y,p in zip(expected,part.y,part.probability))
    pd.DataFrame(rows).to_csv(OUT/'threshold_metrics.csv',index=False)
    pd.DataFrame(predictions).to_csv(OUT/'threshold_predictions.csv.gz',index=False,compression='gzip')
    for path,expected in hashes.items():assert sha256(ROOT/path)==expected,path
    (OUT/'threshold_validation.json').write_text(json.dumps(dict(status='complete',metric_cases=len(rows),
        prediction_instances=len(predictions),test_prediction_instances=0,
        output_sha256={name:sha256(OUT/name) for name in ['threshold_config.json','threshold_metrics.csv','threshold_predictions.csv.gz']}),indent=2))
    print(pd.DataFrame(rows).to_string(index=False),flush=True)


if __name__=='__main__':run()
