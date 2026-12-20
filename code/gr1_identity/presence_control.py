"""One unweighted fixed LR protein-presence control, original AMP train/val only."""
from pathlib import Path
import json
import sys
import warnings
import numpy as np
import pandas as pd
import sklearn
from sklearn.exceptions import ConvergenceWarning
from threadpoolctl import threadpool_limits

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'code/gr1_input_probe'))
from probe import protein_presence,make_probe
sys.path.insert(0,str(ROOT/'code/gr1_loss_followup'))
from audit_thresholds import score,sha256
DATA=ROOT/'data/gr1_gcn'
OUT=ROOT/'results/gr1_gcn/identity_presence_control_20261108'


def run():
    if not (OUT/'PLAN.md').exists() or (OUT/'config.json').exists():raise ValueError('Frozen plan and unused output required')
    paths=[OUT/'PLAN.md',Path(__file__),DATA/'accessory_original.npz',DATA/'gene_protein_mapping.csv',
           DATA/'splits.json',DATA/'AMP_label.csv',ROOT/'results/gr1_gcn/graph_audit.csv',
           ROOT/'code/gr1_input_probe/probe.py',ROOT/'code/gr1_loss_followup/audit_thresholds.py']
    hashes={str(p.relative_to(ROOT)):sha256(p) for p in paths}
    with np.load(DATA/'accessory_original.npz',allow_pickle=False) as a:
        matrix,genes,ids=a['X'],a['genes'].astype(str),a['genomes'].astype(str)
    presence,nodes,_=protein_presence(matrix,genes,pd.read_csv(DATA/'gene_protein_mapping.csv'))
    import hashlib
    expected=pd.read_csv(ROOT/'results/gr1_gcn/graph_audit.csv').set_index('genome_id').reindex(ids)
    assert np.array_equal([hashlib.sha256(row.tobytes()).hexdigest() for row in presence],expected.graph_sha256)
    assert presence.shape==(1167,810)
    splits=json.loads((DATA/'splits.json').read_text())['AMP']
    tr,val=[np.asarray(splits[k],dtype=int) for k in ['train','val']]
    labels=pd.read_csv(DATA/'AMP_label.csv',index_col=0).reindex(ids).iloc[:,0].to_numpy(dtype=int)
    prior=float(labels[tr].mean());assert abs(prior-139/816)<1e-15
    config=dict(model='LogisticRegression',C=1.,solver='liblinear',l1_ratio=0.,class_weight=None,max_iter=2000,
                tol=1e-4,seed=42,thresholds=[.5,prior],feature_scaling=None,constant_filter_fit='train only',
                sklearn_version=sklearn.__version__,source_sha256=hashes,validation_model_selection=False,test_evaluation=False)
    (OUT/'config.json').write_text(json.dumps(config,indent=2))
    model=make_probe('mapped_protein_presence').set_params(logisticregression__class_weight=None)
    with threadpool_limits(limits=1),warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        model.fit(presence[tr],labels[tr])
    if any(issubclass(w.category,ConvergenceWarning) for w in caught):raise ValueError('Fixed LR failed to converge')
    kept=np.flatnonzero(model.named_steps['variancethreshold'].get_support())
    lr=model.named_steps['logisticregression']
    np.savez_compressed(OUT/'model_state.npz',coefficients=lr.coef_,intercept=lr.intercept_,
                        kept_indices=kept,protein_ids=nodes.astype(str))
    records,predictions=[],[]
    for split,ix in [('train',tr),('val',val)]:
        probability=model.predict_proba(presence[ix])[:,1]
        predictions.extend(dict(split=split,genome_id=ids[i],y=int(labels[i]),probability=float(p)) for i,p in zip(ix,probability))
        for t in [.5,prior]:records.append(dict(split=split,**score(labels[ix],probability,t)))
    pd.DataFrame(records).to_csv(OUT/'metrics.csv',index=False)
    pd.DataFrame(predictions).to_csv(OUT/'predictions_train_val.csv',index=False)
    for path,expected in hashes.items():assert sha256(ROOT/path)==expected,path
    receipt=dict(status='complete',n_features_original=810,n_features_kept=len(kept),metric_cases=4,
                 prediction_instances=len(predictions),test_prediction_instances=0,
                 output_sha256={p.name:sha256(p) for p in OUT.iterdir() if p.is_file() and p.suffix in ['.json','.csv','.npz','.md']})
    (OUT/'validation.json').write_text(json.dumps(receipt,indent=2))
    print(pd.DataFrame(records).to_string(index=False),flush=True)


if __name__=='__main__':run()
