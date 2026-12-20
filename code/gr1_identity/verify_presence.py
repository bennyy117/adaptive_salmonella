"""Replay the fixed LR via saved coefficients and independently check every score."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
from scipy.special import expit
from sklearn.metrics import confusion_matrix,precision_score,recall_score,f1_score,average_precision_score,roc_auc_score,log_loss
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'code/gr1_input_probe'))
from probe import protein_presence
sys.path.insert(0,str(ROOT/'code/gr1_loss_followup'))
from audit_thresholds import sha256
from write_report import table
DATA=ROOT/'data/gr1_gcn'
OUT=ROOT/'results/gr1_gcn/identity_presence_control_20261108'


def run():
    config=json.loads((OUT/'config.json').read_text())
    assert config['class_weight'] is None and config['validation_model_selection'] is False and config['test_evaluation'] is False
    for relative,expected in config['source_sha256'].items():assert sha256(ROOT/relative)==expected,relative
    receipt=json.loads((OUT/'validation.json').read_text())
    for name,expected in receipt['output_sha256'].items():assert sha256(OUT/name)==expected,name
    with np.load(DATA/'accessory_original.npz',allow_pickle=False) as a:
        matrix,genes,ids=a['X'],a['genes'].astype(str),a['genomes'].astype(str)
    presence,nodes,_=protein_presence(matrix,genes,pd.read_csv(DATA/'gene_protein_mapping.csv'))
    splits=json.loads((DATA/'splits.json').read_text())['AMP']
    labels=pd.read_csv(DATA/'AMP_label.csv',index_col=0).reindex(ids).iloc[:,0].to_numpy(dtype=int)
    with np.load(OUT/'model_state.npz',allow_pickle=False) as z:
        coef,intercept,kept=z['coefficients'].ravel(),float(z['intercept'][0]),z['kept_indices']
        np.testing.assert_array_equal(z['protein_ids'],nodes)
    np.testing.assert_array_equal(kept,np.flatnonzero(presence[np.asarray(splits['train'])].var(axis=0)>0))
    prediction=pd.read_csv(OUT/'predictions_train_val.csv')
    assert set(prediction.split)=={'train','val'} and len(prediction)==933
    metric=pd.read_csv(OUT/'metrics.csv')
    assert len(metric)==4 and not metric[['split','threshold']].duplicated().any()
    logit_bce={};cases=0
    for split in ['train','val']:
        ix=np.asarray(splits[split],dtype=int)
        part=prediction[prediction.split==split].set_index('genome_id')
        assert set(part.index)==set(ids[ix]) and len(part)==len(ix)
        assert not set(part.index)&set(ids[np.asarray(splits['test'])])
        part=part.loc[ids[ix]]
        np.testing.assert_array_equal(part.y,labels[ix])
        logits=presence[ix][:,kept]@coef+intercept
        probability=expit(logits)
        np.testing.assert_allclose(part.probability,probability,rtol=1e-12,atol=1e-12)
        logit_bce[split]=float(np.mean(np.logaddexp(0.,logits)-labels[ix]*logits))
        for t in config['thresholds']:
            row=metric[(metric.split==split)&np.isclose(metric.threshold,t)].iloc[0]
            called=probability>=t
            tn,fp,fn,tp=confusion_matrix(labels[ix],called,labels=[0,1]).ravel()
            values=dict(n=len(ix),n_positive=int(labels[ix].sum()),tp=tp,fp=fp,fn=fn,tn=tn,
                        precision=precision_score(labels[ix],called,zero_division=0),recall=recall_score(labels[ix],called,zero_division=0),
                        f1=f1_score(labels[ix],called,zero_division=0),average_precision=average_precision_score(labels[ix],probability),
                        auroc=roc_auc_score(labels[ix],probability),bce_from_probabilities=log_loss(labels[ix],probability,labels=[0,1]))
            for name,value in values.items():assert abs(row[name]-value)<1e-12,(split,t,name)
            cases+=1
    proof=dict(status='passed',coefficient_split_replays=2,metric_cases_recomputed=cases,prediction_instances_checked=933,
               kept_columns_fit_only_on_train=True,bce_from_logits_by_split=logit_bce,test_prediction_instances=0,
                source_files_unchanged=True,verifier_sha256=sha256(__file__))
    (OUT/'independent_verification.json').write_text(json.dumps(proof,indent=2))
    summary=f'''# Baseline protein presence, cùng split AMP — 08/11/2026

Một LR unweighted L2 C=1, liblinear, seed42, train816/validation117. Dùng810 protein presence gốc; sau lọc constant trên train giữ{len(kept)} cột. Không scaler binary, chọn C/threshold bằng validation hoặc dự đoán test. Đây là baseline bổ sung chốt sau khi identity GCN đã có loss validation tạm thời, không phải xác nhận độc lập.

{table(metric)}

Metrics đầy đủ ở `metrics.csv`; coefficient/intercept/kept mask ở `model_state.npz`, replay trực tiếp bằng matrix multiply và sigmoid đã khớp. Checkpoint GCN dùng minimum validation BCE; LR chỉ fit một cấu hình, không chọn theo validation. Khác regularization/capacity nên so sánh chưa tách riêng tác động topology.

Xem [báo cáo identity GCN và đối chiếu](../identity_pilot_20261108/SUMMARY_VI.md). Nguồn, kế hoạch và hash giữ trong cùng thư mục. Không có prediction test mới.
'''
    (OUT/'SUMMARY_VI.md').write_text(summary)
    files={p.name:sha256(p) for p in OUT.iterdir() if p.is_file() and p.name!='final_manifest.json' and p.suffix!='.log'}
    (OUT/'final_manifest.json').write_text(json.dumps(dict(status='complete',output_sha256=files),indent=2))
    print(json.dumps(proof,indent=2))


if __name__=='__main__':run()
