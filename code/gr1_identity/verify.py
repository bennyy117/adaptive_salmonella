"""Replay both selected checkpoints, inspect resume state, recompute train/val scores."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import torch
from model import IdentityDataset,IdentityGCN
import train
from audit_results import require, close, sha256, check_split
ROOT=Path(__file__).resolve().parents[2]
SOURCE=ROOT/'results/gr1_gcn'
OUT=SOURCE/'identity_pilot_20261108'


def independent_metrics(y,p):
    y,p = np.asarray(y,dtype=int),np.asarray(p,dtype=float)
    called = p >= .5
    tp,fp,fn,tn = [int(a.sum()) for a in [(called & (y==1)),(called & (y==0)),(~called & (y==1)),(~called & (y==0))]]
    grouped = pd.DataFrame(dict(y=y,p=p)).groupby('p',sort=True).y.agg(['sum','count']).iloc[::-1]
    ap = float((grouped['sum']*grouped['sum'].cumsum()/grouped['count'].cumsum()).sum()/y.sum())
    ranks = pd.Series(p).rank(method='average').to_numpy()
    positives = y==1
    auc = float((ranks[positives].sum()-positives.sum()*(positives.sum()+1)/2)/(positives.sum()*(~positives).sum()))
    eps = np.finfo(np.float64).eps
    p = np.clip(p,eps,1-eps)
    return dict(tp=tp,fp=fp,fn=fn,tn=tn,precision=tp/max(tp+fp,1),recall=tp/max(tp+fn,1),
                f1=2*tp/max(2*tp+fp+fn,1),average_precision=ap,auroc=auc,
                eval_bce=float(-(y*np.log(p)+(1-y)*np.log1p(-p)).mean()))


def run():
    torch.set_num_threads(2)
    torch.set_num_interop_threads(1)
    config = json.loads((OUT / 'config.json').read_text())
    result = json.loads((OUT / 'metrics.json').read_text())
    require(result['test_evaluated'] is False and config['original_test_evaluation'] is False,'Test flag changed')
    for relative,expected in config['source_sha256'].items():
        require(sha256(ROOT / relative)==expected,'Source changed: '+relative)
    receipt = json.loads((OUT / 'validation.json').read_text())
    for name,expected in receipt['output_sha256'].items():
        require(sha256(OUT / name)==expected,'Output changed: '+name)
    data = IdentityDataset()
    tr,val,test = check_split(json.loads((ROOT / 'data/gr1_gcn/splits.json').read_text())['AMP'],len(data.ids))
    data.prepare(tr)
    y = data.y[:,list(data.drugs).index('AMP')]
    require(config['loss']=='BCEWithLogitsLoss, unweighted','Unexpected training objective')
    used=set()
    for i in tr: used.update(data.global_ids[data.node_ptr[i]:data.node_ptr[i+1]].tolist())
    vocabulary=pd.read_csv(OUT/'vocabulary.csv')
    require(set(vocabulary.loc[vocabulary.observed_in_train,'global_index'])==used,'Vocabulary includes non-train protein')
    require(config['vocabulary_size']==len(used)+1==data.vocab_size,'Vocabulary size mismatch')
    pd.testing.assert_frame_equal(vocabulary,data.vocabulary,check_dtype=False)
    init=json.loads((OUT/'initialization_validation.json').read_text())
    require(init['status']=='passed' and init['maximum_initial_logit_difference']<1e-7,'Initial function mismatch')
    require(init['dropout_rng_preserved'] and init['backbone_parameters_bitwise_equal'],'Initialization/RNG check missing')
    for split,ix in [('train',tr),('val',val)]:
        require(data.unknown_statistics(ix)==config['unknown_statistics'][split],'Unknown node statistics mismatch')
    history = pd.read_csv(OUT / 'history.csv')
    require(history.epoch.tolist()==list(range(1,201)),'Missing/duplicate epochs')
    require(np.isfinite(history[['train_unweighted_loss','val_unweighted_loss']]).all().all(),'Nonfinite history')
    selected = int(history.loc[history.val_unweighted_loss.idxmin(),'epoch'])
    require(selected==result['best_epoch'],'Checkpoint not selected by planned loss')
    best = torch.load(OUT / 'best.pt',weights_only=True,map_location='cpu')
    last = torch.load(OUT / 'last.pt',weights_only=True,map_location='cpu')
    require(last['epoch']==200 and len(last['history'])==200,'Last checkpoint incomplete')
    require(best['epoch']==last['best_epoch']==selected,'Resume/best selection mismatch')
    require(last['config_sha256']==best['config_sha256']==sha256(OUT / 'config.json'),'Checkpoint config mismatch')
    require(set(last['optimizer']['state'])==set(last['optimizer']['param_groups'][0]['params']),'Optimizer state incomplete')
    require(len(last['torch_rng'])>0 and last['order_rng']['bit_generator']=='PCG64','Resume RNG missing')
    for key,value in best['state_dict'].items():
        torch.testing.assert_close(last['best_state'][key],value,rtol=0,atol=0)
    prediction = pd.read_csv(OUT / 'predictions_train_val.csv')
    require(len(prediction)==2*(len(tr)+len(val)),'Unexpected prediction count')
    require(set(prediction.split)=={'train','val'},'Unexpected scored split')
    cases = 0
    for variant,path,model,view in [
            ('native_seed42',SOURCE/'models/classification_AMP_best.pt',train.GR1GCN(),data.base),
            ('identity_seed42',OUT/'best.pt',IdentityGCN(data.vocab_size),data)]:
        checkpoint=torch.load(path,weights_only=True,map_location='cpu')
        model.load_state_dict(checkpoint['state_dict'])
        if variant=='identity_seed42':
            torch.testing.assert_close(model.identity.weight[0],torch.zeros(16),rtol=0,atol=0)
            require(sum(p.numel() for p in model.parameters())==result['n_parameters'],'Parameter count mismatch')
        for split,indices in [('train',tr),('val',val)]:
            frame = prediction[(prediction.variant==variant)&(prediction.split==split)].set_index('genome_id')
            require(set(frame.index)==set(data.ids[indices]) and len(frame)==len(indices),'Scored IDs differ from split')
            require(not set(frame.index)&set(data.ids[test]),'Test prediction found')
            frame = frame.loc[data.ids[indices]]
            np.testing.assert_array_equal(frame.y,y[indices])
            loss,logits = train.inference(model,view,indices,y,torch.nn.BCEWithLogitsLoss())
            replay = torch.sigmoid(torch.from_numpy(logits)).numpy()
            close(frame.probability,replay,'Checkpoint prediction replay mismatch',1e-8,1e-7)
            score = next(r for r in result['evaluation'] if r['variant']==variant and r['split']==split)
            recomputed = independent_metrics(frame.y,frame.probability)
            # Selected BCE is defined on logits; float32 sigmoid may round to0/1.
            logits64=logits.astype(np.float64)
            recomputed['eval_bce']=float(np.mean(np.logaddexp(0.,logits64)-frame.y.to_numpy()*logits64))
            for metric,value in recomputed.items():
                close(score[metric],value,'Metric recompute mismatch: '+metric,2e-6,2e-6)
            close(score['eval_bce'],loss,'Checkpoint BCE replay mismatch',2e-6,2e-6)
            cases += 1
    proof = dict(status='passed',checkpoint_split_replays=cases,prediction_instances_checked=len(prediction),
                 epochs_checked=len(history),checkpoint_selection_verified=True,train_only_vocabulary_verified=True,initial_native_equivalence_verified=True,unknown_embedding_zero_verified=True,
                 last_optimizer_and_rng_present=True,source_files_unchanged=True,test_prediction_instances=0,
                 bce_independently_recomputed_from_logits=True,
                 verifier_sha256=sha256(Path(__file__)))
    (OUT / 'independent_verification.json').write_text(json.dumps(proof,indent=2))
    print(json.dumps(proof,indent=2))


if __name__ == '__main__':
    run()
