"""Replay both selected checkpoints, inspect resume state, recompute train/val scores."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import torch
import train
from audit_results import require, close, sha256, check_split
from loss_followup import ROOT, SOURCE, OUT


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
    data = train.GraphDataset()
    tr,val,test = check_split(json.loads((ROOT / 'data/gr1_gcn/splits.json').read_text())['AUG'],len(data.ids))
    data.prepare(tr)
    y = data.y[:,list(data.drugs).index('AUG')]
    close(config['pos_weight'],(len(tr)-y[tr].sum())/y[tr].sum(),'Training-only weight mismatch',1e-12,1e-12)
    history = pd.read_csv(OUT / 'history.csv')
    require(history.epoch.tolist()==list(range(1,201)),'Missing/duplicate epochs')
    require(np.isfinite(history[['train_weighted_loss','val_unweighted_loss']]).all().all(),'Nonfinite history')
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
    model = train.GR1GCN()
    cases = 0
    for variant,path in [('native_seed42',SOURCE / 'models/classification_AUG_best.pt'),('weighted_seed42',OUT / 'best.pt')]:
        checkpoint = torch.load(path,weights_only=True,map_location='cpu')
        model.load_state_dict(checkpoint['state_dict'])
        for split,indices in [('train',tr),('val',val)]:
            frame = prediction[(prediction.variant==variant)&(prediction.split==split)].set_index('genome_id')
            require(set(frame.index)==set(data.ids[indices]) and len(frame)==len(indices),'Scored IDs differ from split')
            require(not set(frame.index)&set(data.ids[test]),'Test prediction found')
            frame = frame.loc[data.ids[indices]]
            np.testing.assert_array_equal(frame.y,y[indices])
            loss,logits = train.inference(model,data,indices,y,torch.nn.BCEWithLogitsLoss())
            replay = torch.sigmoid(torch.from_numpy(logits)).numpy()
            close(frame.probability,replay,'Checkpoint prediction replay mismatch',1e-8,1e-7)
            score = next(r for r in result['evaluation'] if r['variant']==variant and r['split']==split)
            recomputed = independent_metrics(frame.y,frame.probability)
            for metric,value in recomputed.items():
                close(score[metric],value,'Metric recompute mismatch: '+metric,2e-6,2e-6)
            close(score['eval_bce'],loss,'Checkpoint BCE replay mismatch',2e-6,2e-6)
            cases += 1
    proof = dict(status='passed',checkpoint_split_replays=cases,prediction_instances_checked=len(prediction),
                 epochs_checked=len(history),checkpoint_selection_verified=True,training_only_pos_weight_verified=True,
                 last_optimizer_and_rng_present=True,source_files_unchanged=True,test_prediction_instances=0,
                 verifier_sha256=sha256(Path(__file__)))
    (OUT / 'independent_verification.json').write_text(json.dumps(proof,indent=2))
    print(json.dumps(proof,indent=2))


if __name__ == '__main__':
    run()
