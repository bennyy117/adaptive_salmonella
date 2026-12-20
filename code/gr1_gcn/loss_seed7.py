"""Paired AMP model-seed7 positive-weighted follow-up; order seed remains42."""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import copy
import fcntl
import json
import os
import random
import time

import numpy as np
import pandas as pd
import torch

import train
from audit_results import require, close, sha256, check_split
from seed_pilot import evaluate as base_evaluate, write_json

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'results/gr1_gcn'
OUT = SOURCE / 'loss_pilot/AMP_posweight_seed7'
EPOCHS = 200


def average_precision(y, p):
    """Noninterpolated AP; consume all equal-score rows at each threshold."""
    y, p = np.asarray(y, dtype=int), np.asarray(p, dtype=float)
    require(len(y) == len(p) and np.isfinite(p).all(), 'Invalid AP inputs')
    require(np.isin(y, [0, 1]).all() and y.sum() > 0, 'AP requires binary labels and positives')
    order = np.argsort(-p, kind='stable')
    target, score = y[order], p[order]
    end = np.r_[np.flatnonzero(np.diff(score) != 0), len(score)-1]
    tp = np.cumsum(target)[end]
    return float(np.sum(np.diff(np.r_[0, tp]) * tp / (end+1)) / y.sum())


def evaluate(model, data, indices, y, split):
    score, prediction = base_evaluate(model, data, indices, y, split)
    score['average_precision'] = average_precision(prediction.y, prediction.probability)
    return score, prediction


def atomic_torch_save(value, path):
    temp = path.with_suffix(path.suffix+'.tmp')
    torch.save(value, temp)
    temp.replace(path)


def execute(resume):
    paths = [ROOT / 'data/gr1_gcn/graphs.npz', ROOT / 'data/gr1_gcn/splits.json',
             SOURCE / 'seed_pilot/AMP_seed7/best.pt', SOURCE / 'classification_AMP_metrics.json',
             SOURCE / 'seed_pilot/AMP_seed7/history.csv', SOURCE / 'diagnostics/classification_by_split.csv',
             SOURCE / 'manifest.json', ROOT / 'code/gr1_gcn/train.py', ROOT / 'code/gr1_gcn/seed_pilot.py',
             ROOT / 'code/gr1_gcn/audit_results.py', ROOT / 'code/gr1_gcn/diagnose.py',
             Path(__file__), OUT / 'PLAN.md', ROOT / 'code/gr1_gcn/loss_pilot.py',
             SOURCE / 'seed_pilot/AMP_seed7/config.json', SOURCE / 'seed_pilot/AMP_seed7/metrics.json',
             SOURCE / 'seed_pilot/AMP_seed7/validation.json', SOURCE / 'loss_followup_20261107/final_manifest.json',
             SOURCE / 'loss_seed_recheck_20261107/PLAN.md']
    hashes = {str(p.relative_to(ROOT)):sha256(p) for p in paths}
    manifest = json.loads((SOURCE / 'manifest.json').read_text())
    require(hashes['code/gr1_gcn/train.py'] == manifest['code_sha256']['code/gr1_gcn/train.py'],
            'Original training implementation changed')
    original = json.loads((SOURCE / 'classification_AMP_metrics.json').read_text())
    baseline_original = json.loads((SOURCE / 'seed_pilot/AMP_seed7/metrics.json').read_text())
    require(hashes['data/gr1_gcn/graphs.npz'] == original['graphs_sha256'], 'Original graph changed')
    data = train.GraphDataset()
    tr, val, _test = check_split(json.loads(paths[1].read_text())['AMP'], len(data.ids))
    y = data.y[:, list(data.drugs).index('AMP')]
    positives, negatives = int(y[tr].sum()), int(len(tr)-y[tr].sum())
    require((positives, negatives) == (139, 677), 'Unexpected original AMP train label counts')
    pos_weight = negatives / positives
    data.prepare(tr)
    for key in ['mean', 'scale', 'n_train_nodes']:
        close(data.scaler[key], original['scaler'][key], 'Scaler mismatch: '+key, 1e-10, 1e-10)
    config = dict(drug='AMP', model_seed=7, minibatch_order_seed=42, epochs=EPOCHS, batch_size=32,
                  learning_rate=.001, loss='BCEWithLogitsLoss(pos_weight=n_negative/n_positive)',
                  n_train_negative=negatives, n_train_positive=positives, pos_weight=pos_weight,
                  checkpoint_selection='minimum unweighted validation BCE', threshold=.5,
                  torch_version=str(torch.__version__), threads=2, source_sha256=hashes,
                  original_test_evaluation=False, scaler=data.scaler)
    if (OUT / 'config.json').exists():
        require(json.loads((OUT / 'config.json').read_text()) == config, 'Config/source changed; refuse mixed run')
    else:
        require(not resume, 'Cannot resume without config')
        write_json(OUT / 'config.json', config)
    if (OUT / 'metrics.json').exists():
        print('Pilot already complete; retaining results.', flush=True)
        return
    require(resume or not (OUT / 'last.pt').exists(), 'Partial run exists; use --resume')
    random.seed(7)
    np.random.seed(7)
    torch.manual_seed(7)
    model = train.GR1GCN()
    optimizer = torch.optim.Adam(model.parameters(), lr=.001)
    weighted = torch.nn.BCEWithLogitsLoss(pos_weight=torch.tensor(pos_weight, dtype=torch.float32))
    unweighted = torch.nn.BCEWithLogitsLoss()
    rng = np.random.default_rng(42)
    history, trace = [], []
    best_loss, best_epoch, best_state = float('inf'), None, None
    start_epoch, elapsed_before = 1, 0.
    if resume:
        saved = torch.load(OUT / 'last.pt', weights_only=True, map_location='cpu')
        require(saved['config_sha256'] == sha256(OUT / 'config.json'), 'Resume config hash mismatch')
        model.load_state_dict(saved['state_dict'])
        optimizer.load_state_dict(saved['optimizer'])
        torch.set_rng_state(saved['torch_rng'])
        rng.bit_generator.state = saved['order_rng']
        history, trace = saved['history'], saved['trace']
        best_loss, best_epoch, best_state = saved['best_loss'], saved['best_epoch'], saved['best_state']
        start_epoch, elapsed_before = saved['epoch']+1, saved['elapsed']
    else:
        initial, _ = evaluate(model, data, tr, y, 'train')
        trace.append(dict(epoch=0, **initial))
    started = time.monotonic()
    status = dict(status='running', pid=os.getpid(), epochs=EPOCHS, threads=2,
                  started_or_resumed_utc=datetime.now(timezone.utc).isoformat())
    write_json(OUT / 'status.json', status)
    for epoch in range(start_epoch, EPOCHS+1):
        model.train()
        total = 0.
        order = rng.permutation(tr)
        for offset in range(0, len(order), 32):
            indices = order[offset:offset+32]
            optimizer.zero_grad(set_to_none=True)
            logits = model(*data.batch(indices))
            loss = weighted(logits, torch.from_numpy(y[indices].astype(np.float32)))
            require(bool(torch.isfinite(loss)), 'Nonfinite weighted training loss')
            loss.backward()
            optimizer.step()
            total += float(loss.item())*len(indices)
        val_loss, _ = train.inference(model, data, val, y, unweighted)
        history.append(dict(epoch=epoch, train_weighted_loss=total/len(tr), val_unweighted_loss=val_loss,
                            elapsed=elapsed_before+time.monotonic()-started))
        if val_loss < best_loss:
            best_loss, best_epoch, best_state = float(val_loss), epoch, copy.deepcopy(model.state_dict())
            atomic_torch_save(dict(state_dict=best_state, epoch=epoch, val_loss=best_loss, scaler=data.scaler,
                                   pos_weight=pos_weight, target_mean=0., target_scale=1.,
                                   config_sha256=sha256(OUT / 'config.json')), OUT / 'best.pt')
        if epoch == 1 or epoch % 10 == 0:
            for name, indices in [('train',tr), ('val',val)]:
                current, _ = evaluate(model, data, indices, y, name)
                trace.append(dict(epoch=epoch, **current))
            elapsed = elapsed_before+time.monotonic()-started
            atomic_torch_save(dict(state_dict=model.state_dict(), optimizer=optimizer.state_dict(), epoch=epoch,
                                   torch_rng=torch.get_rng_state(), order_rng=rng.bit_generator.state,
                                   best_loss=best_loss, best_epoch=best_epoch, best_state=best_state,
                                   history=history, trace=trace, elapsed=elapsed,
                                   config_sha256=sha256(OUT / 'config.json')), OUT / 'last.pt')
            pd.DataFrame(history).to_csv(OUT / 'history.csv', index=False)
            pd.DataFrame(trace).to_csv(OUT / 'activation_trace.csv', index=False)
            status.update(epoch=epoch, best_epoch=best_epoch, best_val_loss=best_loss, elapsed_seconds=elapsed)
            write_json(OUT / 'status.json', status)
            print(f"AMP seed7 weighted epoch {epoch}/{EPOCHS} val_BCE={val_loss:.5f} best={best_loss:.5f}@{best_epoch} elapsed={elapsed:.1f}s", flush=True)
    saved = torch.load(OUT / 'best.pt', weights_only=True, map_location='cpu')
    require(saved['epoch'] == best_epoch == min(history,key=lambda r:r['val_unweighted_loss'])['epoch'],
            'Selected checkpoint is not minimum unweighted validation BCE')
    scores, predictions = [], []
    for variant, checkpoint in [('native_seed7', SOURCE / 'seed_pilot/AMP_seed7/best.pt'),
                                 ('weighted_seed7', OUT / 'best.pt')]:
        state = torch.load(checkpoint, weights_only=True, map_location='cpu')
        model.load_state_dict(state['state_dict'])
        for name, indices in [('train',tr), ('val',val)]:
            score, prediction = evaluate(model, data, indices, y, name)
            scores.append(dict(variant=variant, **score))
            predictions.append(prediction.assign(variant=variant))
    close(scores[-1]['eval_bce'], best_loss, 'Weighted checkpoint replay BCE mismatch', 1e-6, 1e-5)
    native_val = next(r for r in scores if r['variant']=='native_seed7' and r['split']=='val')
    close(native_val['eval_bce'], baseline_original['best_val_loss'], 'Native checkpoint replay BCE mismatch', 1e-6, 1e-5)
    for relative, expected in hashes.items():
        require(sha256(ROOT / relative) == expected, 'Protected source changed: '+relative)
    pd.DataFrame(scores).to_csv(OUT / 'comparison.csv', index=False)
    pd.concat(predictions,ignore_index=True).to_csv(OUT / 'predictions_train_val.csv', index=False)
    metrics = dict(drug='AMP', epochs=EPOCHS, best_epoch=best_epoch, best_val_loss=best_loss,
                   pos_weight=pos_weight, evaluation=scores, test_evaluated=False,
                   elapsed_seconds=elapsed_before+time.monotonic()-started)
    write_json(OUT / 'metrics.json', metrics)
    write_json(OUT / 'validation.json', dict(status='passed', source_files_unchanged=True, epochs_checked=len(history),
               test_evaluated=False, output_sha256={p.name:sha256(p) for p in OUT.iterdir()
                   if p.is_file() and p.name not in ['run.lock','status.json','validation.json','run.log']}))
    status.update(status='completed', epoch=EPOCHS, completed_utc=datetime.now(timezone.utc).isoformat())
    write_json(OUT / 'status.json', status)
    print(json.dumps(metrics), flush=True)


def run(resume=False):
    torch.set_num_threads(2)
    torch.set_num_interop_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / 'run.lock').open('a+') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError('Weighted pilot already running') from exc
        execute(resume)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--resume', action='store_true')
    run(parser.parse_args().resume)
