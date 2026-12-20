"""Run the pre-declared readout ladder. Selection uses train/validation only.

Usage:
  .venv-gr1/bin/python code/gr1_readout/run_ladder.py --drugs AMP --configs M0_native M1_norm
  .venv-gr1/bin/python code/gr1_readout/run_ladder.py --test-eval --configs M3_weighted
"""
from pathlib import Path
import argparse
import copy
import hashlib
import json
import random
import time
import numpy as np
import pandas as pd
import torch
from torch import nn
import readout_model as rm

OUT = rm.ROOT / "results/gr1_gcn/readout_20261114"


def curve_metrics(y, p):
    order = np.argsort(-p)
    ys = y[order]
    pos, neg = int((y == 1).sum()), int((y == 0).sum())
    ranks = pd.Series(p).rank(method="average").to_numpy()
    auc = (ranks[y == 1].sum() - pos * (pos + 1) / 2) / (pos * neg) if pos and neg else None
    tp = np.cumsum(ys == 1)
    precision = tp / np.arange(1, len(ys) + 1)
    ap = float((precision * (ys == 1)).sum() / pos) if pos else None
    return auc, ap


def at_threshold(y, p, tau):
    pred = p >= tau
    r, s = y == 1, y == 0
    tp, fp, fn, tn = int((pred & r).sum()), int((pred & s).sum()), int((~pred & r).sum()), int((~pred & s).sum())
    return dict(threshold=float(tau), tp=tp, fp=fp, fn=fn, tn=tn,
                precision=tp / max(tp + fp, 1), recall=tp / max(tp + fn, 1),
                f1=2 * tp / max(2 * tp + fp + fn, 1),
                accuracy=(tp + tn) / len(y),
                vme=fn / max(tp + fn, 1), me=fp / max(fp + tn, 1))


def evaluate(model, data, indices, y, criterion, use_edges, tau_prior, batch_size=32):
    total, predictions = 0., []
    model.eval()
    with torch.no_grad():
        for start in range(0, len(indices), batch_size):
            ix = indices[start:start + batch_size]
            logits = model(*data.batch(ix, use_edges=use_edges))
            total += criterion(logits, torch.from_numpy(y[ix].astype(np.float32))).item() * len(ix)
            predictions.extend(logits.numpy())
    logits = np.asarray(predictions)
    prob = 1 / (1 + np.exp(-logits))
    auc, ap = curve_metrics(y[indices], prob)
    return dict(bce=total / len(indices), auroc=auc, average_precision=ap,
                n=len(indices), n_pos=int((y[indices] == 1).sum()),
                at_050=at_threshold(y[indices], prob, .5),
                at_prior=at_threshold(y[indices], prob, tau_prior),
                max_probability=float(prob.max())), prob


def head_diagnostics(model, data, y, use_edges):
    """Reproduce the native failure mode test: how many head units can never fire,
    and what is the largest probability the trained head can emit on ANY genome."""
    model.eval()
    pooled = []
    with torch.no_grad():
        for start in range(0, len(y), 32):
            ix = np.arange(start, min(start + 32, len(y)))
            pooled.append(model.norm(model.pool(*data.batch(ix, use_edges=use_edges))))
    z = torch.cat(pooled)
    w1 = model.head[0].weight.detach()
    b1 = model.head[0].bias.detach()
    w2 = model.head[3].weight.detach().ravel()
    b2 = float(model.head[3].bias.detach())
    pre = z @ w1.T + b1
    active = (pre > 0).any(dim=0)
    logit = torch.relu(pre) @ w2 + b2
    return dict(head_units=int(len(active)),
                units_dead_on_all_graphs=int((~active).sum()),
                active_units_with_positive_output_weight=int(((w2 > 0) & active).sum()),
                positive_weight_units_dead=int(((w2 > 0) & ~active).sum()),
                sigmoid_final_bias=float(1 / (1 + np.exp(-b2))),
                max_probability_cohort=float(torch.sigmoid(logit).max()))


def run(args):
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "models").mkdir(exist_ok=True)
    data = rm.ReadoutDataset()
    splits = json.loads((rm.DATA / "splits.json").read_text())
    rows = []
    for drug in args.drugs:
        train, val, test = [np.asarray(splits[drug][k], dtype=int) for k in ["train", "val", "test"]]
        y = data.y[:, list(data.drugs).index(drug)]
        tau_prior = float(y[train].mean())
        for name in args.configs:
            moments, normalize, weight_mode, use_edges = rm.LADDER[name]
            tag = f"{name}_{drug}" if args.seed == 42 else f"{name}_{drug}_seed{args.seed}"
            path = OUT / f"{tag}.json"
            if path.exists() and not args.force:
                print(tag, "already done", flush=True)
                rows.append(json.loads(path.read_text()))
                continue
            random.seed(args.seed); np.random.seed(args.seed); torch.manual_seed(args.seed)
            data.prepare(train, weight_mode=weight_mode)
            model = rm.ReadoutGCN(moments=moments, normalize=normalize)
            criterion = nn.BCEWithLogitsLoss()
            optimizer = torch.optim.Adam(model.parameters(), lr=.001)
            rng = np.random.default_rng(42)
            best = dict(bce=np.inf)
            best_state, best_epoch, history = None, None, []
            started = time.time()
            for epoch in range(1, args.epochs + 1):
                model.train()
                total = 0.
                order = rng.permutation(train)
                for start in range(0, len(order), 32):
                    ix = order[start:start + 32]
                    optimizer.zero_grad(set_to_none=True)
                    logits = model(*data.batch(ix, use_edges=use_edges))
                    loss = criterion(logits, torch.from_numpy(y[ix].astype(np.float32)))
                    if not torch.isfinite(loss):
                        raise FloatingPointError("non-finite training loss")
                    loss.backward()
                    optimizer.step()
                    total += loss.item() * len(ix)
                vm, _ = evaluate(model, data, val, y, criterion, use_edges, tau_prior)
                history.append(dict(epoch=epoch, train_loss=total / len(train), val_bce=vm["bce"],
                                    val_f1_050=vm["at_050"]["f1"], val_ap=vm["average_precision"]))
                if vm["bce"] < best["bce"]:
                    best, best_epoch = vm, epoch
                    best_state = copy.deepcopy(model.state_dict())
                if epoch == 1 or epoch % 20 == 0:
                    print(tag, epoch, "train", round(total / len(train), 5), "val bce", round(vm["bce"], 5),
                          "val F1@.5", round(vm["at_050"]["f1"], 4), "best", best_epoch,
                          f"{time.time()-started:.0f}s", flush=True)
            model.load_state_dict(best_state)
            torch.save(dict(state_dict=best_state, epoch=best_epoch, config=name, drug=drug,
                            scaler=data.scaler, weight_mode=weight_mode, moments=list(moments),
                            normalize=normalize, use_edges=use_edges),
                       OUT / "models" / f"{tag}_best.pt")
            train_metrics, _ = evaluate(model, data, train, y, criterion, use_edges, tau_prior)
            record = dict(config=name, drug=drug, moments=list(moments), normalize=normalize,
                          weight_mode=weight_mode, use_edges=use_edges, best_epoch=best_epoch,
                          epochs=args.epochs, seed=args.seed, tau_prior=tau_prior,
                          parameters=sum(p.numel() for p in model.parameters()),
                          elapsed_seconds=time.time() - started,
                          validation=best, train=train_metrics,
                          diagnostics=head_diagnostics(model, data, y, use_edges),
                          graphs_sha256=hashlib.sha256((rm.DATA / "graphs.npz").read_bytes()).hexdigest())
            if args.test_eval:
                record["test"], _ = evaluate(model, data, test, y, criterion, use_edges, tau_prior)
            path.write_text(json.dumps(record, indent=2))
            pd.DataFrame(history).to_csv(OUT / f"{tag}_history.csv", index=False)
            print("DONE", tag, json.dumps(dict(val_bce=best["bce"], val_f1=best["at_050"]["f1"],
                                               val_ap=best["average_precision"])), flush=True)
            rows.append(record)
    if rows:
        flat = pd.DataFrame([dict(config=r["config"], drug=r["drug"], best_epoch=r["best_epoch"],
                                  val_bce=r["validation"]["bce"], val_auroc=r["validation"]["auroc"],
                                  val_ap=r["validation"]["average_precision"],
                                  val_f1_050=r["validation"]["at_050"]["f1"],
                                  val_recall_050=r["validation"]["at_050"]["recall"],
                                  val_precision_050=r["validation"]["at_050"]["precision"],
                                  val_f1_prior=r["validation"]["at_prior"]["f1"],
                                  val_recall_prior=r["validation"]["at_prior"]["recall"],
                                  val_vme_050=r["validation"]["at_050"]["vme"],
                                  val_me_050=r["validation"]["at_050"]["me"],
                                  train_f1_050=r["train"]["at_050"]["f1"],
                                  dead_head_units=r["diagnostics"]["units_dead_on_all_graphs"],
                                  max_prob_cohort=r["diagnostics"]["max_probability_cohort"])
                             for r in rows])
        out = OUT / "ladder_validation.csv"
        if out.exists():
            flat = pd.concat([pd.read_csv(out), flat]).drop_duplicates(["config", "drug"], keep="last")
        flat.sort_values(["drug", "config"]).to_csv(out, index=False)
        print(flat.to_string(index=False), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--drugs", nargs="+", default=rm.DRUGS)
    p.add_argument("--configs", nargs="+", default=list(rm.LADDER))
    p.add_argument("--epochs", type=int, default=200)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--force", action="store_true")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--test-eval", action="store_true")
    run(p.parse_args())
