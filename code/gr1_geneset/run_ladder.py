"""Run the pre-declared gene-set ladder. Selection uses train/validation only.

  .venv-gr1/bin/python code/gr1_geneset/run_ladder.py --drugs AMP --configs G3_wide_attn
"""
from pathlib import Path
import argparse
import copy
import json
import random
import sys
import time
import numpy as np
import pandas as pd
import torch
from torch import nn

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geneset_data as gd
from geneset_model import GeneSetModel, LADDER, curve_metrics, at_threshold

OUT = gd.OUT
WEIGHT_DECAY = 1e-3          # frozen in PLAN.md section 2.4


def evaluate(model, data, indices, y, criterion, tau_prior, batch_size=32):
    total, predictions = 0., []
    model.eval()
    with torch.no_grad():
        for start in range(0, len(indices), batch_size):
            ix = indices[start:start + batch_size]
            logits = model(*data.batch(ix))
            total += criterion(logits, torch.from_numpy(y[ix].astype(np.float32))).item() * len(ix)
            predictions.extend(logits.numpy())
    prob = 1 / (1 + np.exp(-np.asarray(predictions)))
    auc, ap = curve_metrics(y[indices], prob)
    return dict(bce=total / len(indices), auroc=auc, average_precision=ap,
                n=len(indices), n_pos=int((y[indices] == 1).sum()),
                at_050=at_threshold(y[indices], prob, .5),
                at_prior=at_threshold(y[indices], prob, tau_prior),
                max_probability=float(prob.max())), prob


def attention_diagnostics(model, data, train, vocab_size):
    """How much attention mass the model puts outside the most common genes."""
    if not model.attention:
        return dict(attention=False)
    model.eval()
    shares = []
    with torch.no_grad():
        for start in range(0, len(train), 32):
            idx, mask, _ = data.batch(train[start:start + 32])
            alpha = model.weights(idx, mask)
            top = torch.sort(alpha, dim=1, descending=True).values
            shares.append(top[:, :20].sum(dim=1).numpy())
    share = np.concatenate(shares)
    uniform = 20.0 / np.median([len(m) for m in data.members])
    return dict(attention=True, top20_mass_mean=float(share.mean()),
                top20_mass_if_uniform=float(uniform),
                concentration_ratio=float(share.mean() / uniform),
                score_std=float(model.score.detach().std()))


def run(args):
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "models").mkdir(exist_ok=True)
    data = gd.GeneSetDataset()
    splits = json.loads((gd.DATA / "splits.json").read_text())
    for drug in args.drugs:
        train, val, test = [np.asarray(splits[drug][k], dtype=int) for k in ["train", "val", "test"]]
        y = data.y[:, data.drugs.index(drug)].astype(np.float32)
        tau_prior = float(y[train].mean())
        for name in args.configs:
            config = LADDER[name]
            tag = f"{name}_{drug}" + ("" if args.seed == 42 else f"_seed{args.seed}")
            target = OUT / f"{tag}.json"
            if target.exists() and not args.force:
                print(tag, "already complete", flush=True)
                continue
            random.seed(args.seed)
            np.random.seed(args.seed)
            torch.manual_seed(args.seed)
            meta = data.prepare(drug, train, shuffle_embedding=config["shuffle"], seed=args.seed)
            model = GeneSetModel(data.embedding, config["use_set"], config["attention"], config["wide"])
            optimizer = torch.optim.Adam(model.parameter_groups(WEIGHT_DECAY), lr=1e-3)
            criterion = nn.BCEWithLogitsLoss()
            if args.benchmark:
                # Times one epoch and writes nothing: no smoke-test file can survive.
                started = time.time()
                for start in range(0, len(train), 32):
                    ix = train[start:start + 32]
                    optimizer.zero_grad(set_to_none=True)
                    loss = criterion(model(*data.batch(ix)), torch.from_numpy(y[ix]))
                    loss.backward()
                    optimizer.step()
                print(json.dumps(dict(tag=tag, seconds_per_epoch=time.time() - started,
                                      parameters=sum(p.numel() for p in model.parameters()),
                                      **meta)), flush=True)
                continue
            rng = np.random.default_rng(args.seed)
            best, best_epoch, best_state, history = np.inf, None, None, []
            started = time.time()
            for epoch in range(1, args.epochs + 1):
                model.train()
                total, order = 0., rng.permutation(train)
                for start in range(0, len(order), 32):
                    ix = order[start:start + 32]
                    optimizer.zero_grad(set_to_none=True)
                    loss = criterion(model(*data.batch(ix)), torch.from_numpy(y[ix]))
                    if not torch.isfinite(loss):
                        raise FloatingPointError("non-finite training loss")
                    loss.backward()
                    optimizer.step()
                    total += loss.item() * len(ix)
                validation, _ = evaluate(model, data, val, y, criterion, tau_prior)
                history.append(dict(epoch=epoch, train_loss=total / len(train),
                                    val_loss=validation["bce"], elapsed=time.time() - started))
                if validation["bce"] < best:
                    best, best_epoch = validation["bce"], epoch
                    best_state = copy.deepcopy(model.state_dict())
                if epoch == 1 or epoch % 25 == 0:
                    print(tag, epoch, "train", round(total / len(train), 5),
                          "val", round(validation["bce"], 5), "best", best_epoch,
                          f"{time.time()-started:.0f}s", flush=True)
            model.load_state_dict(best_state)
            torch.save(dict(state_dict=best_state, epoch=best_epoch, val_bce=best,
                            config=config, meta=meta, drug=drug, seed=args.seed,
                            epochs=args.epochs), OUT / "models" / f"{tag}_best.pt")
            record = dict(rung=name, drug=drug, seed=args.seed, epochs=args.epochs,
                          best_epoch=best_epoch, tau_prior=tau_prior,
                          parameters=sum(p.numel() for p in model.parameters()),
                          elapsed_seconds=time.time() - started,
                          torch_version=torch.__version__, **meta, **config)
            for split_name, indices in (("train", train), ("validation", val)):
                metrics, _ = evaluate(model, data, indices, y, criterion, tau_prior)
                record[split_name] = metrics
            record["attention"] = attention_diagnostics(model, data, train, meta["n_vocabulary"])
            target.write_text(json.dumps(record, indent=2))
            pd.DataFrame(history).to_csv(OUT / f"{tag}_history.csv", index=False)
            print("COMPLETED", tag, "val bce", round(best, 5),
                  "val AP", round(record["validation"]["average_precision"], 4),
                  "val F1", round(record["validation"]["at_050"]["f1"], 4), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--drugs", nargs="+", default=["AMP", "AUG", "AXO", "CHL", "FOX"])
    parser.add_argument("--configs", nargs="+", default=list(LADDER))
    parser.add_argument("--epochs", type=int, default=200)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--benchmark", action="store_true")
    run(parser.parse_args())
