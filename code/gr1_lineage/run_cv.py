"""Stage 2: cross-validated gene-set models under lineage-grouped vs random folds.

Everything but the fold scheme is frozen at the stage 1 values. Each genome is
predicted exactly once, in the fold where its whole lineage cluster was absent
from training (scheme L) or where it simply fell at random (scheme R).

Two readouts are saved for every run, declared in PLAN.md section 3.3:
  best   the checkpoint with the lowest inner validation BCE
  final  the state after the last epoch, with no selection at all

Runs under .venv-gr1 (torch 2.5.1), the same interpreter as the published run.

  KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_lineage/run_cv.py \
      --schemes L150 R150 --threads 4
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

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "code/gr1_geneset"))
sys.path.insert(0, str(HERE))
import geneset_data as gd                                            # noqa: E402
from geneset_model import GeneSetModel, LADDER, curve_metrics, at_threshold  # noqa: E402
from folds import inner_split, scheme_spec, N_FOLDS                 # noqa: E402

OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DATA = ROOT / "data/gr1_gcn"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
CONFIGS = ["G3_wide_attn", "G2_wide"]
WEIGHT_DECAY = 1e-3          # frozen, stage 1 value
EPOCHS = 200
SEED = 42


def prepare_fold(data, inner_train, tag):
    """Vocabulary and PPMI embedding from this fold's inner training genomes only.

    Label blind and drug independent, so one call serves all five antibiotics.
    Cached under this experiment's own directory; the stage 1 cache is never
    touched, and the cache key is the exact index set it was built from.
    """
    cache = OUT / "cache" / f"{tag}.npz"
    cache.parent.mkdir(parents=True, exist_ok=True)
    key = gd._hash_indices(inner_train)
    if cache.exists():
        stored = np.load(cache)
        if str(stored["train_hash"]) != key:
            raise ValueError(f"cache {tag} was built on a different index set")
        vocab, embedding = stored["vocab"], stored["embedding"]
    else:
        vocab = gd.build_vocabulary(data.x, inner_train)
        embedding = gd.ppmi_embedding(
            data.x[np.ix_(inner_train, vocab)].astype(np.float64))
        np.savez_compressed(cache, vocab=vocab, embedding=embedding, train_hash=key)
    data.vocab = vocab
    data.presence = data.x[:, vocab].astype(np.float32)
    data.embedding = torch.from_numpy(np.ascontiguousarray(embedding))
    data.members = [np.flatnonzero(row).astype(np.int64) for row in data.presence]
    data.t_presence = torch.from_numpy(data.presence)
    return dict(n_vocabulary=int(len(vocab)), embedding_dim=int(embedding.shape[1]),
                set_size_median=float(np.median([len(m) for m in data.members])))


def predict(model, data, indices, batch_size=64):
    model.eval()
    logits = []
    with torch.no_grad():
        for start in range(0, len(indices), batch_size):
            logits.extend(model(*data.batch(indices[start:start + batch_size])).numpy())
    return 1 / (1 + np.exp(-np.asarray(logits, dtype=np.float64)))


def bce_of(model, data, indices, y, criterion, batch_size=64):
    model.eval()
    total = 0.0
    with torch.no_grad():
        for start in range(0, len(indices), batch_size):
            ix = indices[start:start + batch_size]
            logits = model(*data.batch(ix))
            total += criterion(logits, torch.from_numpy(y[ix].astype(np.float32))).item() * len(ix)
    return total / len(indices)


def run(args):
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    data = gd.GeneSetDataset()
    genomes = list(data.ids)
    table = pd.read_csv(OUT / "folds.csv")
    if list(table.genome_id) != genomes:
        raise ValueError("fold table and cohort order differ")

    rows, records = [], []
    started_all = time.time()
    for scheme in args.schemes:
        spec = scheme_spec(scheme)
        clusters = table[spec["cluster_column"]].to_numpy()
        assignment = table[spec["fold_column"]].to_numpy()
        for fold in range(N_FOLDS):
            held = np.flatnonzero(assignment == fold)
            train_mask = assignment != fold
            itrain_mask, ival_mask = inner_split(scheme, clusters, train_mask, seed=SEED)
            itrain, ival = np.flatnonzero(itrain_mask), np.flatnonzero(ival_mask)
            assert not (set(itrain) & set(ival)) and not (set(itrain) & set(held))
            meta = prepare_fold(data, itrain, f"{scheme}_f{fold}")
            print(f"[{scheme} fold {fold}] held {len(held)} inner_train {len(itrain)} "
                  f"inner_val {len(ival)} vocab {meta['n_vocabulary']}", flush=True)

            for drug in DRUGS:
                y = data.y[:, data.drugs.index(drug)].astype(np.float32)
                for name in args.configs:
                    tag = f"{scheme}_f{fold}_{drug}_{name}"
                    config = LADDER[name]
                    random.seed(SEED)
                    np.random.seed(SEED)
                    torch.manual_seed(SEED)
                    model = GeneSetModel(data.embedding, config["use_set"],
                                         config["attention"], config["wide"])
                    optimizer = torch.optim.Adam(
                        model.parameter_groups(WEIGHT_DECAY), lr=1e-3)
                    criterion = nn.BCEWithLogitsLoss()
                    rng = np.random.default_rng(SEED)
                    best, best_epoch, best_state = np.inf, None, None
                    t0 = time.time()
                    for epoch in range(1, args.epochs + 1):
                        model.train()
                        order = rng.permutation(itrain)
                        for start in range(0, len(order), 32):
                            ix = order[start:start + 32]
                            optimizer.zero_grad(set_to_none=True)
                            loss = criterion(model(*data.batch(ix)),
                                             torch.from_numpy(y[ix]))
                            if not torch.isfinite(loss):
                                raise FloatingPointError(f"non-finite loss in {tag}")
                            loss.backward()
                            optimizer.step()
                        v = bce_of(model, data, ival, y, criterion)
                        if v < best:
                            best, best_epoch = v, epoch
                            best_state = copy.deepcopy(model.state_dict())
                    final_state = copy.deepcopy(model.state_dict())

                    for readout, state in (("best", best_state), ("final", final_state)):
                        model.load_state_dict(state)
                        prob = predict(model, data, held)
                        rows.append(pd.DataFrame(dict(
                            scheme=scheme, fold=fold, drug=drug, config=name,
                            readout=readout, genome_id=[genomes[i] for i in held],
                            y=y[held].astype(int), probability=prob)))
                    records.append(dict(
                        tag=tag, scheme=scheme, fold=fold, drug=drug, config=name,
                        n_held=len(held), n_held_pos=int(y[held].sum()),
                        n_inner_train=len(itrain), n_inner_train_pos=int(y[itrain].sum()),
                        n_inner_val=len(ival), n_inner_val_pos=int(y[ival].sum()),
                        best_epoch=best_epoch, best_inner_val_bce=float(best),
                        seconds=time.time() - t0, torch_version=torch.__version__,
                        parameters=sum(p.numel() for p in model.parameters()), **meta))
                    print(f"  {tag:38s} best_ep {best_epoch:>3} "
                          f"inner_val_bce {best:.4f} {time.time()-t0:.0f}s", flush=True)

    suffix = "_".join(args.schemes)
    pd.concat(rows, ignore_index=True).to_csv(OUT / f"predictions_{suffix}.csv", index=False)
    pd.DataFrame(records).to_csv(OUT / f"runs_{suffix}.csv", index=False)
    print(f"\nwrote predictions_{suffix}.csv and runs_{suffix}.csv in {time.time()-started_all:.0f}s")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--schemes", nargs="+", default=["L150", "R150"])
    p.add_argument("--configs", nargs="+", default=CONFIGS)
    p.add_argument("--epochs", type=int, default=EPOCHS)
    p.add_argument("--threads", type=int, default=4)
    run(p.parse_args())
