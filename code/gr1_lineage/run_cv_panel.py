"""The gene-set architecture on the 71 allele panel. Amendment A15.

A12 showed the architecture on the Roary matrix loses to a linear model on the
panel, and left the right question open: what happens when the architecture is
given the good input. This file answers it.

The architecture is `GeneSetModel` from stage 1, imported unchanged. Every
hyperparameter is the stage 1 value. The only thing that differs from
`run_cv.py` is the input matrix, plus the two deviations declared in the A15
section of PLAN.md:

  1 one sentinel column `no_determinant`, because set pooling is undefined on an
    empty set and 919 of 1167 genomes carry no named allele
  2 the vocabulary is every panel column with non-zero variance on the inner
    training genomes, not the 1 to 99 per cent band, because on a determinant
    panel the rare alleles are the signal

All five rungs run and all five are reported; see rule 58.

  KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_lineage/run_cv_panel.py \
      --schemes L150v --threads 4
"""
from pathlib import Path
import argparse
import copy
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
from geneset_model import GeneSetModel, LADDER                       # noqa: E402
from folds import inner_split, scheme_spec, N_FOLDS                  # noqa: E402

OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
CONFIGS = ["G0_mean", "G1_attn", "G2_wide", "G3_wide_attn", "A1_shuffle"]
WEIGHT_DECAY = 1e-3          # frozen, stage 1 value
EPOCHS = 200                 # frozen, stage 1 value
SEED = 42
SENTINEL = "no_determinant"  # the A15 deviation 1


def panel_matrix():
    """The 71 allele panel, aligned to the cohort order. No sentinel yet.

    The sentinel cannot be built here. A first attempt did build it globally and
    the guard in prepare_fold caught the consequence: an allele carried by one
    held-out genome and by nobody in that fold's training rows is dropped from
    the vocabulary, and that genome is then left with an empty set even though it
    does carry a determinant. So the sentinel has to mean "carries nothing IN
    THIS FOLD'S VOCABULARY", which is a per fold quantity.
    """
    archive = np.load(ROOT / "data/gr1_gcn/accessory_original.npz", allow_pickle=False)
    genomes = [str(g) for g in archive["genomes"]]
    frame = pd.read_csv(ROOT / "results/seqgraph_data/determ_allele.csv", index_col=0)
    if list(frame.index) != genomes:
        raise ValueError("allele table and cohort order differ")
    return frame.to_numpy().astype(np.uint8), list(frame.columns), genomes


def prepare_fold(data, inner_train, tag):
    """Every usable panel column, with a PPMI embedding from the inner train rows.

    Deviation 2 of A15: no frequency band. `gd.ppmi_embedding` is the stage 1
    function, imported unchanged. The cache key is the exact index set, so a hit
    can never be a different split.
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
        vocab = np.flatnonzero(data.x[inner_train].std(axis=0) > 0).astype(np.int64)
        presence = _with_sentinel(data.x, vocab)
        embedding = gd.ppmi_embedding(presence[inner_train].astype(np.float64))
        np.savez_compressed(cache, vocab=vocab, embedding=embedding, train_hash=key)
    data.vocab = vocab
    data.presence = _with_sentinel(data.x, vocab)
    data.embedding = torch.from_numpy(np.ascontiguousarray(embedding))
    data.members = [np.flatnonzero(row).astype(np.int64) for row in data.presence]
    empty = sum(1 for m in data.members if len(m) == 0)
    if empty:
        raise ValueError(f"{empty} genomes have an empty set, the sentinel failed")
    data.t_presence = torch.from_numpy(data.presence)
    sizes = [len(m) for m in data.members]
    return dict(n_vocabulary=int(data.presence.shape[1]),
                n_alleles_in_vocabulary=int(len(vocab)),
                embedding_dim=int(embedding.shape[1]),
                sentinel_carriers=int(data.presence[:, -1].sum()),
                set_size_median=float(np.median(sizes)), set_size_min=int(min(sizes)),
                set_size_max=int(max(sizes)))


def _with_sentinel(x, vocab):
    """This fold's allele columns, plus one column meaning "none of the above".

    The sentinel is always kept, whatever its variance, because without it the
    set of a genome carrying no vocabulary allele is empty and both poolings in
    `GeneSetModel` are undefined there. Declared as deviation 1 of A15.
    """
    kept = x[:, vocab].astype(np.float32)
    empty = (kept.sum(axis=1) == 0).astype(np.float32)[:, None]
    return np.ascontiguousarray(np.hstack([kept, empty]))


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
            total += criterion(logits,
                               torch.from_numpy(y[ix].astype(np.float32))).item() * len(ix)
    return total / len(indices)


def run(args):
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    data = gd.GeneSetDataset()
    matrix, names, genomes = panel_matrix()
    if list(data.ids) != genomes:
        raise ValueError("dataset and panel genome order differ")
    data.x = matrix                      # the only substantive change from run_cv.py
    print(f"panel input {matrix.shape}, the sentinel column is added per fold",
          flush=True)

    table = pd.read_csv(OUT / "folds.csv")
    if list(table.genome_id) != genomes:
        raise ValueError("fold table and cohort order differ")

    rows, records = [], []
    started = time.time()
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
            assert not (set(ival) & set(held))
            meta = prepare_fold(data, itrain, f"panelarch_{scheme}_f{fold}")
            print(f"[{scheme} fold {fold}] held {len(held)} inner_train {len(itrain)} "
                  f"inner_val {len(ival)} vocab {meta['n_vocabulary']} "
                  f"set sizes {meta['set_size_min']} to {meta['set_size_max']}",
                  flush=True)

            for drug in DRUGS:
                y = data.y[:, data.drugs.index(drug)].astype(np.float32)
                for name in args.configs:
                    tag = f"{scheme}_f{fold}_{drug}_{name}"
                    config = LADDER[name]
                    random.seed(SEED)
                    np.random.seed(SEED)
                    torch.manual_seed(SEED)
                    if config["shuffle"]:
                        # permute over the FULL vocabulary, sentinel included: the
                        # embedding has one row more than `data.vocab` has entries,
                        # and using len(data.vocab) here sized the wide path wrong
                        order = np.random.default_rng(SEED).permutation(
                            data.embedding.shape[0])
                        embedding = data.embedding[torch.from_numpy(order)].clone()
                    else:
                        embedding = data.embedding
                    model = GeneSetModel(embedding, config["use_set"],
                                         config["attention"], config["wide"])
                    optimizer = torch.optim.Adam(
                        model.parameter_groups(WEIGHT_DECAY), lr=1e-3)
                    criterion = nn.BCEWithLogitsLoss()
                    rng = np.random.default_rng(SEED)
                    best, best_epoch, best_state = np.inf, None, None
                    t0 = time.time()
                    for epoch in range(1, args.epochs + 1):
                        model.train()
                        shuffled = rng.permutation(itrain)
                        for start in range(0, len(shuffled), 32):
                            ix = shuffled[start:start + 32]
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
                        n_inner_train=len(itrain), n_inner_val=len(ival),
                        best_epoch=best_epoch, best_inner_val_bce=float(best),
                        seconds=time.time() - t0, torch_version=torch.__version__,
                        parameters=sum(p.numel() for p in model.parameters()), **meta))
                    print(f"  {tag:40s} best_ep {best_epoch:>3} "
                          f"val_bce {best:.4f} {time.time()-t0:.0f}s", flush=True)

    pd.concat(rows, ignore_index=True).to_csv(OUT / "panelarch_predictions.csv", index=False)
    pd.DataFrame(records).to_csv(OUT / "panelarch_runs.csv", index=False)
    print(f"\nwrote panelarch_predictions.csv and panelarch_runs.csv "
          f"in {time.time()-started:.0f}s")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--schemes", nargs="+", default=["L150v"])
    p.add_argument("--configs", nargs="+", default=CONFIGS)
    p.add_argument("--epochs", type=int, default=EPOCHS)
    p.add_argument("--threads", type=int, default=4)
    run(p.parse_args())
