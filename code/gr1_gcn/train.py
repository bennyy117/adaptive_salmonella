"""GR1 architecture: GCN(3,128) -> ReLU -> GCN(128,128) -> ReLU
-> global mean pool -> Linear(128,64) -> ReLU -> Dropout(.3) -> Linear(64,1).

CPU sparse-matrix implementation of the standard normalized GCN operator.
The report's architecture, optimizer, split, loss and threshold are kept fixed.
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

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn"


class GR1GCN(nn.Module):
    def __init__(self):
        super().__init__()
        self.w1 = nn.Parameter(torch.empty(3, 128))
        self.b1 = nn.Parameter(torch.zeros(128))
        self.w2 = nn.Parameter(torch.empty(128, 128))
        self.b2 = nn.Parameter(torch.zeros(128))
        nn.init.xavier_uniform_(self.w1)
        nn.init.xavier_uniform_(self.w2)
        self.head = nn.Sequential(nn.Linear(128, 64), nn.ReLU(), nn.Dropout(.3), nn.Linear(64, 1))

    def forward(self, normalized_ax, adjacency, sizes):
        # A_norm(X W) = (A_norm X) W: first sparse multiplication can be cached.
        # Bias is added AFTER graph aggregation, matching GCNConv.
        h = torch.relu(normalized_ax @ self.w1 + self.b1)
        h = torch.relu(torch.sparse.mm(adjacency, h) @ self.w2 + self.b2)
        pooled = torch.stack([part.mean(dim=0) for part in torch.split(h, sizes)])
        return self.head(pooled).squeeze(-1)


class GraphDataset:
    def __init__(self):
        self.archive = np.load(DATA / "graphs.npz", allow_pickle=False)
        z = self.archive
        self.ids, self.drugs, self.y = z["genomes"], z["drugs"], z["y"]
        self.x, self.ax, self.aones = z["x"], z["ax"], z["aones"]
        self.node_ptr, self.edge_ptr = z["node_ptr"], z["edge_ptr"]
        self.crow, self.columns, self.values = z["indptr"], z["columns"], z["values"]

    def prepare(self, train):
        # Pool only training nodes when fitting the three-feature scaler.
        n = 0
        total, squared = np.zeros(3, dtype=np.float64), np.zeros(3, dtype=np.float64)
        for i in train:
            x = self.x[self.node_ptr[i]:self.node_ptr[i+1]].astype(np.float64)
            n += len(x)
            total += x.sum(axis=0)
            squared += (x*x).sum(axis=0)
        mean = total/n
        scale = np.sqrt(np.maximum(squared/n-mean*mean, 1e-12))
        self.scaler = dict(mean=mean.tolist(), scale=scale.tolist(), n_train_nodes=n)
        self.scaled_ax = torch.from_numpy(((self.ax - self.aones[:, None]*mean)/scale).astype(np.float32))
        self.t_columns = torch.from_numpy(self.columns)
        self.t_values = torch.from_numpy(self.values)
        self.t_crow = torch.from_numpy(self.crow)

    def batch(self, indices):
        features, csr, col, value, sizes = [], [], [], [], []
        node_offset, edge_offset = 0, 0
        for i in indices:
            n0, n1 = self.node_ptr[i:i+2]
            e0, e1 = self.edge_ptr[i:i+2]
            sizes.append(int(n1-n0))
            features.append(self.scaled_ax[n0:n1])
            # Each preceding graph contributes one extra leading zero to indptr.
            csr.append(self.t_crow[n0+i:n1+i] + edge_offset)
            col.append(self.t_columns[e0:e1] + node_offset)
            value.append(self.t_values[e0:e1])
            node_offset += n1-n0
            edge_offset += e1-e0
        csr.append(torch.tensor([edge_offset], dtype=torch.int64))
        adjacency = torch.sparse_csr_tensor(torch.cat(csr), torch.cat(col), torch.cat(value),
                                             size=(node_offset, node_offset))
        return torch.cat(features), adjacency, sizes


def classification_metrics(y, p):
    pred = p >= .5
    r, s = y == 1, y == 0
    tp, fp, fn, tn = int((pred&r).sum()), int((pred&s).sum()), int((~pred&r).sum()), int((~pred&s).sum())
    ranks = pd.Series(p).rank(method="average").to_numpy()
    auc = (ranks[r].sum()-r.sum()*(r.sum()+1)/2)/(r.sum()*s.sum()) if r.any() and s.any() else None
    return dict(accuracy=(tp+tn)/len(y), precision=tp/max(tp+fp, 1), recall=tp/max(tp+fn, 1),
                f1=2*tp/max(2*tp+fp+fn, 1), auroc=auc, tp=tp, fp=fp, fn=fn, tn=tn,
                threshold=.5, n=len(y), n_R=int(r.sum()))


def inference(model, dataset, indices, y, loss, batch_size=32):
    total, predictions = 0., []
    model.eval()
    with torch.no_grad():
        for start in range(0, len(indices), batch_size):
            ix = indices[start:start+batch_size]
            predicted = model(*dataset.batch(ix))
            target = torch.from_numpy(y[ix].astype(np.float32))
            total += loss(predicted, target).item()*len(ix)
            predictions.extend(predicted.numpy())
    return total/len(indices), np.asarray(predictions)


def run(args):
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    data = GraphDataset()
    splits = json.loads((DATA / "splits.json").read_text())
    (OUT / "models").mkdir(exist_ok=True)
    for drug in args.drugs:
        prefix = args.task + "_" + drug
        if (OUT / (prefix+"_metrics.json")).exists() and not args.force and not args.benchmark:
            print(prefix, "already completed; retaining existing test evaluation", flush=True)
            continue
        random.seed(42)
        np.random.seed(42)
        torch.manual_seed(42)
        train, val, test = [np.asarray(splits[drug][key], dtype=int) for key in ["train", "val", "test"]]
        data.prepare(train)
        if args.task == "classification":
            y = data.y[:, list(data.drugs).index(drug)]
            target_mean, target_scale = 0., 1.
            criterion = nn.BCEWithLogitsLoss()
        else:
            # Optional GR1 regression head uses the same backbone, plain MSE,
            # and the original paper's numeric MIC; no ordinal decoder/fusion.
            mic = pd.read_csv(DATA / "mic.csv", index_col=0).reindex(data.ids)
            raw_y = mic[drug].to_numpy(dtype=np.float32)
            target_mean, target_scale = float(raw_y[train].mean()), float(raw_y[train].std())
            y = (raw_y-target_mean)/max(target_scale, 1e-8)
            criterion = nn.MSELoss()
        model = GR1GCN()
        optimizer = torch.optim.Adam(model.parameters(), lr=.001)
        rng = np.random.default_rng(42)
        if args.benchmark:
            ix = train[:32]
            batch = data.batch(ix)
            start = time.time()
            for _ in range(5):
                optimizer.zero_grad()
                value = criterion(model(*batch), torch.from_numpy(y[ix].astype(np.float32)))
                value.backward()
                optimizer.step()
            print(json.dumps(dict(seconds_per_train_batch=(time.time()-start)/5,
                                  estimated_seconds_per_epoch=(time.time()-start)/5*np.ceil(len(train)/32),
                                  parameters=sum(p.numel() for p in model.parameters()), nodes=sum(batch[2]),
                                  adjacency_nonzero=batch[1]._nnz())), flush=True)
            return
        best_loss, best_epoch, best_state = np.inf, None, None
        history = []
        started = time.time()
        for epoch in range(1, args.epochs+1):
            model.train()
            total = 0.
            order = rng.permutation(train)
            for start in range(0, len(order), 32):
                ix = order[start:start+32]
                optimizer.zero_grad(set_to_none=True)
                predicted = model(*data.batch(ix))
                loss = criterion(predicted, torch.from_numpy(y[ix].astype(np.float32)))
                if not torch.isfinite(loss):
                    raise FloatingPointError("Non-finite training loss")
                loss.backward()
                optimizer.step()
                total += loss.item()*len(ix)
            val_loss, _ = inference(model, data, val, y, criterion)
            history.append(dict(epoch=epoch, train_loss=total/len(train), val_loss=val_loss, elapsed=time.time()-started))
            if val_loss < best_loss:
                best_loss, best_epoch = val_loss, epoch
                best_state = copy.deepcopy(model.state_dict())
                torch.save(dict(state_dict=best_state, epoch=epoch, val_loss=val_loss,
                                scaler=data.scaler, target_mean=target_mean, target_scale=target_scale),
                           OUT / "models" / (prefix+"_best.pt"))
            if epoch == 1 or epoch % 10 == 0:
                print(prefix, epoch, "train", round(total/len(train), 5), "val", round(val_loss, 5),
                      "best epoch", best_epoch, f"{time.time()-started:.1f}s", flush=True)
                pd.DataFrame(history).to_csv(OUT / (prefix+"_history.csv"), index=False)
        model.load_state_dict(best_state)
        test_loss, prediction = inference(model, data, test, y, criterion)
        if args.task == "classification":
            probability = 1/(1+np.exp(-prediction))
            metrics = classification_metrics(y[test], probability)
            output = pd.DataFrame(dict(genome_id=data.ids[test], y=y[test], probability=probability,
                                       prediction=(probability >= .5).astype(int)))
        else:
            prediction = prediction*target_scale+target_mean
            observed = raw_y[test]
            error = prediction-observed
            metrics = dict(n=len(test), mae=float(np.abs(error).mean()), rmse=float(np.sqrt((error**2).mean())),
                           r2=float(1-(error**2).sum()/((observed-observed.mean())**2).sum()))
            output = pd.DataFrame(dict(genome_id=data.ids[test], MIC=observed, prediction_MIC=prediction))
        metrics.update(drug=drug, task=args.task, best_epoch=best_epoch, best_val_loss=best_loss,
                       final_test_loss=test_loss, epochs=args.epochs, n_train=len(train), n_val=len(val),
                       elapsed_seconds=time.time()-started, torch_version=torch.__version__, device="cpu",
                       threads=args.threads, scaler=data.scaler,
                       graphs_sha256=hashlib.sha256((DATA/"graphs.npz").read_bytes()).hexdigest())
        output.to_csv(OUT / (prefix+"_test_predictions.csv"), index=False)
        (OUT / (prefix+"_metrics.json")).write_text(json.dumps(metrics, indent=2))
        pd.DataFrame(history).to_csv(OUT / (prefix+"_history.csv"), index=False)
        print("COMPLETED", prefix, json.dumps(metrics), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--task", choices=["classification", "regression"], default="classification")
    parser.add_argument("--drugs", nargs="+", default=["AMP", "AUG", "AXO", "CHL", "FOX"])
    parser.add_argument("--epochs", type=int, default=200)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--benchmark", action="store_true")
    parser.add_argument("--force", action="store_true")
    run(parser.parse_args())
