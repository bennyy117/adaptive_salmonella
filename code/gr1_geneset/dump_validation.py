"""Write per-genome validation probabilities for each rung, for paired tests."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
import torch
from torch import nn

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geneset_data as gd
from geneset_model import GeneSetModel, LADDER
from run_ladder import evaluate

OUT = gd.OUT
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]

data = gd.GeneSetDataset()
splits = json.loads((gd.DATA / "splits.json").read_text())
for rung, config in LADDER.items():
    for drug in DRUGS:
        path = OUT / "models" / f"{rung}_{drug}_best.pt"
        if not path.exists():
            continue
        train, val = [np.asarray(splits[drug][k], dtype=int) for k in ["train", "val"]]
        y = data.y[:, data.drugs.index(drug)].astype(np.float32)
        data.prepare(drug, train, shuffle_embedding=config["shuffle"])
        model = GeneSetModel(data.embedding, config["use_set"], config["attention"], config["wide"])
        model.load_state_dict(torch.load(path, weights_only=False)["state_dict"])
        _, probability = evaluate(model, data, val, y, nn.BCEWithLogitsLoss(), float(y[train].mean()))
        pd.DataFrame(dict(genome_id=data.ids[val], y=y[val], probability=probability)).to_csv(
            OUT / f"{rung}_validation_{drug}.csv", index=False)
        print("wrote", rung, drug, flush=True)
