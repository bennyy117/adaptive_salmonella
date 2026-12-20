"""Independently replay the pilot on its train/validation rows and inspect completion."""
import json

import numpy as np
import pandas as pd
import torch

import train
from audit_results import check_split, close, require, sha256
from seed_pilot import ROOT, SOURCE, OUT, evaluate, write_json


def run():
    torch.set_num_threads(2)
    torch.set_num_interop_threads(1)
    config = json.loads((OUT / "config.json").read_text())
    status = json.loads((OUT / "status.json").read_text())
    metrics = json.loads((OUT / "metrics.json").read_text())
    require(status["status"] == "completed", "Pilot is not complete")
    require(config["model_seed"] == 7 and config["minibatch_order_seed"] == 42, "Wrong RNG control")
    require(config["epochs"] == metrics["epochs"] == 200, "Incomplete epoch count")
    require(not metrics["test_evaluated"] and not config["test_evaluation"], "Unexpected holdout evaluation")
    for relative, digest in config["source_sha256"].items():
        require(sha256(ROOT / relative) == digest, f"Frozen source changed: {relative}")
    history = pd.read_csv(OUT / "history.csv")
    require(history.epoch.tolist() == list(range(1, 201)), "Missing epoch history")
    require(np.isfinite(history[["train_loss", "val_loss"]]).all().all(), "Invalid loss history")
    best = history.loc[history.val_loss.idxmin()]
    saved = torch.load(OUT / "best.pt", map_location="cpu", weights_only=True)
    require(int(best.epoch) == saved["epoch"] == metrics["best_epoch"], "Best checkpoint selection mismatch")
    close([saved["val_loss"], metrics["best_val_loss"]], best.val_loss, "Best validation loss mismatch")
    last = torch.load(OUT / "last.pt", map_location="cpu", weights_only=True)
    require(last["epoch"] == 200 and len(last["history"]) == 200, "Incomplete resume checkpoint")
    # 816 train samples, batch 32 => 26 optimizer steps in each of 200 epochs.
    steps = [int(state["step"].item()) for state in last["optimizer"]["state"].values()]
    require(steps and set(steps) == {5200}, "Optimizer did not complete 5,200 updates per parameter")
    data = train.GraphDataset()
    split = json.loads((ROOT / "data/gr1_gcn/splits.json").read_text())["AMP"]
    tr, val, _held_out = check_split(split, len(data.ids))
    data.prepare(tr)
    for key in ["mean", "scale", "n_train_nodes"]:
        close(saved["scaler"][key], data.scaler[key], f"Train-only scaler mismatch: {key}", 1e-10, 1e-10)
    model = train.GR1GCN()
    model.load_state_dict(saved["state_dict"])
    y = data.y[:, list(data.drugs).index("AMP")]
    stored = pd.read_csv(OUT / "predictions_train_val.csv")
    require(set(stored.split) == {"train", "val"} and len(stored) == len(tr) + len(val),
            "Prediction table contains unexpected rows or splits")
    require(stored.genome_id.is_unique, "Prediction rows are duplicated")
    maxima = {}
    for name, indices in [("train", tr), ("val", val)]:
        fresh, prediction = evaluate(model, data, indices, y, name)
        reference = stored[stored.split == name]
        require(prediction.genome_id.tolist() == reference.genome_id.tolist(), f"{name} sample order mismatch")
        require(np.array_equal(prediction.y, reference.y), f"{name} label mismatch")
        require(np.array_equal(prediction.prediction, reference.prediction), f"{name} thresholded label mismatch")
        close(prediction.probability, reference.probability, f"{name} prediction mismatch", 1e-6, 1e-5)
        recorded = next(row for row in metrics["evaluation"] if row["split"] == name)
        for key in ["eval_bce", "accuracy", "precision", "recall", "f1", "auroc", "active_units",
                    "active_positive_weight_units", "active_negative_weight_units", "n_predicted_positive"]:
            close(fresh[key], recorded[key], f"{name}/{key} mismatch", 1e-6, 1e-5)
        maxima[name] = float(np.max(np.abs(prediction.probability.to_numpy() - reference.probability.to_numpy())))
    trace = pd.read_csv(OUT / "activation_trace.csv")
    require(trace.epoch.tolist() == [0, 1] + list(range(10, 201, 10)), "Missing activation trace")
    require(set(trace.split) == {"train"}, "Activation trace includes unexpected split")
    verification = dict(status="passed", epochs=200, optimizer_updates_per_parameter=5200,
                        n_train_replayed=len(tr), n_val_replayed=len(val), test_evaluated=False,
                        max_absolute_prediction_error=maxima, frozen_source_hashes_match=True,
                        verifier_sha256=sha256(ROOT / "code/gr1_gcn/verify_seed_pilot.py"),
                        best_checkpoint_sha256=sha256(OUT / "best.pt"))
    write_json(OUT / "verification.json", verification)
    print(json.dumps(verification, indent=2))


if __name__ == "__main__":
    run()
