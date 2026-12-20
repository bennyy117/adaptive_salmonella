"""Run the trained AMP GCN on 12 unchanged samples from the original test split."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "code/gr1_gcn"))
import train


def main():
    torch.set_num_threads(2)
    torch.set_num_interop_threads(1)
    train.DATA = ROOT / "data/gr1_gcn"
    data = train.GraphDataset()
    saved = torch.load(ROOT / "models/classification_AMP_best.pt", map_location="cpu", weights_only=True)
    mean = np.asarray(saved["scaler"]["mean"])
    scale = np.asarray(saved["scaler"]["scale"])
    data.scaled_ax = torch.from_numpy(((data.ax-data.aones[:, None]*mean)/scale).astype(np.float32))
    data.t_columns = torch.from_numpy(data.columns)
    data.t_values = torch.from_numpy(data.values)
    data.t_crow = torch.from_numpy(data.crow)
    model = train.GR1GCN()
    model.load_state_dict(saved["state_dict"])
    model.eval()
    with torch.no_grad():
        probability = torch.sigmoid(model(*data.batch(np.arange(len(data.ids))))).numpy()
    observed = data.y[:, list(data.drugs).index("AMP")].astype(int)
    result = pd.DataFrame(dict(genome_id=data.ids, y=observed, probability=probability,
                               prediction=(probability >= .5).astype(int)))
    reference = pd.read_csv(ROOT / "results/demo_reference.csv")
    assert result.genome_id.tolist() == reference.genome_id.tolist()
    assert np.array_equal(result.y, reference.y)
    max_error = float(np.max(np.abs(probability-reference.probability)))
    assert max_error < 1e-5, f"Prediction mismatch: {max_error}"
    assert np.array_equal(result.prediction, reference.prediction)
    result.to_csv(ROOT / "results/demo_predictions.csv", index=False)
    validation = dict(n_samples=len(result), original_test_prediction_max_absolute_error=max_error,
                      matches_original_evaluation=True, checkpoint_epoch=saved["epoch"],
                      parameters=sum(p.numel() for p in model.parameters()), device="cpu", threads=2)
    (ROOT / "results/demo_validation.json").write_text(json.dumps(validation, indent=2))
    print(result.to_string(index=False))
    print("\nPASS: 12 predictions match the original held-out evaluation.")
    print("This subset illustrates inference; full test metrics use 234 samples per drug.")


if __name__ == "__main__":
    main()
