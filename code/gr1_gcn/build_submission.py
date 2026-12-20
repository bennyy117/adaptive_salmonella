"""Package completed classification results and a small real held-out inference demo."""
from pathlib import Path
import csv
import json
import shutil
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEST = ROOT / "submission_gr1"
OUT = ROOT / "results/gr1_gcn"


def main():
    for folder in ["code/gr1_gcn", "data/gr1_gcn", "models", "results"]:
        (DEST / folder).mkdir(parents=True, exist_ok=True)
    for name in ["train.py", "prepare_graphs.py", "test_gcn.py", "requirements.txt", "README.md"]:
        shutil.copy2(ROOT / "code/gr1_gcn" / name, DEST / "code/gr1_gcn" / name)
    for name in ["manifest.json", "splits.csv", "graph_duplicate_split_audit.csv", "tests.log"]:
        shutil.copy2(OUT / name, DEST / "results" / name)
    shutil.copy2(OUT / "models/classification_AMP_best.pt", DEST / "models/classification_AMP_best.pt")
    splits = json.loads((ROOT / "data/gr1_gcn/splits.json").read_text())
    rows = []
    for drug in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
        for kind in ["metrics.json", "history.csv", "test_predictions.csv"]:
            name = f"classification_{drug}_{kind}"
            shutil.copy2(OUT / name, DEST / "results" / name)
        m = json.loads((OUT / f"classification_{drug}_metrics.json").read_text())
        # Select the constant baseline label on TRAIN, then score it on TEST.
        s = pd.read_csv(OUT / "splits.csv")
        train_y = s[(s.drug == drug) & (s.split == "train")].y.to_numpy()
        test_y = s[(s.drug == drug) & (s.split == "test")].y.to_numpy()
        baseline_label = int(train_y.mean() >= .5)
        rows.append(dict(drug=drug, n_test=m["n"], n_positive=m["n_R"],
                         majority_label_from_train=baseline_label,
                         majority_accuracy=float((test_y == baseline_label).mean()),
                         **{k: m[k] for k in ["accuracy", "precision", "recall", "f1", "auroc", "best_epoch"]}))
    pd.DataFrame(rows).to_csv(DEST / "results/classification_summary.csv", index=False)
    # Preserve original order: first 12 entries of the AMP test split, with no label selection.
    selected = splits["AMP"]["test"][:12]
    z = np.load(ROOT / "data/gr1_gcn/graphs.npz", allow_pickle=False)
    parts = {key: [] for key in ["x", "ax", "aones", "indptr", "columns", "values"]}
    node_ptr, edge_ptr = [0], [0]
    for i in selected:
        n0, n1 = z["node_ptr"][i:i+2]
        e0, e1 = z["edge_ptr"][i:i+2]
        for key in ["x", "ax", "aones"]:
            parts[key].append(z[key][n0:n1])
        parts["indptr"].append(z["indptr"][n0+i:n1+i+1])
        for key in ["columns", "values"]:
            parts[key].append(z[key][e0:e1])
        node_ptr.append(node_ptr[-1]+int(n1-n0))
        edge_ptr.append(edge_ptr[-1]+int(e1-e0))
    np.savez_compressed(DEST / "data/gr1_gcn/graphs.npz",
                        **{key: np.concatenate(value) for key, value in parts.items()},
                        node_ptr=np.array(node_ptr), edge_ptr=np.array(edge_ptr),
                        genomes=z["genomes"][selected], y=z["y"][selected], drugs=z["drugs"])
    reference = pd.read_csv(OUT / "classification_AMP_test_predictions.csv").set_index("genome_id")
    reference.loc[z["genomes"][selected]].reset_index().to_csv(DEST / "results/demo_reference.csv", index=False)
    (DEST / "data/gr1_gcn/demo_provenance.json").write_text(json.dumps(dict(
        source="Original You et al. Salmonella cohort", drug="AMP", split="test",
        selection="First 12 entries in the saved test split; no label or prediction filtering",
        original_graph_indices=selected,
        source_graphs_sha256=json.loads((OUT / "classification_AMP_metrics.json").read_text())["graphs_sha256"],
        note="Illustrative inference subset only. Use the full 234-sample test results for evaluation."
    ), indent=2))
    print(DEST)


if __name__ == "__main__":
    main()
