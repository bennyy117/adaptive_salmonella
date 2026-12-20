"""Replay frozen GR1 checkpoints and audit all ten runs without training or tuning."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
import torch

import train

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(actual, expected, message, atol=2e-6, rtol=2e-6):
    require(np.allclose(actual, expected, atol=atol, rtol=rtol), message)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def check_split(split, n):
    parts = [np.asarray(split[name], dtype=int) for name in ["train", "val", "test"]]
    require([len(p) for p in parts] == [816, 117, 234], "Unexpected split sizes")
    joined = np.concatenate(parts)
    require(len(joined) == n and np.array_equal(np.sort(joined), np.arange(n)),
            "Splits must cover each genome exactly once, without overlap")
    return parts


def regression_metrics(observed, prediction):
    observed, prediction = np.asarray(observed, dtype=float), np.asarray(prediction, dtype=float)
    error = prediction - observed
    denominator = np.square(observed - observed.mean()).sum()
    require(denominator > 0, "R2 is undefined for constant targets")
    return dict(mae=float(np.abs(error).mean()), rmse=float(np.sqrt(np.square(error).mean())),
                r2=float(1 - np.square(error).sum() / denominator))


def regression_baselines(train_y, test_y):
    """Select constants only from training targets; never fit a baseline on test."""
    result = {}
    for name, value in [("mean", float(np.mean(train_y))), ("median", float(np.median(train_y)))]:
        result[f"train_{name}_MIC"] = value
        result.update({f"{name}_baseline_{key}": metric for key, metric in
                       regression_metrics(test_y, np.full(len(test_y), value)).items()})
    return result


def markdown_table(frame, columns):
    rows = [[f"{row[c]:.4f}" if isinstance(row[c], (float, np.floating)) else str(row[c])
             for c in columns] for _, row in frame.iterrows()]
    return "\n".join(["| " + " | ".join(columns) + " |", "| " + " | ".join(["---"] * len(columns)) + " |"]
                     + ["| " + " | ".join(row) + " |" for row in rows])


def run():
    torch.set_num_threads(2)
    torch.set_num_interop_threads(1)
    manifest = json.loads((OUT / "manifest.json").read_text())
    require(sha256(ROOT / "code/gr1_gcn/train.py") == manifest["code_sha256"]["code/gr1_gcn/train.py"],
            "Training implementation differs from the recorded code snapshot")
    for relative, expected in manifest["input_sha256"].items():
        require(sha256(ROOT / relative) == expected, f"Input hash mismatch: {relative}")
    data = train.GraphDataset()
    require(len(data.ids) == 1167 and len(set(data.ids)) == 1167, "Unexpected genome IDs")
    require(data.drugs.tolist() == DRUGS, "Unexpected antibiotic order")
    graph_hash = sha256(DATA / "graphs.npz")
    splits = json.loads((DATA / "splits.json").read_text())
    split_csv = pd.read_csv(OUT / "splits.csv")
    require(len(split_csv) == len(data.ids) * len(DRUGS), "Unexpected split CSV rows")
    require(set(split_csv.drug) == set(DRUGS), "Unexpected split CSV drugs")
    graph = pd.read_csv(OUT / "graph_audit.csv").set_index("genome_id")
    require(graph.index.is_unique and set(graph.index) == set(data.ids), "Graph audit IDs mismatch")
    graph = graph.loc[data.ids]
    require(np.array_equal(graph.n_nodes, np.diff(data.node_ptr)), "Graph node counts mismatch")
    require(np.array_equal(2 * graph.n_edges + graph.n_nodes, np.diff(data.edge_ptr)),
            "Graph edge counts mismatch")
    require(graph.graph_sha256.nunique() == manifest["n_unique_graphs"], "Graph signature count mismatch")
    mic = pd.read_csv(DATA / "mic.csv", index_col=0)
    require(mic.index.is_unique and set(mic.index) == set(data.ids), "MIC IDs mismatch")
    mic = mic.loc[data.ids, DRUGS]
    require(np.isfinite(mic.to_numpy()).all() and (mic.to_numpy() > 0).all(), "Invalid numeric MIC")
    # Reconstruct the supplied numeric MIC table using the original accession map.
    source = pd.read_csv(DATA / "source_samples.csv")
    pairs = pd.read_csv(DATA / "SAMN2GCA.txt", sep="\t", dtype=str)
    source["genome_id"] = source["NCBI Accession Number"].map(dict(zip(pairs.iloc[:, 0], pairs.iloc[:, 1])))
    source = source.set_index("genome_id").reindex(data.ids)
    for drug in DRUGS:
        close(pd.to_numeric(source[drug + " Rslt"], errors="raise"), mic[drug], f"Source MIC mismatch: {drug}", 0, 0)
    classification, regression, replay = [], [], []
    for drug in DRUGS:
        tr, val, test = check_split(splits[drug], len(data.ids))
        column = DRUGS.index(drug)
        original = pd.read_csv(DATA / f"{drug}_label.csv", index_col=0)
        require(original.index.is_unique and original.shape == (1167, 1), f"Label schema mismatch: {drug}")
        require(np.array_equal(original.reindex(data.ids).iloc[:, 0], data.y[:, column]), f"Labels mismatch: {drug}")
        expected_hash = next(r["sha256"] for r in manifest["label_files"] if r["drug"] == drug)
        require(sha256(DATA / f"{drug}_label.csv") == expected_hash, f"Label hash mismatch: {drug}")
        for name, indices in zip(["train", "val", "test"], [tr, val, test]):
            rows = split_csv[(split_csv.drug == drug) & (split_csv.split == name)]
            require(rows.genome_id.tolist() == data.ids[indices].tolist(), f"Split CSV ID mismatch: {drug}/{name}")
            require(np.array_equal(rows.y, data.y[indices, column]), f"Split CSV labels mismatch: {drug}/{name}")
        data.prepare(tr)
        train_signatures = set(graph.iloc[tr].graph_sha256)
        seen = graph.iloc[test].graph_sha256.isin(train_signatures).to_numpy()
        for task in ["classification", "regression"]:
            prefix = f"{task}_{drug}"
            metrics = json.loads((OUT / f"{prefix}_metrics.json").read_text())
            history = pd.read_csv(OUT / f"{prefix}_history.csv")
            saved_predictions = pd.read_csv(OUT / f"{prefix}_test_predictions.csv")
            checkpoint = torch.load(OUT / "models" / f"{prefix}_best.pt", map_location="cpu", weights_only=True)
            require(metrics["drug"] == drug and metrics["task"] == task, f"Run identity mismatch: {prefix}")
            require(metrics["graphs_sha256"] == graph_hash, f"Training graph hash mismatch: {prefix}")
            require(metrics["epochs"] == 200 and history.epoch.tolist() == list(range(1, 201)), f"Incomplete run: {prefix}")
            require(np.isfinite(history[["train_loss", "val_loss"]]).all().all(), f"Nonfinite loss: {prefix}")
            require([metrics[k] for k in ["n_train", "n_val", "n"]] == [len(tr), len(val), len(test)], f"Run sizes mismatch: {prefix}")
            best = history.loc[history.val_loss.idxmin()]
            require(metrics["best_epoch"] == checkpoint["epoch"] == int(best.epoch), f"Checkpoint epoch mismatch: {prefix}")
            close([metrics["best_val_loss"], checkpoint["val_loss"]], best.val_loss, f"Checkpoint loss mismatch: {prefix}")
            for scaler in [metrics["scaler"], checkpoint["scaler"]]:
                for key in ["mean", "scale", "n_train_nodes"]:
                    close(scaler[key], data.scaler[key], f"Training-only scaler mismatch: {prefix}/{key}", 1e-10, 1e-10)
            require(saved_predictions.genome_id.tolist() == data.ids[test].tolist(), f"Test prediction order mismatch: {prefix}")
            model = train.GR1GCN()
            model.load_state_dict(checkpoint["state_dict"])
            if task == "classification":
                y = data.y[:, column]
                close([checkpoint["target_mean"], checkpoint["target_scale"]], [0, 1], f"Classification target scaler mismatch: {prefix}", 0, 0)
                loss, logits = train.inference(model, data, test, y, torch.nn.BCEWithLogitsLoss())
                prediction = torch.sigmoid(torch.from_numpy(logits)).numpy()
                reference = saved_predictions.probability.to_numpy()
                require(np.array_equal(saved_predictions.y, y[test]), f"Test label mismatch: {prefix}")
                require(np.isfinite(reference).all() and ((reference >= 0) & (reference <= 1)).all(), f"Invalid probability: {prefix}")
                require(np.array_equal(saved_predictions.prediction, reference >= .5), f"Threshold mismatch: {prefix}")
                calculated = train.classification_metrics(y[test], reference)
                for key, value in calculated.items():
                    close(metrics[key], value, f"Classification metric mismatch: {prefix}/{key}")
                majority = int(y[tr].mean() >= .5)
                baseline = train.classification_metrics(y[test], np.full(len(test), majority))
                classification.append(dict(drug=drug, n_test=len(test), n_positive=int(y[test].sum()),
                    n_predicted_positive=int(saved_predictions.prediction.sum()), **calculated,
                    balanced_accuracy=(calculated["recall"] + calculated["tn"] / (calculated["tn"] + calculated["fp"])) / 2,
                    majority_label_from_train=majority, majority_accuracy=baseline["accuracy"],
                    accuracy_minus_majority=calculated["accuracy"] - baseline["accuracy"],
                    test_graph_seen_in_train=int(seen.sum()), best_epoch=checkpoint["epoch"]))
            else:
                raw_y = mic[drug].to_numpy(dtype=np.float32)
                target_mean, target_scale = float(raw_y[tr].mean()), float(raw_y[tr].std())
                close([checkpoint["target_mean"], checkpoint["target_scale"]], [target_mean, target_scale], f"MIC training-only scaler mismatch: {prefix}", 1e-7, 1e-7)
                y = (raw_y - target_mean) / max(target_scale, 1e-8)
                loss, scaled = train.inference(model, data, test, y, torch.nn.MSELoss())
                prediction = scaled * checkpoint["target_scale"] + checkpoint["target_mean"]
                reference = saved_predictions.prediction_MIC.to_numpy()
                close(saved_predictions.MIC, raw_y[test], f"Test MIC mismatch: {prefix}", 0, 0)
                require(np.isfinite(reference).all(), f"Invalid MIC prediction: {prefix}")
                calculated = regression_metrics(raw_y[test], reference)
                for key, value in calculated.items():
                    close(metrics[key], value, f"Regression metric mismatch: {prefix}/{key}")
                baselines = regression_baselines(raw_y[tr], raw_y[test])
                regression.append(dict(drug=drug, n_test=len(test), **calculated, **baselines,
                    rmse_reduction_vs_mean=baselines["mean_baseline_rmse"] - calculated["rmse"],
                    mae_reduction_vs_median=baselines["median_baseline_mae"] - calculated["mae"],
                    n_negative_predictions=int((reference < 0).sum()), best_epoch=checkpoint["epoch"]))
            close(loss, metrics["final_test_loss"], f"Replayed test loss mismatch: {prefix}", 1e-6, 1e-5)
            close(prediction, reference, f"Replayed prediction mismatch: {prefix}", 1e-5, 1e-5)
            replay.append(dict(run=prefix, n_test=len(test), best_epoch=checkpoint["epoch"],
                               max_absolute_prediction_error=float(np.max(np.abs(prediction - reference))),
                               checkpoint_sha256=sha256(OUT / "models" / f"{prefix}_best.pt")))
            print(f"PASS {prefix}: {len(test)} test predictions, epoch {checkpoint['epoch']}", flush=True)
    # Write only after every run passes. Frozen training files are never modified.
    cls, reg = pd.DataFrame(classification), pd.DataFrame(regression)
    cls.to_csv(OUT / "classification_audit.csv", index=False)
    reg.to_csv(OUT / "regression_audit.csv", index=False)
    report = dict(status="passed", runs=len(replay), test_predictions_replayed=sum(r["n_test"] for r in replay),
                  graphs_sha256=graph_hash, audit_script_sha256=sha256(Path(__file__)),
                  scope="Frozen checkpoints, source labels/MIC, hashes, splits, training-only scalers, validation selection and metrics; no retraining or tuning",
                  replay=replay)
    (OUT / "audit_validation.json").write_text(json.dumps(report, indent=2) + "\n")
    text = f"""# Kiểm chứng kết quả GCN GR1

Kiểm tra lại 10 checkpoint trên **2.340 lượt dự đoán test** (234 mẫu × 5 thuốc × 2 bài toán). Đây không phải 2.340 genome độc lập hay một tập kiểm chứng mới. Không huấn luyện lại, không chọn cấu hình hoặc ngưỡng theo test.

## Kết quả kiểm chứng

Đạt: hash đầu vào và nhãn gốc, đối chiếu MIC với bảng nguồn, split không trùng accession, scaler chỉ fit train, đủ 200 epoch, checkpoint tại validation loss thấp nhất, dự đoán và metrics khớp các file đã lưu. Chi tiết sai số tính toán và hash checkpoint ở `audit_validation.json`.

## Phân loại và baseline

Baseline là nhãn chiếm đa số **trên train**, đánh giá trên cùng test. Ngưỡng GCN giữ 0,5.

{markdown_table(cls, ['drug', 'n_positive', 'n_predicted_positive', 'accuracy', 'majority_accuracy', 'accuracy_minus_majority', 'recall', 'f1', 'balanced_accuracy', 'auroc'])}

AXO, CHL, FOX không dự đoán nhãn 1 nào. Accuracy cao ở các thuốc này bằng baseline đa số, nên không chứng minh mô hình phát hiện được nhãn 1. AUROC mô tả thứ hạng xác suất và không thay thế recall tại ngưỡng 0,5.

## Hồi quy MIC và baseline

Mean và median đều tính từ **MIC train**. Mean là đối chứng cho MSE/RMSE; median là đối chứng cho MAE. Tất cả sai số dưới đây tính trên đơn vị mg/L như lượt train gốc.

{markdown_table(reg, ['drug', 'mae', 'median_baseline_mae', 'mae_reduction_vs_median', 'rmse', 'mean_baseline_rmse', 'rmse_reduction_vs_mean', 'r2'])}

Cột reduction dương nghĩa là GCN có sai số thấp hơn baseline tương ứng. Đây là mô tả một split; chưa có kiểm định khác biệt hay bằng chứng tổng quát hóa sang quần thể mới. MIC nguồn là bảng số được bài báo phân phối; kiểm chứng này không khôi phục dấu censoring hoặc xác nhận cách đo AST. Không suy ra chất lượng lâm sàng từ các metrics này.

## Trùng biểu diễn graph

{markdown_table(cls, ['drug', 'n_test', 'test_graph_seen_in_train'])}

Accession train/test khác nhau nhưng một số graph sau mapping có cùng signature. Không loại các mẫu này hay thay split sau khi đã xem kết quả; ghi rõ đây là giới hạn của phép đánh giá. Chỉ 812/18.125 gene map vào 810 protein; chưa tái lập bước lọc AMR/VFDB của GR1.

## Chạy lại

```bash
.venv-gr1/bin/python code/gr1_gcn/audit_results.py
```

Script đọc đủ dữ liệu graph trong workspace gốc, phát lỗi nếu phát hiện sai lệch và chỉ ghi bảng audit sau khi cả 10 lượt đạt. Demo 12 mẫu trong `submission_gr1/` minh họa riêng nhánh phân loại AMP.
"""
    (OUT / "AUDIT_VI.md").write_text(text)
    print(OUT / "AUDIT_VI.md")


if __name__ == "__main__":
    run()
