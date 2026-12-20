"""Describe frozen GR1 failures; keep the original models, splits and threshold."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
import torch

import train
from audit_results import DRUGS, close, require, sha256, check_split, markdown_table

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
SOURCE = ROOT / "results/gr1_gcn"
OUT = SOURCE / "diagnostics"


def conflict_counts(signatures, labels):
    """A label-aware descriptive bound, never a predictor or a feature."""
    groups = pd.DataFrame(dict(signature=signatures, y=labels)).groupby("signature").y.agg(["size", "sum"])
    conflicting = (groups["sum"] > 0) & (groups["sum"] < groups["size"])
    return dict(n_samples=len(labels), n_unique_signatures=len(groups),
                n_conflicting_signatures=int(conflicting.sum()),
                n_samples_in_conflicting_signatures=int(groups.loc[conflicting, "size"].sum()),
                identical_graph_min_errors=int(np.minimum(groups["sum"], groups["size"] - groups["sum"]).sum()))


def constant_bce(labels, train_prevalence):
    require(0 < train_prevalence < 1, "Train must contain both labels")
    labels = np.asarray(labels)
    return float(-np.mean(labels * np.log(train_prevalence) + (1 - labels) * np.log1p(-train_prevalence)))


def coverage_table(matrix, genes, mapping):
    accepted = mapping[mapping.status == "accepted"]
    require(set(accepted.feature).issubset(set(genes)), "Mapping contains unknown original genes")
    mapped = np.isin(genes, accepted.feature.unique())
    n_present = matrix.sum(axis=1).astype(int)
    n_mapped = matrix[:, mapped].sum(axis=1).astype(int)
    require((n_present > 0).all(), "Genome with no accessory genes")
    return pd.DataFrame(dict(n_present_genes=n_present, n_present_mapped_genes=n_mapped,
                             fraction_present_genes_mapped=n_mapped / n_present))


def head_activity(activations, weights, bias):
    """Describe the evaluated samples only, without claiming global dead units."""
    activations, weights = np.asarray(activations), np.asarray(weights).reshape(-1)
    require(activations.ndim == 2 and activations.shape[1] == len(weights), "Head dimensions mismatch")
    require(np.isfinite(activations).all() and (activations >= 0).all(), "Expected finite ReLU activations")
    active = (activations > 0).any(axis=0)
    return dict(n_units=len(weights), active_units=int(active.sum()),
                active_positive_weight_units=int((active & (weights > 0)).sum()),
                active_negative_weight_units=int((active & (weights < 0)).sum()),
                inactive_positive_weight_units=int((~active & (weights > 0)).sum()),
                samples_with_all_zero_head=int((activations == 0).all(axis=1).sum()),
                output_bias=float(bias), probability_at_zero_head=float(1 / (1 + np.exp(-bias))))


def analyze():
    torch.set_num_threads(2)
    torch.set_num_interop_threads(1)
    manifest = json.loads((SOURCE / "manifest.json").read_text())
    require(sha256(ROOT / "code/gr1_gcn/train.py") == manifest["code_sha256"]["code/gr1_gcn/train.py"],
            "Training implementation changed")
    for name, expected in manifest["input_sha256"].items():
        require(sha256(ROOT / name) == expected, f"Input hash mismatch: {name}")
    data = train.GraphDataset()
    graph_hash = sha256(DATA / "graphs.npz")
    splits = json.loads((DATA / "splits.json").read_text())
    graph = pd.read_csv(SOURCE / "graph_audit.csv").set_index("genome_id").loc[data.ids]
    mic = pd.read_csv(DATA / "mic.csv", index_col=0).loc[data.ids]
    with np.load(DATA / "accessory_original.npz", allow_pickle=False) as source:
        matrix, genomes, genes = source["X"], source["genomes"], source["genes"]
    require(np.array_equal(genomes, data.ids), "Original accessory row order mismatch")
    mapping = pd.read_csv(DATA / "gene_protein_mapping.csv")
    coverage = coverage_table(matrix, genes, mapping)
    coverage.insert(0, "genome_id", data.ids)
    # Reconstruct the exact protein-membership signature, independent of labels.
    accepted = mapping[mapping.status == "accepted"]
    gene_index = {name: i for i, name in enumerate(genes)}
    presence = np.column_stack([matrix[:, [gene_index[g] for g in rows.feature]].any(axis=1)
                                for _, rows in accepted.groupby("string_id", sort=True)])
    signatures = [hashlib.sha256(row.tobytes()).hexdigest() for row in presence]
    require(signatures == graph.graph_sha256.tolist(), "Protein graph signatures do not match original genes")
    curves, split_metrics, quantiles, conflicts, seen_rows, predictions = [], [], [], [], [], []
    snapshots, head_rows = {}, []
    for drug in DRUGS:
        tr, val, test = check_split(splits[drug], len(data.ids))
        column = list(data.drugs).index(drug)
        y = data.y[:, column]
        p_train = float(y[tr].mean())
        train_signatures = set(graph.iloc[tr].graph_sha256)
        for task in ["classification", "regression"]:
            prefix = f"{task}_{drug}"
            history_path = SOURCE / f"{prefix}_history.csv"
            metrics_path = SOURCE / f"{prefix}_metrics.json"
            history = pd.read_csv(history_path)
            recorded = json.loads(metrics_path.read_text())
            require(recorded["graphs_sha256"] == graph_hash, f"Graph hash mismatch: {prefix}")
            require(history.epoch.tolist() == list(range(1, 201)), f"Incomplete history: {prefix}")
            best = history.loc[history.val_loss.idxmin()]
            require(int(best.epoch) == recorded["best_epoch"], f"Best epoch mismatch: {prefix}")
            if task == "classification":
                baseline_val_loss = constant_bce(y[val], p_train)
            else:
                raw_mic = mic[drug].to_numpy(dtype=np.float32)
                scaled = (raw_mic - raw_mic[tr].mean()) / raw_mic[tr].std()
                baseline_val_loss = float(np.square(scaled[val]).mean())
            curves.append(dict(task=task, drug=drug, best_epoch=int(best.epoch), best_val_loss=float(best.val_loss),
                               constant_from_train_val_loss=baseline_val_loss,
                               val_loss_reduction_vs_constant=baseline_val_loss - float(best.val_loss),
                               epoch1_val_loss=float(history.val_loss.iloc[0]),
                               epoch200_val_loss=float(history.val_loss.iloc[-1]),
                               stored_train_loss_at_best=float(best.train_loss)))
            snapshots[str(history_path.relative_to(ROOT))] = sha256(history_path)
            snapshots[str(metrics_path.relative_to(ROOT))] = sha256(metrics_path)
        checkpoint_path = SOURCE / "models" / f"classification_{drug}_best.pt"
        checkpoint = torch.load(checkpoint_path, map_location="cpu", weights_only=True)
        data.prepare(tr)
        for key in ["mean", "scale", "n_train_nodes"]:
            close(checkpoint["scaler"][key], data.scaler[key], f"Scaler mismatch: {drug}/{key}", 1e-10, 1e-10)
        model = train.GR1GCN()
        model.load_state_dict(checkpoint["state_dict"])
        for name, indices in zip(["train", "val", "test"], [tr, val, test]):
            head_batches = []
            hook = model.head[2].register_forward_hook(
                lambda _module, _inputs, output: head_batches.append(output.detach().numpy().copy())) if name == "train" else None
            loss, logits = train.inference(model, data, indices, y, torch.nn.BCEWithLogitsLoss())
            if hook is not None:
                hook.remove()
                activation = np.concatenate(head_batches)
                weights = model.head[3].weight.detach().numpy().ravel()
                bias = float(model.head[3].bias.detach().item())
                close(activation @ weights + bias, logits, f"Head reconstruction mismatch: {drug}", 1e-6, 1e-5)
                head_rows.append(dict(drug=drug, split="train", **head_activity(activation, weights, bias)))
            p = torch.sigmoid(torch.from_numpy(logits)).numpy()
            calculated = train.classification_metrics(y[indices], p)
            split_metrics.append(dict(drug=drug, split=name, eval_bce=loss,
                                      constant_from_train_bce=constant_bce(y[indices], p_train),
                                      n_predicted_positive=int((p >= .5).sum()),
                                      n_errors=int(calculated["fp"] + calculated["fn"]),
                                      probability_max=float(p.max()), **calculated))
            conflicts.append(dict(drug=drug, split=name, **conflict_counts(graph.iloc[indices].graph_sha256.to_numpy(), y[indices])))
            for label in [0, 1]:
                q = p[y[indices] == label]
                require(len(q) > 0, f"Missing label in {drug}/{name}")
                quantiles.append(dict(drug=drug, split=name, label=label, n=len(q),
                                      **{key: float(value) for key, value in zip(
                                          ["min", "q05", "q25", "median", "q75", "q95", "max"],
                                          np.quantile(q, [0, .05, .25, .5, .75, .95, 1]))}))
            predictions.append(pd.DataFrame(dict(drug=drug, split=name, genome_id=data.ids[indices],
                                                  y=y[indices].astype(int), probability=p,
                                                  prediction=(p >= .5).astype(int))))
            if name == "val":
                expected = json.loads((SOURCE / f"classification_{drug}_metrics.json").read_text())
                close(loss, expected["best_val_loss"], f"Validation replay mismatch: {drug}", 1e-6, 1e-5)
            if name == "test":
                reference_path = SOURCE / f"classification_{drug}_test_predictions.csv"
                reference = pd.read_csv(reference_path)
                require(reference.genome_id.tolist() == data.ids[indices].tolist(), f"Test order mismatch: {drug}")
                close(p, reference.probability, f"Test replay mismatch: {drug}", 1e-5, 1e-5)
                seen = graph.iloc[indices].graph_sha256.isin(train_signatures).to_numpy()
                for value, title in [(True, "seen_in_train"), (False, "unseen_in_train")]:
                    keep = seen == value
                    require(keep.any(), f"Empty graph stratum: {drug}/{title}")
                    seen_rows.append(dict(drug=drug, stratum=title,
                                          **train.classification_metrics(y[indices][keep], p[keep])))
                snapshots[str(reference_path.relative_to(ROOT))] = sha256(reference_path)
        snapshots[str(checkpoint_path.relative_to(ROOT))] = sha256(checkpoint_path)
        print(f"PASS {drug}: train/val/test inference; validation loss and original test predictions match", flush=True)
    frames = dict(learning_curves=pd.DataFrame(curves), classification_by_split=pd.DataFrame(split_metrics),
                  probability_quantiles=pd.DataFrame(quantiles), graph_conflicts=pd.DataFrame(conflicts),
                  test_graph_strata=pd.DataFrame(seen_rows), input_coverage=coverage,
                  head_activity=pd.DataFrame(head_rows),
                  diagnostic_predictions=pd.concat(predictions, ignore_index=True))
    OUT.mkdir(parents=True, exist_ok=True)
    for name, frame in frames.items():
        frame.to_csv(OUT / f"{name}.csv", index=False)
    source_files = [DATA / "splits.json", SOURCE / "graph_audit.csv", SOURCE / "manifest.json"]
    snapshots.update({str(p.relative_to(ROOT)): sha256(p) for p in source_files})
    validation = dict(status="passed", classification_checkpoints=5, predictions=5 * len(data.ids),
                      scope="Post-hoc description of fixed checkpoints, no training, threshold selection, or new test set",
                      graphs_sha256=graph_hash, script_sha256=sha256(Path(__file__)),
                      source_sha256=snapshots)
    (OUT / "validation.json").write_text(json.dumps(validation, indent=2) + "\n")
    plot(frames)
    write_report(frames)
    return frames


def plot(frames):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})
    fig, axes = plt.subplots(2, 5, figsize=(18, 7), sharex=True)
    for row, task in enumerate(["classification", "regression"]):
        for col, drug in enumerate(DRUGS):
            ax = axes[row, col]
            history = pd.read_csv(SOURCE / f"{task}_{drug}_history.csv")
            summary = frames["learning_curves"].query("task == @task and drug == @drug").iloc[0]
            ax.plot(history.epoch, history.train_loss, color="#888888", label="Train (dropout on)")
            ax.plot(history.epoch, history.val_loss, color="black", label="Validation")
            ax.axhline(summary.constant_from_train_val_loss, color="#3778a5", linestyle=":", label="Constant from train")
            ax.scatter([summary.best_epoch], [summary.best_val_loss], color="black", s=25, zorder=3)
            ax.set_title(f"{drug} | best epoch {int(summary.best_epoch)}")
            if col == 0:
                ax.set_ylabel("BCE" if row == 0 else "MSE (train-standardized MIC)")
            if row == 1:
                ax.set_xlabel("Epoch")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False)
    fig.suptitle("Frozen GR1 learning curves | checkpoint selected by validation loss", fontsize=15)
    fig.tight_layout(rect=(0, .06, 1, .94))
    fig.savefig(OUT / "learning_curves.png", dpi=170)
    plt.close(fig)

    fig, axes = plt.subplots(2, 5, figsize=(18, 7), sharey=True)
    predictions = frames["diagnostic_predictions"]
    for row, split in enumerate(["train", "val"]):
        for col, drug in enumerate(DRUGS):
            ax = axes[row, col]
            subset = predictions.query("drug == @drug and split == @split")
            values = [subset.loc[subset.y == label, "probability"].to_numpy() for label in [0, 1]]
            ax.boxplot(values, positions=[0, 1], widths=.5, manage_ticks=False,
                       flierprops={"marker": ".", "markersize": 2, "alpha": .35},
                       medianprops={"color": "black"})
            ax.axhline(.5, color="#a45838", linestyle="--", linewidth=1)
            ax.set_xticks([0, 1], [f"y=0 (n={len(values[0])})", f"y=1 (n={len(values[1])})"])
            ax.set_ylim(-.02, 1.02)
            ax.set_title(f"{drug} | {split}")
            if col == 0:
                ax.set_ylabel("Predicted P(y=1), eval mode")
    fig.suptitle("Train and validation probabilities | original threshold 0.5", fontsize=15)
    fig.tight_layout(rect=(0, 0, 1, .94))
    fig.savefig(OUT / "train_validation_probabilities.png", dpi=170)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    fractions = frames["input_coverage"].fraction_present_genes_mapped.to_numpy() * 100
    axes[0].hist(fractions, bins=25, color="#888888", edgecolor="white")
    axes[0].axvline(np.median(fractions), color="black", linestyle="--")
    axes[0].set_xlabel("Present accessory genes with protein mapping (%)")
    axes[0].set_ylabel("Genomes")
    axes[0].set_title(f"Per-genome coverage | median {np.median(fractions):.1f}%")
    conflicts = frames["graph_conflicts"].query("split == 'train'").set_index("drug").loc[DRUGS]
    observed = frames["classification_by_split"].query("split == 'train'").set_index("drug").loc[DRUGS]
    x = np.arange(len(DRUGS))
    axes[1].bar(x - .18, observed.n_errors, .36, color="#888888", label="GCN errors on train")
    axes[1].bar(x + .18, conflicts.identical_graph_min_errors, .36, color="#3778a5", label="Exact-signature lower bound")
    axes[1].set_xticks(x, DRUGS)
    axes[1].set_ylabel("Training samples")
    axes[1].set_title("Conflicting labels among identical graphs")
    axes[1].legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "graph_input_diagnostics.png", dpi=170)
    plt.close(fig)


def write_report(frames):
    scores, curves = frames["classification_by_split"], frames["learning_curves"]
    comparison = scores.query("split == 'train'").merge(
        scores.query("split == 'val'"), on="drug", suffixes=("_train", "_val"))
    comparison["eval_bce_gap_val_minus_train"] = comparison.eval_bce_val - comparison.eval_bce_train
    columns = ["drug", "n_predicted_positive_train", "recall_train", "n_predicted_positive_val", "recall_val", "eval_bce_gap_val_minus_train"]
    conflict = frames["graph_conflicts"].query("split == 'train'")
    conflict = conflict.merge(scores.query("split == 'train'")[["drug", "n_errors"]], on="drug")
    fraction = frames["input_coverage"].fraction_present_genes_mapped
    cls_curve = curves.query("task == 'classification'")
    zero_train = ", ".join(scores.query("split == 'train' and n_predicted_positive == 0").drug) or "không có"
    no_gain = ", ".join(cls_curve.loc[cls_curve.val_loss_reduction_vs_constant <= 0, "drug"]) or "không có"
    heads = frames["head_activity"]
    no_positive_path = ", ".join(heads.loc[heads.active_positive_weight_units == 0, "drug"]) or "không có"
    text = f"""# Chẩn đoán GCN GR1 sau huấn luyện

Phân tích mô tả từ 5 checkpoint phân loại đã cố định và lịch sử 10 lượt train. Giữ nguyên 1.167 mẫu, split, kiến trúc, BCE/MSE và ngưỡng 0,5. Không huấn luyện mới hay chọn ngưỡng theo test. Các suy luận dưới đây được thực hiện **sau khi đã xem kết quả test**, nên không gọi là kiểm chứng độc lập.

## Mô hình đã học được gì?

{markdown_table(cls_curve, ['drug', 'best_epoch', 'best_val_loss', 'constant_from_train_val_loss', 'val_loss_reduction_vs_constant'])}

Baseline xác suất hằng số là tỷ lệ nhãn 1 trên **train**, đánh giá BCE trên validation. Reduction dương là loss thấp hơn baseline. Thuốc chưa vượt baseline này: **{no_gain}**. Đây là đối chứng mô tả, chưa có kiểm định khác biệt.

![Lịch sử train và validation](learning_curves.png)

Train loss trong lịch sử được ghi khi dropout hoạt động và trọng số đang cập nhật, nên không lấy khoảng cách giữa hai đường để kết luận quá khớp trực tiếp. Mục tiếp theo chạy lại checkpoint ở eval mode trên cả train và validation để so cùng điều kiện. Baseline hồi quy trong hình dự đoán mean MIC train; MSE tính theo scaler MIC train như lượt gốc.

## Phân biệt xếp hạng xác suất và dự đoán nhãn

{markdown_table(comparison, columns)}

Các thuốc không dự đoán nhãn 1 nào ngay trên **train** tại ngưỡng 0,5: **{zero_train}**. Nếu train cũng bỏ sót nhiều nhãn 1 thì không thể chỉ quy kết quả yếu cho quá khớp train/test. BCE không trọng số có thể giảm khi xác suất phân biệt hai lớp tốt hơn mà vẫn nằm dưới 0,5; AUROC và F1 vì vậy trả lời hai câu hỏi khác nhau. Bảng chỉ mô tả checkpoint hiện có, không chứng minh riêng mất cân bằng hay kiến trúc là nguyên nhân.

![Xác suất train và validation](train_validation_probabilities.png)

`classification_by_split.csv` lưu metrics ở ngưỡng gốc cho đủ train, validation, test. `probability_quantiles.csv` lưu phân vị theo nhãn. Không dùng các bảng này để thay ngưỡng trên tập test đã xem.

## Kiểm tra activation của lớp đầu ra

{markdown_table(heads, ['drug', 'active_units', 'active_positive_weight_units', 'active_negative_weight_units', 'inactive_positive_weight_units', 'samples_with_all_zero_head', 'probability_at_zero_head'])}

Thuốc không có unit hoạt động với trọng số đầu ra dương trên train: **{no_positive_path}**. Activation sau ReLU không âm; nếu mọi unit hoạt động có trọng số đầu ra không dương thì logit trên các mẫu đã kiểm tra không vượt bias cuối. `probability_at_zero_head` là sigmoid của bias, không phải ngưỡng được tune. Với AMP/AUG, một số mẫu có toàn bộ 64 activation bằng 0, nên chúng nhận đúng xác suất từ bias và nhiều dự đoán bị gom vào cùng giá trị.

Đã tái dựng logit từ activation × weight + bias và đối chiếu với forward gốc. Đây là mô tả checkpoint trên train hiện tại; không chứng minh các unit bất hoạt với mọi graph có thể có, hoặc xác định chúng đã bất hoạt từ epoch nào. Không thay initialization hoặc huấn luyện lại từ phát hiện này.

## Độ phủ đầu vào cần diễn giải đúng

812/18.125 là **4,5% số cột gene trong toàn bộ pangenome**. Một genome chỉ có một phần các cột đó. Tính trên gene thực sự hiện diện trong từng genome, tỷ lệ có mapping có median **{fraction.median():.1%}**, khoảng **{fraction.min():.1%}–{fraction.max():.1%}**. Hai tỷ lệ có mẫu số khác nhau; không được diễn giải 4,5% thành việc mỗi genome chỉ giữ lại 4,5% gene hiện diện, hoặc thành tỷ lệ tín hiệu dự đoán được giữ lại.

Mapping vẫn chưa tương đương bước chọn protein AMR/VFDB của GR1. Phân tích hiện tại chỉ kiểm tra độ phủ và đặc tính biểu diễn; chưa chứng minh gene bị bỏ nào gây ra lỗi. Model chỉ nhận ba đặc trưng cấu trúc/chiều dài, chưa có danh tính protein hoặc trình tự trong node feature.

![Chẩn đoán đầu vào và trùng graph](graph_input_diagnostics.png)

## Trùng graph có giải thích toàn bộ lỗi không?

{markdown_table(conflict, ['drug', 'n_conflicting_signatures', 'n_samples_in_conflicting_signatures', 'identical_graph_min_errors', 'n_errors'])}

Với mỗi signature train, lấy số nhãn ít hơn rồi cộng lại cho cột `identical_graph_min_errors`. Đây là số lỗi tối thiểu của một bộ phân loại xác định nếu các mẫu có cùng graph thật sự cho cùng đầu ra, khi mô tả chính các nhãn train đã biết; không phải mô hình dự đoán hoặc ước lượng accuracy trên dữ liệu mới. Các lỗi bắt buộc do trùng signature hiện ít hơn nhiều số lỗi GCN trên train. Vì vậy, những trường hợp trùng signature đã tìm được không đủ để giải thích toàn bộ lỗi. Chưa kiểm tra mọi cặp graph đẳng cấu hay các biểu diễn khác nhau nhưng bị pooling cho cùng đầu ra.

`test_graph_strata.csv` tách mô tả test theo graph đã/chưa xuất hiện trong train. Số mẫu và số nhãn 1 khác nhau giữa hai nhóm; không lấy chênh lệch này làm bằng chứng nhân quả về leakage, không lọc lại test hoặc chọn checkpoint từ nhóm có điểm cao hơn.

## Quyết định cho bước tiếp theo

1. Giữ bản GR1 hiện tại làm mốc cố định. Không tự tăng epoch hoặc thay loss/ngưỡng chỉ vì đã thấy test yếu.
2. Ưu tiên xác định đầu vào protein cần thiết để tương đương GR1; ghi nguồn và tiêu chí mapping trước khi dựng lại graph. Không tự gọi bộ gene hiện tại là AMR/VFDB.
3. Mọi thay đổi đầu vào, loss hoặc ngưỡng phải là thí nghiệm riêng có cấu hình chốt trước. Chọn bằng train/validation; test đã xem chỉ còn vai trò so sánh khám phá trên cùng cohort.

## Tái lập

```bash
.venv-gr1/bin/python code/gr1_gcn/diagnose.py
```

Cần matplotlib bên cạnh môi trường PyTorch hiện có. `validation.json` lưu hash các checkpoint và đầu vào đọc trong lần chạy. Đã chạy lại 5.835 lượt dự đoán (1.167 × 5 thuốc), đối chiếu validation loss và dự đoán test với kết quả gốc; đây vẫn là 1.167 genome cũ.
"""
    (OUT / "DIAGNOSIS_VI.md").write_text(text)
    print(OUT / "DIAGNOSIS_VI.md")


if __name__ == "__main__":
    analyze()
