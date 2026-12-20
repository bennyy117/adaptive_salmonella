"""One frozen AMP seed-7 control: train/validation only, never evaluate test."""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import copy
import fcntl
import json
import os
import random
import time

import numpy as np
import pandas as pd
import torch

import train
from audit_results import close, require, sha256, check_split, markdown_table
from diagnose import head_activity, constant_bce

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "results/gr1_gcn"
OUT = SOURCE / "seed_pilot/AMP_seed7"
EPOCHS, MODEL_SEED, ORDER_SEED, DRUG = 200, 7, 42, "AMP"


def write_json(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(path)


def evaluate(model, data, indices, y, split):
    require(split in {"train", "val"}, "This pilot permits train/validation evaluation only")
    collected = []
    was_training = model.training
    hook = model.head[2].register_forward_hook(
        lambda _module, _inputs, output: collected.append(output.detach().numpy().copy()))
    try:
        loss, logits = train.inference(model, data, indices, y, torch.nn.BCEWithLogitsLoss())
    finally:
        hook.remove()
        model.train(was_training)
    activation = np.concatenate(collected)
    weights = model.head[3].weight.detach().numpy().ravel()
    bias = float(model.head[3].bias.detach().item())
    close(activation @ weights + bias, logits, "Head logit reconstruction mismatch", 1e-6, 1e-5)
    probability = torch.sigmoid(torch.from_numpy(logits)).numpy()
    metrics = dict(split=split, eval_bce=loss, **train.classification_metrics(y[indices], probability),
                   n_predicted_positive=int((probability >= .5).sum()), probability_max=float(probability.max()),
                   **head_activity(activation, weights, bias))
    metrics = {key: value.item() if isinstance(value, np.generic) else value for key, value in metrics.items()}
    prediction = pd.DataFrame(dict(genome_id=data.ids[indices], split=split, y=y[indices].astype(int),
                                   probability=probability, prediction=(probability >= .5).astype(int)))
    return metrics, prediction


def summarize():
    current = json.loads((OUT / "metrics.json").read_text())
    original = pd.read_csv(SOURCE / "diagnostics/classification_by_split.csv")
    original = original[(original.drug == DRUG) & original.split.isin(["train", "val"])].copy()
    original["model_seed"] = 42
    rows = original[["model_seed", "split", "eval_bce", "recall", "f1", "auroc", "n_predicted_positive", "probability_max"]]
    new = pd.DataFrame(current["evaluation"])
    new["model_seed"] = MODEL_SEED
    comparison = pd.concat([rows, new[rows.columns]], ignore_index=True)
    comparison.to_csv(OUT / "comparison.csv", index=False)
    val42 = float(rows.loc[rows.split == "val", "eval_bce"].iloc[0])
    val7 = next(r for r in current["evaluation"] if r["split"] == "val")
    head = next(r for r in current["evaluation"] if r["split"] == "train")
    delta = val7["eval_bce"] - val42
    outcome = "thấp hơn" if delta < 0 else "cao hơn hoặc bằng"
    plot_comparison(current)
    text = f"""# Đối chứng AMP, model seed 7

Đã chạy đủ **200 epoch**, giữ kiến trúc GR1, split và thứ tự minibatch của seed 42. Chỉ đổi RNG mô hình (initialization và dropout). Kế hoạch chốt trước ở [PLAN.md](../PLAN.md). Đây là đối chứng khám phá một thuốc trên cùng dữ liệu đã xem, không phải đánh giá độc lập.

## Train và validation

{markdown_table(comparison, list(rows.columns))}

Checkpoint seed 7 được chọn tại epoch **{current['best_epoch']}** bằng validation BCE thấp nhất. Validation BCE seed 7 là **{val7['eval_bce']:.4f}**, {outcome} seed 42 (**{val42:.4f}**), chênh lệch seed7 − seed42 **{delta:+.4f}**. Baseline xác suất train có validation BCE **{current['constant_from_train_val_bce']:.4f}**. Đây là so sánh mô tả, chưa có kiểm định hoặc kết luận về generalization.

## Lớp đầu ra ở checkpoint được chọn

Trên 816 mẫu train có **{head['active_positive_weight_units']}** unit hoạt động với trọng số cuối dương và **{head['active_negative_weight_units']}** unit hoạt động với trọng số cuối âm. Seed 42 có 0 unit dương hoạt động trên cùng train. Xác suất lớn nhất seed 7 trên train là **{head['probability_max']:.4f}**; xác suất khi activation head bằng 0 là **{head['probability_at_zero_head']:.4f}**.

Không suy ra unit luôn bất hoạt với mọi graph. `activation_trace.csv` ghi trace train mỗi 10 epoch; trace không tham gia chọn checkpoint. Đối chứng thay cả initialization và chuỗi mask dropout nên chưa tách được tác động riêng của từng yếu tố.

![Validation loss và activation theo epoch](seed_control.png)

## Phạm vi kết luận

Chỉ một seed mới và một thuốc; không chọn seed theo test, không đổi loss/ngưỡng hay lấy F1 cao nhất để chọn checkpoint. **Không tính test cho seed 7.** Mô hình và kết quả seed 42 giữ nguyên. Kết quả không đủ để xác nhận hoặc loại bỏ hiện tượng ở các thuốc khác.

## Tái lập và tệp

```bash
.venv-gr1/bin/python code/gr1_gcn/seed_pilot.py
# Nếu bị ngắt sau khi đã lưu checkpoint:
.venv-gr1/bin/python code/gr1_gcn/seed_pilot.py --resume
```

`config.json` ghi hash dữ liệu, code và split; `history.csv` đủ 200 epoch; `best.pt` lưu checkpoint chọn bằng validation; `last.pt` lưu trạng thái resume; `predictions_train_val.csv` và `metrics.json` chỉ có train/validation. `validation.json` xác nhận checkpoint, scaler, metrics và dữ liệu gốc không bị thay đổi.
"""
    (OUT / "SUMMARY_VI.md").write_text(text)
    print(OUT / "SUMMARY_VI.md", flush=True)


def plot_comparison(current):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    original_history = pd.read_csv(SOURCE / "classification_AMP_history.csv")
    new_history = pd.read_csv(OUT / "history.csv")
    trace = pd.read_csv(OUT / "activation_trace.csv")
    original_metrics = json.loads((SOURCE / "classification_AMP_metrics.json").read_text())
    selected_head = next(r for r in current["evaluation"] if r["split"] == "train")
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    axes[0].plot(original_history.epoch, original_history.val_loss, color="black", label="Seed 42 validation")
    axes[0].plot(new_history.epoch, new_history.val_loss, color="#3778a5", label="Seed 7 validation")
    axes[0].axhline(current["constant_from_train_val_bce"], color="#888888", linestyle=":", label="Constant from train")
    axes[0].scatter([original_metrics["best_epoch"], current["best_epoch"]],
                    [original_metrics["best_val_loss"], current["best_val_loss"]], color=["black", "#3778a5"], zorder=3)
    axes[0].set_ylabel("Validation BCE")
    axes[0].legend(frameon=False)
    axes[1].plot(trace.epoch, trace.active_positive_weight_units, color="#3778a5", label="Seed 7 trace on train")
    axes[1].scatter([original_metrics["best_epoch"]], [0], color="black", s=45, label="Seed 42 selected checkpoint")
    axes[1].scatter([current["best_epoch"]], [selected_head["active_positive_weight_units"]],
                    color="#3778a5", s=60, marker="s", label="Seed 7 selected checkpoint", zorder=3)
    axes[1].set_ylabel("Active head units with positive output weight")
    axes[1].set_xlabel("Epoch")
    axes[1].set_ylim(bottom=-1)
    axes[1].legend(frameon=False)
    fig.suptitle("AMP seed control | fixed GR1, split, minibatch order and 200 epochs")
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "seed_control.png", dpi=170, facecolor="white")
    plt.close(fig)


def run(resume=False):
    torch.set_num_threads(2)
    torch.set_num_interop_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "run.lock").open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError("A seed-pilot process already holds the run lock") from exc
        execute(resume)


def execute(resume):
    original_manifest = json.loads((SOURCE / "manifest.json").read_text())
    train_hash = sha256(ROOT / "code/gr1_gcn/train.py")
    require(train_hash == original_manifest["code_sha256"]["code/gr1_gcn/train.py"], "Original training code changed")
    paths = [ROOT / "data/gr1_gcn/graphs.npz", ROOT / "data/gr1_gcn/splits.json",
             SOURCE / "models/classification_AMP_best.pt", SOURCE / "classification_AMP_metrics.json",
             SOURCE / "classification_AMP_history.csv", SOURCE / "diagnostics/validation.json",
             SOURCE / "diagnostics/classification_by_split.csv", SOURCE / "diagnostics/head_activity.csv",
             SOURCE / "seed_pilot/PLAN.md", ROOT / "code/gr1_gcn/train.py",
             ROOT / "code/gr1_gcn/audit_results.py", ROOT / "code/gr1_gcn/diagnose.py", Path(__file__).resolve()]
    source_hashes = {str(p.relative_to(ROOT)): sha256(p) for p in paths}
    diagnostic_snapshot = json.loads((SOURCE / "diagnostics/validation.json").read_text())
    require(source_hashes["data/gr1_gcn/splits.json"] == diagnostic_snapshot["source_sha256"]["data/gr1_gcn/splits.json"],
            "Split differs from the audited original split")
    config = dict(drug=DRUG, model_seed=MODEL_SEED, minibatch_order_seed=ORDER_SEED, split_seed=42,
                  epochs=EPOCHS, batch_size=32, learning_rate=.001, loss="BCEWithLogitsLoss, unweighted",
                  threshold=.5, selection="minimum validation BCE", torch_version=str(torch.__version__),
                  threads=2, test_evaluation=False, source_sha256=source_hashes)
    if (OUT / "config.json").exists():
        require(json.loads((OUT / "config.json").read_text()) == config, "Config or source hashes changed; refusing to mix runs")
    else:
        require(not resume, "No existing pilot config to resume")
        write_json(OUT / "config.json", config)
    if (OUT / "metrics.json").exists():
        print("Pilot already complete; keeping its models and scores.", flush=True)
        summarize()
        return
    require(resume or not (OUT / "last.pt").exists(), "Incomplete pilot exists; use --resume")
    data = train.GraphDataset()
    splits = json.loads((ROOT / "data/gr1_gcn/splits.json").read_text())
    tr, val, _held_out = check_split(splits[DRUG], len(data.ids))
    y = data.y[:, list(data.drugs).index(DRUG)]
    data.prepare(tr)
    original = json.loads((SOURCE / "classification_AMP_metrics.json").read_text())
    require(sha256(ROOT / "data/gr1_gcn/graphs.npz") == original["graphs_sha256"], "Graph hash differs from original run")
    for key in ["mean", "scale", "n_train_nodes"]:
        close(data.scaler[key], original["scaler"][key], f"Train scaler mismatch: {key}", 1e-10, 1e-10)
    random.seed(MODEL_SEED)
    np.random.seed(MODEL_SEED)
    torch.manual_seed(MODEL_SEED)
    model = train.GR1GCN()
    optimizer = torch.optim.Adam(model.parameters(), lr=.001)
    criterion = torch.nn.BCEWithLogitsLoss()
    rng = np.random.default_rng(ORDER_SEED)
    history, trace, best_loss, best_epoch, best_state, start_epoch, elapsed_before = [], [], float("inf"), None, None, 1, 0.
    if resume:
        require((OUT / "last.pt").exists(), "No last checkpoint to resume")
        saved = torch.load(OUT / "last.pt", weights_only=True, map_location="cpu")
        model.load_state_dict(saved["state_dict"])
        optimizer.load_state_dict(saved["optimizer"])
        torch.set_rng_state(saved["torch_rng"])
        rng.bit_generator.state = saved["order_rng"]
        history, trace = saved["history"], saved["trace"]
        best_loss, best_epoch, best_state = saved["best_loss"], saved["best_epoch"], saved["best_state"]
        start_epoch, elapsed_before = saved["epoch"] + 1, saved["elapsed"]
    else:
        initial, _ = evaluate(model, data, tr, y, "train")
        trace.append(dict(epoch=0, **initial))
    started = time.monotonic()
    status = dict(status="running", pid=os.getpid(), drug=DRUG, model_seed=MODEL_SEED,
                  started_or_resumed_utc=datetime.now(timezone.utc).isoformat(), epochs=EPOCHS, threads=2)
    write_json(OUT / "status.json", status)
    for epoch in range(start_epoch, EPOCHS + 1):
        model.train()
        total = 0.
        order = rng.permutation(tr)
        for offset in range(0, len(order), 32):
            indices = order[offset:offset + 32]
            optimizer.zero_grad(set_to_none=True)
            predicted = model(*data.batch(indices))
            loss = criterion(predicted, torch.from_numpy(y[indices].astype(np.float32)))
            require(bool(torch.isfinite(loss)), "Nonfinite training loss")
            loss.backward()
            optimizer.step()
            total += float(loss.item()) * len(indices)
        val_loss, _ = train.inference(model, data, val, y, criterion)
        history.append(dict(epoch=epoch, train_loss=total / len(tr), val_loss=val_loss,
                            elapsed=elapsed_before + time.monotonic() - started))
        if val_loss < best_loss:
            best_loss, best_epoch, best_state = float(val_loss), epoch, copy.deepcopy(model.state_dict())
            torch.save(dict(state_dict=best_state, epoch=epoch, val_loss=best_loss, scaler=data.scaler,
                            target_mean=0., target_scale=1., model_seed=MODEL_SEED), OUT / "best.pt")
        if epoch == 1 or epoch % 10 == 0:
            current, _ = evaluate(model, data, tr, y, "train")
            trace.append(dict(epoch=epoch, **current))
            elapsed = elapsed_before + time.monotonic() - started
            torch.save(dict(state_dict=model.state_dict(), optimizer=optimizer.state_dict(),
                            epoch=epoch, torch_rng=torch.get_rng_state(), order_rng=rng.bit_generator.state,
                            best_loss=best_loss, best_epoch=best_epoch, best_state=best_state,
                            history=history, trace=trace, elapsed=elapsed), OUT / "last.pt")
            pd.DataFrame(history).to_csv(OUT / "history.csv", index=False)
            pd.DataFrame(trace).to_csv(OUT / "activation_trace.csv", index=False)
            status.update(epoch=epoch, best_epoch=best_epoch, best_val_loss=best_loss, elapsed_seconds=elapsed)
            write_json(OUT / "status.json", status)
            print(f"AMP seed7 epoch {epoch}/{EPOCHS} val={val_loss:.5f} best={best_loss:.5f}@{best_epoch} "
                  f"active_positive={current['active_positive_weight_units']} elapsed={elapsed:.1f}s", flush=True)
    # Replay the selected checkpoint; only train and validation are permitted.
    saved = torch.load(OUT / "best.pt", weights_only=True, map_location="cpu")
    model.load_state_dict(saved["state_dict"])
    require(saved["epoch"] == best_epoch == int(min(history, key=lambda r: r["val_loss"])["epoch"]), "Best epoch mismatch")
    scores, predictions = [], []
    for name, indices in [("train", tr), ("val", val)]:
        score, prediction = evaluate(model, data, indices, y, name)
        scores.append(score)
        predictions.append(prediction)
    close(scores[1]["eval_bce"], best_loss, "Selected checkpoint validation loss mismatch", 1e-6, 1e-5)
    for relative, expected in source_hashes.items():
        require(sha256(ROOT / relative) == expected, f"Original input changed during pilot: {relative}")
    elapsed = elapsed_before + time.monotonic() - started
    metrics = dict(drug=DRUG, model_seed=MODEL_SEED, epochs=EPOCHS, best_epoch=best_epoch,
                   best_val_loss=best_loss, elapsed_seconds=elapsed, evaluation=scores,
                   constant_from_train_val_bce=constant_bce(y[val], float(y[tr].mean())), test_evaluated=False)
    pd.concat(predictions, ignore_index=True).to_csv(OUT / "predictions_train_val.csv", index=False)
    write_json(OUT / "metrics.json", metrics)
    write_json(OUT / "validation.json", dict(status="passed", epochs_checked=len(history),
               source_files_unchanged=True, test_evaluated=False, best_checkpoint_sha256=sha256(OUT / "best.pt")))
    status.update(status="completed", epoch=EPOCHS, elapsed_seconds=elapsed,
                  completed_utc=datetime.now(timezone.utc).isoformat())
    write_json(OUT / "status.json", status)
    summarize()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume", action="store_true")
    run(resume=parser.parse_args().resume)
