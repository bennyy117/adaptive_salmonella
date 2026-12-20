"""Report 46: S/I/R-resolved evaluation of the readout experiment.

Develops report 45, whose closing requirement was that every later report must
describe performance on R and on I separately, because the training target merges
I with R. Report 45 left the representation change in the no-result state; the
readout ladder of 14/11/2026 is that change, so this audit reads it under the
label convention report 45 fixed.

Three parts:
  1. Rebuild per-accession S/I/R from the pinned source AST table, independently
     of report 44's script, and check it against report 44's published counts.
  2. Recompute the irreducible error floor from duplicate graph membership, check
     the cohort-wide numbers against report 45's table, and extend them to each
     split, which report 45 did not give.
  3. For every finished ladder configuration, break the validation and train
     predictions into S/I/R and report F1 on the I/R target next to VME R/S and
     ME R/S, under report 45's section 2 convention.

No training, no threshold search, no new embedding.
"""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_readout"))
import readout_model as rm  # noqa: E402
from run_ladder import at_threshold, curve_metrics  # noqa: E402

DATA = rm.DATA
LADDER_OUT = ROOT / "results/gr1_gcn/readout_20261114"
OUT = Path(__file__).resolve().parent
DRUGS = rm.DRUGS
# Published in reports/44_label_audit_20261110: counts of S, I, R per drug.
REPORT_44 = {"AMP": (968, 0, 199), "AUG": (1028, 68, 71), "AXO": (1096, 0, 71),
             "CHL": (1041, 11, 115), "FOX": (1096, 8, 63)}
# Published in reports/45_all_cases_sir_20261110 section 5, cohort-wide.
REPORT_45_FLOOR = {"AMP": (7, 7), "AUG": (5, 6), "AXO": (2, 2), "CHL": (8, 8), "FOX": (2, 2)}


def sir_labels():
    """Per-genome S/I/R from the source AST table, aligned to the graph order."""
    z = np.load(DATA / "graphs.npz", allow_pickle=False)
    genomes = list(z["genomes"])
    binary = pd.DataFrame(z["y"], index=genomes, columns=list(z["drugs"]))
    pairs = pd.read_csv(DATA / "SAMN2GCA.txt", sep="\t", dtype=str)
    lookup = dict(zip(pairs.iloc[:, 0], pairs.iloc[:, 1]))
    samples = pd.read_csv(DATA / "source_samples.csv")
    samples["genome_id"] = samples["NCBI Accession Number"].map(lookup)
    samples = samples.set_index("genome_id").reindex(genomes)
    if samples.isna().all(axis=1).any():
        raise ValueError("source AST rows do not align with the graph accessions")
    sir = pd.DataFrame({d: samples[d + " Concl"].astype(str).str.strip() for d in DRUGS},
                       index=genomes)
    checks = []
    for drug in DRUGS:
        counts = sir[drug].value_counts()
        got = (int(counts.get("S", 0)), int(counts.get("I", 0)), int(counts.get("R", 0)))
        if set(counts.index) - {"S", "I", "R"}:
            raise ValueError(f"unexpected AST conclusion for {drug}: {set(counts.index)}")
        expected_binary = sir[drug].isin(["I", "R"]).astype(np.float32)
        mismatch = int((expected_binary.to_numpy() != binary[drug].to_numpy()).sum())
        checks.append(dict(drug=drug, n_S=got[0], n_I=got[1], n_R=got[2],
                           matches_report_44=got == REPORT_44[drug],
                           binary_label_mismatches=mismatch))
        if mismatch:
            raise ValueError(f"{drug}: binary label is not 1 == (I or R)")
    return sir, binary, checks


def membership_groups():
    """Group genomes by the graph membership signature prepare_graphs.py stores."""
    presence = rm.presence_matrix()
    signatures = [hashlib.sha256(row.tobytes()).hexdigest() for row in presence]
    frame = pd.DataFrame({"signature": signatures})
    return frame.groupby("signature").indices


def floors(sir, binary, splits):
    groups = membership_groups()
    duplicate = {k: v for k, v in groups.items() if len(v) > 1}
    rows = []
    for drug in DRUGS:
        b = binary[drug].to_numpy()
        s = sir[drug].to_numpy()
        for scope, members in [("cohort", np.arange(len(b)))] + \
                              [(k, np.asarray(splits[drug][k], dtype=int)) for k in ["train", "val", "test"]]:
            inside = set(members.tolist())
            binary_floor = sir_floor = conflict_binary = conflict_sir = 0
            for index in duplicate.values():
                part = [i for i in index if i in inside]
                if len(part) < 2:
                    continue
                labels = b[part]
                counts = [int((labels == 0).sum()), int((labels == 1).sum())]
                if min(counts) > 0:
                    conflict_binary += 1
                    binary_floor += min(counts)
                triple = [int((s[part] == v).sum()) for v in ["S", "I", "R"]]
                if sum(1 for t in triple if t > 0) > 1:
                    conflict_sir += 1
                    sir_floor += len(part) - max(triple)
            row = dict(drug=drug, scope=scope, n=len(members),
                       conflicting_groups_binary=conflict_binary, min_errors_binary=binary_floor,
                       conflicting_groups_sir=conflict_sir, min_errors_sir=sir_floor)
            if scope in ("val", "test"):
                # Sharper quantity: a deterministic model that fits the training set
                # must err on any held-out sample whose membership also occurs in
                # train carrying a different label.
                train_index = set(np.asarray(splits[drug]["train"], dtype=int).tolist())
                shared = forced = 0
                for index in groups.values():
                    held = [i for i in index if i in inside]
                    seen = [i for i in index if i in train_index]
                    if not held or not seen:
                        continue
                    shared += len(held)
                    train_labels = set(b[seen].tolist())
                    forced += sum(1 for i in held if b[i] not in train_labels or len(train_labels) > 1)
                row["shares_membership_with_train"] = shared
                row["forced_errors_if_train_is_fitted"] = forced
            if scope == "cohort":
                row["matches_report_45"] = (binary_floor, sir_floor) == REPORT_45_FLOOR[drug]
            rows.append(row)
    return pd.DataFrame(rows), len(duplicate), sum(len(v) for v in duplicate.values())


def predictions(data, drug, name, indices):
    moments, normalize, weight_mode, use_edges = rm.LADDER[name]
    path = LADDER_OUT / "models" / f"{name}_{drug}_best.pt"
    record = LADDER_OUT / f"{name}_{drug}.json"
    if not path.exists() or not record.exists():
        return None
    meta = json.loads(record.read_text())
    # Refuse a checkpoint left behind by a short technical run: only the declared
    # 200-epoch, seed-42 configuration of PLAN.md may be read here.
    if meta.get("epochs") != 200 or meta.get("seed") != 42:
        raise ValueError(f"{name}_{drug}: checkpoint is not the declared 200-epoch seed-42 run")
    checkpoint = torch.load(path, weights_only=False)
    model = rm.ReadoutGCN(moments=moments, normalize=normalize)
    model.load_state_dict(checkpoint["state_dict"])
    model.eval()
    logits = []
    with torch.no_grad():
        for start in range(0, len(indices), 32):
            logits.extend(model(*data.batch(indices[start:start + 32], use_edges=use_edges)).numpy())
    return 1 / (1 + np.exp(-np.asarray(logits)))


def sir_breakdown(truth, binary_truth, prob, tau):
    pred = prob >= tau
    cells = {f"{c}_to_{int(v)}": int(((truth == c) & (pred == bool(v))).sum())
             for c in ["S", "I", "R"] for v in [0, 1]}
    n_r = int((truth == "R").sum())
    n_s = int((truth == "S").sum())
    out = dict(threshold=float(tau), n_S=n_s, n_I=int((truth == "I").sum()), n_R=n_r, **cells)
    binary = at_threshold(binary_truth, prob, tau)
    out.update(f1_IR=binary["f1"], recall_IR=binary["recall"], precision_IR=binary["precision"],
               errors_binary=binary["fp"] + binary["fn"])
    out["vme_RS"] = cells["R_to_0"] / n_r if n_r else None
    out["me_RS"] = cells["S_to_1"] / n_s if n_s else None
    return out


def run():
    torch.set_num_threads(2)
    sir, binary, label_checks = sir_labels()
    splits = json.loads((DATA / "splits.json").read_text())
    floor_frame, n_dup_groups, n_dup_samples = floors(sir, binary, splits)
    data = rm.ReadoutDataset()
    rows, missing = [], []
    for drug in DRUGS:
        train = np.asarray(splits[drug]["train"], dtype=int)
        val = np.asarray(splits[drug]["val"], dtype=int)
        tau_prior = float(binary[drug].to_numpy()[train].mean())
        for name in rm.LADDER:
            moments, normalize, weight_mode, use_edges = rm.LADDER[name]
            data.prepare(train, weight_mode=weight_mode)
            for split, indices in [("train", train), ("validation", val)]:
                prob = predictions(data, drug, name, indices)
                if prob is None:
                    missing.append(f"{name}_{drug}")
                    continue
                truth = sir[drug].to_numpy()[indices]
                bt = binary[drug].to_numpy()[indices]
                auc, ap = curve_metrics(bt, prob)
                for rule, tau in [("0.50", .5), ("train_prior", tau_prior)]:
                    rows.append(dict(drug=drug, config=name, split=split, rule=rule,
                                     auroc=auc, average_precision=ap,
                                     **sir_breakdown(truth, bt, prob, tau)))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "sir_readout_cases.csv", index=False)
    floor_frame.to_csv(OUT / "error_floor_by_split.csv", index=False)
    payload = dict(label_checks=label_checks,
                   duplicate_membership_groups=n_dup_groups,
                   samples_in_duplicate_groups=n_dup_samples,
                   distinct_membership=int(len(membership_groups())),
                   floors=floor_frame.to_dict(orient="records"),
                   configurations_missing_checkpoint=sorted(set(missing)),
                   n_case_rows=len(frame),
                   source_sha256={p: hashlib.sha256((DATA / p).read_bytes()).hexdigest()
                                  for p in ["source_samples.csv", "SAMN2GCA.txt", "graphs.npz", "splits.json"]})
    (OUT / "SIR_READOUT_AUDIT.json").write_text(json.dumps(payload, indent=2, default=str))
    print(pd.DataFrame(label_checks).to_string(index=False))
    print(f"\ndistinct membership {payload['distinct_membership']} of 1167; "
          f"{n_dup_groups} duplicate groups holding {n_dup_samples} samples")
    print(floor_frame.to_string(index=False))
    if not frame.empty:
        view = frame[(frame.split == "validation") & (frame.rule == "0.50")]
        print("\n" + view[["drug", "config", "n_R", "R_to_1", "I_to_1", "S_to_1", "f1_IR",
                           "vme_RS", "average_precision"]].round(4).to_string(index=False))
    print("\nmissing checkpoints:", payload["configurations_missing_checkpoint"] or "none")


if __name__ == "__main__":
    run()
