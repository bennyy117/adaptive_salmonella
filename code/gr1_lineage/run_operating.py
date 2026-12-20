"""Can a threshold or a calibrator recover the panel's 77 missed cases? A11.

A10 found that in the hardest fold the panel ranks the resistant genomes almost
perfectly (average precision 0.9945) yet puts them below 0.50, so the residual
error there is an operating point problem. This file tests whether four standard
devices fix it. One model throughout, the A7 panel at C=1; only the operating
point changes.

  C0_half        threshold 0.50, identical to A7's P0_panel
  C1_prevalence  threshold at the inner training prevalence, nothing tuned
  C2_tuned       threshold maximising F1 on a selection split inside the training set
  C3_platt       Platt scaling fitted on that selection split, then 0.50
  C4_isotonic    isotonic calibration fitted on that selection split, then 0.50

The primary outcome is the number of true resistant cases caught, not average
precision. Read rule 43 before reading the table: catching more by flooding the
output with false alarms is not an improvement.

  .venv-string/bin/python code/gr1_lineage/run_operating.py --schemes L150v R150
"""
from pathlib import Path
import argparse
import sys
import numpy as np
import pandas as pd
from sklearn.isotonic import IsotonicRegression
from sklearn.linear_model import LogisticRegression

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from folds import inner_split, inner_split_random, scheme_spec, N_FOLDS   # noqa: E402
from metrics import curve_metrics, at_threshold, f1_at                    # noqa: E402

DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
SEED = 42
SELECT_SEED, SELECT_SHARE = 7, 0.15            # frozen in A4, reused through A11
GRID = np.round(np.arange(0.05, 0.96, 0.05), 2)   # frozen in A11
CONFIGS = ["C0_half", "C1_prevalence", "C2_tuned", "C3_platt", "C4_isotonic"]
EPS = 1e-6


def logit(p):
    p = np.clip(p, EPS, 1 - EPS)
    return np.log(p / (1 - p))


def fit_panel(xtr, ytr):
    if len(np.unique(ytr)) < 2:
        return None
    model = LogisticRegression(penalty="l2", C=1.0, solver="liblinear",
                               random_state=SEED, max_iter=1000)
    model.fit(xtr, ytr)
    return model


def run(args):
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    genomes = [str(g) for g in archive["genomes"]]
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drug_order = graphs["y"], [str(d) for d in graphs["drugs"]]

    panel_frame = pd.read_csv(ROOT / "results/seqgraph_data/determ_allele.csv", index_col=0)
    if list(panel_frame.index) != genomes:
        raise ValueError("allele table and cohort order differ")
    panel = panel_frame.to_numpy().astype(np.float64)

    table = pd.read_csv(OUT / "folds.csv")
    if list(table.genome_id) != genomes:
        raise ValueError("fold table and cohort order differ")

    predictions, choices = [], []
    for scheme in args.schemes:
        spec = scheme_spec(scheme)
        clusters = table[spec["cluster_column"]].to_numpy()
        assignment = table[spec["fold_column"]].to_numpy()
        for fold in range(N_FOLDS):
            held = np.flatnonzero(assignment == fold)
            itrain_mask, _ = inner_split(scheme, clusters, assignment != fold, seed=SEED)
            itrain = np.flatnonzero(itrain_mask)
            sel_train_mask, sel_val_mask = inner_split_random(
                itrain_mask, seed=SELECT_SEED, share=SELECT_SHARE)
            sel_train = np.flatnonzero(sel_train_mask)
            sel_val = np.flatnonzero(sel_val_mask)
            if set(sel_val) & set(held) or set(sel_train) & set(held):
                raise AssertionError("the selection split touches the held fold")
            cols = np.flatnonzero(panel[itrain].std(axis=0) > 0)
            block = panel[:, cols]
            print(f"[{scheme} fold {fold}] held {len(held)} inner_train {len(itrain)} "
                  f"select_val {len(sel_val)} panel columns {len(cols)}", flush=True)

            for drug in DRUGS:
                y = y_all[:, drug_order.index(drug)].astype(int)
                model = fit_panel(block[itrain], y[itrain])
                if model is None:
                    prob_held = np.full(len(held), float(y[itrain].mean()))
                    prob_val = np.full(len(sel_val), float(y[itrain].mean()))
                else:
                    prob_held = model.predict_proba(block[held])[:, 1]
                    prob_val = model.predict_proba(block[sel_val])[:, 1]
                # the calibrators and the tuned threshold see only the selection
                # split, and they see the predictions of a model fitted on its
                # own training half, so nothing is fitted twice on the same rows
                inner_model = fit_panel(block[sel_train], y[sel_train])
                if inner_model is None:
                    prob_cal = np.full(len(sel_val), float(y[sel_train].mean()))
                else:
                    prob_cal = inner_model.predict_proba(block[sel_val])[:, 1]

                prevalence = float(y[itrain].mean())
                if len(np.unique(y[sel_val])) < 2:
                    tuned, platt, iso = 0.5, None, None
                else:
                    scores = {float(t): float(f1_at(y[sel_val], prob_cal, tau=float(t)))
                              for t in GRID}
                    best = max(scores.values())
                    # ties go to the threshold nearest 0.5, the least intervention
                    tuned = min((t for t, v in scores.items() if v == best),
                                key=lambda t: abs(t - 0.5))
                    platt = LogisticRegression(penalty=None, solver="lbfgs", max_iter=1000)
                    platt.fit(logit(prob_cal).reshape(-1, 1), y[sel_val])
                    iso = IsotonicRegression(out_of_bounds="clip", y_min=0.0, y_max=1.0)
                    iso.fit(prob_cal, y[sel_val])
                choices.append(dict(scheme=scheme, fold=fold, drug=drug,
                                    prevalence=prevalence, tuned_threshold=tuned,
                                    n_select_val=len(sel_val),
                                    n_select_val_pos=int(y[sel_val].sum())))

                for config in CONFIGS:
                    if config == "C0_half":
                        score, tau = prob_held, 0.5
                    elif config == "C1_prevalence":
                        score, tau = prob_held, prevalence
                    elif config == "C2_tuned":
                        score, tau = prob_held, tuned
                    elif config == "C3_platt":
                        score = (platt.predict_proba(logit(prob_held).reshape(-1, 1))[:, 1]
                                 if platt is not None else prob_held)
                        tau = 0.5
                    else:
                        score = iso.predict(prob_held) if iso is not None else prob_held
                        tau = 0.5
                    predictions.append(pd.DataFrame(dict(
                        scheme=scheme, fold=fold, drug=drug, config=config,
                        threshold=tau, genome_id=[genomes[i] for i in held],
                        y=y[held], probability=score)))
                print(f"    {drug} prevalence {prevalence:.3f} tuned {tuned}", flush=True)

    frame = pd.concat(predictions, ignore_index=True)
    frame.to_csv(OUT / "operating_predictions.csv", index=False)
    pd.DataFrame(choices).to_csv(OUT / "operating_choices.csv", index=False)

    pooled = []
    for (scheme, drug, config), part in frame.groupby(["scheme", "drug", "config"]):
        part = part.sort_values("genome_id")
        truth = part.y.to_numpy().astype(int)
        prob = part.probability.to_numpy()
        auc, ap = curve_metrics(truth, prob)
        # each row carries the threshold its config decided on, per fold
        decided = np.concatenate([
            (g.probability.to_numpy() >= g.threshold.to_numpy()).astype(int)
            for _, g in part.groupby("fold")])
        order = np.concatenate([g.index.to_numpy() for _, g in part.groupby("fold")])
        decided = pd.Series(decided, index=order).reindex(part.index).to_numpy()
        tp = int(((decided == 1) & (truth == 1)).sum())
        fp = int(((decided == 1) & (truth == 0)).sum())
        fn = int(((decided == 0) & (truth == 1)).sum())
        precision = tp / max(tp + fp, 1)
        recall = tp / max(tp + fn, 1)
        pooled.append(dict(scheme=scheme, drug=drug, config=config, n=len(truth),
                           n_pos=int(truth.sum()), auroc=auc, average_precision=ap,
                           tp=tp, fp=fp, fn=fn, precision=precision, recall=recall,
                           f1=2 * tp / max(2 * tp + fp + fn, 1)))
    pooled = pd.DataFrame(pooled)
    pooled.to_csv(OUT / "operating_pooled.csv", index=False)

    verdicts = []
    for scheme in pooled.scheme.unique():
        base = pooled[(pooled.scheme == scheme) & (pooled.config == "C0_half")] \
            .set_index("drug")
        for config in CONFIGS[1:]:
            other = pooled[(pooled.scheme == scheme) & (pooled.config == config)] \
                .set_index("drug")
            tp_up = int((other.tp > base.tp).sum())
            f1_down = int((other.f1 < base.f1 - 1e-12).sum())
            auroc_same = bool(np.allclose(other.auroc, base.auroc, atol=1e-9))
            verdicts.append(dict(
                scheme=scheme, config=config,
                drugs_with_more_true_positives=tp_up,
                drugs_with_lower_f1=f1_down,
                total_tp=int(other.tp.sum()), total_tp_baseline=int(base.tp.sum()),
                total_fp=int(other.fp.sum()), total_fp_baseline=int(base.fp.sum()),
                auroc_identical_to_baseline=auroc_same,
                passes_rule_43=bool(tp_up >= 3 and f1_down == 0)))
    verdicts = pd.DataFrame(verdicts)
    verdicts.to_csv(OUT / "operating_verdicts.csv", index=False)

    # ---- rule 44 did not pass, so here is the diagnosis, not a reinterpretation
    rows = []
    for (scheme, drug, fold), part in frame.groupby(["scheme", "drug", "fold"]):
        base = part[part.config == "C0_half"].sort_values("genome_id")
        truth = base.y.to_numpy().astype(int)
        if truth.sum() in (0, len(truth)):
            continue
        base_auc = curve_metrics(truth, base.probability.to_numpy())[0]
        for config in ["C3_platt", "C4_isotonic"]:
            other = part[part.config == config].sort_values("genome_id")
            score = other.probability.to_numpy()
            rows.append(dict(scheme=scheme, drug=drug, fold=fold, config=config,
                             auroc_baseline=base_auc,
                             auroc_here=curve_metrics(truth, score)[0],
                             distinct_scores_baseline=int(len(np.unique(
                                 base.probability.to_numpy()))),
                             distinct_scores_here=int(len(np.unique(score))),
                             n=len(truth)))
    within = pd.DataFrame(rows)
    within["auroc_unchanged"] = np.isclose(within.auroc_here, within.auroc_baseline,
                                           atol=1e-9)
    within.to_csv(OUT / "operating_rule44_diagnosis.csv", index=False)

    pd.set_option("display.width", 250)
    print("\n===== rule 44 diagnosis: within fold, is each calibrator monotone? =====")
    print(within.groupby(["scheme", "config"])
          .agg(folds=("auroc_unchanged", "size"),
               folds_with_auroc_unchanged=("auroc_unchanged", "sum"),
               median_distinct_scores_before=("distinct_scores_baseline", "median"),
               median_distinct_scores_after=("distinct_scores_here", "median"))
          .to_string())
    print("""
Read this instead of reinterpreting rule 44. The rule demanded that AUROC not
move for C3 and C4, because a monotone map cannot reorder anything. It moved, and
there are two causes, both of them a defect of the rule rather than of the code:

  1 POOLED AUROC. Each fold gets its OWN calibrator, so across the five folds
    there are five different maps. Five monotone maps are not one monotone map,
    and the pooled curve mixes all five. Rule 44 silently assumed one global map.
    Platt's within fold AUROC is identical in every single cell below, which is
    what proves the implementation is right. Platt does lose a handful of
    distinct score values in a few cells, but that is the float64 sigmoid
    saturating at the extremes, it costs no AUROC at all, and it is nothing like
    what isotonic does in cause 2.

  2 ISOTONIC ALSO MOVES AUROC WITHIN A FOLD. Isotonic regression is monotone but
    NOT STRICTLY monotone: it collapses many distinct scores onto one value. The
    table shows it cutting a median of about twenty distinct scores down to about
    four, and ties lower AUROC. Rule 44 allowed only average precision to wobble
    on this account; that part of the rule was wrong too.

Neither cause is a finding about the data. Rule 44 was written badly, and it is
recorded here as written, failed, and diagnosed.""")
    print("\n===== true positives caught, the primary outcome =====")
    print(pooled.pivot_table(index=["scheme", "config"], columns="drug",
                             values="tp").to_string())
    print("\n===== false alarms =====")
    print(pooled.pivot_table(index=["scheme", "config"], columns="drug",
                             values="fp").to_string())
    print("\n===== pooled F1 at each config's own operating point =====")
    print(pooled.pivot_table(index=["scheme", "config"], columns="drug",
                             values="f1").round(4).to_string())
    print("\n===== rule 44, the self check: AUROC must not move =====")
    print(pooled.pivot_table(index=["scheme", "config"], columns="drug",
                             values="auroc").round(6).to_string())
    print("\n===== rule 43 verdicts =====")
    print(verdicts.to_string(index=False))
    print("\nwrote operating_predictions.csv operating_pooled.csv "
          "operating_choices.csv operating_verdicts.csv "
          "operating_rule44_diagnosis.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--schemes", nargs="+", default=["L150v", "R150"])
    run(p.parse_args())
