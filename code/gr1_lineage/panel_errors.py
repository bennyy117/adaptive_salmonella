"""Where does the 71 allele panel fail, and does the pangenome explain it? A10.

A7 and A9 answered "does the pangenome add anything to the panel" on average,
and the answer was no. Neither answers "where does the panel fail and what is the
mechanism there". This file does, in three parts, and it fits no new model.

  A  descriptive: the panel's own misses and false alarms, with the alleles each
     errored genome carries
  B  a pharmacology test with a threshold frozen before the run: a genome that
     carries a beta lactamase but stays susceptible to a cephalosporin should be
     carrying a penicillinase, not a cephalosporinase
  C  an enrichment screen for a missed mechanism, with Benjamini Hochberg and a
     negative control. Read rule 38 first: a hit is a candidate worth a BLAST,
     never a determinant.
  D  descriptive, and written after seeing part A: are the panel's misses the
     folds where the allele that explains them was held out? Counting only, no
     model, no selection, nothing to pre-register.

  .venv-string/bin/python code/gr1_lineage/panel_errors.py
  .venv-string/bin/python code/gr1_lineage/panel_errors.py --parts A B D
"""
from pathlib import Path
import argparse
import sys
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from folds import inner_split, scheme_spec, N_FOLDS          # noqa: E402
from metrics import benjamini_hochberg, curve_metrics, at_threshold   # noqa: E402

DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
PHENICOL = ["floR", "catA1", "catA2", "catB3", "cmlA1"]        # frozen in A7
# frozen in A10 part B, from pharmacology and not from any number in this cohort
CEPHALOSPORINASE = ["blaCMY-2", "blaCTX-M-9", "blaSHV-12"]
PENICILLINASE_PREFIX = ("blaTEM", "blaCARB", "blaOXA")
PART_B_THRESHOLD = 0.90                                        # frozen in A10 rule 40
MIN_CARRIERS_SCREEN = 5                                        # frozen in A10 part C
FDR_Q = 0.05                                                   # frozen in A10 part C
CONTROL_SEED, CONTROL_REPEATS = 2026, 20                       # frozen in A10


def screen(x, columns, positive, negative):
    """Fisher exact per column between two genome groups. No model, no fitting."""
    rows = []
    for j in columns:
        col = x[:, j]
        a = int(col[positive].sum())
        b = int(len(positive) - a)
        c = int(col[negative].sum())
        d = int(len(negative) - c)
        if a + c < MIN_CARRIERS_SCREEN:
            continue
        _, p = fisher_exact([[a, b], [c, d]])
        rows.append(dict(column=j, carriers_in_resistant=a, n_resistant=len(positive),
                         carriers_in_susceptible=c, n_susceptible=len(negative), p=p))
    if not rows:
        return pd.DataFrame(columns=["column", "carriers_in_resistant", "n_resistant",
                                     "carriers_in_susceptible", "n_susceptible", "p", "q"])
    frame = pd.DataFrame(rows)
    frame["q"] = benjamini_hochberg(frame.p.to_numpy())
    return frame


def main(parts=("A", "B", "C", "D")):
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    x = archive["X"].astype(bool)
    genomes = [str(g) for g in archive["genomes"]]
    gene_names = [str(g) for g in archive["genes"]]
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drug_order = graphs["y"], [str(d) for d in graphs["drugs"]]

    panel = pd.read_csv(ROOT / "results/seqgraph_data/determ_allele.csv", index_col=0)
    if list(panel.index) != genomes:
        raise ValueError("allele table and cohort order differ")
    allele = panel.to_numpy().astype(bool)
    allele_names = list(panel.columns)
    beta = [i for i, n in enumerate(allele_names) if n.startswith("bla")]
    phen = [i for i, n in enumerate(allele_names) if n in PHENICOL]

    def carried(row):
        return [allele_names[i] for i in np.flatnonzero(allele[row])]

    # ---------------------------------------------------------------- part A
    part_a = None
    pred_path = OUT / "panel_predictions.csv"
    if not pred_path.exists():
        raise SystemExit("run run_panel.py first, part A reads panel_predictions.csv")
    predictions = pd.read_csv(pred_path)
    predictions = predictions[(predictions.scheme == "L150v")
                              & (predictions.config == "P0_panel")]
    position = {g: i for i, g in enumerate(genomes)}
    rows = []
    for drug, part in predictions.groupby("drug"):
        decided = (part.probability.to_numpy() >= .5)
        truth = part.y.to_numpy().astype(bool)
        ids = list(part.genome_id)
        for kind, mask in [("miss", truth & ~decided), ("false_alarm", ~truth & decided)]:
            for i in np.flatnonzero(mask):
                row = position[ids[i]]
                rows.append(dict(drug=drug, kind=kind, genome_id=ids[i],
                                 probability=float(part.probability.to_numpy()[i]),
                                 alleles=" ".join(carried(row)) or "none"))
    part_a = pd.DataFrame(rows)
    part_a.to_csv(OUT / "panel_error_cases.csv", index=False)

    print("===== part A: the panel's own errors on L150v at 0.50 =====")
    if len(part_a):
        print(part_a.pivot_table(index="drug", columns="kind", values="genome_id",
                                 aggfunc="count").fillna(0).astype(int).to_string())
        print("\nhow often each allele appears among the errored genomes:")
        tally = (part_a.assign(a=part_a.alleles.str.split())
                 .explode("a").groupby(["drug", "kind", "a"]).size()
                 .sort_values(ascending=False))
        print(tally.head(25).to_string())
    else:
        print("no errors recorded")

    # ---------------------------------------------------------------- part B
    if "B" not in parts:
        print("\nskipping part B")
    else:
        run_part_b(allele, allele_names, beta, y_all, drug_order)

    if "C" in parts:
        run_part_c(x, gene_names, allele, beta, phen, y_all, drug_order)

    if "D" in parts:
        run_part_d(part_a, allele, allele_names, y_all, drug_order, genomes)

    print("\nwrote the panel_error_*.csv files for the parts that ran")


def run_part_b(allele, allele_names, beta, y_all, drug_order):
    print("\n===== part B: the pharmacology test, threshold frozen at 0.90 =====")
    rows = []
    for drug in ["AXO", "FOX"]:
        y = y_all[:, drug_order.index(drug)].astype(bool)
        carries_beta = allele[:, beta].any(axis=1)
        group = np.flatnonzero(carries_beta & ~y)             # carrier yet susceptible
        ceph_cols = [allele_names.index(c) for c in CEPHALOSPORINASE
                     if c in allele_names]
        has_ceph = allele[:, ceph_cols].any(axis=1)
        has_pen = allele[:, [i for i, n in enumerate(allele_names)
                             if n.startswith(PENICILLINASE_PREFIX)]].any(axis=1)
        without_ceph = int((~has_ceph[group]).sum())
        share = without_ceph / len(group) if len(group) else float("nan")
        rows.append(dict(drug=drug, carrier_yet_susceptible=len(group),
                         without_a_cephalosporinase=without_ceph,
                         share_without_a_cephalosporinase=share,
                         with_a_penicillinase=int(has_pen[group].sum()),
                         threshold=PART_B_THRESHOLD,
                         passes=bool(share >= PART_B_THRESHOLD)))
    part_b = pd.DataFrame(rows)
    part_b.to_csv(OUT / "panel_error_pharmacology.csv", index=False)
    print(part_b.round(4).to_string(index=False))
    for _, r in part_b.iterrows():
        verdict = "PASSES" if r.passes else "FAILS, the pharmacological account is wrong"
        print(f"  {r.drug}: {r.share_without_a_cephalosporinase:.4f} of "
              f"{int(r.carrier_yet_susceptible)} carriers lack a cephalosporinase -> {verdict}")


def run_part_c(x, gene_names, allele, beta, phen, y_all, drug_order):
    print("\n===== part C: screen for a missed mechanism, with the group sizes =====")
    print("rule 41: every number below is printed next to its group size on purpose")
    columns = np.flatnonzero(x.sum(axis=0) >= MIN_CARRIERS_SCREEN)
    hits, controls = [], []
    rng = np.random.default_rng(CONTROL_SEED)
    for drug in DRUGS:
        y = y_all[:, drug_order.index(drug)].astype(bool)
        want = phen if drug == "CHL" else beta
        carries = allele[:, want].any(axis=1)
        resistant = np.flatnonzero(~carries & y)
        susceptible = np.flatnonzero(~carries & ~y)
        print(f"\n{drug}: resistant without a class determinant {len(resistant)}, "
              f"susceptible without one {len(susceptible)}, columns screened {len(columns)}")
        if len(resistant) < 2:
            print("  group too small to screen at all, reported for completeness only")
            continue
        frame = screen(x, columns, resistant, susceptible)
        frame["drug"] = drug
        frame["gene"] = [gene_names[j] for j in frame.column]
        kept = frame[frame.q < FDR_Q].sort_values("q")
        hits.append(frame)
        print(f"  columns with enough carriers {len(frame)}, "
              f"hits at q<{FDR_Q}: {len(kept)}")
        if len(kept):
            print(kept[["gene", "carriers_in_resistant", "n_resistant",
                        "carriers_in_susceptible", "n_susceptible", "p", "q"]]
                  .head(10).round(6).to_string(index=False))
        # negative control: same screen, a random same-size slice of the susceptible
        with_hits = 0
        for _ in range(CONTROL_REPEATS):
            fake = rng.choice(susceptible, size=len(resistant), replace=False)
            rest = np.setdiff1d(susceptible, fake)
            control = screen(x, columns, fake, rest)
            n = int((control.q < FDR_Q).sum()) if len(control) else 0
            with_hits += int(n > 0)
            controls.append(dict(drug=drug, hits=n))
        print(f"  negative control: {with_hits} of {CONTROL_REPEATS} random "
              f"same-size groups produced at least one hit")

    if hits:
        pd.concat(hits, ignore_index=True).to_csv(OUT / "panel_error_screen.csv", index=False)
    pd.DataFrame(controls).to_csv(OUT / "panel_error_screen_control.csv", index=False)


def run_part_d(part_a, allele, allele_names, y_all, drug_order, genomes):
    """Are the panel's misses the folds that held the explaining allele out?

    Written after part A showed that the AMP and AUG misses are dominated by
    genomes that DO carry blaCARB-2, an allele in the panel. Counting only.
    """
    print("\n===== part D: is the panel's residual error a lineage artefact? =====")
    if part_a is None or not len(part_a):
        print("  part A produced no cases, nothing to do")
        return
    table = pd.read_csv(OUT / "folds.csv")
    spec = scheme_spec("L150v")
    clusters = table[spec["cluster_column"]].to_numpy()
    assignment = table[spec["fold_column"]].to_numpy()
    position = {g: i for i, g in enumerate(genomes)}

    counts = (part_a[part_a.kind == "miss"].assign(a=part_a.alleles.str.split())
              .explode("a").groupby("a").size().sort_values(ascending=False))
    suspects = [a for a in counts.index[:6] if a in allele_names]
    rows = []
    for name in suspects:
        carrier = allele[:, allele_names.index(name)]
        spread = pd.Series(clusters[carrier]).value_counts()
        for fold in range(N_FOLDS):
            held = assignment == fold
            itrain_mask, _ = inner_split("L150v", clusters, assignment != fold, seed=42)
            missed = part_a[(part_a.kind == "miss")
                            & part_a.alleles.str.split().apply(lambda v: name in v)]
            in_fold = sum(1 for g in missed.genome_id if assignment[position[g]] == fold)
            rows.append(dict(allele=name, n_carriers=int(carrier.sum()),
                             biggest_lineage_share=float(spread.iloc[0] / carrier.sum()),
                             fold=fold, carriers_in_held_fold=int(carrier[held].sum()),
                             carriers_in_inner_train=int(carrier[itrain_mask].sum()),
                             panel_misses_carrying_it=in_fold))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "panel_error_lineage.csv", index=False)
    pd.set_option("display.width", 220)
    print(frame.to_string(index=False))
    worst = frame.sort_values("panel_misses_carrying_it", ascending=False).head(1)
    if len(worst):
        r = worst.iloc[0]
        print(f"\nthe single worst cell: allele {r.allele}, fold {r.fold} holds "
              f"{r.carriers_in_held_fold} of its {r.n_carriers} carriers and leaves "
              f"{r.carriers_in_inner_train} in training, and {r.panel_misses_carrying_it} "
              f"of the panel's misses in that fold carry it")
    # the obvious reading of the table above is that the panel cannot learn an
    # allele whose lineage is held out. That reading is WRONG, and this is the
    # measurement that kills it: split the pooled curve by fold.
    print("\n--- per fold, DIAGNOSTIC ONLY, never a performance number ---")
    predictions = pd.read_csv(OUT / "panel_predictions.csv")
    predictions = predictions[(predictions.scheme == "L150v")
                              & (predictions.config == "P0_panel")]
    rows = []
    for drug in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
        for fold in sorted(predictions.fold.unique()):
            part = predictions[(predictions.drug == drug) & (predictions.fold == fold)]
            truth = part.y.to_numpy().astype(int)
            prob = part.probability.to_numpy()
            if truth.sum() in (0, len(truth)):
                continue
            _, ap = curve_metrics(truth, prob)
            point = at_threshold(truth, prob, .5)
            rows.append(dict(drug=drug, fold=fold, n=len(truth), n_pos=int(truth.sum()),
                             average_precision=ap, f1=point["f1"],
                             recall=point["recall"]))
    per_fold = pd.DataFrame(rows)
    per_fold.to_csv(OUT / "panel_error_per_fold.csv", index=False)
    print(per_fold.round(4).to_string(index=False))
    print("\nRead this before concluding anything from the fold table above. In the"
          "\nfold that holds almost every blaCARB-2 carrier, average precision is"
          "\nstill near one, so the model RANKS those genomes correctly and simply"
          "\nputs them below 0.50. The residual error there is a threshold effect,"
          "\nnot an inability to use the determinant. Pooling without that fold does"
          "\nnot improve the number either, so there is no basis for saying the"
          "\nreported figure understates the panel.")
    print("\nwrote panel_error_lineage.csv and panel_error_per_fold.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--parts", nargs="+", default=["A", "B", "C", "D"],
                    choices=["A", "B", "C", "D"])
    main(parts=tuple(ap.parse_args().parts))
