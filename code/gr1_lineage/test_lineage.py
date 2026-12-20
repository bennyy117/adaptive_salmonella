"""Checks for stage 2. The metric comparison needs torch, so run under .venv-gr1.

  KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_lineage/test_lineage.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "code/gr1_geneset"))
import metrics as m                                                  # noqa: E402
from folds import (lineage_folds, matched_random_folds, inner_split,  # noqa: E402
                   inner_split_random, greedy_pack, one_hot, scheme_spec, N_FOLDS)

OUT = ROOT / "results/gr1_gcn/lineage_20261116"
PASSED = []


def check(name, condition, detail=""):
    if not condition:
        raise AssertionError(f"{name}: {detail}")
    PASSED.append(name)
    print(f"  ok  {name}")


def test_metrics_match_stage_one():
    """metrics.py must be digit identical to the stage 1 implementations."""
    try:
        from geneset_model import curve_metrics as ref_curve, at_threshold as ref_at
    except ImportError:
        print("  skip  metrics parity (torch not importable here)")
        return
    rng = np.random.default_rng(7)
    for _ in range(50):
        n = int(rng.integers(20, 400))
        y = (rng.random(n) < rng.uniform(0.05, 0.5)).astype(int)
        if y.sum() == 0 or y.sum() == n:
            continue
        p = rng.random(n)
        p[rng.random(n) < 0.1] = 0.5          # force ties, which ranking must handle
        a1, a2 = m.curve_metrics(y, p), ref_curve(y, p)
        check_pair = (abs(a1[0] - a2[0]) == 0 and abs(a1[1] - a2[1]) == 0)
        if not check_pair:
            raise AssertionError(f"curve_metrics differs: {a1} vs {a2}")
        t1, t2 = m.at_threshold(y, p, .5), ref_at(y, p, .5)
        if t1 != t2:
            raise AssertionError(f"at_threshold differs: {t1} vs {t2}")
    check("metrics identical to stage 1", True)


def test_greedy_pack_is_deterministic():
    sizes = {"a": 10, "b": 10, "c": 5, "d": 1}
    first = greedy_pack(sizes, 2)
    check("greedy pack deterministic", first == greedy_pack(dict(reversed(list(sizes.items()))), 2),
          "ordering of the input changed the result")


def test_folds_are_a_partition():
    table = pd.read_csv(OUT / "folds.csv")
    n = len(table)
    for scheme in ("L150", "R150", "L300", "R300"):
        folds = table[f"fold_{scheme}"].to_numpy()
        check(f"{scheme} covers every genome once",
              len(folds) == n and set(folds) == set(range(N_FOLDS)))
    for level in ("L150", "L300"):
        clusters = table[f"cluster_{level}"].to_numpy()
        folds = table[f"fold_{level}"].to_numpy()
        per_cluster = pd.DataFrame({"c": clusters, "f": folds}).groupby("c").f.nunique()
        check(f"{level} never splits a cluster across folds", int(per_cluster.max()) == 1)
        sizes_l = [int((folds == f).sum()) for f in range(N_FOLDS)]
        sizes_r = [int((table[f'fold_R{level[1:]}'].to_numpy() == f).sum())
                   for f in range(N_FOLDS)]
        check(f"R{level[1:]} fold sizes match {level}", sizes_l == sizes_r,
              f"{sizes_l} vs {sizes_r}")


def test_scheme_spec():
    a = scheme_spec("L150")
    check("L150 uses lineage folds and grouped inner",
          (a["fold_column"], a["cluster_column"], a["inner"]) ==
          ("fold_L150", "cluster_L150", "grouped"), str(a))
    b = scheme_spec("R150")
    check("R150 uses random folds and random inner",
          (b["fold_column"], b["inner"]) == ("fold_R150", "random"), str(b))
    c = scheme_spec("L150v")
    check("L150v keeps the lineage folds but takes a random inner split",
          (c["fold_column"], c["cluster_column"], c["inner"]) ==
          ("fold_L150", "cluster_L150", "random"), str(c))


def test_L150v_outer_fold_is_still_lineage_disjoint():
    """The amendment must not weaken the held-out fold, only the inner split."""
    table = pd.read_csv(OUT / "folds.csv")
    clusters = table["cluster_L150"].to_numpy()
    folds = table["fold_L150"].to_numpy()
    for f in range(N_FOLDS):
        held = folds == f
        itrain, ival = inner_split("L150v", clusters, ~held)
        seen = set(clusters[itrain]) | set(clusters[ival])
        leaked = seen & set(clusters[held])
        if leaked:
            raise AssertionError(f"fold {f}: clusters {sorted(leaked)[:3]} seen in training")
    check("L150v held-out clusters absent from all training data", True)


def test_inner_split_is_disjoint():
    table = pd.read_csv(OUT / "folds.csv")
    for level in ("L150", "L300"):
        clusters = table[f"cluster_{level}"].to_numpy()
        for scheme in (level, f"R{level[1:]}"):
            folds = table[f"fold_{scheme}"].to_numpy()
            for f in range(N_FOLDS):
                held = folds == f
                itrain, ival = inner_split(scheme, clusters, ~held)
                check_name = f"{scheme} fold {f} inner split disjoint"
                if (itrain & ival).any() or (itrain & held).any() or (ival & held).any():
                    raise AssertionError(check_name)
                if int(itrain.sum() + ival.sum() + held.sum()) != len(folds):
                    raise AssertionError(f"{check_name}: parts do not cover the cohort")
                if scheme.startswith("L"):
                    shared = set(clusters[itrain]) & set(clusters[ival])
                    if shared:
                        raise AssertionError(
                            f"{check_name}: clusters {sorted(shared)[:3]} on both sides")
    check("inner splits disjoint, and cluster disjoint under L", True)


def test_lineage_only_sees_nothing_under_L():
    table = pd.read_csv(OUT / "folds.csv")
    clusters = table["cluster_L150"].to_numpy()
    folds = table["fold_L150"].to_numpy()
    for f in range(N_FOLDS):
        held = np.flatnonzero(folds == f)
        train = np.flatnonzero(folds != f)
        features = one_hot(clusters, train)
        if features[held].sum() != 0:
            raise AssertionError(f"fold {f}: a held-out genome has a seen cluster")
    check("LINEAGE_ONLY has zero information under scheme L", True)
    folds_r = table["fold_R150"].to_numpy()
    seen_any = 0
    for f in range(N_FOLDS):
        held = np.flatnonzero(folds_r == f)
        train = np.flatnonzero(folds_r != f)
        seen_any += int(one_hot(clusters, train)[held].sum())
    check("LINEAGE_ONLY does see clusters under scheme R", seen_any > 0, str(seen_any))


def test_holm():
    adjusted = m.holm([0.01, 0.04, 0.03, 0.005, 0.5])
    expected = [0.04, 0.09, 0.09, 0.025, 0.5]
    check("holm adjustment", np.allclose(adjusted, expected, atol=1e-12),
          f"{adjusted} vs {expected}")
    check("holm is monotone in rank",
          np.all(np.diff(np.sort(m.holm(np.sort(np.random.default_rng(1).random(8))))) >= -1e-12))


def test_pooled_predictions_are_complete():
    hits = list(OUT.glob("predictions_*.csv")) + list(OUT.glob("linear_predictions_*.csv"))
    if not hits:
        print("  skip  prediction completeness (no prediction file yet)")
        return
    n_cohort = len(pd.read_csv(OUT / "folds.csv"))
    for path in hits:
        frame = pd.read_csv(path)
        counts = frame.groupby(["scheme", "drug", "config", "readout"]).genome_id.nunique()
        if not (counts == n_cohort).all():
            bad = counts[counts != n_cohort]
            raise AssertionError(f"{path.name}: incomplete cells\n{bad}")
    check("every genome predicted exactly once per model and scheme", True)


def test_selection_split_never_touches_the_held_fold():
    """Amendment A4: the split that chooses k lives inside the inner training set."""
    table = pd.read_csv(OUT / "folds.csv")
    for scheme in ("L150v", "R150"):
        spec = scheme_spec(scheme)
        clusters = table[spec["cluster_column"]].to_numpy()
        assignment = table[spec["fold_column"]].to_numpy()
        for fold in range(N_FOLDS):
            held = set(np.flatnonzero(assignment == fold).tolist())
            itrain, ival = inner_split(scheme, clusters, assignment != fold, seed=42)
            sel_train, sel_val = inner_split_random(itrain, seed=7, share=0.15)
            st = set(np.flatnonzero(sel_train).tolist())
            sv = set(np.flatnonzero(sel_val).tolist())
            iv = set(np.flatnonzero(ival).tolist())
            if st & sv:
                raise AssertionError(f"{scheme} fold {fold}: selection halves overlap")
            if (st | sv) & held:
                raise AssertionError(f"{scheme} fold {fold}: selection touches held fold")
            if (st | sv) & iv:
                raise AssertionError(f"{scheme} fold {fold}: selection eats inner val")
            if st | sv != set(np.flatnonzero(itrain).tolist()):
                raise AssertionError(f"{scheme} fold {fold}: halves miss inner train")
            if not 0.10 <= len(sv) / (len(st) + len(sv)) <= 0.20:
                raise AssertionError(f"{scheme} fold {fold}: share {len(sv)}")
    check("the k selection split stays inside the inner training genomes", True)


def test_containment_statistics():
    """Amendment A5: the containment measure on a case worked out by hand."""
    import annotate as a
    col = np.array([1, 1, 1, 0, 0, 0], dtype=bool)
    allele = np.array([1, 1, 1, 1, 1, 0], dtype=bool)
    st = a.pair_stats(col, allele)
    check("containment is one sided and correct",
          st["shared"] == 3 and st["p_allele_given_column"] == 1.0
          and abs(st["p_column_given_allele"] - 0.6) < 1e-12
          and abs(st["jaccard"] - 0.6) < 1e-12,
          str(st))
    check("the drug class table does not fall through on the alleles it names",
          a.drug_class("blaCMY-2") == "beta_lactam"
          and a.drug_class("floR") == "phenicol"
          and a.drug_class("tet(G)") == "tetracycline"
          and a.drug_class("something_new") == "other")


def test_nested_k_chose_without_the_held_fold():
    """The recorded choices must only ever use k values from the frozen grid."""
    path = OUT / "nested_k_choices.csv"
    if not path.exists():
        print("  skip  nested k choices (not run yet)")
        return
    frame = pd.read_csv(path)
    allowed = {"5", "10", "20", "50", "100", "500", "all"}
    bad = set(frame.chosen_k.astype(str)) - allowed
    check("every chosen k comes from the frozen A4 grid", not bad, str(bad))
    check("a choice exists for every scheme, fold and drug",
          len(frame) == len(frame.drop_duplicates(["scheme", "fold", "drug"]))
          and len(frame) == 2 * N_FOLDS * 5, str(len(frame)))
    cols = frame.n_columns.to_numpy()
    check("the column count matches the chosen k where k is a number",
          all(int(k) == c for k, c in zip(frame.chosen_k, cols) if k != "all"))


def test_colmerge_copies_match_the_stage_one_originals():
    """colmerge.py holds numpy copies of two geneset_data functions.

    The copies exist because geneset_data imports torch while merge_columns
    needs scikit-learn, and no environment here has both. This check is the
    reason the copies are allowed to exist.
    """
    import colmerge
    try:
        import geneset_data as gd
    except Exception as exc:                        # torch missing
        print(f"  skip  colmerge copy check ({exc})")
        return
    rng = np.random.default_rng(4)
    x = (rng.random((60, 40)) < 0.3).astype(np.float64)
    train = np.arange(40)
    check("band_columns equals build_vocabulary",
          np.array_equal(colmerge.band_columns(x, train), gd.build_vocabulary(x, train)))
    vocab = gd.build_vocabulary(x, train)
    a = colmerge.ppmi_embedding(x[np.ix_(train, vocab)], dim=8)
    b = gd.ppmi_embedding(x[np.ix_(train, vocab)], dim=8)
    check("ppmi_embedding is digit identical to the stage 1 version",
          np.array_equal(a, b), f"max abs diff {np.abs(a - b).max()}")
    check("the two constants did not drift",
          (colmerge.LOW, colmerge.HIGH, colmerge.EMBED_DIM)
          == (gd.LOW, gd.HIGH, gd.EMBED_DIM))


def test_merge_union_is_an_or_over_the_group():
    """Hand worked: the merged feature is 1 exactly when a member column is."""
    import colmerge
    x = np.array([[1, 0, 0],
                  [0, 1, 0],
                  [0, 0, 1],
                  [0, 0, 0]], dtype=np.float64)
    columns = np.array([0, 1, 2])
    labels = np.array([0, 0, 1])            # columns 0 and 1 merge, column 2 alone
    got = colmerge.merge_union(x, columns, labels, 2)
    want = np.array([[1, 0], [1, 0], [0, 1], [0, 0]], dtype=np.float64)
    check("merge_union is an or over the group members", np.array_equal(got, want),
          str(got))
    check("three mutually exclusive columns become one feature covering all carriers",
          colmerge.merge_union(x, columns, np.zeros(3, dtype=int), 1).sum() == 3)
    empty = colmerge.merge_union(x, columns, np.array([0, 0, 0]), 3)
    check("an empty group comes back as an all zero feature, not a missing one",
          empty.shape == (4, 3) and empty[:, 1].sum() == 0 and empty[:, 2].sum() == 0)
    skipped = colmerge.merge_union(x, columns, np.array([-1, 0, -1]), 1)
    check("a column with label -1 joins no group",
          np.array_equal(skipped[:, 0], x[:, 1]), str(skipped))


def test_oracle_groups_follows_containment_only():
    """Hand worked: a column joins an allele only when it sits inside its carriers."""
    import colmerge
    #                 c0 c1 c2      c0 is inside allele A, c2 inside allele B,
    x = np.array([[1, 1, 0],    #   c1 straddles both so it joins neither
                  [1, 1, 0],
                  [1, 0, 0],
                  [0, 1, 1],
                  [0, 1, 1],
                  [0, 0, 1]], dtype=np.float64)
    allele = np.array([[1, 0], [1, 0], [1, 0], [0, 1], [0, 1], [0, 1]], dtype=bool)
    labels, n, kept = colmerge.oracle_groups(x, np.arange(6), np.array([0, 1, 2]),
                                             allele, min_carriers=3)
    check("a column fully inside one allele joins that allele", labels[0] == 0)
    check("a column spread over two alleles joins neither", labels[1] == -1)
    check("the second column inside the second allele joins it", labels[2] == 1)
    check("only alleles above the carrier floor become groups",
          n == 2 and list(kept) == [0, 1], f"{n} {kept}")
    few, n_few, _ = colmerge.oracle_groups(x, np.arange(6), np.array([0, 1, 2]),
                                           allele, min_carriers=4)
    check("raising the carrier floor above every allele leaves no group",
          n_few == 0 and set(few) == {-1}, f"{n_few} {few}")


def test_random_control_keeps_the_group_sizes():
    """The negative control must differ only in which column sits where."""
    import colmerge
    labels = np.array([0, 0, 0, 1, 1, 2, 2, 2, 2, 3])
    shuffled, n = colmerge.random_control_labels(labels, 4)
    check("the random control preserves every group size",
          np.array_equal(np.bincount(labels, minlength=4),
                         np.bincount(shuffled, minlength=4)))
    check("the random control does actually move columns",
          not np.array_equal(labels, shuffled))
    again, _ = colmerge.random_control_labels(labels, 4)
    check("the random control is reproducible", np.array_equal(shuffled, again))


def test_merge_choices_came_from_the_frozen_grid():
    """A6: every chosen k is on the frozen grid or is the no-merge option."""
    path = OUT / "merge_choices.csv"
    if not path.exists():
        print("  skip  merge choices (not run yet)")
        return
    frame = pd.read_csv(path)
    allowed = {"100", "250", "500", "1000", "2000", "none"}
    bad = set(frame.chosen_k.astype(str)) - allowed
    check("every chosen k comes from the frozen A6 grid", not bad, str(bad))
    check("one choice per scheme, fold, drug and config",
          len(frame) == len(frame.drop_duplicates(["scheme", "fold", "drug", "config"])))
    curve = pd.read_csv(OUT / "merge_select_curve.csv")
    joined = frame.merge(curve, on=["scheme", "fold", "drug", "config"],
                         suffixes=("", "_c"))
    best = joined.groupby(["scheme", "fold", "drug", "config"]).select_val_ap.max()
    stated = frame.set_index(["scheme", "fold", "drug", "config"]).ap_at_choice
    check("the chosen k is the argmax of the selection curve, not a later edit",
          np.allclose(best.sort_index().to_numpy(), stated.sort_index().to_numpy()),
          "a recorded choice does not match the best selection score")


def test_merge_features_never_shrink_the_raw_set():
    """A6 F2, F3 and F4 add features to F0, so they can never have fewer."""
    path = OUT / "merge_runs.csv"
    if not path.exists():
        print("  skip  merge runs (not run yet)")
        return
    frame = pd.read_csv(path)
    key = ["scheme", "fold", "drug"]
    base = frame[frame.config == "F0_raw"].set_index(key).n_features
    for config in ["F2_raw_plus_merged", "F3_raw_plus_oracle", "F4_raw_plus_random"]:
        other = frame[frame.config == config].set_index(key).n_features
        check(f"{config} adds features to F0 and never removes any",
              bool((other.sort_index() >= base.sort_index()).all()))
    merged = frame[frame.config == "F2_raw_plus_merged"].set_index(key)
    added = (merged.n_features - base.sort_index())
    expected = merged.chosen_k.replace("none", 0).astype(int)
    check("the number of added features equals the chosen k",
          bool((added.sort_index() == expected.sort_index()).all()), str(added.head()))



def test_panel_rule_has_no_fitted_parameter():
    """A7 P3: the class rule must stay a presence rule, frozen before the run."""
    import colmerge as rp
    frame = pd.read_csv(ROOT / "results/seqgraph_data/determ_allele.csv", index_col=0)
    allele, names = frame.to_numpy().astype(bool), list(frame.columns)
    check("the frozen phenicol list is the one A7 declared",
          rp.PHENICOL == ["floR", "catA1", "catA2", "catB3", "cmlA1"], str(rp.PHENICOL))
    flags, members = rp.class_rule(allele, names, "CHL")
    check("the CHL rule uses only phenicol alleles",
          set(members) <= set(rp.PHENICOL) and "floR" in members, str(members))
    flags_b, members_b = rp.class_rule(allele, names, "AXO")
    check("the beta lactam rule uses every bla allele and nothing else",
          all(n.startswith("bla") for n in members_b) and len(members_b) > 1,
          str(members_b))
    check("the rule emits only 0 and 1, so nothing was fitted",
          set(np.unique(flags)) <= {0.0, 1.0} and set(np.unique(flags_b)) <= {0.0, 1.0})
    check("the four beta lactam drugs share one rule",
          np.array_equal(rp.class_rule(allele, names, "AMP")[0], flags_b)
          and np.array_equal(rp.class_rule(allele, names, "FOX")[0], flags_b))


def test_panel_feature_counts_add_up():
    """A7 P2 must be exactly the panel block beside the raw block."""
    path = OUT / "panel_runs.csv"
    if not path.exists():
        print("  skip  panel runs (not run yet)")
        return
    frame = pd.read_csv(path)
    key = ["scheme", "fold", "drug"]
    wide = frame.pivot_table(index=key, columns="config", values="n_features")
    check("P2 holds exactly the panel columns plus the raw columns",
          bool(np.all(wide.P2_both == wide.P0_panel + wide.P1_raw)), str(wide.head()))
    check("the rule is a single feature", bool(np.all(wide.P3_rule == 1)))
    check("every scheme, fold and drug ran all four models",
          len(frame) == 2 * N_FOLDS * 5 * 4, str(len(frame)))


def test_panel_rows_are_paired():
    """Every paired test in A7 needs the same held genomes in the same order."""
    path = OUT / "panel_predictions.csv"
    if not path.exists():
        print("  skip  panel predictions (not run yet)")
        return
    frame = pd.read_csv(path)
    bad = []
    for (scheme, fold, drug), part in frame.groupby(["scheme", "fold", "drug"]):
        sets = {c: tuple(sorted(g.genome_id)) for c, g in part.groupby("config")}
        if len(set(sets.values())) != 1:
            bad.append((scheme, fold, drug))
    check("all four A7 models predicted the same held genomes", not bad, str(bad[:3]))
    truth = frame.groupby(["drug", "genome_id"]).y.nunique()
    check("one genome never carries two different labels for one drug",
          bool((truth == 1).all()))



def test_fair_choices_came_from_the_frozen_grids():
    """A9: every C and every k must be on the grid A9 froze before the run."""
    path = OUT / "fair_choices.csv"
    if not path.exists():
        print("  skip  fair choices (not run yet)")
        return
    frame = pd.read_csv(path)
    tuned = frame[frame.config.isin(["S2_both_tuned", "S3_panel_tuned"])]
    bad_c = set(tuned.choice.astype(str)) - {"0.01", "0.1", "1.0", "10.0"}
    check("every chosen C comes from the frozen A9 grid", not bad_c, str(bad_c))
    topk = frame[frame.config == "S4_panel_plus_topk"]
    bad_k = set(topk.choice.astype(str)) - {"10", "50", "200"}
    check("every chosen k comes from the frozen A9 grid", not bad_k, str(bad_k))
    stack = frame[frame.config == "S1_stack"]
    check("the stacked model recorded its two meta weights every time",
          len(stack) == 2 * N_FOLDS * 5
          and bool(stack.choice.astype(str).str.contains("meta").all()),
          str(len(stack)))
    curve = pd.read_csv(OUT / "fair_select_curve.csv")
    joined = tuned.merge(curve, on=["scheme", "fold", "drug", "config"])
    best = joined.groupby(["scheme", "fold", "drug", "config"]).select_val_ap.max()
    stated = tuned.set_index(["scheme", "fold", "drug", "config"]).ap_at_choice
    check("the chosen C is the argmax of its selection curve",
          np.allclose(best.sort_index().to_numpy(), stated.sort_index().to_numpy()))


def test_fair_compares_against_its_own_control():
    """A9 rule 35: S2 must be tested against S3, never against S0."""
    path = OUT / "fair_tests.csv"
    if not path.exists():
        print("  skip  fair tests (not run yet)")
        return
    frame = pd.read_csv(path)
    pairs = set(zip(frame.model, frame.against))
    check("the tuned pair is compared against the tuned panel, not the default one",
          ("S2_both_tuned", "S3_panel_tuned") in pairs
          and ("S2_both_tuned", "S0_panel") not in pairs, str(pairs))
    check("exactly the three pre-declared comparisons were run",
          pairs == {("S1_stack", "S0_panel"),
                    ("S2_both_tuned", "S3_panel_tuned"),
                    ("S4_panel_plus_topk", "S0_panel")}, str(pairs))
    check("one row per comparison, scheme and drug",
          len(frame) == 2 * 3 * 5, str(len(frame)))


def test_fair_feature_counts_match_the_recorded_choice():
    """A9: the panel-only models must really be panel-only, and S4 must add k."""
    path = OUT / "fair_runs.csv"
    if not path.exists():
        print("  skip  fair runs (not run yet)")
        return
    frame = pd.read_csv(path)
    key = ["scheme", "fold", "drug"]
    wide = frame.pivot_table(index=key, columns="config", values="n_features")
    check("S0 and S3 see exactly the same columns, so only C differs",
          bool(np.all(wide.S0_panel == wide.S3_panel_tuned)))
    check("S2 holds the panel columns plus every raw column",
          bool(np.all(wide.S2_both_tuned > wide.S0_panel)))
    added = frame[frame.config == "S4_panel_plus_topk"].set_index(key)
    k = added.setting.str.replace("k=", "", regex=False).astype(int)
    check("S4 adds exactly k raw columns to the panel",
          bool(np.all(added.n_features.sort_index()
                      == (wide.S0_panel.sort_index() + k.sort_index()))))
    check("the stacked model reports the whole feature pool it drew on",
          bool(np.all(wide.S1_stack == wide.S2_both_tuned)))



def test_panel_is_the_narms_determinant_column_and_not_the_phenotype():
    """Where the A7 panel comes from, and that it is not the label restated.

    This is the check A7's whole conclusion rests on. The panel must be exactly
    a multi-hot parse of the `Resistance Determinants` column of the NARMS
    sample table that ships with the dataset, so it is prior genotype
    annotation; and it must disagree with the AST phenotype in both directions,
    so it is not the label wearing another name.
    """
    import re
    samples = ROOT / "data/gr1_gcn/source_samples.csv"
    panel_path = ROOT / "results/seqgraph_data/determ_allele.csv"
    if not samples.exists() or not panel_path.exists():
        print("  skip  panel provenance (inputs missing)")
        return
    archive = np.load(ROOT / "data/gr1_gcn/accessory_original.npz", allow_pickle=False)
    genomes = [str(g) for g in archive["genomes"]]
    mapping = {}
    for i, line in enumerate((ROOT / "data/gr1_gcn/SAMN2GCA.txt").read_text().split("\n")):
        if i == 0 or not line.strip():
            continue
        left, right = line.rstrip("\n").split("\t")
        mapping[left] = right
    frame = pd.read_csv(samples)
    frame["GCA"] = frame["NCBI Accession Number"].map(mapping)
    frame = frame.dropna(subset=["GCA"]).set_index("GCA").reindex(genomes)

    def tokens(text):
        if text in ("No determinants detected", "nan", ""):
            return []
        return [t for t in re.split(r"[\s,;]+", text.strip()) if t]

    column = frame["Resistance Determinants"].astype(str)
    names = sorted({t for text in column for t in tokens(text)})
    rebuilt = np.zeros((len(genomes), len(names)), dtype=np.uint8)
    index = {n: i for i, n in enumerate(names)}
    for row, text in enumerate(column):
        for t in tokens(text):
            rebuilt[row, index[t]] = 1
    panel = pd.read_csv(panel_path, index_col=0)
    check("the A7 panel is parsed from the NARMS determinant column, cell for cell",
          list(panel.index) == genomes and sorted(panel.columns) == names
          and np.array_equal(rebuilt, panel[names].to_numpy().astype(np.uint8)),
          "determ_allele.csv does not match a fresh parse of source_samples.csv")

    graphs = np.load(ROOT / "data/gr1_gcn/graphs.npz", allow_pickle=False)
    y_all, drugs = graphs["y"], [str(d) for d in graphs["drugs"]]
    beta = [c for c in panel.columns if c.startswith("bla")]
    phenicol = [c for c in panel.columns if c in ["floR", "catA1", "catA2", "catB3", "cmlA1"]]
    both_ways = True
    for drug in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
        want = phenicol if drug == "CHL" else beta
        carries = panel[want].to_numpy().astype(bool).any(axis=1)
        y = y_all[:, drugs.index(drug)].astype(bool)
        if drug == "CHL":                       # carriers are a subset here
            both_ways &= int((~carries & y).sum()) > 0
        else:
            both_ways &= int((carries & ~y).sum()) > 0 and int((~carries & y).sum()) > 0
    check("the panel disagrees with the AST phenotype, so it is genotype not label",
          both_ways, "a drug shows zero genotype to phenotype discordance")

    used = []
    for name in ["Resistance Pattern", "Predictive Resistance Pattern"]:
        for path in sorted((ROOT / "code/gr1_lineage").glob("*.py")):
            if path.name == Path(__file__).name:      # this file names them to check them
                continue
            if name in path.read_text():
                used.append((name, path.name))
    check("no stage 2 script reads the phenotype pattern columns", not used, str(used))



def test_benjamini_hochberg():
    """A10 needs false discovery rate control, and I wrote it, so it gets a check."""
    q = m.benjamini_hochberg([0.01, 0.02, 0.03, 0.04, 0.05])
    check("the textbook five p value example gives 0.05 everywhere",
          np.allclose(q, 0.05), str(q))
    check("one tiny p among two scales by the count",
          np.allclose(m.benjamini_hochberg([0.001, 0.5]), [0.002, 0.5]))
    rng = np.random.default_rng(11)
    p = rng.random(500)
    q = m.benjamini_hochberg(p)
    check("every q is at least its own p", bool(np.all(q >= p - 1e-12)))
    check("q is monotone in the order of p",
          bool(np.all(np.diff(q[np.argsort(p)]) >= -1e-12)))
    check("q never exceeds one", bool(np.all(q <= 1.0)))
    check("the order of the input is preserved",
          np.allclose(m.benjamini_hochberg(p[::-1]), q[::-1]))
    check("an empty input is allowed", len(m.benjamini_hochberg([])) == 0)
    check("Holm is never more lenient than Benjamini Hochberg",
          bool(np.all(m.holm(p) >= q - 1e-12)))


def test_panel_error_anatomy():
    """A10: the frozen threshold, the negative control, and the fold table."""
    pharm = OUT / "panel_error_pharmacology.csv"
    if not pharm.exists():
        print("  skip  panel error anatomy (not run yet)")
        return
    frame = pd.read_csv(pharm)
    check("part B kept its frozen threshold of 0.90",
          bool(np.all(frame.threshold == 0.90)), str(set(frame.threshold)))
    check("part B reports a verdict for both cephalosporins",
          set(frame.drug) == {"AXO", "FOX"}, str(set(frame.drug)))
    check("the recorded verdict follows from the recorded share",
          bool(np.all(frame.passes == (frame.share_without_a_cephalosporinase >= 0.90))))
    control = pd.read_csv(OUT / "panel_error_screen_control.csv")
    check("the part C negative control ran the frozen number of repeats",
          bool(np.all(control.groupby("drug").size() == 20)), str(control.groupby("drug").size().to_dict()))
    check("the negative control produced no hit, so a real hit would mean something",
          int(control.hits.sum()) == 0, str(int(control.hits.sum())))
    cases = pd.read_csv(OUT / "panel_error_cases.csv")
    check("every error case is a miss or a false alarm, nothing else",
          set(cases.kind) <= {"miss", "false_alarm"}, str(set(cases.kind)))
    check("a miss sits below 0.5 and a false alarm at or above it",
          bool((cases[cases.kind == "miss"].probability < .5).all())
          and bool((cases[cases.kind == "false_alarm"].probability >= .5).all()))
    per_fold = OUT / "panel_error_per_fold.csv"
    if per_fold.exists():
        fold = pd.read_csv(per_fold)
        check("the per fold table covers every drug and never claims a pooled number",
              set(fold.drug) == {"AMP", "AUG", "AXO", "CHL", "FOX"}
              and len(fold) <= 5 * N_FOLDS, str(len(fold)))
        high = fold[fold.fold == 3]
        check("the fold that holds the blaCARB-2 lineage still ranks AMP nearly perfectly",
              float(high[high.drug == "AMP"].average_precision.iloc[0]) > 0.95,
              "if this drops, the threshold reading in SUMMARY_VI section 7j is wrong")



def test_operating_points_only_move_the_threshold():
    """A11: C0, C1 and C2 share one score column, so only the cut point differs."""
    path = OUT / "operating_pooled.csv"
    if not path.exists():
        print("  skip  operating points (not run yet)")
        return
    pooled = pd.read_csv(path)
    for scheme in pooled.scheme.unique():
        part = pooled[pooled.scheme == scheme].set_index(["config", "drug"])
        for config in ["C1_prevalence", "C2_tuned"]:
            same_auc = np.allclose(part.loc[config].sort_index().auroc.to_numpy(),
                                   part.loc["C0_half"].sort_index().auroc.to_numpy(),
                                   atol=1e-12)
            same_ap = np.allclose(part.loc[config].sort_index().average_precision.to_numpy(),
                                  part.loc["C0_half"].sort_index().average_precision.to_numpy(),
                                  atol=1e-12)
            check(f"{config} on {scheme} moves only the threshold, not the ranking",
                  same_auc and same_ap, "a threshold change altered a curve metric")
    choices = pd.read_csv(OUT / "operating_choices.csv")
    check("every tuned threshold sits on the frozen A11 grid",
          set(np.round(choices.tuned_threshold, 2))
          <= set(np.round(np.arange(0.05, 0.96, 0.05), 2)) | {0.5},
          str(sorted(set(choices.tuned_threshold))))
    check("the recorded prevalence is a training prevalence, not a label rate of the fold",
          bool(((choices.prevalence > 0) & (choices.prevalence < 0.5)).all()),
          str(choices.prevalence.describe().to_dict()))
    predictions = pd.read_csv(OUT / "operating_predictions.csv")
    per_config = predictions.groupby("config").threshold.nunique()
    check("C0, C3 and C4 all cut at exactly 0.50",
          bool(np.all([per_config[c] == 1 for c in ["C0_half", "C3_platt", "C4_isotonic"]])),
          str(per_config.to_dict()))


def test_operating_rule_44_was_diagnosed_not_reinterpreted():
    """A11 rule 44 failed. The diagnosis has to hold, or the code is wrong."""
    path = OUT / "operating_rule44_diagnosis.csv"
    if not path.exists():
        print("  skip  rule 44 diagnosis (not run yet)")
        return
    frame = pd.read_csv(path)
    platt = frame[frame.config == "C3_platt"]
    check("Platt leaves within fold AUROC untouched in every single cell",
          bool(platt.auroc_unchanged.all()),
          "if this fails the Platt implementation really is broken, "
          "and the rule 44 diagnosis in SUMMARY_VI section 7k is wrong")
    # Platt is strictly monotone in exact arithmetic, but the sigmoid saturates in
    # float64, so a few extreme scores can land on the same value. That costs no
    # AUROC, checked above, and it is nothing like what isotonic does.
    kept_platt = platt.distinct_scores_here / platt.distinct_scores_baseline
    check("Platt keeps nearly every distinct score, losing a few only to float saturation",
          bool((kept_platt >= 0.7).all()), f"worst retention {kept_platt.min():.3f}")
    iso = frame[frame.config == "C4_isotonic"]
    kept_iso = iso.distinct_scores_here / iso.distinct_scores_baseline
    check("isotonic collapses distinct scores far harder, which is why it moves AUROC",
          bool((iso.distinct_scores_here <= iso.distinct_scores_baseline).all())
          and float(kept_iso.median()) < 0.5 < float(kept_platt.median()),
          f"isotonic median retention {kept_iso.median():.3f}, "
          f"Platt median retention {kept_platt.median():.3f}")
    verdicts = pd.read_csv(OUT / "operating_verdicts.csv")
    check("the recorded rule 43 verdict follows from the recorded counts",
          bool(np.all(verdicts.passes_rule_43
                      == ((verdicts.drugs_with_more_true_positives >= 3)
                          & (verdicts.drugs_with_lower_f1 == 0)))))
    check("no operating point passed rule 43, which is what section 7k reports",
          not bool(verdicts.passes_rule_43.any()),
          "if one passes now, SUMMARY_VI section 7k must be rewritten")



def test_arch_vs_panel_reuses_the_published_numbers():
    """A12 must not quietly recompute the architecture differently.

    The architecture's average precision in A12 has to equal the number already
    in pooled_metrics_L150v_R150.csv for the same config, readout and drug. If it
    does not, A12 is comparing against something other than what section 3
    reports, and its conclusion is void.
    """
    path = OUT / "arch_vs_panel_pooled.csv"
    if not path.exists():
        print("  skip  architecture against panel (not run yet)")
        return
    mine = pd.read_csv(path)
    published = pd.read_csv(OUT / "pooled_metrics_L150v_R150.csv")
    joined = (mine[mine.side == "architecture"]
              .merge(published, on=["scheme", "drug", "config", "readout"],
                     suffixes=("_a12", "_published")))
    check("A12 matched every architecture cell against the published table",
          len(joined) == len(mine[mine.side == "architecture"]),
          f"{len(joined)} of {len(mine[mine.side == 'architecture'])} rows matched")
    check("the architecture's average precision in A12 equals the published one",
          np.allclose(joined.average_precision_a12, joined.average_precision_published,
                      atol=1e-9),
          "A12 is scoring a different architecture run than section 3 reports")
    panel_side = mine[mine.side == "panel"]
    panel_pooled = pd.read_csv(OUT / "panel_pooled.csv")
    panel_pooled = panel_pooled[panel_pooled.config == "P0_panel"]
    joined = panel_side.merge(panel_pooled, on=["scheme", "drug"],
                              suffixes=("_a12", "_a7"))
    check("the panel's average precision in A12 equals the one A7 reported",
          np.allclose(joined.average_precision_a12, joined.average_precision_a7,
                      atol=1e-9))
    tests_frame = pd.read_csv(OUT / "arch_vs_panel_tests.csv")
    primary = tests_frame[(tests_frame.scheme == "L150v")
                          & (tests_frame.readout == "best")]
    check("the pre-declared comparison covers all five drugs",
          len(primary) == 5 and set(primary.drug) == {"AMP", "AUG", "AXO", "CHL", "FOX"})
    arch = mine[(mine.scheme == "L150v") & (mine.readout == "best")
                & (mine.side == "architecture")].set_index("drug")
    pan = mine[(mine.scheme == "L150v") & (mine.readout == "best")
               & (mine.side == "panel")].set_index("drug")
    stated = primary.set_index("drug").delta_ap
    # The two sides are not expected to agree to the last digit: the pooled table
    # uses curve_metrics while delta_ap uses average_precision, and audit A13
    # measured that those two disagree by up to 0.005 on a model with a near
    # continuous score. See results/gr1_gcn/AUDIT_AP_20261117.md. What must hold
    # is the sign and the magnitude.
    difference = (arch.average_precision - pan.average_precision).sort_index()
    check("the recorded delta is the architecture minus the panel, not the reverse",
          bool(np.all(np.sign(difference) == np.sign(stated.sort_index()))),
          "the sign convention in arch_vs_panel_tests.csv is wrong")
    check("the two average precision implementations stay within the audited 0.005",
          float(np.abs(difference - stated.sort_index()).max()) < 0.005,
          f"worst {float(np.abs(difference - stated.sort_index()).max()):.5f}, "
          "which would mean audit A13 needs redoing")
    check("the architecture did not beat the panel, which is what section 7l reports",
          float(stated.mean()) < 0,
          "if the architecture now wins, SUMMARY_VI section 7l must be rewritten")



def test_tie_aware_average_precision():
    """Audit A13 added this function, so it gets its own checks."""
    y = np.array([1, 0, 1, 0])
    check("with no ties it agrees with the ordinary definition",
          abs(m.average_precision_tie_aware(y, np.array([0.9, 0.8, 0.7, 0.6]))
              - m.average_precision(y, np.array([0.9, 0.8, 0.7, 0.6]))) < 1e-12)
    flat = np.full(4, 0.5)
    check("one single tied block gives the base rate",
          abs(m.average_precision_tie_aware(y, flat) - 0.5) < 1e-12,
          str(m.average_precision_tie_aware(y, flat)))
    rng = np.random.default_rng(7)
    worst = 0.0
    for _ in range(200):
        n = int(rng.integers(12, 200))
        labels = (rng.random(n) < rng.uniform(0.08, 0.5)).astype(int)
        if labels.sum() in (0, n):
            continue
        levels = int(rng.integers(2, 10))
        score = rng.integers(0, levels, n) / levels
        first = m.average_precision_tie_aware(labels, score)
        for _ in range(5):
            order = rng.permutation(n)
            worst = max(worst, abs(
                m.average_precision_tie_aware(labels[order], score[order]) - first))
    check("it does not move when the rows are reordered, which is the whole point",
          worst < 1e-12, f"worst movement {worst:.3e}")
    check("an empty positive class gives nan",
          np.isnan(m.average_precision_tie_aware(np.zeros(4, dtype=int),
                                                 np.array([.1, .2, .3, .4]))))
    check("the two inherited functions DO move when the rows are reordered",
          _order_sensitivity_exists(m), "if this stops being true, audit A13 is stale")


def _order_sensitivity_exists(mod):
    rng = np.random.default_rng(5)
    labels = np.r_[np.ones(20, dtype=int), np.zeros(80, dtype=int)]
    score = np.where(labels == 1, 0.6, 0.6)
    score[:10] = 0.9
    score[60:] = 0.2
    seen = set()
    for _ in range(40):
        order = rng.permutation(len(labels))
        seen.add(round(mod.curve_metrics(labels[order], score[order])[1], 10))
    return len(seen) > 1


def test_ap_audit_table():
    """The audit's own conclusions have to be what the table says."""
    path = OUT / "audit_ap.csv"
    if not path.exists():
        print("  skip  average precision audit (not run yet)")
        return
    audit = pd.read_csv(path)
    check("the tie aware function matched scikit-learn on every audited cell",
          bool(audit.tie_aware_matches_sklearn.all()),
          f"{int((~audit.tie_aware_matches_sklearn).sum())} cells disagreed")
    clean = audit[audit.tie_fraction < 0.5]
    check("every near continuous cell stays within 0.006 of row order",
          float(clean.order_spread.max()) < 0.006,
          f"worst {clean.order_spread.max():.6f}, which would change AUDIT_AP_20261117.md")
    dirty = audit[audit.tie_fraction >= 0.9]
    check("the damage really is confined to the tie heavy cells",
          float(dirty.order_spread.max()) > 10 * float(clean.order_spread.max()),
          "the audit's central claim no longer holds")
    check("the audit covered every stage 2 prediction table that exists",
          audit.file.nunique() >= 9, str(audit.file.nunique()))



def test_summary_numbers_match_the_files():
    """Every headline figure quoted in SUMMARY_VI must still be in the data.

    The numbers below are transcribed from SUMMARY_VI.md sections 7f to 7m. If a
    rerun moves a result, this check fails and the prose has to be updated, which
    is the whole point of writing them down twice.
    """
    def near(got, want, tol=5e-5):
        return abs(float(got) - float(want)) <= tol

    claims = []
    path = OUT / "merge_tests.csv"
    if path.exists():
        frame = pd.read_csv(path)
        frame = frame[frame.scheme == "L150v"]
        for config, want in [("F3_raw_plus_oracle", 0.0053),
                             ("F2_raw_plus_merged", 0.0000),
                             ("F1_merged_band", -0.0036),
                             ("F4_raw_plus_random", -0.0016)]:
            claims.append((f"7f {config}",
                           frame[frame.config == config].delta_ap.mean(), want))
    path = OUT / "panel_tests.csv"
    if path.exists():
        frame = pd.read_csv(path)
        frame = frame[frame.scheme == "L150v"]
        claims.append(("7g panel over raw",
                       frame[frame.model == "P0_panel"].delta_ap.mean(), 0.0500))
        claims.append(("7g both over panel",
                       frame[frame.model == "P2_both"].delta_ap.mean(), -0.0400))
        pooled = pd.read_csv(OUT / "panel_pooled.csv")
        pooled = pooled[(pooled.scheme == "L150v")
                        & (pooled.config == "P0_panel")].set_index("drug")
        for drug, want in [("AMP", 0.9466), ("AUG", 0.9545), ("AXO", 0.9700),
                           ("CHL", 0.9188), ("FOX", 0.9494)]:
            claims.append((f"7g panel AP {drug}",
                           pooled.loc[drug, "average_precision"], want))
    path = OUT / "fair_tests.csv"
    if path.exists():
        frame = pd.read_csv(path)
        frame = frame[frame.scheme == "L150v"]
        for model, want in [("S1_stack", -0.0155), ("S2_both_tuned", -0.0576),
                            ("S4_panel_plus_topk", -0.0037)]:
            claims.append((f"7i {model}",
                           frame[frame.model == model].delta_ap.mean(), want))
    path = OUT / "operating_verdicts.csv"
    if path.exists():
        frame = pd.read_csv(path)
        frame = frame[frame.scheme == "L150v"].set_index("config")
        claims.append(("7k prevalence true positives",
                       frame.loc["C1_prevalence", "total_tp"], 571))
        claims.append(("7k prevalence false alarms",
                       frame.loc["C1_prevalence", "total_fp"], 147))
        claims.append(("7k baseline true positives",
                       frame.loc["C1_prevalence", "total_tp_baseline"], 529))
    path = OUT / "arch_vs_panel_tests.csv"
    if path.exists():
        frame = pd.read_csv(path)
        frame = frame[(frame.scheme == "L150v") & (frame.readout == "best")]
        claims.append(("7l architecture minus panel", frame.delta_ap.mean(), -0.0799))
        pooled = pd.read_csv(OUT / "arch_vs_panel_pooled.csv")
        pooled = pooled[(pooled.scheme == "L150v") & (pooled.readout == "best")]
        claims.append(("7l architecture true positives",
                       pooled[pooled.side == "architecture"].tp.sum(), 454))
        claims.append(("7l panel true positives",
                       pooled[pooled.side == "panel"].tp.sum(), 529))
    path = OUT / "audit_ap.csv"
    if path.exists():
        frame = pd.read_csv(path)
        claims.append(("7m near continuous worst spread",
                       frame[frame.tie_fraction < 0.5].order_spread.max(), 0.0052))
        claims.append(("7m tie heavy worst spread",
                       frame[frame.tie_fraction >= 0.9].order_spread.max(), 0.1923))
    path = OUT / "nonlinear_verdicts.csv"
    if path.exists():
        frame = pd.read_csv(path)
        frame = frame[frame.scheme == "L150v"].set_index("config")
        for config, want in [("N1_lr_pairs", -0.0011), ("N2_forest", -0.0003),
                             ("N3_boost", -0.0083)]:
            claims.append((f"7n {config}",
                           frame.loc[config, "mean_delta_ap_tie_aware"], want))
    for suffix, want_c1, want_c2 in [("_L300_R300", 0.0866, -0.0748),
                                     ("_seed7", 0.0478, -0.0387)]:
        path = OUT / f"panel_tests{suffix}.csv"
        if not path.exists():
            continue
        frame = pd.read_csv(path)
        lineage = "L300" if suffix == "_L300_R300" else "L150v"
        part = frame[frame.scheme == lineage]
        claims.append((f"7p C1{suffix}",
                       part[part.model == "P0_panel"].delta_ap.mean(), want_c1))
        claims.append((f"7p C2{suffix}",
                       part[part.model == "P2_both"].delta_ap.mean(), want_c2))
    path = OUT / "panelarch_verdicts.csv"
    if path.exists():
        frame = pd.read_csv(path).set_index("comparison")
        for comparison, want in [("E1", -0.0176), ("E2", 0.0029),
                                 ("E3", -0.0069), ("E4", 0.0148)]:
            claims.append((f"7o {comparison}",
                           frame.loc[comparison, "mean_delta_ap_tie_aware"], want))
        pooled = pd.read_csv(OUT / "panelarch_pooled.csv")
        best = pooled[pooled.readout.isin(["best", "fit"])]
        for config, want in [("P0_panel", 0.9445), ("A1_shuffle", 0.9417),
                             ("G2_wide", 0.9375), ("G3_wide_attn", 0.9269),
                             ("G1_attn", 0.9239), ("G0_mean", 0.9210)]:
            claims.append((f"7o mean AP {config}",
                           best[best.config == config].average_precision.mean(), want))
        claims.append(("7o G3 final readout",
                       pooled[(pooled.readout == "final")
                              & (pooled.config == "G3_wide_attn")]
                       .average_precision.mean(), 0.9288))
    path = OUT / "audit_ap_a7_sensitivity.csv"
    if path.exists():
        frame = pd.read_csv(path)
        frame = frame[frame.scheme == "L150v"]
        claims.append(("7m C1 tie aware", frame.c1_tie_aware.mean(), 0.0470))
        claims.append(("7m C2 tie aware", frame.c2_tie_aware.mean(), -0.0370))
    if not claims:
        print("  skip  summary figures (no result files yet)")
        return
    wrong = [(name, float(got), float(want)) for name, got, want in claims
             if not near(got, want, 5e-5 if abs(float(want)) < 10 else 0.5)]
    check(f"all {len(claims)} headline figures in SUMMARY_VI still match the files",
          not wrong, "; ".join(f"{n}: file {g:.4f} vs report {w:.4f}" for n, g, w in wrong))



def test_nonlinear_panel_models():
    """A14: frozen defaults, the pair block, and the recorded verdicts."""
    path = OUT / "nonlinear_runs.csv"
    if not path.exists():
        print("  skip  nonlinear panel models (not run yet)")
        return
    runs = pd.read_csv(path)
    key = ["scheme", "fold", "drug"]
    wide = runs.pivot_table(index=key, columns="config", values="n_features")
    check("the three panel-only models see exactly the same columns",
          bool(np.all(wide.N0_lr == wide.N2_forest))
          and bool(np.all(wide.N0_lr == wide.N3_boost)))
    check("the pair model adds a triangular number of products",
          bool(np.all(wide.N1_lr_pairs > wide.N0_lr)),
          "the interaction block is empty, so A14 tested nothing")
    verdicts = pd.read_csv(OUT / "nonlinear_verdicts.csv")
    check("the recorded rule 53 verdict follows from the recorded counts",
          bool(np.all(verdicts.passes_rule_53
                      == ((verdicts.drugs_clear_of_zero >= 3)
                          & (verdicts.drugs_with_fewer_true_positives == 0)
                          & (verdicts.mean_delta_ap_tie_aware > 0)))))
    check("no non-linear model beat the panel, which is what section 7n reports",
          not bool(verdicts.passes_rule_53.any()),
          "if one passes now, SUMMARY_VI section 7n must be rewritten")
    pooled = pd.read_csv(OUT / "nonlinear_pooled.csv")
    check("A14 reported tie aware average precision, as audit A13 requires",
          bool((pooled.average_precision != pooled.ap_curve_metrics_for_comparison).any()),
          "the two columns are identical, so the tie aware function was not used")
    trees = pooled[pooled.config.isin(["N2_forest", "N3_boost"])]
    check("the tree models really do emit many tied scores, which is why A13 applies",
          bool((trees.distinct_scores < 0.15 * trees.n).all()),
          str(trees.distinct_scores.max()))



def test_panelarch_input_and_sentinel():
    """A15: the sentinel has to make every set non-empty, in every fold."""
    path = OUT / "panelarch_runs.csv"
    if not path.exists():
        print("  skip  panel architecture (not run yet)")
        return
    runs = pd.read_csv(path)
    check("no genome ever has an empty set, which the pooling could not handle",
          bool((runs.set_size_min >= 1).all()), str(runs.set_size_min.min()))
    check("the sentinel is one column on top of the fold's alleles",
          bool((runs.n_vocabulary == runs.n_alleles_in_vocabulary + 1).all()))
    check("the sentinel is actually carried by most of the cohort",
          bool((runs.sentinel_carriers > 500).all()), str(runs.sentinel_carriers.min()))
    check("the embedding width is the frozen 64, or the vocabulary when that is smaller",
          bool((runs.embedding_dim == np.minimum(64, runs.n_vocabulary)).all()),
          str(sorted(set(zip(runs.n_vocabulary, runs.embedding_dim)))))
    check("every fold, drug and rung ran once",
          len(runs) == N_FOLDS * 5 * 5, str(len(runs)))


def test_panelarch_used_the_frozen_ladder():
    """The parameter counts must follow the frozen rung definitions exactly.

    If a rung were quietly given a different shape, these identities break. They
    are what lets A15 claim the architecture is stage 1's, unchanged.
    """
    path = OUT / "panelarch_runs.csv"
    if not path.exists():
        print("  skip  panel architecture ladder (not run yet)")
        return
    runs = pd.read_csv(path)
    wide = runs.pivot_table(index=["scheme", "fold", "drug"], columns="config",
                            values="parameters")
    width = runs.pivot_table(index=["scheme", "fold", "drug"],
                             values="n_vocabulary").n_vocabulary
    check("the attention rung adds exactly one score per vocabulary entry",
          bool(np.all(wide.G1_attn - wide.G0_mean == width)))
    check("the wide path adds exactly one weight per vocabulary entry",
          bool(np.all(wide.G3_wide_attn - wide.G1_attn == width)))
    check("the wide only rung is a weight per entry plus one bias",
          bool(np.all(wide.G2_wide == width + 1)))
    check("the shuffle ablation has the same shape as the rung it ablates",
          bool(np.all(wide.A1_shuffle == wide.G3_wide_attn)))


def test_panelarch_verdicts():
    """A15: the recorded verdicts have to follow from the recorded numbers."""
    path = OUT / "panelarch_verdicts.csv"
    if not path.exists():
        print("  skip  panel architecture verdicts (not run yet)")
        return
    frame = pd.read_csv(path)
    check("the four declared comparisons all ran",
          set(frame.comparison) == {"E1", "E2", "E3", "E4"}, str(set(frame.comparison)))
    check("each recorded verdict follows from its own counts",
          bool(np.all(frame.passes_rule_57
                      == ((frame.drugs_clear_of_zero >= 3)
                          & (frame.drugs_with_fewer_true_positives == 0)
                          & (frame.mean_delta_ap_tie_aware > 0)))))
    pooled = pd.read_csv(OUT / "panelarch_pooled.csv")
    check("all five rungs and the linear bar are in the table, as rule 58 requires",
          {"G0_mean", "G1_attn", "G2_wide", "G3_wide_attn", "A1_shuffle", "P0_panel"}
          <= set(pooled.config), str(sorted(set(pooled.config))))
    check("both readouts were kept, so the robustness check is possible",
          {"best", "final"} <= set(pooled.readout))



def test_panel_conclusion_is_robust():
    """A16: C1 and C2 must keep their sign in every condition that was run."""
    source = (HERE / "run_panel.py").read_text()
    check("run_panel still defaults to the inner split seed A7 used",
          "INNER_SEED = 42" in source and "SEED = 42" in source
          and "default=INNER_SEED" in source,
          "the A16 parameter changed the default, so A7 no longer reproduces")
    rows = []
    for suffix in ["", "_L300_R300", "_seed7"]:
        path = OUT / f"panel_tests{suffix}.csv"
        if not path.exists():
            continue
        frame = pd.read_csv(path)
        for scheme in sorted(frame.scheme.unique()):
            part = frame[frame.scheme == scheme]
            rows.append(dict(
                condition=f"{scheme}{suffix}",
                c1=float(part[part.model == "P0_panel"].delta_ap.mean()),
                c2=float(part[part.model == "P2_both"].delta_ap.mean())))
    if not rows:
        print("  skip  panel robustness (not run yet)")
        return
    table = pd.DataFrame(rows)
    check("A16 covered at least the six condition cells", len(table) >= 6, str(len(table)))
    bad = table[table.c1 <= 0]
    check("the panel beats the pangenome in every condition, rule 63",
          not len(bad), bad.to_string(index=False))
    bad = table[table.c2 > 0]
    check("adding the pangenome never helps, in any condition, rule 64",
          not len(bad), bad.to_string(index=False))
    fine = table[table.condition == "L300_L300_R300"].c1
    coarse = table[table.condition == "L150v"].c1
    if len(fine) and len(coarse):
        check("the finer clustering widens the gap rather than closing it",
              float(fine.iloc[0]) > float(coarse.iloc[0]),
              "if this flips, section 7p's explanation must be rewritten")
    check("A16 did not overwrite A7's own files",
          (OUT / "panel_tests.csv").exists()
          and (OUT / "panel_tests_L300_R300.csv").exists()
          and (OUT / "panel_tests_seed7.csv").exists())



if __name__ == "__main__":
    print("stage 2 checks")
    test_metrics_match_stage_one()
    test_greedy_pack_is_deterministic()
    test_scheme_spec()
    test_folds_are_a_partition()
    test_L150v_outer_fold_is_still_lineage_disjoint()
    test_inner_split_is_disjoint()
    test_lineage_only_sees_nothing_under_L()
    test_holm()
    test_pooled_predictions_are_complete()
    test_selection_split_never_touches_the_held_fold()
    test_containment_statistics()
    test_nested_k_chose_without_the_held_fold()
    test_colmerge_copies_match_the_stage_one_originals()
    test_merge_union_is_an_or_over_the_group()
    test_oracle_groups_follows_containment_only()
    test_random_control_keeps_the_group_sizes()
    test_merge_choices_came_from_the_frozen_grid()
    test_merge_features_never_shrink_the_raw_set()
    test_panel_rule_has_no_fitted_parameter()
    test_panel_feature_counts_add_up()
    test_panel_rows_are_paired()
    test_panel_is_the_narms_determinant_column_and_not_the_phenotype()
    test_fair_choices_came_from_the_frozen_grids()
    test_fair_compares_against_its_own_control()
    test_fair_feature_counts_match_the_recorded_choice()
    test_benjamini_hochberg()
    test_panel_error_anatomy()
    test_operating_points_only_move_the_threshold()
    test_operating_rule_44_was_diagnosed_not_reinterpreted()
    test_arch_vs_panel_reuses_the_published_numbers()
    test_tie_aware_average_precision()
    test_ap_audit_table()
    test_nonlinear_panel_models()
    test_panel_conclusion_is_robust()
    test_panelarch_input_and_sentinel()
    test_panelarch_used_the_frozen_ladder()
    test_panelarch_verdicts()
    test_summary_numbers_match_the_files()
    print(f"\n{len(PASSED)} checks passed")
