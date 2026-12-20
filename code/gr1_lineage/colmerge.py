"""Label-free feature constructions for plan amendments A6 and A7.

Roary splits one acquired gene across many columns, because a gene sitting on a
mobile element is annotated with a locus tag of its own in every strain. This
module turns groups of columns back into one feature per group.

Everything here is label free. Nothing reads a resistance label, and every
statistic is computed from the rows the caller passes in, which the caller must
restrict to training genomes.

numpy only, on purpose: `test_lineage.py` runs under .venv-gr1, which has torch
but not scikit-learn, and it has to be able to import this module to check that
`ppmi_embedding` below still matches `code/gr1_geneset/geneset_data.py`, and that
the A7 class rule still holds the allele list A7 froze. The scikit-learn callers
live in merge_columns.py and run_panel.py.
"""
import numpy as np

LOW, HIGH = 0.01, 0.99          # frozen in stage 1 PLAN.md section 2.1
EMBED_DIM = 64                  # frozen in stage 1 PLAN.md section 2.2
CONTAIN = 0.90                  # frozen in A5 rule 1, reused by A6
MIN_CARRIERS = 20               # frozen in A5 rule 1, reused by A6
RANDOM_CONTROL_SEED = 999       # frozen in A6, grouping 3


def band_columns(x, train):
    """Columns whose frequency among `train` rows lies strictly inside the band.

    A verbatim copy of `build_vocabulary` in code/gr1_geneset/geneset_data.py.
    The copy exists because that module imports torch; see the module docstring.
    """
    frequency = x[train].mean(axis=0)
    return np.flatnonzero((frequency > LOW) & (frequency < HIGH)).astype(np.int64)


def ppmi_embedding(x_train, dim=EMBED_DIM):
    """Label-free gene embedding from co-occurrence across training genomes.

    A verbatim copy of the function of the same name in
    code/gr1_geneset/geneset_data.py. `test_lineage.py` asserts they agree.
    """
    counts = (x_train.T @ x_train).astype(np.float64)
    total = counts.sum()
    if total <= 0:
        raise FloatingPointError("empty co-occurrence matrix")
    joint = counts / total
    marginal = joint.sum(axis=1)
    outer = np.outer(marginal, marginal)
    with np.errstate(divide="ignore", invalid="ignore"):
        pmi = np.log(np.where(joint > 0, joint, 1.0) / np.where(outer > 0, outer, 1.0))
    ppmi = np.where((joint > 0) & (outer > 0), np.maximum(pmi, 0.0), 0.0)
    values, vectors = np.linalg.eigh(ppmi)           # ascending
    keep = np.argsort(-values)[:dim]
    embedding = vectors[:, keep] * np.sqrt(np.maximum(values[keep], 0.0))
    norm = np.linalg.norm(embedding, axis=1, keepdims=True)
    embedding = embedding / np.where(norm > 1e-12, norm, 1.0)
    if not np.isfinite(embedding).all():
        raise FloatingPointError("non-finite embedding")
    return embedding.astype(np.float32)


def merge_union(x, columns, labels, n_groups):
    """One feature per group: 1 if the genome carries any member column.

    `columns` are indices into the columns of `x`; `labels[i]` is the group of
    `columns[i]`. Empty groups come back as all-zero features, which the linear
    model drops anyway, so the feature block always has exactly `n_groups`
    columns and the group id is its position.
    """
    out = np.zeros((x.shape[0], n_groups), dtype=np.float64)
    for group in range(n_groups):
        members = columns[labels == group]
        if len(members):
            out[:, group] = x[:, members].max(axis=1)
    return out


def oracle_groups(x, train, columns, allele, min_carriers=MIN_CARRIERS,
                  contain=CONTAIN):
    """Group the band columns by the named allele whose carrier set contains them.

    `allele` is a genomes-by-alleles boolean matrix with the same row order as
    `x`. A column joins allele a when P(a | column) >= contain on the training
    rows. A column contained in several alleles joins the one with the highest
    conditional, ties broken toward the allele with fewer carriers, so the more
    specific annotation wins. A column contained in none gets label -1 and no
    feature of its own, because in A6 the oracle block is always added beside
    the raw columns, where such a column already appears unchanged.

    Returns (labels, n_groups, allele_index) with allele_index[g] the column of
    `allele` that group g stands for.
    """
    counts = allele[train].sum(axis=0)
    keep = np.flatnonzero(counts >= min_carriers)
    if len(keep) == 0:
        return np.full(len(columns), -1, dtype=np.int64), 0, keep
    present = (x[np.ix_(train, columns)] > 0)
    carriers = present.sum(axis=0).astype(np.float64)           # per column
    shared = present.T.astype(np.float64) @ allele[np.ix_(train, keep)].astype(np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        conditional = np.where(carriers[:, None] > 0, shared / np.maximum(carriers[:, None], 1), 0.0)
    sizes = counts[keep].astype(np.float64)
    # highest conditional wins; a tie goes to the allele with fewer carriers, so
    # subtract a strictly smaller tie-break term that cannot cross a real gap
    score = conditional - 1e-9 * sizes[None, :] / max(sizes.max(), 1.0)
    labels = np.where(conditional.max(axis=1) >= contain, score.argmax(axis=1), -1)
    return labels.astype(np.int64), len(keep), keep


def random_control_labels(labels, n_groups, seed=RANDOM_CONTROL_SEED):
    """Shuffle which column sits in which group, keeping every group's size.

    A6 grouping 3. If this scores as well as the PPMI grouping, the gain is a
    dimensionality effect and not a gene-recovery effect.
    """
    rng = np.random.default_rng(seed)
    return np.asarray(labels)[rng.permutation(len(labels))], n_groups


# ---------------------------------------------------------------- A7, the class rule

PHENICOL = ["floR", "catA1", "catA2", "catB3", "cmlA1"]   # frozen in A7, do not edit


def class_rule(allele, names, drug):
    """The parameter-free rule frozen in A7: any allele of the drug's class.

    Beta lactam for AMP, AUG, AXO and FOX, which means every allele whose name
    starts with "bla". Phenicol for CHL, which means the five names in PHENICOL.
    Deliberately crude: it does not tell a penicillinase from a
    cephalosporinase, and A7 predicted in writing that it would therefore do
    badly on AXO and FOX before the run.
    """
    if drug == "CHL":
        want = [i for i, n in enumerate(names) if n in PHENICOL]
    else:
        want = [i for i, n in enumerate(names) if n.startswith("bla")]
    if not want:
        raise ValueError(f"no allele matches the frozen class list for {drug}")
    return allele[:, want].any(axis=1).astype(float), [names[i] for i in want]
