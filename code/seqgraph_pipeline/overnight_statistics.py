"""Cluster-paired exploratory comparisons for the completed follow-up batch."""
from overnight_common import *


def holm(p):
    p = np.asarray(p)
    order = np.argsort(p)
    adjusted = np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    out = np.empty(len(p))
    out[order] = adjusted
    return out


def mic_statistics(draws=5000):
    frame = pd.read_csv(OUT / "mic/oof.csv.gz")
    rows = []
    rng = np.random.default_rng(20261018)
    for grouping, group in frame.groupby("grouping"):
        for drug, drug_frame in group.groupby("drug"):
            reference = drug_frame[drug_frame.model == "RF_regression"].sort_values(["genome_id", "repeat"])
            for model in ["RF_distribution_EA", "ordinal_EA", "RF_distribution_EA_STRING"]:
                target = drug_frame[drug_frame.model == model].sort_values(["genome_id", "repeat"])
                assert np.array_equal(reference[["genome_id", "repeat", "y_log2"]].values,
                                      target[["genome_id", "repeat", "y_log2"]].values)
                differences = target.reported_EA.to_numpy(dtype=float) - reference.reported_EA.to_numpy(dtype=float)
                # Average repeats per genome first; they are not independent samples.
                d = reference[["genome_id", "group"]].copy()
                d["difference"] = differences
                d = d.groupby(["genome_id", "group"], as_index=False).difference.mean()
                aggregate = d.groupby("group").difference.agg(["sum", "count"])
                vals, sizes = aggregate["sum"].to_numpy(), aggregate["count"].to_numpy()
                point = vals.sum()/sizes.sum()
                weights = rng.multinomial(len(vals), np.full(len(vals), 1/len(vals)), size=draws)
                bs = (weights @ vals)/(weights @ sizes)
                signs = rng.integers(0, 2, size=(draws, len(vals))) * 2 - 1
                null = signs @ vals / sizes.sum()
                p = (1 + (np.abs(null) >= abs(point) - 1e-12).sum())/(draws+1)
                rows.append(dict(grouping=grouping, drug=drug, model=model, comparator="RF_regression",
                                 delta_EA=point, ci_lo=np.quantile(bs, .025), ci_hi=np.quantile(bs, .975),
                                 permutation_p=p, n_genomes=len(d), n_groups=len(vals)))
    result = pd.DataFrame(rows)
    result["holm_p_all"] = holm(result.permutation_p)
    result.to_csv(OUT / "mic/paired_statistics.csv", index=False)
    print(result[result.model == "ordinal_EA"].round(4).to_string(index=False))


if __name__ == "__main__":
    mic_statistics()
