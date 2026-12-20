"""Why did the annotation-free merge recover none of the oracle ceiling? A6 follow up.

A6 measured two things: grouping the band columns by the named allele that
contains them adds about +0.005 AP over the raw columns, and grouping them by
KMeans on the PPMI embedding adds nothing. This script asks the obvious next
question, with no model and no fitting: does the PPMI clustering actually put an
allele's fragmented columns in one group?

For every named allele with enough carriers, it reports how many distinct PPMI
clusters hold the columns contained in that allele, and how large the biggest
single intersection is. One cluster per allele would mean the clustering found
the gene; many clusters means it did not.

  .venv-string/bin/python code/gr1_lineage/merge_diagnose.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from folds import inner_split, scheme_spec                      # noqa: E402
import colmerge                                                 # noqa: E402

DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
CACHE = OUT / "cache"
SEED = 42
SCHEME, FOLD = "L150v", 0           # one fold is enough for a structural question
KS = [100, 250, 500, 1000, 2000]


def main():
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    x = archive["X"].astype(np.float64)
    genomes = [str(g) for g in archive["genomes"]]
    allele_frame = pd.read_csv(ROOT / "results/seqgraph_data/determ_allele.csv", index_col=0)
    assert list(allele_frame.index) == genomes, "allele table order differs"
    allele = allele_frame.to_numpy().astype(bool)
    allele_names = list(allele_frame.columns)

    table = pd.read_csv(OUT / "folds.csv")
    spec = scheme_spec(SCHEME)
    clusters = table[spec["cluster_column"]].to_numpy()
    assignment = table[spec["fold_column"]].to_numpy()
    itrain_mask, _ = inner_split(SCHEME, clusters, assignment != FOLD, seed=SEED)
    itrain = np.flatnonzero(itrain_mask)
    usable = np.flatnonzero(x[itrain].std(axis=0) > 0)
    band = np.intersect1d(colmerge.band_columns(x, itrain), usable)
    print(f"{SCHEME} fold {FOLD}: inner_train {len(itrain)} band {len(band)}")

    # reuse the embedding merge_columns.py already cached for this exact split
    import hashlib
    key = hashlib.sha256(np.concatenate([itrain, band]).tobytes()).hexdigest()[:16]
    path = CACHE / f"merge_ppmi_{SCHEME}_f{FOLD}_{key}.npy"
    emb = np.load(path) if path.exists() else colmerge.ppmi_embedding(
        x[np.ix_(itrain, band)].astype(np.float64))
    print(f"embedding {emb.shape} from {'cache' if path.exists() else 'scratch'}")

    oracle_labels, n_oracle, oracle_keep = colmerge.oracle_groups(x, itrain, band, allele)
    rows = []
    for k in KS:
        km = KMeans(n_clusters=k, n_init=10, random_state=SEED).fit_predict(emb)
        for g in range(n_oracle):
            members = np.flatnonzero(oracle_labels == g)
            if len(members) < 2:
                continue
            assigned = km[members]
            counts = pd.Series(assigned).value_counts()
            name = allele_names[oracle_keep[g]]
            rows.append(dict(k=k, allele=name, n_columns=len(members),
                             ppmi_clusters_used=int(len(counts)),
                             biggest_cluster_share=float(counts.iloc[0] / len(members)),
                             columns_per_cluster=float(len(members) / len(counts))))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "merge_why.csv", index=False)

    pd.set_option("display.width", 220)
    print("\n===== how many PPMI clusters hold one allele's contained columns =====")
    print(frame.pivot_table(index="allele", columns="k",
                            values="ppmi_clusters_used").to_string())
    print("\n===== share of those columns that land in the allele's biggest cluster =====")
    print(frame.pivot_table(index="allele", columns="k",
                            values="biggest_cluster_share").round(3).to_string())
    print("\ncolumns per allele:")
    print(frame[frame.k == KS[0]][["allele", "n_columns"]].to_string(index=False))
    print(f"\nwrote {OUT/'merge_why.csv'}")


if __name__ == "__main__":
    main()
