"""Original Salmonella paper data -> one protein graph per isolate for GR1 GCN.

This is an independent graph-classification experiment. No old predictions,
feature fusion, external cohort, calibration, or community features are inputs.
Protein mapping is annotation of the original accessory columns, not a learned model.
"""
from pathlib import Path
import hashlib
import json
import shutil
from urllib.parse import quote
from urllib.request import urlretrieve
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.model_selection import train_test_split

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn"
COMMIT = "e32c4d159772c954339731a35130d67629238d22"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def run():
    DATA.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    # Stage paper data / annotation assets in this experiment's own directory.
    # The existing sequence mapping is reused only as protein annotation; no
    # prior model outputs, community features, labels, or predictions are loaded.
    assets = {
        "accessory_original.npz": "data/string_pilot/accessory.npz",
        "gene_protein_mapping.csv": "results/string_pilot/mapping_audit.csv",
        "string_edges.csv": "results/string_pilot/string_edges.csv",
        "string_protein_info.txt.gz": "data/string_pilot/99287.protein.info.v12.0.txt.gz",
    }
    for filename, source in assets.items():
        if not (DATA/filename).exists():
            shutil.copyfile(ROOT/source, DATA/filename)
    z = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    a = pd.DataFrame(z["X"], index=z["genomes"], columns=z["genes"])
    # Use the paper's own published binary label files exactly as distributed.
    # Do not substitute labels reconstructed by an earlier analysis pipeline.
    labels = pd.DataFrame(index=a.index)
    label_audit = []
    for drug in DRUGS:
        file = DATA / f"{drug}_label.csv"
        if not file.exists():
            path = f"data/csv/{drug}/{drug}_label.csv"
            urlretrieve("https://raw.githubusercontent.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/" + COMMIT + "/" + quote(path), file)
        frame = pd.read_csv(file, index_col=0)
        print(drug, frame.shape, frame.columns.tolist(), frame.head(2).to_dict(), flush=True)
        if frame.shape[1] != 1:
            raise ValueError("Unexpected original label-file schema")
        series = frame.iloc[:, 0]
        if not set(series.dropna().unique()).issubset({0, 1}):
            raise ValueError("Unexpected phenotype coding")
        labels[drug] = series.reindex(a.index)
        if labels[drug].isna().any():
            raise ValueError("Paper label accessions do not align with accessory matrix")
        label_audit.append(dict(drug=drug, n=len(series), n_R=int(series.sum()),
                                sha256=hashlib.sha256(file.read_bytes()).hexdigest()))
    # Frozen, label-blind sequence annotation of original genes, produced from
    # real proteins of six source-cohort genomes. All original gene indicators
    # drive graph membership; no learned tabular features are used.
    mapping = pd.read_csv(DATA / "gene_protein_mapping.csv")
    mapping = mapping[mapping.status == "accepted"]
    nodes = sorted(mapping.string_id.unique())
    index = {node: i for i, node in enumerate(nodes)}
    presence = np.column_stack([a[mapping.loc[mapping.string_id == node, "feature"]].max(axis=1)
                                for node in nodes]).astype(bool)
    info = pd.read_csv(DATA / "string_protein_info.txt.gz", sep="\t", index_col=0)
    sizes = info.reindex(nodes).protein_size.to_numpy(dtype=np.float32)
    assert np.isfinite(sizes).all() and (sizes > 0).all()
    edges = pd.read_csv(DATA / "string_edges.csv")
    # The GR1 listing loads the STRING network without a new confidence cutoff.
    # Here all available induced edges from the release are used, not the old
    # pilot's >=700 graph. The GCN adjacency is unweighted, like default GCNConv.
    left = edges.protein1.map(index).to_numpy(dtype=int)
    right = edges.protein2.map(index).to_numpy(dtype=int)
    score = edges.combined_score.to_numpy(dtype=np.float32)
    keep = left != right
    left, right, score = left[keep], right[keep], score[keep]
    node_features, aggregated, row_sums, indptr, columns, weights = [], [], [], [], [], []
    node_ptr, edge_ptr, graph_rows = [0], [0], []
    for i, present in enumerate(presence):
        selected = np.flatnonzero(present)
        local = np.full(len(nodes), -1, dtype=int)
        local[selected] = np.arange(len(selected))
        on = present[left] & present[right]
        u, v, s = local[left[on]], local[right[on]], score[on]
        degree = np.bincount(np.r_[u, v], minlength=len(selected)).astype(np.float32)
        sum_scores = np.bincount(np.r_[u, v], weights=np.r_[s, s], minlength=len(selected))
        average = np.divide(sum_scores, degree, out=np.zeros(len(selected)), where=degree > 0)
        feature = np.column_stack([degree, average, sizes[selected]]).astype(np.float32)
        # Symmetric normalized adjacency including self loops, the GCN operator.
        self_nodes = np.arange(len(selected))
        rows, cols = np.r_[u, v, self_nodes], np.r_[v, u, self_nodes]
        inverse = 1 / np.sqrt(degree + 1)
        value = inverse[rows] * inverse[cols]
        adj = sparse.csr_matrix((value, (rows, cols)), shape=(len(selected), len(selected)), dtype=np.float32)
        node_features.append(feature)
        aggregated.append(adj @ feature)
        row_sums.append(np.asarray(adj.sum(axis=1)).ravel())
        # CSR arrays are stored per graph; ptrs make the archive pickle-free.
        indptr.append(adj.indptr.astype(np.int64))
        columns.append(adj.indices.astype(np.int64))
        weights.append(adj.data)
        node_ptr.append(node_ptr[-1]+len(selected))
        edge_ptr.append(edge_ptr[-1]+len(adj.data))
        graph_rows.append(dict(genome_id=a.index[i], n_nodes=len(selected), n_edges=len(u),
                               n_isolated=int((degree == 0).sum()), graph_sha256=hashlib.sha256(present.tobytes()).hexdigest()))
    # Every indptr includes its own leading zero, hence length sum(n_nodes+1).
    np.savez_compressed(DATA / "graphs.npz", x=np.concatenate(node_features), ax=np.concatenate(aggregated),
                        aones=np.concatenate(row_sums), indptr=np.concatenate(indptr), columns=np.concatenate(columns),
                        values=np.concatenate(weights), node_ptr=np.asarray(node_ptr), edge_ptr=np.asarray(edge_ptr),
                        genomes=np.asarray(a.index, dtype=str), y=labels.to_numpy(dtype=np.float32), drugs=np.asarray(DRUGS))
    labels.to_csv(OUT / "labels.csv")
    samples_path = DATA / "source_samples.csv"
    pairs_path = DATA / "SAMN2GCA.txt"
    for name, path in [("Salmonella_resistance_data_samples.csv", samples_path), ("SAMN2GCA.txt", pairs_path)]:
        if not path.exists():
            remote = "data/data acquisition/"+name
            urlretrieve("https://raw.githubusercontent.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/"+COMMIT+"/"+quote(remote), path)
    samples = pd.read_csv(samples_path)
    pairs = pd.read_csv(pairs_path, sep="\t", dtype=str)
    lookup = dict(zip(pairs.iloc[:, 0], pairs.iloc[:, 1]))
    samples["genome_id"] = samples["NCBI Accession Number"].map(lookup)
    samples = samples.set_index("genome_id").reindex(a.index)
    mic = pd.DataFrame({drug: pd.to_numeric(samples[drug+" Rslt"], errors="raise") for drug in DRUGS})
    assert mic.notna().all().all()
    mic.to_csv(DATA / "mic.csv")
    graphs = pd.DataFrame(graph_rows)
    graphs.to_csv(OUT / "graph_audit.csv", index=False)
    mapping.to_csv(OUT / "protein_mapping.csv", index=False)
    # Exact GR1 70%/10%/20% split, stratified separately for each antibiotic.
    splits = {}
    split_rows = []
    for drug in DRUGS:
        indices = np.arange(len(a))
        train_val, test = train_test_split(indices, test_size=.2, random_state=42, stratify=labels[drug])
        train, val = train_test_split(train_val, test_size=.125, random_state=42, stratify=labels[drug].iloc[train_val])
        assert not (set(train) & set(test) or set(train) & set(val) or set(val) & set(test))
        splits[drug] = {"train": train.tolist(), "val": val.tolist(), "test": test.tolist()}
        for name, values in splits[drug].items():
            split_rows.extend(dict(drug=drug, split=name, genome_id=a.index[j], y=int(labels[drug].iloc[j])) for j in values)
    (DATA / "splits.json").write_text(json.dumps(splits, indent=2))
    pd.DataFrame(split_rows).to_csv(OUT / "splits.csv", index=False)
    manifest = dict(dataset="Original You et al. Salmonella cohort only", source_commit=COMMIT,
                    n_genomes=len(a), n_original_genes=a.shape[1], n_mapped_features=len(mapping), n_proteins=len(nodes),
                    node_features=["degree within isolate graph", "mean incident STRING combined score", "STRING protein length"],
                    string_version="12.0", string_taxon=99287, string_min_score="all release-induced edges; no added cutoff",
                    label_files=label_audit, n_unique_graphs=graphs.graph_sha256.nunique(),
                    input_adaptation="Presence-induced graphs from accessory matrix; not new AMRFinder/VFDB annotations of every genome.",
                    limitations=["Only the source gene columns with representative protein mapping are included.",
                                 "The AMR+virulence-only selection stage in GR1 is not reproduced: the paper does not distribute that annotation/protein input.",
                                 "No per-isolate allele or sequence mutation features.",
                                 "Duplicate graph signatures can occur across the report's random split."],
                    source_paths=[str((DATA/name).relative_to(ROOT)) for name in assets])
    manifest["input_sha256"] = {p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in manifest["source_paths"]}
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2))
    print(graphs[["n_nodes", "n_edges"]].describe().to_string(), flush=True)


if __name__ == "__main__":
    run()
