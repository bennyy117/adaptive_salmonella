"""Shared, local-path data utilities for the exploratory follow-up batch."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"
import json
from pathlib import Path
from urllib.parse import quote
import numpy as np
import pandas as pd
from string_prepare import ROOT, DATA, COMMIT, download, load_accessory

OUT = ROOT / "results/gr1_followup"
OUT.mkdir(parents=True, exist_ok=True)


def source_data():
    a = load_accessory()
    directory = ROOT / "results/seqgraph_data"
    y = pd.read_csv(directory / "labels.csv", index_col=0)
    m = pd.read_csv(directory / "determ_allele.csv", index_col=0)
    g = pd.read_csv(directory / "lineage_clusters.csv", index_col=0).reindex(a.index)
    assert a.index.equals(y.index) and a.index.equals(m.index)
    return a, y, m, g


def mic_data():
    base = "https://raw.githubusercontent.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/" + COMMIT + "/"
    files = [("data/data acquisition/Salmonella_resistance_data_samples.csv", "source_samples.csv"),
             ("data/data acquisition/SAMN2GCA.txt", "SAMN2GCA.txt")]
    for remote, local in files:
        download(base + quote(remote), DATA / local)
    samples = pd.read_csv(DATA / "source_samples.csv")
    pairs = pd.read_csv(DATA / "SAMN2GCA.txt", sep="\t", dtype=str)
    s2g = dict(zip(pairs.iloc[:, 0], pairs.iloc[:, 1]))
    samples["genome_id"] = samples["NCBI Accession Number"].map(s2g)
    assert samples.genome_id.notna().all() and samples.genome_id.is_unique
    samples = samples.set_index("genome_id")
    a, y, m, g = source_data()
    samples = samples.reindex(a.index)
    assert samples["NCBI Accession Number"].notna().all()
    drugs = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
    mic = pd.DataFrame({d: pd.to_numeric(samples[d + " Rslt"], errors="raise") for d in drugs})
    assert np.isfinite(mic.values).all() and (mic.values > 0).all()
    # Verify labels and MIC came from the same samples, not just matching row counts.
    for d in drugs:
        source_labels = samples[d + " Concl"].map({"S": 0., "R": 1.})
        assert np.allclose(source_labels, y[d], equal_nan=True)
    return a, y, m, g, np.log2(mic)


def metric_counts(y, p):
    y, p = np.asarray(y), np.asarray(p)
    tp, fp = int(((y == 1) & (p == 1)).sum()), int(((y == 0) & (p == 1)).sum())
    fn, tn = int(((y == 1) & (p == 0)).sum()), int(((y == 0) & (p == 0)).sum())
    return dict(tp=tp, fp=fp, fn=fn, tn=tn, f1=2*tp/max(2*tp+fp+fn, 1),
                vme=fn/(tp+fn) if tp+fn else np.nan, me=fp/(fp+tn) if fp+tn else np.nan)


def json_save(path, value):
    path.write_text(json.dumps(value, indent=2, default=lambda v: v.item() if hasattr(v, "item") else str(v)))
