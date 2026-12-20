"""Recover real isolate proteins and map accessory genes to STRING by DIAMOND.

Run from any directory with Python >=3.10, numpy/pandas, and DIAMOND.
No phenotypes are used in sequence selection, mapping, or graph construction.
Downloads are pinned and SHA256 recorded. No old scratchpad paths are needed.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import time
from urllib.parse import quote, unquote, urlencode
from urllib.request import urlopen, Request
import zipfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/string_pilot"
OUT = ROOT / "results/string_pilot"
COMMIT = "e32c4d159772c954339731a35130d67629238d22"
STRING_VERSION = "12.0"
TAXON = "99287"  # S. Typhimurium LT2, a fixed reference chosen without phenotypes


def download(url: str, path: Path) -> Path:
    """Atomically cache downloads; never mistake partial data for a valid cache."""
    if path.exists():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(3):
        try:
            req = Request(url, headers={"User-Agent": "salmonella-string-pilot/1.0"})
            with urlopen(req, timeout=90) as response, path.with_suffix(path.suffix + ".part").open("wb") as f:
                shutil.copyfileobj(response, f)
            path.with_suffix(path.suffix + ".part").replace(path)
            return path
        except Exception:
            if attempt == 2:
                raise
            time.sleep(2 + attempt)
    raise RuntimeError(url)


def fasta_records(text):
    name, seq = None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def load_accessory():
    cache = DATA / "accessory.npz"
    if cache.exists():
        z = np.load(cache, allow_pickle=False)
        return pd.DataFrame(z["X"], index=z["genomes"], columns=z["genes"])
    name = "accessory gene existence matrix"
    archive = download(
        "https://raw.githubusercontent.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/"
        + COMMIT + "/" + quote("results/Roary/" + name + ".rar"), DATA / (name + ".rar"))
    raw = DATA / (name + ".csv")
    if not raw.exists():
        subprocess.run(["tar", "-xf", str(archive), "-C", str(DATA)], check=True)
    a = pd.read_csv(raw, index_col=0, dtype={0: str}).astype(np.uint8)
    if not a.index.is_unique or not a.columns.is_unique or not np.isin(a.values, [0, 1]).all():
        raise ValueError("Invalid accessory matrix")
    np.savez_compressed(cache, X=a.to_numpy(), genomes=np.asarray(a.index, dtype=str),
                        genes=np.asarray(a.columns, dtype=str))
    return a


def select_genomes(a, n):
    """Label-blind greedy gene coverage, starting with first accession in fixed matrix order."""
    x = a.to_numpy().astype(bool)
    selected = [0]
    covered = x[0].copy()
    for _ in range(min(n, len(a)) - 1):
        gains = np.sum(x & ~covered, axis=1).astype(float)
        gains[selected] = -1
        i = int(np.argmax(gains))
        selected.append(i)
        covered |= x[i]
    return [re.search(r"GCA_\d+\.\d+", a.index[i]).group() for i in selected]


def fetch_isolate(accession):
    path = DATA / "isolates" / (accession + ".zip")
    params = urlencode([("include_annotation_type", "PROT_FASTA"),
                        ("include_annotation_type", "GENOME_GFF")])
    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{accession}/download?{params}"
    download(url, path)
    with zipfile.ZipFile(path) as z:
        protein_file = next((p for p in z.namelist() if p.endswith("/protein.faa")), None)
        gff_file = next((p for p in z.namelist() if p.endswith("/genomic.gff")), None)
        if not protein_file or not gff_file:
            raise ValueError(f"Missing protein/GFF for {accession}")
        proteins = dict(fasta_records(z.read(protein_file).decode()))
        gff = z.read(gff_file).decode()
    print(f"{accession}: {len(proteins)} proteins", flush=True)
    return accession, proteins, gff


def extract_queries(a, isolates):
    """Only exact gene-symbol or locus-tag joins; ambiguous within-isolate joins are rejected.

    Reference sequences are real isolate proteins. A representative sequence for a
    pangenome column is NOT a per-genome mutation/allele call.
    """
    features = set(a.columns)
    accession_rows = {re.search(r"GCA_\d+\.\d+", name).group(): name for name in a.index}
    entries = []
    rejected = []
    for accession, proteins, gff in isolates:
        candidates = defaultdict(set)
        for line in gff.splitlines():
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) != 9 or fields[2] != "CDS":
                continue
            attrs = dict(x.split("=", 1) for x in fields[8].split(";") if "=" in x)
            pid = attrs.get("protein_id")
            if pid not in proteins:
                continue
            for key in ("gene", "locus_tag"):
                feature = unquote(attrs.get(key, ""))
                if feature in features:
                    candidates[feature].add(pid)
        for feature, pids in sorted(candidates.items()):
            if len(pids) != 1:
                rejected.append(dict(accession=accession, feature=feature, reason="nonunique_gene_in_isolate"))
                continue
            # A reused symbol is not enough to identify a Roary cluster. Require
            # agreement with the source isolate's original presence call as well.
            if not a.loc[accession_rows[accession], feature]:
                rejected.append(dict(accession=accession, feature=feature, reason="absent_in_source_matrix"))
                continue
            pid = next(iter(pids))
            seq = proteins[pid].rstrip("*")
            if len(seq) >= 30:
                entries.append(dict(feature=feature, accession=accession, protein_id=pid,
                                    sequence=seq, sequence_sha256=hashlib.sha256(seq.encode()).hexdigest()))
    # Keep independent isolate sequences for consistency checking across genomes.
    unique = {}
    for e in entries:
        unique.setdefault((e["feature"], e["sequence_sha256"]), e)
    entries = list(unique.values())
    with (DATA / "queries.faa").open("w") as f:
        for i, e in enumerate(entries):
            e["query_id"] = f"q{i:06d}"
            f.write(f">{e['query_id']}\n{e['sequence']}\n")
    meta = pd.DataFrame(entries).drop(columns="sequence")
    meta.to_csv(OUT / "query_provenance.csv", index=False)
    pd.DataFrame(rejected, columns=["accession", "feature", "reason"]).to_csv(OUT / "query_join_rejections.csv", index=False)
    return meta


HIT_COLUMNS = ["query_id", "string_id", "identity", "alignment_length", "query_length",
               "subject_length", "evalue", "bitscore", "query_coverage", "subject_coverage"]


def resolve_hits(meta, hits, features, min_identity=90, min_coverage=80, ambiguity_ratio=.95):
    """Audit every original feature, including unavailable, ambiguous and unmapped genes."""
    accepted, audit = {}, []
    grouped = {q: g for q, g in hits.groupby("query_id")}
    for feature in features:
        queries = meta[meta.feature == feature]
        decisions = []
        for q in queries.itertuples():
            h = grouped.get(q.query_id, pd.DataFrame(columns=HIT_COLUMNS))
            valid = h[(h.identity >= min_identity) & (h.query_coverage >= min_coverage)
                      & (h.subject_coverage >= min_coverage) & (h.evalue <= 1e-10)]
            valid = valid.sort_values(["bitscore", "identity"], ascending=False).drop_duplicates("string_id")
            if valid.empty:
                decisions.append(("no_confident_hit", None))
            elif len(valid) > 1 and valid.iloc[1].bitscore >= ambiguity_ratio * valid.iloc[0].bitscore:
                decisions.append(("ambiguous_homology", valid.iloc[0]))
            else:
                decisions.append(("accepted", valid.iloc[0]))
        best = next((h for status, h in decisions if h is not None), None)
        targets = {h.string_id for status, h in decisions if status == "accepted"}
        if queries.empty:
            status = "no_query_sequence"
        elif len(targets) > 1:
            status = "discordant_across_isolates"
        elif any(s == "ambiguous_homology" for s, _ in decisions):
            status = "ambiguous_homology"
        elif len(targets) == 1:
            status = "accepted"
            best = next(h for s, h in decisions if s == "accepted")
            accepted[feature] = best.string_id
        else:
            status = "no_confident_hit"
        row = dict(feature=feature, status=status, n_query_sequences=len(queries))
        if best is not None:
            row.update({k: best[k] for k in HIT_COLUMNS if k != "query_id"})
        audit.append(row)
    return pd.DataFrame(audit), accepted


def prepare(n_genomes=6, diamond=None):
    OUT.mkdir(parents=True, exist_ok=True)
    DATA.mkdir(parents=True, exist_ok=True)
    a = load_accessory()
    accessions = select_genomes(a, n_genomes)
    print("Label-blind reference isolates:", accessions, flush=True)
    # At most two NCBI downloads concurrently.
    with ThreadPoolExecutor(2) as pool:
        isolates = list(pool.map(fetch_isolate, accessions))
    meta = extract_queries(a, isolates)
    if meta.empty:
        raise ValueError("No real query proteins found")
    print(f"{len(meta)} distinct feature-sequence pairs / {meta.feature.nunique()} features", flush=True)
    for kind, ext in [("protein.sequences", "fa"), ("protein.links.detailed", "txt"),
                      ("protein.info", "txt")]:
        filename = f"{TAXON}.{kind}.v{STRING_VERSION}.{ext}.gz"
        download(f"https://stringdb-downloads.org/download/{kind}.v{STRING_VERSION}/{filename}", DATA / filename)
    target = DATA / "string_proteins.faa"
    with gzip.open(DATA / f"{TAXON}.protein.sequences.v{STRING_VERSION}.fa.gz", "rb") as src, target.open("wb") as dst:
        shutil.copyfileobj(src, dst)
    diamond = diamond or shutil.which("diamond") or str(DATA / "bin/diamond")
    version = subprocess.check_output([diamond, "version"], text=True).strip()
    subprocess.run([diamond, "makedb", "--in", str(target), "-d", str(DATA / "string"), "--threads", "2"], check=True)
    hit_path = OUT / "sequence_hits.tsv"
    subprocess.run([diamond, "blastp", "--query", str(DATA / "queries.faa"), "--db", str(DATA / "string"),
                    "--out", str(hit_path), "--outfmt", "6", "qseqid", "sseqid", "pident", "length",
                    "qlen", "slen", "evalue", "bitscore", "qcovhsp", "scovhsp", "--very-sensitive",
                    "--evalue", "1e-10", "--max-target-seqs", "10", "--max-hsps", "1", "--threads", "2"], check=True)
    hits = pd.read_csv(hit_path, sep="\t", names=HIT_COLUMNS)
    audit, accepted = resolve_hits(meta, hits, a.columns)
    info = pd.read_csv(DATA / f"{TAXON}.protein.info.v{STRING_VERSION}.txt.gz", sep="\t")
    info = info.rename(columns={info.columns[0]: "string_id"})
    audit = audit.merge(info[["string_id", "preferred_name", "annotation"]], on="string_id", how="left")
    audit.to_csv(OUT / "mapping_audit.csv", index=False)
    links_path = DATA / f"{TAXON}.protein.links.detailed.v{STRING_VERSION}.txt.gz"
    links = pd.read_csv(links_path, sep=r"\s+")
    nodes = set(accepted.values())
    edges = links[links.protein1.isin(nodes) & links.protein2.isin(nodes)].copy()
    edges["pair"] = edges.apply(lambda r: "|".join(sorted([r.protein1, r.protein2])), axis=1)
    edges = edges.drop_duplicates("pair").drop(columns="pair")
    edges.to_csv(OUT / "string_edges.csv", index=False)
    # Zero-feature genes are retained in the original matrix and baseline.
    manifest = dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                    source_commit=COMMIT, string_version=STRING_VERSION, string_taxon=TAXON,
                    query_isolates=accessions, diamond_version=version,
                    mapping_rule=dict(identity=90, query_coverage=80, subject_coverage=80,
                                      max_evalue=1e-10, ambiguity_bitscore_ratio=.95),
                    n_genomes=len(a), n_accessory=a.shape[1], n_query_features=meta.feature.nunique(),
                    mapping_status=audit.status.value_counts().to_dict(), n_accepted=len(accepted),
                    n_string_nodes=len(nodes), n_induced_edges=len(edges),
                    caveats=["Representative protein per pangenome feature, not isolate-level allele calling.",
                             "Exact gene-symbol joins can conflate homologous names; ambiguous sequence hits rejected.",
                             "Single LT2 reference can miss acquired/plasmid genes; unmapped genes retained in baseline.",
                             "Label-blind sequence reference selection uses available cohort genotypes."])
    files = list(DATA.glob("*.gz")) + list((DATA / "isolates").glob("*.zip")) + [DATA / "accessory.npz"]
    manifest["sha256"] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2))
    print(json.dumps({k: v for k, v in manifest.items() if k not in ("sha256", "caveats")}, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genomes", type=int, default=6)
    parser.add_argument("--diamond")
    args = parser.parse_args()
    prepare(args.genomes, args.diamond)
