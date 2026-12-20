"""Tai TOAN BO proteome PATRIC cua ca hai cohort de chu giai lai bang mot cong cu.

Khong doc nhan. Moi bo gen: tai FASTA protein, bam md5 tung trinh tu, ghi danh sach
md5 theo bo gen, gop trinh tu khac nhau vao mot tep. Khong giu FASTA goc (dia hep).

  /opt/anaconda3/bin/python code/gr1_reannot/fetch_proteomes.py
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import sys
import threading
import time
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gr1_scaling"))
import cohort as CO

OUT = CO.ROOT / "results/gr1_reannot_20261120"
CACHE = OUT / "cache_full"
API = "https://www.bv-brc.org/api"
LOCK = threading.Lock()
WORKERS = 6


def get(url, accept, tries=6, timeout=300):
    for attempt in range(tries):
        try:
            r = requests.get(url, headers={"Accept": accept}, timeout=timeout)
            if r.status_code == 200:
                return r
        except Exception:
            pass
        time.sleep(3 + 5 * attempt)
    return None


def map_internal(accessions):
    """GCA_xxx -> genome_id BV BRC. Mot accession co the co nhieu ban; lay ban nhieu CDS nhat."""
    path = CACHE / "internal_map.json"
    if path.exists():
        return json.load(open(path))
    table = {}
    for start in range(0, len(accessions), 50):
        chunk = accessions[start:start + 50]
        r = requests.post(f"{API}/genome/", headers={
            "Accept": "application/json",
            "Content-Type": "application/x-www-form-urlencoded"},
            data=f"in(assembly_accession,({','.join(chunk)}))"
                 "&select(genome_id,assembly_accession,patric_cds)&limit(1000)", timeout=120)
        for row in r.json():
            acc = row.get("assembly_accession")
            if acc and row.get("patric_cds", 0) > table.get(acc, ("", -1))[1]:
                table[acc] = (row["genome_id"], row.get("patric_cds", 0))
    json.dump(table, open(path, "w"))
    return table


def parse_fasta(text):
    seq, out = [], []
    for line in text.splitlines():
        if line.startswith(">"):
            if seq:
                out.append("".join(seq))
            seq = []
        else:
            seq.append(line.strip())
    if seq:
        out.append("".join(seq))
    return out


def work(item, fh_idx, fh_seq, seen):
    key, gid = item
    url = (f"{API}/genome_feature/?and(eq(genome_id,{gid}),eq(annotation,PATRIC),"
           "eq(feature_type,CDS))&limit(25000)&http_accept=application/protein+fasta")
    r = get(url, "application/protein+fasta")
    if r is None:
        with LOCK:
            fh_idx.write(json.dumps(dict(key=key, genome_id=gid, error=True)) + "\n")
        return
    seqs = parse_fasta(r.text)
    md5s = [hashlib.md5(s.encode()).hexdigest() for s in seqs]
    with LOCK:
        for m, s in zip(md5s, seqs):
            if m not in seen:
                seen.add(m)
                fh_seq.write(f">{m}\n{s}\n")
        fh_idx.write(json.dumps(dict(key=key, genome_id=gid, n=len(seqs),
                                     md5=sorted(set(md5s)))) + "\n")
        fh_idx.flush()


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    ext = list(CO.read_keyed(CO.SEQ / "external_meta.csv", numeric=False).index)
    internal = list(CO.read_keyed(CO.SEQ / "labels.csv").index)
    acc = {k: "_".join(k.split("_")[:2]) for k in internal}
    table = map_internal(sorted(set(acc.values())))
    print(f"noi bo: {len(internal)} khoa, anh xa duoc "
          f"{sum(a in table for a in acc.values())}", flush=True)
    items = [(k, k) for k in ext] + [(k, table[a][0]) for k, a in acc.items() if a in table]
    idx_path, seq_path = CACHE / "genome_md5.jsonl", CACHE / "unique.faa"
    done, seen = set(), set()
    if idx_path.exists():
        for line in open(idx_path):
            row = json.loads(line)
            if not row.get("error") and row.get("n", 0) > 0:
                done.add(row["key"])
    if seq_path.exists():
        for line in open(seq_path):
            if line.startswith(">"):
                seen.add(line[1:].strip())
    todo = [it for it in items if it[0] not in done]
    print(f"can tai {len(todo)}/{len(items)} bo gen, da co {len(seen)} trinh tu", flush=True)
    t0 = time.time()
    with open(idx_path, "a") as fh_idx, open(seq_path, "a") as fh_seq, \
            ThreadPoolExecutor(WORKERS) as pool:
        for i, _ in enumerate(pool.map(lambda it: work(it, fh_idx, fh_seq, seen), todo)):
            if i % 100 == 0:
                print(f"{i}/{len(todo)} bo gen, {len(seen)} trinh tu khac nhau, "
                      f"{time.time() - t0:.0f}s", flush=True)
    print(f"xong: {len(seen)} trinh tu khac nhau, {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
