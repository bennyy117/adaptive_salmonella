"""Tai trinh tu protein ung vien cua 2.675 bo gen ngoai tu BV BRC de chu giai lai.

Chi doc `external_meta.csv` de lay danh sach genome_id. KHONG doc nhan.
Ung vien = moi feature co product chua mot trong cac tu khoa duoi day. Tu khoa
`Dihydropteroate` la phep do chinh (ho sul); bon tu khoa con lai phuc vu phep thu
phu "sul co phai lo hong duy nhat khong".

  .venv-string/bin/python code/gr1_reannot/fetch_proteins.py
"""
from pathlib import Path
import json
import sys
import time
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gr1_scaling"))
import cohort as CO

OUT = CO.ROOT / "results/gr1_reannot_20261120"
CACHE = OUT / "cache"
API = "https://www.bv-brc.org/api"
HEAD = {"Accept": "application/json",
        "Content-Type": "application/x-www-form-urlencoded"}
TOKENS = ["Dihydropteroate", "lactamase", "tetracycline", "chloramphenicol",
          "florfenicol"]
BATCH = 25
LIMIT = 25000


def post(endpoint, body, tries=6):
    for attempt in range(tries):
        try:
            r = requests.post(f"{API}/{endpoint}/", data=body, headers=HEAD, timeout=180)
            if r.status_code == 200:
                return r.json()
        except Exception:
            pass
        time.sleep(2 + 4 * attempt)
    raise RuntimeError(f"BV BRC khong tra loi: {endpoint} {body[:120]}")


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    meta = CO.read_keyed(CO.SEQ / "external_meta.csv", numeric=False)
    gids = list(meta.index)
    feat_path = CACHE / "features.jsonl"
    done = set()
    if feat_path.exists():
        for line in open(feat_path):
            done.add(json.loads(line)["batch_start"])
    clause = "or(" + ",".join(f"eq(product,{t})" for t in TOKENS) + ")"
    with open(feat_path, "a") as fh:
        for start in range(0, len(gids), BATCH):
            if start in done:
                continue
            chunk = gids[start:start + BATCH]
            body = (f"and(in(genome_id,({','.join(chunk)})),{clause})"
                    "&select(genome_id,annotation,patric_id,product,aa_sequence_md5,"
                    f"aa_length,feature_type)&limit({LIMIT})")
            rows = post("genome_feature", body)
            assert len(rows) < LIMIT, "cham tran limit, phai giam BATCH"
            fh.write(json.dumps(dict(batch_start=start, genomes=chunk, rows=rows)) + "\n")
            fh.flush()
            print(f"feature {start + len(chunk)}/{len(gids)}: {len(rows)} dong", flush=True)

    md5 = set()
    for line in open(feat_path):
        for row in json.loads(line)["rows"]:
            if row.get("aa_sequence_md5"):
                md5.add(row["aa_sequence_md5"])
    seq_path = CACHE / "sequences.json"
    seqs = json.load(open(seq_path)) if seq_path.exists() else {}
    todo = sorted(md5 - set(seqs))
    print(f"{len(md5)} md5 khac nhau, con phai tai {len(todo)}", flush=True)
    for start in range(0, len(todo), 100):
        chunk = todo[start:start + 100]
        rows = post("feature_sequence",
                    f"in(md5,({','.join(chunk)}))&select(md5,sequence)&limit(5000)")
        for row in rows:
            seqs[row["md5"]] = row["sequence"]
        if start % 1000 == 0:
            json.dump(seqs, open(seq_path, "w"))
            print(f"sequence {start + len(chunk)}/{len(todo)}", flush=True)
    json.dump(seqs, open(seq_path, "w"))
    missing = md5 - set(seqs)
    print(f"xong: {len(seqs)} trinh tu, thieu {len(missing)}")


if __name__ == "__main__":
    main()
