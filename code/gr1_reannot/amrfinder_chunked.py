"""AMRFinderPlus sap o amr_report (HmmAlignment::Domain) voi vai protein trong proteome
day du. Chay theo manh; manh hong thi chia 10 va chay lai, toi khi con <= 10 protein
thi ghi vao skipped.txt va bo qua.

  /opt/anaconda3/bin/python code/gr1_reannot/amrfinder_chunked.py
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import subprocess

OUT = Path(__file__).resolve().parents[2] / "results/gr1_reannot_20261120"
W = OUT / "cache_full/chunks"
DB = "/opt/anaconda3/share/amrfinderplus/data/2026-08-07.1"
ENV = dict(os.environ, CONDA_PREFIX="/opt/anaconda3/envs/amr",
           PATH="/opt/anaconda3/envs/amr/bin:/usr/bin:/bin")


def read_fasta(path):
    recs, name = [], None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].strip()
        elif name:
            recs.append((name, line.strip()))
            name = None
    return recs


def run(recs, tag):
    fa, tsv = W / f"{tag}.faa", W / f"{tag}.tsv"
    with open(fa, "w") as fh:
        for n, s in recs:
            fh.write(f">{n}\n{s}\n")
    r = subprocess.run(["amrfinder", "-p", str(fa), "-o", str(tsv), "--threads", "1",
                        "--plus", "--database", DB], env=ENV, capture_output=True)
    fa.unlink()
    return (tag, recs, r.returncode == 0 and tsv.exists())


def main():
    W.mkdir(parents=True, exist_ok=True)
    recs = read_fasta(OUT / "cache_full/unique.faa")
    jobs = [(recs[i:i + 7000], f"c{i // 7000:03d}") for i in range(0, len(recs), 7000)]
    skipped, good = [], []
    with ThreadPoolExecutor(8) as pool:
        while jobs:
            results = list(pool.map(lambda j: run(*j), jobs))
            jobs = []
            for tag, rs, ok in results:
                if ok:
                    good.append(tag)
                elif len(rs) <= 10:
                    skipped += [n for n, _ in rs]
                else:
                    step = (len(rs) + 9) // 10
                    jobs += [(rs[i:i + step], f"{tag}_{i // step}")
                             for i in range(0, len(rs), step)]
            print(f"dat {len(good)} manh, con {len(jobs)} manh phai chia, "
                  f"bo qua {len(skipped)} protein", flush=True)
    with open(OUT / "amrfinder_full_calls.tsv", "w") as out:
        for i, tag in enumerate(sorted(good)):
            lines = open(W / f"{tag}.tsv").read().splitlines()
            out.write("\n".join(lines if i == 0 else lines[1:]) + "\n" if lines[1 if i else 0:]
                      else "")
    open(OUT / "amrfinder_full_skipped.txt", "w").write("\n".join(skipped) + "\n")
    print(f"xong: {len(recs)} protein, bo qua {len(skipped)}")


if __name__ == "__main__":
    main()
