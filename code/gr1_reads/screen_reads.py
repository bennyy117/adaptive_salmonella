"""Map read tho (R1, toi da 600.000 read) vao catalog AMR + 5 doan moc nhiem sac the.

Chay: PYTHONPATH=<thu muc co mappy> python screen_reads.py [so tien trinh]
Doc selection.csv, ghi per_family/<run>.csv. Khong luu fastq xuong dia.
"""
import sys, gzip, re, subprocess, time
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_reads_20261129"
DB = Path("/opt/anaconda3/share/amrfinderplus/data/2026-08-07.1/AMR_CDS.fa")
MAX_READS, MIN_ID, MIN_LEN = 600_000, 0.97, 60


def build_reference():
    ref = OUT / "cache/reference.fa"
    if not ref.exists():
        ref.write_text(DB.read_text() + (OUT / "cache/chrom_markers.fa").read_text())
    return ref


def family_of(name):
    if name.startswith("CHROM_"):
        return name
    f = name.split("|")
    return f[5] if len(f) > 5 else name


def screen(row):
    import mappy
    run, url = row["run"], row["fastq1"]
    dest = OUT / "per_family" / f"{run}.csv"
    if dest.exists():
        return run, "cached"
    al = mappy.Aligner(str(build_reference()), preset="sr", best_n=20)
    cov = {n: np.zeros(len(al.seq(n)) + 1, dtype=np.int32) for n in al.seq_names}
    proc = subprocess.Popen(["curl", "-s", "-L", "--retry", "3", "https://" + url],
                            stdout=subprocess.PIPE)
    n = 0
    try:
        with gzip.open(proc.stdout, "rt") as fh:
            while n < MAX_READS:
                if not fh.readline():
                    break
                seq = fh.readline().strip(); fh.readline(); fh.readline()
                n += 1
                for h in al.map(seq):
                    if h.blen >= MIN_LEN and h.mlen / h.blen >= MIN_ID:
                        c = cov[h.ctg]; c[h.r_st] += 1; c[h.r_en] -= 1
    except (EOFError, OSError) as exc:
        if n < 50_000:
            proc.kill(); return run, f"loi tai: {exc}"
    proc.kill()
    rows = []
    for name, d in cov.items():
        depth = np.cumsum(d[:-1])
        br = float((depth > 0).mean())
        if br >= 0.3 or name.startswith("CHROM_"):
            rows.append(dict(ref=name, family=family_of(name), length=len(depth),
                             breadth=round(br, 4), depth=round(float(depth.mean()), 3)))
    df = pd.DataFrame(rows)
    chrom = df[df.family.str.startswith("CHROM_")].depth.median()
    best = (df[~df.family.str.startswith("CHROM_")]
            .sort_values(["breadth", "depth"], ascending=False).groupby("family").head(1).copy())
    best["chrom_depth"] = chrom
    best["ratio"] = (best.depth / chrom).round(3) if chrom > 0 else np.nan
    best["reads"] = n
    best["call"] = np.where((best.breadth >= 0.90) & (best.ratio >= 0.25), "du",
                            np.where(best.breadth >= 0.50, "thap", "vang"))
    best.to_csv(dest, index=False)
    return run, f"{n} read, moc {chrom:.1f}x, {int((best.call == 'du').sum())} ho du"


if __name__ == "__main__":
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    (OUT / "per_family").mkdir(exist_ok=True)
    build_reference()
    sel = pd.read_csv(OUT / "selection.csv", dtype=str).fillna("")
    if len(sys.argv) > 2:
        sel = sel.head(int(sys.argv[2]))
    todo = [r for r in sel.to_dict("records") if r["run"] and r["fastq1"]]
    t0 = time.time()
    with Pool(workers) as pool:
        for run, msg in pool.imap_unordered(screen, todo):
            print(f"[{time.time() - t0:6.0f}s] {run}: {msg}", flush=True)
