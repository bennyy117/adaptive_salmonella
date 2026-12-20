"""Chon ca va doi chung cho phep kiem read tho. Khong doc ket qua nao."""
import re, json, urllib.request, time
import numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/gr1_reads_20261129"
toks = lambda x: [] if x.startswith("No ") else re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x)
s = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
s["yr"] = s["Data Year"].str.rstrip("*").astype(int)
s["pat"] = s["Resistance Pattern"].map(toks)
s["nodet"] = s["Resistance Determinants"].str.startswith("No ")
early = s.yr <= 2016
rng = np.random.default_rng(20261129)
def pick(mask, n_early=9, n_late=3):
    a = rng.choice(s.index[mask & early], n_early, replace=False)
    b = rng.choice(s.index[mask & ~early], n_late, replace=False)
    return list(a) + list(b)
case = list(s.index[s.nodet & (s.pat.map(len) > 0)])
pos = pick(~s.nodet & (s.pat.map(len) > 0)); neg = pick(s.nodet & (s.pat.map(len) == 0))
rows = []
for grp, idx in (("case", case), ("pos", pos), ("neg", neg)):
    for i in idx:
        r = s.loc[i]; acc = r["NCBI Accession Number"]
        url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=%s&result=read_run"
               "&fields=run_accession,instrument_model,read_count,fastq_ftp&format=tsv" % acc)
        for _ in range(4):
            try:
                txt = urllib.request.urlopen(url, timeout=60).read().decode(); break
            except Exception: time.sleep(3); txt = ""
        lines = txt.strip().split("\n")[1:]
        run = inst = ftp = ""; n = 0
        if lines:
            f = lines[0].split("\t"); run, inst, n = f[0], f[1], f[2]
            ftp = f[3].split(";")[0] if len(f) > 3 else ""
        rows.append(dict(group=grp, specimen=r["Specimen ID"], biosample=acc, year=r.yr,
                         pattern=r["Resistance Pattern"], determinants=r["Resistance Determinants"].strip(),
                         run=run, instrument=inst, read_count=n, n_runs=len(lines), fastq1=ftp))
df = pd.DataFrame(rows); df.to_csv(OUT / "selection.csv", index=False)
print(df.groupby("group").size().to_dict(), "khong co run:", (df.run == "").sum())
print(df.instrument.value_counts().to_dict())
