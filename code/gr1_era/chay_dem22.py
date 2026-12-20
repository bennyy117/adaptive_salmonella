"""Hang doi cho dem thu hai muoi hai: dot CX (ba hat), CZ (duong cong co), DC (nam phep chia).

Chay doc lap voi phien, viet log vao results/gr1_era_20261209/chay/.

  /c/Python313/python.exe code/gr1_era/chay_dem22.py
"""
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
LOG = OUT / "chay"
LOG.mkdir(parents=True, exist_ok=True)
PY = r"C:\Python313\python.exe"
SCRIPT = str(ROOT / "code/gr1_gcn/train_families.py")

jobs = []
jobs.append(("cx_s42", ["--out", "results/gr1_era_20261209/cx_ho_gene", "--seed", "42", "--external"]))
for h in (7, 2026):
    jobs.append((f"cx_s{h}", ["--out", f"results/gr1_era_20261209/cx_ho_gene_s{h}", "--seed", str(h)]))
for n in (50, 100, 200, 400):
    for h in (42, 7, 2026):
        jobs.append((f"cz_n{n}_s{h}", ["--out", f"results/gr1_era_20261209/cz_n{n}_s{h}", "--seed", str(h), "--ntrain", str(n)]))
for h in (2026090, 2026091, 2026092, 2026093, 2026094):
    jobs.append((f"dc_{h}", ["--out", f"results/gr1_era_20261209/dc_chia_{h}", "--seed", "42",
                             "--splits", f"results/gr1_era_20261209/dc_chia/splits_{h}.json"]))


def run(job):
    name, extra = job
    with open(LOG / f"{name}.txt", "w", encoding="utf-8") as fh:
        rc = subprocess.run([PY, SCRIPT, "--threads", "2"] + extra, stdout=fh, stderr=subprocess.STDOUT,
                            cwd=str(ROOT)).returncode
    (LOG / f"{name}.rc").write_text(str(rc))
    return name, rc


with ThreadPoolExecutor(max_workers=5) as ex:
    for name, rc in ex.map(run, jobs):
        print(name, "rc", rc, flush=True)
print("HET HANG DOI", flush=True)
