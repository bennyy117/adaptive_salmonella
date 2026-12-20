"""Hang doi dem thu hai muoi tu: dot DR, GCN voi nut allele, ba hat."""
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOG = ROOT / "results/gr1_era_20261211/chay"
LOG.mkdir(parents=True, exist_ok=True)
PY = r"C:\Python313\python.exe"
SC = str(ROOT / "code/gr1_gcn/train_families.py")
jobs = [(f"dr_s{h}", ["--features", "allele", "--seed", str(h),
                      "--out", f"results/gr1_era_20261211/dr_allele{'' if h == 42 else f'_s{h}'}"]
         + (["--external"] if h == 42 else [])) for h in (42, 7, 2026)]


def run(job):
    name, extra = job
    with open(LOG / f"{name}.txt", "w", encoding="utf-8") as fh:
        rc = subprocess.run([PY, SC, "--threads", "2"] + extra, stdout=fh, stderr=subprocess.STDOUT,
                            cwd=str(ROOT)).returncode
    (LOG / f"{name}.rc").write_text(str(rc))
    return name, rc


with ThreadPoolExecutor(max_workers=3) as ex:
    for name, rc in ex.map(run, jobs):
        print(name, "rc", rc, flush=True)
print("HET HANG DOI DEM 24", flush=True)
