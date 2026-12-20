"""Hang doi dot DI: bo mot serovar ra ngoai, huan luyen tren cohort ngoai, hai thuoc AMP va CHL."""
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOG = ROOT / "results/gr1_era_20261209/chay_di"
LOG.mkdir(parents=True, exist_ok=True)
PY = r"C:\Python313\python.exe"
SCRIPT = str(ROOT / "code/gr1_gcn/train_external_loso.py")
SERO = ["Anatum", "Enteritidis", "Heidelberg", "Infantis", "Kentucky", "Montevideo", "Newport", "Saintpaul"]
jobs = [(d, s) for d in ("AMP", "CHL") for s in SERO]


def run(job):
    d, s = job
    with open(LOG / f"di_{d}_{s}.txt", "w", encoding="utf-8") as fh:
        rc = subprocess.run([PY, SCRIPT, "--threads", "1", "--drugs", d, "--serovars", s,
                             "--out", "results/gr1_era_20261209/di_loso"],
                            stdout=fh, stderr=subprocess.STDOUT, cwd=str(ROOT)).returncode
    (LOG / f"di_{d}_{s}.rc").write_text(str(rc))
    return f"{d} {s}", rc


with ThreadPoolExecutor(max_workers=4) as ex:
    for name, rc in ex.map(run, jobs):
        print(name, "rc", rc, flush=True)
print("HET HANG DOI DI", flush=True)
