"""Hang doi dot DF: chay lai CL (co nut protein) tren hai phep chia moi cua dot DC.

  /c/Python313/python.exe code/gr1_era/chay_df.py
"""
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOG = ROOT / "results/gr1_era_20261209/chay_df"
LOG.mkdir(parents=True, exist_ok=True)
PY = r"C:\Python313\python.exe"
SCRIPT = str(ROOT / "code/gr1_gcn/train_identity_amr.py")
jobs = [(f"df_{h}_{d}", h, d) for h in (2026093, 2026094) for d in ("AMP", "AUG", "AXO", "CHL", "FOX")]


def run(job):
    name, h, d = job
    with open(LOG / f"{name}.txt", "w", encoding="utf-8") as fh:
        rc = subprocess.run([PY, SCRIPT, "--threads", "2", "--drugs", d, "--seed", "42",
                             "--out", f"results/gr1_era_20261209/df_cl_chia_{h}",
                             "--splits", f"results/gr1_era_20261209/dc_chia/splits_{h}.json"],
                            stdout=fh, stderr=subprocess.STDOUT, cwd=str(ROOT)).returncode
    (LOG / f"{name}.rc").write_text(str(rc))
    return name, rc


with ThreadPoolExecutor(max_workers=5) as ex:
    for name, rc in ex.map(run, jobs):
        print(name, "rc", rc, flush=True)
print("HET HANG DOI DF", flush=True)
