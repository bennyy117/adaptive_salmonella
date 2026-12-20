"""Hang doi dem thu hai muoi ba: dot DK (luu checkpoint), DL (bo ngau nhien ho gene), DN (duong cong co).

  /c/Python313/python.exe code/gr1_era/chay_dem23.py
"""
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOG = ROOT / "results/gr1_era_20261210/chay"
LOG.mkdir(parents=True, exist_ok=True)
PY = r"C:\Python313\python.exe"
SC = str(ROOT / "code/gr1_gcn/train_external_loso.py")
SERO = ["Anatum", "Enteritidis", "Heidelberg", "Infantis", "Kentucky", "Montevideo", "Newport", "Saintpaul"]
jobs = []
# DK: chay lai hai o cua dot DI co luu checkpoint
for d in ("CHL", "AMP"):
    jobs.append((f"dk_{d}_Infantis", ["--drugs", d, "--serovars", "Infantis", "--save-model",
                                      "--out", "results/gr1_era_20261210/dk_ckpt"]))
# DL: bo ngau nhien 0,3, muoi sau o
for d in ("AMP", "CHL"):
    for s in SERO:
        jobs.append((f"dl_{d}_{s}", ["--drugs", d, "--serovars", s, "--drop", "0.3",
                                     "--out", "results/gr1_era_20261210/dl_drop"]))
# DN: duong cong co, chi AMP
for n in (100, 250, 500, 1000):
    for s in SERO:
        jobs.append((f"dn_{n}_{s}", ["--drugs", "AMP", "--serovars", s, "--ntrain", str(n),
                                     "--out", f"results/gr1_era_20261210/dn_n{n}"]))


def run(job):
    name, extra = job
    with open(LOG / f"{name}.txt", "w", encoding="utf-8") as fh:
        rc = subprocess.run([PY, SC, "--threads", "1"] + extra, stdout=fh, stderr=subprocess.STDOUT,
                            cwd=str(ROOT)).returncode
    (LOG / f"{name}.rc").write_text(str(rc))
    return name, rc


with ThreadPoolExecutor(max_workers=6) as ex:
    for name, rc in ex.map(run, jobs):
        print(name, "rc", rc, flush=True)
print("HET HANG DOI DEM 23", flush=True)
