"""Hang doi dot DG: ban chi co nut ho gene, gop bang TONG, ba hat.

  /c/Python313/python.exe code/gr1_era/chay_dg.py
"""
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOG = ROOT / "results/gr1_era_20261209/chay_dg"
LOG.mkdir(parents=True, exist_ok=True)
PY = r"C:\Python313\python.exe"
SCRIPT = str(ROOT / "code/gr1_gcn/train_families.py")
for h in (42, 7, 2026):
    extra = ["--external"] if h == 42 else []
    with open(LOG / f"dg_s{h}.txt", "w", encoding="utf-8") as fh:
        rc = subprocess.run([PY, SCRIPT, "--threads", "2", "--pool", "sum", "--seed", str(h),
                             "--out", f"results/gr1_era_20261209/dg_tong{'' if h == 42 else f'_s{h}'}"] + extra,
                            stdout=fh, stderr=subprocess.STDOUT, cwd=str(ROOT)).returncode
    (LOG / f"dg_s{h}.rc").write_text(str(rc))
    print("dg", h, "rc", rc, flush=True)
print("HET HANG DOI DG", flush=True)
