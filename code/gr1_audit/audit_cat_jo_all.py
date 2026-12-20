"""Chay lan luot nam script kiem toan cat_jo va ghi mot console gop.

  /c/Python313/python.exe code/gr1_audit/audit_cat_jo_all.py

Ghi: results/gr1_audit_20261208/cat_jo_console.txt (gop) va cat_jo_<n>_console.txt (tung phan).
Thu tu bat buoc: phan 2 phai chay truoc phan 4 va 5 (chung doc cat_jo_c6_cells.csv, cat_jo_c7_cells.csv, cat_jo_c8_*.csv).
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "results/gr1_audit_20261208"
OUT.mkdir(parents=True, exist_ok=True)
parts = []
for i in range(1, 6):
    r = subprocess.run([sys.executable, str(HERE / f"audit_cat_jo_{i}.py")], cwd=str(HERE), capture_output=True)
    txt = r.stdout.decode("utf-8", errors="replace").replace("\r\n", "\n")
    err = r.stderr.decode("utf-8", errors="replace").replace("\r\n", "\n")
    (OUT / f"cat_jo_{i}_console.txt").write_text(txt, encoding="utf-8", newline="\n")
    (OUT / f"cat_jo_{i}_stderr.txt").write_text(err, encoding="utf-8", newline="\n")
    parts.append(f"{'#' * 110}\n# audit_cat_jo_{i}.py  (ma thoat {r.returncode})\n{'#' * 110}\n{txt}")
    print(f"audit_cat_jo_{i}.py: ma thoat {r.returncode}, {len(txt.splitlines())} dong, stderr {len(err)} ky tu")
(OUT / "cat_jo_console.txt").write_text("\n".join(parts), encoding="utf-8", newline="\n")
print("da ghi", OUT / "cat_jo_console.txt")
