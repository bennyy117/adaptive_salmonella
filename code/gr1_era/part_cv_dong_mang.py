"""Phan lam sau cua dot CV: cac ho gene di cung nhau the nao trong cohort noi bo (dem thu hai muoi mot).

  /c/Python313/python.exe code/gr1_era/part_cv_dong_mang.py > results/gr1_era_20261208/part_cv_dong_mang_console.txt

Giai thich vi sao phep bo tung nut khong tach duoc floR o CHL: moi bo gen mang floR deu mang tet.
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()
X, Y, s, _ = K.load_internal()
rows = []
for a in ("floR", "cat", "cmlA", "blaCMY", "blaCARB"):
    if a not in X.columns:
        continue
    ma = X[a] > 0
    for b in ("tet", "sul", "aadA", "blaCARB", "blaCMY", "floR"):
        if b == a or b not in X.columns:
            continue
        rows.append(dict(ho=a, cung_mang=b, n_ho=int(ma.sum()), n_cung=int((ma & (X[b] > 0)).sum()),
                         ti_le=float((X[b] > 0)[ma].mean()) if ma.any() else float("nan")))
T = pd.DataFrame(rows)
T.round(4).to_csv(ROOT / "results/gr1_era_20261208/cv_dong_mang.csv", index=False)
pd.set_option("display.width", 200)
print(T.round(4).to_string(index=False))
f = X["floR"] > 0
print(f"\nso bo gen mang floR: {int(f.sum())}; trong do mang tet: {int((f & (X['tet'] > 0)).sum())}; mang sul: {int((f & (X['sul'] > 0)).sum())}")
print("nguong cua tep chot truoc CT2 (de phep soat so tim duoc): 0.10")
