"""Mo ta: gioi han phat hien vet cua phep soi doc tho dem 34 (doc ung ho mdsA cong mdsB tren moi kb o mot ban sao).

  /c/Python313/python.exe -P code/gr1_era/part_gioi_han_phat_hien.py > results/doc_tho_20261224/part_gioi_han_phat_hien_console.txt
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
vals = []
for d in ("results/doc_tho_20261222/ket_qua", "results/doc_tho_20261222/ket_qua_ngoai"):
    for p in (ROOT / d).glob("*.csv"):
        df = pd.read_csv(p); q = df[df.ho.isin(["mdsA", "mdsB"])]
        n = q.doc_ung_ho.sum(); L = q.do_dai.sum()
        if n >= 50:
            vals.append(n / L * 1000)
v = np.array(vals)
print(f"bo gen: {len(v)} | doc ung ho tren moi kb o mot ban sao: trung vi {np.median(v):.1f}, thap nhat {v.min():.1f}, phan vi 10 {np.percentile(v, 10):.1f}")
print(f"nguong vet 3 doc cho gene 1 kb: o bo gen trung vi phat hien duoc ti le te bao {3 / np.median(v):.4f}, o bo gen yeu nhat {3 / v.min():.4f}")
