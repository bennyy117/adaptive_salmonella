"""Doi chieu dem 38 va 39: in cac con so tong ket ma deck 98 trich."""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
for n in (38.0, 39.0):
    q = d[d.night == n]; g = q[q.outcome.isin(["dat", "truot"])]
    print(f"dem {int(n)}: {len(q)} du doan, {len(g)} phep thu that, {int((g.outcome == 'truot').sum())} truot, tin tb {g.confidence.mean():.2f}")
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"dem 2 toi 39: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot")
