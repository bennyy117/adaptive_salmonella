"""Doi chieu dem thu ba muoi sau: in cac con so tong ket ma deck 96 trich."""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
q = d[d.night == 36.0]; g = q[q.outcome.isin(["dat", "truot"])]
print(f"dem 36: {len(q)} du doan, {len(g)} phep thu that, {int((g.outcome == 'truot').sum())} truot, tin tb {g.confidence.mean():.1f}, "
      f"truot ky vong {(1 - g.confidence / 100).sum():.2f}")
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"dem 2 toi 36: {len(a)} du doan da cham, {int((a.outcome == 'khong_phai_phep_thu').sum())} khong phai phep thu, "
      f"{len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot")
G = pd.read_csv(ROOT / "results/ban_thao_q1/hinh_4_data.csv")
print(G[G.cells > 0].to_string(index=False))
