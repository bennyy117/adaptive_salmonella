"""Dot CP: ket qua cua CF va CL co dung khi doi hat khong (dem thu hai muoi mot).

  /c/Python313/python.exe code/gr1_era/part_cp.py > results/gr1_era_20261208/part_cp_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CP.md. So trung binh dien tich ROC tap kiem nam thuoc giua hat 42 va hat 7.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.stdout.reconfigure(encoding="utf-8")
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
rows = []
for nm, a, b in (("CF", "cf_identity", "cf_identity_seed7"), ("CL", "cl_identity_amr", "cl_identity_amr_seed7")):
    for d in GD:
        p42 = OUT / a / f"{d}_test_predictions.csv"; p7 = OUT / b / f"{d}_test_predictions.csv"
        if not p7.exists():
            continue
        g42 = pd.read_csv(p42).set_index("genome_id"); g7 = pd.read_csv(p7).set_index("genome_id").reindex(g42.index)
        assert (g42.y == g7.y).all()
        f1 = lambda g: (lambda tp, fp, fn: 2 * tp / max(2 * tp + fp + fn, 1))(int(((g.probability >= .5) & (g.y == 1)).sum()),
                                                                              int(((g.probability >= .5) & (g.y == 0)).sum()),
                                                                              int(((g.probability < .5) & (g.y == 1)).sum()))
        rows.append(dict(mo_hinh=nm, thuoc=d, auc_42=roc_auc_score(g42.y, g42.probability), auc_7=roc_auc_score(g7.y, g7.probability),
                         f1_42=f1(g42), f1_7=f1(g7)))
if not rows:
    sys.exit("chua thuoc nao xong")
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "cp_hai_hat.csv", index=False)
pd.set_option("display.width", 200)
print(T.round(4).to_string(index=False))
print("\n" + "=" * 30, "cham du doan")
for nm, ten, nguong in (("CL", "CP1", 0.02), ("CF", "CP2", 0.03)):
    q = T[T.mo_hinh == nm]
    if len(q) < 5:
        print(f"{ten}: {nm} hat 7 chua xong du nam thuoc ({len(q)}/5)"); continue
    dm = q.auc_7.mean() - q.auc_42.mean()
    print(f"{ten} du doan: {nm} hat 7 trong vong {nguong} cua hat 42 -> {q.auc_42.mean():.4f} va {q.auc_7.mean():.4f}, chenh {dm:+.4f} -> "
          f"{'dat' if abs(dm) <= nguong else 'TRUOT'}")
