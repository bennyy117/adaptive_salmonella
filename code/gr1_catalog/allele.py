"""Ma tran allele dung chung cho dem thu hai muoi tu (dot DQ, DR).

Dinh nghia chep tu results/gr1_era_20261211/PREREGISTRATION_DQ.md: mot cot cho moi allele co mat o it nhat
10 bo gen trong 3.685 bo gen cua hai cohort, bo mdsA va mdsB.
"""
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
NGUON = ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv"
BO = {"mdsA", "mdsB"}
NMIN = 10
_re = re.compile(r"=.*$")


def _tach(x):
    if not isinstance(x, str):
        return []
    return sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO)


def load():
    """Tra (X, cohort) voi X la bang 0/1, hang la khoa bo gen, cot la allele."""
    d = pd.read_csv(NGUON, dtype=str)
    als = d.AMR_genotypes.map(_tach)
    dem = Counter(a for v in als for a in v)
    cot = sorted(a for a, n in dem.items() if n >= NMIN)
    M = np.zeros((len(d), len(cot)), dtype=np.uint8)
    idx = {a: j for j, a in enumerate(cot)}
    for i, v in enumerate(als):
        for a in v:
            j = idx.get(a)
            if j is not None:
                M[i, j] = 1
    X = pd.DataFrame(M, index=d.key.astype(str), columns=cot)
    return X, pd.Series(d.cohort.values, index=X.index)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    X, c = load()
    print(f"ma tran allele: {X.shape[0]} bo gen, {X.shape[1]} cot allele (co mat o it nhat {NMIN} bo gen)")
    print(f"trung binh allele moi bo gen: {X.to_numpy().sum(1).mean():.2f}, "
          f"bo gen khong mang allele nao: {int((X.to_numpy().sum(1) == 0).sum())}")
    print("theo cohort:", c.value_counts().to_dict())
    print("\nmuoi allele hay gap nhat:", X.sum().sort_values(ascending=False).head(10).to_dict())
