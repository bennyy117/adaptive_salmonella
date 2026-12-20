"""Dem thu nam muoi: cham GK1, GK2 theo PREREGISTRATION_GK.md (cap bu giua o bo sot trong allele va o bao nham noi bo, theo so mau).

  /c/Python313/python.exe -P code/gr1_era/part_gk.py > results/cap_noi_bo_20270107/part_gk_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, _ = C.load()
W = pd.read_csv(ROOT / "results/doc_tho_20261224/giai_phau_moi_o_sai.csv", dtype=str)
Wn = W[W.cohort == "noi"]
B = pd.read_csv(ROOT / "results/gr1_era_20261223/bang_21_bo_gen.csv", dtype=str)
M = B[B.nhom_ngan == "A"].genome.tolist()
F = sorted(Wn[Wn.chieu == "bao nham"].bo_gen.unique())
print(f"M (trong allele, bo sot): {len(M)} | F (co o bao nham): {len(F)} | o bao nham: {int((Wn.chieu == 'bao nham').sum())}")
mm = s["Specimen ID"].str.extract(r"^(\d{4}AM)-(\d+)$")
pre = dict(zip(s.index, mm[0])); num = dict(zip(s.index, pd.to_numeric(mm[1])))
bo_sot = {g: set(Wn[(Wn.bo_gen == g) & (Wn.chieu == "bo sot")].thuoc) for g in M}
bao_nham = {g: set(Wn[(Wn.bo_gen == g) & (Wn.chieu == "bao nham")].thuoc) for g in F}
print("F:", [(s.at[g, "Specimen ID"], sorted(bao_nham[g])) for g in F])


def dem(vitri):
    """vitri: {F: (tien to, so)}; tra ve tap M co cap bu."""
    co = set()
    for m in M:
        for f in F:
            p, n = vitri[f]
            if p == pre[m] and abs(n - num[m]) <= 2 and (bo_sot[m] & bao_nham[f]):
                co.add(m)
    return co


obs = dem({f: (pre[f], num[f]) for f in F})
print(f"M co cap bu (quan sat): {len(obs)} -> {[s.at[m, 'Specimen ID'] for m in obs]}")
rng = np.random.default_rng(2026)
theo_nam = {}
for g in s.index:
    theo_nam.setdefault(pre[g], []).append(num[g])
null = []
for _ in range(10_000):
    vt = {f: (pre[f], theo_nam[pre[f]][rng.integers(len(theo_nam[pre[f]]))]) for f in F}
    null.append(len(dem(vt)))
null = np.array(null)
p = float((null >= len(obs)).mean())
print(f"hoan vi: trung binh {null.mean():.3f}, ti le lan dat tu {len(obs)}: {p:.4f}")
kq = {"GK1": "DAT" if len(obs) >= 1 else "TRUOT", "GK2": "DAT" if p < 0.05 else "TRUOT"}
print("TONG KET:", kq)
pd.Series(kq).to_csv(ROOT / "results/cap_noi_bo_20270107/gk_ket_qua.csv", header=["ket_qua"])
