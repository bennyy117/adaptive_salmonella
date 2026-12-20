"""Dem thu bon muoi ba, HAU NGHIEM, mo ta: cap tra doi (bo gen cua A la serovar ghi cua B va nguoc lai) trong vong nam vi tri, so voi hoan vi.

  /c/Python313/python.exe -P code/gr1_era/part_gd_hau_nghiem.py > results/quet_du_an_20261231/part_gd_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/quet_du_an_20261231"
sys.stdout.reconfigure(encoding="utf-8")
R = pd.read_csv(OUT / "gd_luot.csv", dtype=str).reset_index(drop=True)
sv = R.sv.fillna("").values; ss = R.st_sv.fillna("").values; lib = R.library_name.fillna("").values
W = 5


def cap_tra_doi(ss_):
    out = []
    for i in range(len(R)):
        if not ss_[i] or not sv[i] or ss_[i] == sv[i]:
            continue
        for j in range(i + 1, min(len(R), i + W + 1)):
            if ss_[j] and sv[j] and ss_[j] != sv[j] and ss_[i] == sv[j] and ss_[j] == sv[i]:
                out.append((i, j))
    return out


obs = cap_tra_doi(ss)
print(f"cap tra doi trong vong {W} vi tri: {len(obs)}")
for i, j in obs:
    print(f"  {R.run_accession[i]} ({lib[i]}, ghi {sv[i]}, bo gen {ss[i]})  <->  {R.run_accession[j]} ({lib[j]}, ghi {sv[j]}, bo gen {ss[j]}), cach {j - i}")
rng = np.random.default_rng(2026)
# Phep hoan vi dau tien (xao kieu bo gen giua moi luot danh gia duoc) pha vo su khop cua 97 phan tram luot nen khong dung duoc; giu lai so lieu de minh bach.
ev = np.flatnonzero(ss != "")
dem = []
for _ in range(500):
    s2 = ss.copy(); s2[ev] = rng.permutation(ss[ev])
    dem.append(len(cap_tra_doi(s2)))
print(f"[khong dung] xao kieu bo gen giua moi luot: trung binh {np.mean(dem):.2f}")
BO = {f"SRR{i}" for i in range(3664702, 3664715)}
ngoai = [(i, j) for i, j in obs if R.run_accession[i] not in BO and R.run_accession[j] not in BO]
print(f"cap tra doi ngoai bo da biet: {len(ngoai)}")
tr = np.flatnonzero((ss != "") & (sv != "") & (ss != sv))
# Gia thuyet khong A: giu vi tri va serovar ghi cua cac luot trai MLST, xao kieu bo gen giua chinh cac luot ay
demA = []
for _ in range(2000):
    s2 = ss.copy(); s2[tr] = rng.permutation(ss[tr])
    demA.append(len([(i, j) for i, j in cap_tra_doi(s2) if R.run_accession[i] not in BO and R.run_accession[j] not in BO]))
demA = np.array(demA)
print(f"A, xao kieu bo gen giua {len(tr)} luot trai MLST: trung binh {demA.mean():.2f}, phan vi 99 {np.quantile(demA, 0.99):.0f}, ti le tu {len(ngoai)} cap {(demA >= len(ngoai)).mean():.4f}")
# Gia thuyet khong B: giu cap (ghi, bo gen) cua moi luot trai MLST, doi cho chung toi vi tri ngau nhien trong cac luot danh gia duoc
ev2 = np.flatnonzero((ss != "") & (sv != ""))
demB = []
for _ in range(2000):
    sv2, ss2 = sv.copy(), ss.copy()
    vt = rng.choice(ev2, len(tr), replace=False)
    goc_sv, goc_ss = sv[tr].copy(), ss[tr].copy()
    ss2[tr] = sv[tr]   # cho cu tro thanh luot khop
    sv2[vt], ss2[vt] = goc_sv, goc_ss
    c = 0
    for i in vt:
        for j in vt:
            if 0 < j - i <= W and ss2[i] == sv2[j] and ss2[j] == sv2[i] and ss2[i] != sv2[i] and ss2[j] != sv2[j]:
                c += 1
    demB.append(c)
demB = np.array(demB)
print(f"B, doi cho cac luot trai MLST toi vi tri ngau nhien: trung binh {demB.mean():.3f}, ti le tu {len(ngoai)} cap {(demB >= len(ngoai)).mean():.4f}")
