"""Dot FU, HAU NGHIEM (viet sau khi thay ket qua): cac ban ghi lech serovar co o sai giong serovar nao, va o sai cua chung la gi;
kiem gia thuyet hai ban ghi canh nhau 590.12899 va 590.12900 bi trao bo gen.

  /c/Python313/python.exe -P code/gr1_era/part_fu_hau_nghiem.py > results/lech_ban_ghi_20261228/part_fu_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lech_ban_ghi_20261228"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 220)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
keys = [str(k) for k in Ye.index]
HSD = ROOT / "results/dong_20261227/ho_so"
B = np.stack([np.unpackbits(np.load(HSD / f"{k}.npz")["co"])[:200_000] for k in keys]).astype(np.float32)
n = B.sum(axis=1); sv = np.array([SV.get(k, "") for k in keys])
W = pd.read_csv(ROOT / "results/doc_tho_20261224/giai_phau_moi_o_sai.csv", dtype=str)
W = W[W.cohort == "ngoai"]
G = pd.read_csv(OUT / "fu_bo_gen.csv", dtype={"bo_gen": str})
dich = G[G.lech & G.o_sai].bo_gen.tolist() + ["590.12900"]
for k in dich:
    i = keys.index(k)
    d = (n[i] + n - 2 * (B @ B[i])) / B.shape[1]; d[i] = np.inf
    o = np.argsort(d)[:10]
    ms = pd.Series(sv[o]).value_counts()
    cells = W[W.bo_gen == k][["thuoc", "chieu", "loai"]].to_dict("records")
    lb = {dr: (Ye.at[k, dr] if k in Ye.index.astype(str) else None) for dr in K.PRIMARY if dr in Ye.columns}
    print(f"\n== {k} | ghi {SV.get(k, '')} | {int(n[i])} k-mer | 10 gan nhat: {ms.to_dict()} | gan nhat {keys[o[0]]} ({sv[o[0]]}, {int(round(d[o[0]] * 200000))} k-mer khac)")
    print(f"   allele: {ALS.get(k, '')}")
    print(f"   nhan bay thuoc: { {a: (None if pd.isna(b) else int(b)) for a, b in lb.items()} }")
    print(f"   o sai: {cells}")
i, j = keys.index("590.12899"), keys.index("590.12900")
dij = (n[i] + n[j] - 2 * float(B[i] @ B[j])) / B.shape[1]
print(f"\nkhoang cach 590.12899 va 590.12900: {int(round(dij * 200000))} k-mer khac")
