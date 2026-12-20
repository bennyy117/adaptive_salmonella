"""Dot FU, HAU NGHIEM: quy tac lech serovar thu hai (da so serovar trong 10 bo gen gan nhat khac serovar ghi trong ban ghi), vi quy tac da chot
(khoang cach toi bo gen cung serovar gan nhat) bi che khi hai ban ghi cung lech dung canh nhau.

  /c/Python313/python.exe -P code/gr1_era/part_fu_da_so.py > results/lech_ban_ghi_20261228/part_fu_da_so_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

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
ds = []
for a in range(0, len(keys), 400):
    D = (n[a:a + 400, None] + n[None, :] - 2 * (B[a:a + 400] @ B.T)) / B.shape[1]
    for r in range(D.shape[0]):
        D[r, a + r] = np.inf
    o = np.argsort(D, axis=1)[:, :10]
    for r in range(D.shape[0]):
        ds.append(pd.Series(sv[o[r]]).value_counts().index[0])
G = pd.read_csv(OUT / "fu_bo_gen.csv", dtype={"bo_gen": str}).set_index("bo_gen").loc[keys].reset_index()
G["da_so"] = ds
G["lech_da_so"] = (G.da_so != G.serovar) | (G.so_kmer < 100_000)
G.to_csv(OUT / "fu_da_so.csv", index=False)
print(f"quy tac da so: {int(G.lech_da_so.sum())} ban ghi lech tren {len(G)} | trung quy tac da chot: {int((G.lech_da_so & G.lech).sum())} | "
      f"chi quy tac da so: {int((G.lech_da_so & ~G.lech).sum())} | chi quy tac da chot: {int((~G.lech_da_so & G.lech).sum())}")
for nhan, df in (("moi bo gen", G), ("bo Z", G[~G.Z])):
    a = int((df.o_sai & df.lech_da_so).sum()); b = int((df.o_sai & ~df.lech_da_so).sum()); c = int((~df.o_sai & df.lech_da_so).sum()); d = int((~df.o_sai & ~df.lech_da_so).sum())
    o_, p_ = fisher_exact([[a, b], [c, d]], alternative="greater")
    print(f"{nhan}: lech o bo gen co o sai {a}/{a + b}, khong co {c}/{c + d} | OR {o_:.2f} | p {p_:.5f}")
print("\nbo gen co o sai ma lech theo quy tac da so:")
print(G[G.o_sai & G.lech_da_so][["bo_gen", "serovar", "da_so", "so_kmer", "d_cung_serovar", "Z"]].to_string(index=False))
W = pd.read_csv(ROOT / "results/doc_tho_20261224/giai_phau_moi_o_sai.csv", dtype=str)
W = W[W.cohort == "ngoai"]
lech_ds = set(G[G.lech_da_so].bo_gen); lech_ct = set(G[G.lech].bo_gen)
print(f"\no sai ngoai: {len(W)} | nam o bo gen lech theo quy tac da chot: {int(W.bo_gen.isin(lech_ct).sum())} | theo quy tac da so: {int(W.bo_gen.isin(lech_ds).sum())}")
print("theo chieu, quy tac da so:", W[W.bo_gen.isin(lech_ds)].chieu.value_counts().to_dict())
