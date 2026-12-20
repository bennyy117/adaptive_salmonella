"""Dot FT, HAU NGHIEM (viet sau khi thay ket qua): bo gen Z nao xa moi bo gen cung serovar, va no gan serovar nao nhat; ti le nen cua chuyen ay o Q, P.

  /c/Python313/python.exe -P code/gr1_era/part_ft_hau_nghiem.py > results/dong_20261227/part_ft_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/dong_20261227"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 220)
T = pd.read_csv(OUT / "bang_ft.csv", dtype=str)
HS = {p.stem: np.load(p) for p in (OUT / "ho_so").glob("*.npz")}
B = np.stack([np.unpackbits(HS[k]["co"])[:200_000].astype(np.float32) for k in T.bo_gen])
n = B.sum(axis=1)
Dm = (n[:, None] + n[None, :] - 2 * (B @ B.T)) / B.shape[1]
np.fill_diagonal(Dm, np.inf)
T["so_kmer_co"] = n.astype(int)
T["contig"] = [int(HS[k]["contig"]) for k in T.bo_gen]; T["do_dai"] = [int(HS[k]["do_dai"]) for k in T.bo_gen]
cung = []
for i in range(len(T)):
    m = (T.serovar == T.serovar[i]).to_numpy().copy(); m[i] = False
    cung.append(float(Dm[i, m].min()) if m.any() else np.nan)
T["d_cung_serovar_gan_nhat"] = cung
nn = np.argsort(Dm, axis=1)[:, :5]
T["serovar_gan_nhat"] = [T.serovar[nn[i, 0]] for i in range(len(T))]
T["d_gan_nhat_moi_serovar"] = [float(Dm[i, nn[i, 0]]) for i in range(len(T))]
T["da_so_5_gan_nhat"] = [pd.Series(T.serovar[nn[i]].to_list()).value_counts().index[0] for i in range(len(T))]
T.to_csv(OUT / "ft_hau_nghiem.csv", index=False)
print("khoang cach toi bo gen cung serovar gan nhat, theo nhom (phan vi 50, 90, 99, lon nhat):")
for g, q in T.groupby("nhom"):
    v = q.d_cung_serovar_gan_nhat.dropna()
    print(f"  {g}: n {len(v)} | {np.percentile(v, [50, 90, 99]).round(4).tolist()} | lon nhat {v.max():.4f} | so bo gen xa hon 0,05: {int((v > 0.05).sum())}")
print("\nmoi bo gen xa bo gen cung serovar gan nhat hon 0,05:")
cols = ["bo_gen", "serovar", "nhom", "so_kmer_co", "contig", "do_dai", "d_cung_serovar_gan_nhat", "serovar_gan_nhat", "d_gan_nhat_moi_serovar", "da_so_5_gan_nhat"]
print(T[T.d_cung_serovar_gan_nhat > 0.05][cols].to_string(index=False))
print("\nbo gen Z:"); print(T[T.nhom == "Z"][cols].to_string(index=False))
from scipy.stats import fisher_exact  # noqa: E402
xa = T.d_cung_serovar_gan_nhat > 0.05
a = int((xa & (T.nhom == "Z")).sum()); b = int((T.nhom == "Z").sum()) - a; c = int((xa & (T.nhom != "Z")).sum()); d = int((T.nhom != "Z").sum()) - c
print(f"\nbo gen xa serovar cua chinh minh: Z {a} tren {a + b}, Q va P {c} tren {c + d} | Fisher mot phia p {fisher_exact([[a, b], [c, d]], alternative='greater')[1]:.3f}")
for k in ("590.12900", "590.12643"):
    i = int(T.index[T.bo_gen == k][0]); o = np.argsort(Dm[i])[:3]
    print(f"{k} ({T.serovar[i]}, {T.so_kmer_co[i]} k-mer): gan nhat " + "; ".join(f"{T.bo_gen[j]} ({T.serovar[j]}, {T.nhom[j]}, {T.so_kmer_co[j]} k-mer, {int(round(Dm[i, j] * 200000))} k-mer khac)" for j in o))
