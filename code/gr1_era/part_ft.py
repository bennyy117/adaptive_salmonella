"""Dot FT (dem thu ba muoi chin): dong cua nhom Z ngoai theo ho so k-mer nhiem sac the LT2 tren ban lap rap.

  /c/Python313/python.exe -P code/gr1_era/part_ft.py > results/dong_20261227/part_ft_console.txt

Moi dinh nghia chep tu results/dong_20261227/PREREGISTRATION_FT.md.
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
T = T[T.bo_gen.isin(HS)].reset_index(drop=True)
print(f"bo gen co ho so: {len(T)} tren 456 | theo nhom: {T.nhom.value_counts().to_dict()}")
B = np.stack([np.unpackbits(HS[k]["co"])[:200_000].astype(np.float32) for k in T.bo_gen])
print("so k-mer mau co mat moi bo gen: trung vi", int(np.median(B.sum(axis=1))), "| thap nhat", int(B.sum(axis=1).min()), "| cao nhat", int(B.sum(axis=1).max()))
rows = []; ser_rows = []
for s, g in T.groupby("serovar"):
    idx = g.index.to_numpy(); Bs = B[idx]
    n = Bs.sum(axis=1)
    Dm = (n[:, None] + n[None, :] - 2 * (Bs @ Bs.T)) / Bs.shape[1]
    nhom = g.nhom.to_numpy()
    pool = np.flatnonzero(np.isin(nhom, ["Q", "P"]))
    nnq = {}
    for i in range(len(idx)):
        cand = pool[pool != i]
        order = cand[np.argsort(Dm[i, cand], kind="stable")][:10]
        nnq[i] = int((nhom[order] == "Q").sum())
        rows.append(dict(bo_gen=g.bo_gen.iloc[i], serovar=s, nhom=nhom[i], nnq=nnq[i],
                         d_q_gan_nhat=float(Dm[i, [j for j in pool if j != i and nhom[j] == "Q"]].min()) if any(nhom[j] == "Q" and j != i for j in pool) else np.nan,
                         d_p_gan_nhat=float(Dm[i, [j for j in pool if j != i and nhom[j] == "P"]].min()) if any(nhom[j] == "P" and j != i for j in pool) else np.nan))
    mq = float(np.median([nnq[i] for i in range(len(idx)) if nhom[i] == "Q"])) if (nhom == "Q").any() else np.nan
    mp = float(np.median([nnq[i] for i in range(len(idx)) if nhom[i] == "P"])) if (nhom == "P").any() else np.nan
    ser_rows.append(dict(serovar=s, Q=int((nhom == "Q").sum()), P=int((nhom == "P").sum()), Z=int((nhom == "Z").sum()), trung_vi_nnq_Q=mq,
                         trung_vi_nnq_P=mp, phan_biet=bool(mq - mp >= 3) if not (np.isnan(mq) or np.isnan(mp)) else False, diem_giua=(mq + mp) / 2))
R = pd.DataFrame(rows); S = pd.DataFrame(ser_rows)
R.to_csv(OUT / "ft_nnq.csv", index=False); S.to_csv(OUT / "ft_serovar.csv", index=False)
print("\ntheo serovar:"); print(S.to_string(index=False))
Zr = R[R.nhom == "Z"].merge(S[["serovar", "phan_biet", "diem_giua"]], on="serovar")
Zr["giong_nhay"] = Zr.nnq <= Zr.diem_giua
print("\nbo gen Z:"); print(Zr.to_string(index=False))
print("\n" + "=" * 30 + " cham du doan")
if len(T) < 400:
    print(f"FT1 (tin 50): KHONG PHAI PHEP THU | {len(T)} bo gen"); print(f"FT3 (tin 45): KHONG PHAI PHEP THU | {len(T)} bo gen")
else:
    npb = int(S.phan_biet.sum())
    print(f"FT1 (tin 50): {'DAT' if npb >= 3 else 'TRUOT'} | {npb} serovar phan biet duoc: {S[S.phan_biet].serovar.tolist()}")
zp = Zr[Zr.phan_biet]
if len(zp) < 4:
    print(f"FT2 (tin 60): KHONG PHAI PHEP THU | {len(zp)} bo gen Z trong serovar phan biet duoc")
else:
    ti = float(zp.giong_nhay.mean())
    print(f"FT2 (tin 60): {'DAT' if ti >= 2 / 3 else 'TRUOT'} | {int(zp.giong_nhay.sum())} tren {len(zp)} bo gen Z giong chung nhay ({ti:.3f})")
if len(T) >= 400:
    rng = np.random.default_rng(2026)
    qby = {s: R[(R.serovar == s) & (R.nhom == "Q")].nnq.to_numpy() for s in R.serovar.unique()}
    mz = float(Zr.nnq.mean()); thap = 0
    for _ in range(1000):
        draw = [rng.choice(qby[s]) for s in Zr.serovar]
        thap += int(mz < np.mean(draw))
    print(f"FT3 (tin 45): {'DAT' if thap / 1000 >= 0.95 else 'TRUOT'} | trung binh NNQ cua Z {mz:.2f}; thap hon nhom Q rut khop o {thap} tren 1000 lan")
