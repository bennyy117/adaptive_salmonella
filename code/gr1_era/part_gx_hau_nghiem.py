"""MO TA HAU NGHIEM cho dem thu sau muoi hai (dot GX). Khong doi diem nao cua GX1 toi GX4.

Cau hoi: phep chinh dem theo O, ma 38 o bo sot chi dua tren 21 bo gen, nen cac o cua cung mot bo gen khong doc lap
va khoang tin cua phep chinh hep hon thuc te. Lam lai o don vi BO GEN, va kem mot phep hoan vi khong gia dinh gi.

  /c/Python313/python.exe -P code/gr1_era/part_gx_hau_nghiem.py > results/theo_vung_20270120/part_gx_hau_nghiem_console.txt
"""
import sys
from math import erfc, sqrt
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/theo_vung_20270120"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 240)
print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")

O = pd.read_csv(OUT / "gx_o.csv", dtype={"bo_gen": str})
O["bo_sot"] = O.bo_sot.astype(bool)
O["som"] = O.year.isin([2015, 2016])
print(f"o co nhan khang: {len(O)} | o bo sot: {int(O.bo_sot.sum())} | "
      f"bo gen co o khang: {O.bo_gen.nunique()} | bo gen co o bo sot: {O[O.bo_sot].bo_gen.nunique()}")


def mh(B):
    a, b, c, d = (B.a.values.astype(float), B.b.values.astype(float), B.c.values.astype(float), B.d.values.astype(float))
    n = a + b + c + d
    R_ = a * d / n; S_ = b * c / n
    m = R_.sum() / S_.sum()
    P = (a + d) / n; Q = (b + c) / n
    var = ((P * R_).sum() / (2 * R_.sum() ** 2) + ((P * S_ + Q * R_).sum()) / (2 * R_.sum() * S_.sum())
           + (Q * S_).sum() / (2 * S_.sum() ** 2))
    se = sqrt(var); kc = np.exp(np.log(m) + np.array([-1.96, 1.96]) * se)
    E = (a + b) * (a + c) / n
    V = (a + b) * (c + d) * (a + c) * (b + d) / (n ** 2 * (n - 1))
    z = (abs(a.sum() - E.sum()) - 0.5) / sqrt(V.sum())
    p = erfc(z / sqrt(2)) / 2 if a.sum() > E.sum() else 1 - erfc(z / sqrt(2)) / 2
    X2 = 0.0
    for i in range(len(B)):
        n1 = a[i] + b[i]; m1 = a[i] + c[i]; N = n[i]
        A = m - 1.0
        if abs(A) < 1e-9:
            ae = n1 * m1 / N
        else:
            B2 = -(m * (n1 + m1) + (N - n1 - m1)); C2 = m * n1 * m1
            disc = max(B2 * B2 - 4 * A * C2, 0.0)
            ae = (-B2 - sqrt(disc)) / (2 * A)
            if ae < max(0.0, n1 + m1 - N) or ae > min(n1, m1):
                ae = (-B2 + sqrt(disc)) / (2 * A)
        be = n1 - ae; ce = m1 - ae; de = N - n1 - m1 + ae
        with np.errstate(divide="ignore", invalid="ignore"):
            v = 1.0 / (1.0 / ae + 1.0 / be + 1.0 / ce + 1.0 / de)
        if np.isfinite(v) and v > 0:
            X2 += (a[i] - ae) ** 2 / v
    return m, kc, z, p, X2, float(chi2.sf(X2, len(B) - 1))


def bang(df, don_vi):
    rows = []
    for v, d in df.groupby("vung"):
        a = int((d.som & d.bo_sot).sum()); b = int(d.som.sum()) - a
        c = int((~d.som & d.bo_sot).sum()); e = int((~d.som).sum()) - c
        rows.append(dict(tang=v, som=a + b, muon=c + e, a=a, b=b, c=c, d=e, bo_sot=a + c))
    B = pd.DataFrame(rows).sort_values("tang")
    B["dung"] = (B.som >= 1) & (B.muon >= 1) & (B.bo_sot >= 1)
    print(f"\n=== don vi {don_vi}: {int(B.dung.sum())} tang dung duoc")
    print(B.to_string(index=False))
    U = B[B.dung]
    if len(U) < 2:
        print("  khong du tang"); return None
    m, kc, z, p, X2, p_bd = mh(U)
    print(f"  Mantel Haenszel {m:.3f} (95 phan tram {kc[0]:.3f} toi {kc[1]:.3f}) | z {z:.3f} | p mot phia {p:.4f}")
    print(f"  Breslow Day chi binh phuong {X2:.3f} ({len(U) - 1} bac tu do) | p {p_bd:.4f}")
    return m, kc, p, p_bd


# 1. don vi bo gen: bo gen co it nhat mot o bo sot / bo gen co it nhat mot o khang
G = (O.groupby("bo_gen").agg(bo_sot=("bo_sot", "max"), som=("som", "first"), vung=("vung", "first")).reset_index())
kq_o = bang(O, "O (phep chinh cua GX, de doi chieu)")
kq_g = bang(G, "BO GEN (moi bo gen dem mot lan)")

# 2. phep hoan vi o don vi bo gen: xao nhan thoi ky trong tung vung
print("\n=== Phep hoan vi o don vi bo gen: xao nhan thoi ky BEN TRONG tung vung, 200.000 lan")
rng = np.random.default_rng(20270120)
vung_dung = [v for v, d in G.groupby("vung") if d.som.any() and (~d.som).any() and d.bo_sot.any()]
U = G[G.vung.isin(vung_dung)].copy()
that = 0.0
cac_vung = []
for v, d in U.groupby("vung"):
    s = d.som.to_numpy(); f = d.bo_sot.to_numpy()
    cac_vung.append((s, f))
    that += (s & f).sum()
dem = 0
N = 200_000
for _ in range(N):
    tong = 0
    for s, f in cac_vung:
        tong += (rng.permutation(s) & f).sum()
    dem += int(tong >= that)
print(f"  so bo gen 'thoi ky som va co o bo sot' that: {int(that)} | p hoan vi {dem / N:.5f} ({dem} tren {N})")

# 3. chi lo hoi cuu: tach thoi ky khoi 'do tre giai trinh tu'
print("\n=== Doi chieu: bo gen theo vung, chi trong thoi ky som (khong phai phep thu)")
print(G[G.som].groupby("vung").agg(bo_gen=("bo_gen", "size"), co_o_bo_sot=("bo_sot", "sum")).to_string())
print("\nxong")
