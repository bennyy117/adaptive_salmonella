"""Dem thu sau muoi hai: cham GX1 toi GX4 theo PREREGISTRATION_GX.md.
Hieu ung thoi ky (2015 va 2016 so voi 2017 toi 2022) tren o bo sot, phan tang theo vung NARMS.
Mantel Haenszel va Breslow Day dung lai nguyen cach tinh cua part_gv.py.

  /c/Python313/python.exe -P code/gr1_era/part_gx.py > results/theo_vung_20270120/part_gx_console.txt
"""
import sys
from math import erfc, sqrt
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/theo_vung_20270120"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 240)

X, Y, s, nodet = K.load_internal()
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
print(f"bo gen noi bo: {len(X)} | thuoc: {THUOC}")

# mot dong moi o (bo gen, thuoc) co nhan kháng, danh dau o bo sot
dong = []
for d in THUOC:
    fams = [f for f in K.CN.FAM_DRUG.get(d, []) if f in X.columns]
    goi = X[fams].to_numpy().max(axis=1) > 0 if fams else np.zeros(len(X), bool)
    y = Y[d].to_numpy()
    for i, g in enumerate(X.index):
        if y[i] == 1.0:            # nhan la khang (I da gop hoac bo theo load_internal)
            dong.append((g, d, bool(not goi[i])))
O = pd.DataFrame(dong, columns=["bo_gen", "thuoc", "bo_sot"])
meta = s[["Region Name", "year"]].rename(columns={"Region Name": "vung"})
O = O.join(meta, on="bo_gen")
O["som"] = O.year.isin([2015, 2016])
O.to_csv(OUT / "gx_o.csv", index=False)
print(f"o co nhan khang: {len(O)} | o bo sot: {int(O.bo_sot.sum())}")
print("\nthoi ky, khong phan tang:")
tho = O.groupby("som").bo_sot.agg(["sum", "count"])
print(tho.to_string())
a0 = int(tho.loc[True, "sum"]); b0 = int(tho.loc[True, "count"]) - a0
c0 = int(tho.loc[False, "sum"]); d0 = int(tho.loc[False, "count"]) - c0
or_tho = (a0 * d0) / (b0 * c0) if b0 * c0 else float("inf")
print(f"  som {a0}/{a0 + b0} | muon {c0}/{c0 + d0} | ti so chenh tho {or_tho:.3f}")

bang = []
for v, d in O.groupby("vung"):
    a = int((d.som & d.bo_sot).sum()); b = int(d.som.sum()) - a
    c = int((~d.som & d.bo_sot).sum()); e = int((~d.som).sum()) - c
    bang.append(dict(tang=v, o_som=a + b, o_muon=c + e, a=a, b=b, c=c, d=e, bo_sot=a + c))
B = pd.DataFrame(bang).sort_values("tang")
B["dung"] = (B.o_som >= 1) & (B.o_muon >= 1) & (B.bo_sot >= 1)
B.to_csv(OUT / "gx_tang.csv", index=False)
print(f"\ntong tang: {len(B)} | tang dung duoc: {int(B.dung.sum())}")
print(B.to_string(index=False))

kq = {}
U = B[B.dung].copy()
if len(U) < 5:
    print("\nduoi nam tang dung duoc: theo luat rong, GX1 toi GX4 khong phai phep thu")
    kq = {k: "KHONG PHAI PHEP THU" for k in ("GX1", "GX2", "GX3", "GX4")}
else:
    a, b, c, d = (U.a.values.astype(float), U.b.values.astype(float),
                  U.c.values.astype(float), U.d.values.astype(float))
    n = a + b + c + d
    R_ = a * d / n; S_ = b * c / n
    mh = R_.sum() / S_.sum()
    P = (a + d) / n; Q = (b + c) / n
    var = ((P * R_).sum() / (2 * R_.sum() ** 2) + ((P * S_ + Q * R_).sum()) / (2 * R_.sum() * S_.sum())
           + (Q * S_).sum() / (2 * S_.sum() ** 2))
    se = sqrt(var); kc = np.exp(np.log(mh) + np.array([-1.96, 1.96]) * se)
    E = (a + b) * (a + c) / n
    V = (a + b) * (c + d) * (a + c) * (b + d) / (n ** 2 * (n - 1))
    z = (abs(a.sum() - E.sum()) - 0.5) / sqrt(V.sum())
    p_mh = erfc(z / sqrt(2)) / 2 if a.sum() > E.sum() else 1 - erfc(z / sqrt(2)) / 2
    print(f"\nGX1: ti so chenh Mantel Haenszel {mh:.3f} (khoang 95 phan tram {kc[0]:.3f} toi {kc[1]:.3f}) "
          f"| z {z:.3f} | p mot phia {p_mh:.4f}")
    print(f"     so tang dung: {len(U)} | o som {int(U.o_som.sum())} | o muon {int(U.o_muon.sum())} "
          f"| o bo sot trong do {int(U.bo_sot.sum())}")
    kq["GX1"] = "DAT" if (mh > 1 and p_mh < 0.05) else "TRUOT"
    print(f"GX2: ti so chenh tho {or_tho:.3f} | Mantel Haenszel {mh:.3f} -> "
          f"{'nho hon' if mh < or_tho else 'khong nho hon'}")
    kq["GX2"] = "DAT" if mh < or_tho else "TRUOT"
    X2 = 0.0
    for i in range(len(U)):
        n1, n2 = a[i] + b[i], c[i] + d[i]; m1 = a[i] + c[i]; N = n[i]
        A = mh - 1.0
        if abs(A) < 1e-9:
            ae = n1 * m1 / N
        else:
            B2 = -(mh * (n1 + m1) + (N - n1 - m1))
            C2 = mh * n1 * m1
            disc = max(B2 * B2 - 4 * A * C2, 0.0)
            ae = (-B2 - sqrt(disc)) / (2 * A)
            if ae < max(0.0, n1 + m1 - N) or ae > min(n1, m1):
                ae = (-B2 + sqrt(disc)) / (2 * A)
        be = n1 - ae; ce = m1 - ae; de = N - n1 - m1 + ae
        with np.errstate(divide="ignore", invalid="ignore"):
            v = 1.0 / (1.0 / ae + 1.0 / be + 1.0 / ce + 1.0 / de)
        if np.isfinite(v) and v > 0:
            X2 += (a[i] - ae) ** 2 / v
    p_bd = float(chi2.sf(X2, len(U) - 1))
    print(f"GX3: Breslow Day chi binh phuong {X2:.3f} ({len(U) - 1} bac tu do) | p {p_bd:.4f}")
    kq["GX3"] = "DAT" if p_bd >= 0.05 else "TRUOT"
    U = U.assign(ti_som=U.a / U.o_som, ti_muon=U.c / U.o_muon)
    U = U.assign(or_tang=[(a[i] * d[i]) / (b[i] * c[i]) if b[i] * c[i] > 0 else np.inf for i in range(len(U))])
    khong_nho_hon = int((U.ti_som >= U.ti_muon).sum())
    print(f"GX4: tang co ti le o bo sot thoi ky som khong nho hon thoi ky muon: {khong_nho_hon} tren {len(U)}")
    kq["GX4"] = "DAT" if khong_nho_hon >= 6 else "TRUOT"
    print(U[["tang", "o_som", "o_muon", "a", "c", "ti_som", "ti_muon", "or_tang"]].to_string(index=False))
    U.to_csv(OUT / "gx_tang_dung.csv", index=False)

# phu: don vi bo gen (bo gen co it nhat mot o bo sot / bo gen co it nhat mot o khang)
G = O.groupby("bo_gen").agg(bo_sot=("bo_sot", "max"), som=("som", "first"), vung=("vung", "first"))
print("\nphu, don vi bo gen (khong phai phep thu, bao kem):")
gb = G.groupby("som").bo_sot.agg(["sum", "count"])
print(gb.to_string())
pg = []
for v, d in G.groupby("vung"):
    a = int((d.som & d.bo_sot).sum()); b = int(d.som.sum()) - a
    c = int((~d.som & d.bo_sot).sum()); e = int((~d.som).sum()) - c
    pg.append(dict(vung=v, bg_som=a + b, bg_muon=c + e, a=a, c=c))
print(pd.DataFrame(pg).to_string(index=False))

print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gx_ket_qua.csv", header=["ket_qua"])
