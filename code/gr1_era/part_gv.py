"""Dem thu sau muoi mot: cham GV1 toi GV4 theo PREREGISTRATION_GV.md. Phan tang theo du an, Mantel Haenszel va Breslow Day tu viet.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gv.py > results/trong_du_an_20270118/part_gv_console.txt
"""
import sys
from math import erfc, sqrt
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/trong_du_an_20270118"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)
R = pd.read_csv(ROOT / "results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})
D = R[R.du == True].copy()  # noqa: E712
D["co_o_sai"] = D.co_o_sai.astype(bool)
D["tang"] = D.bioproject.fillna("(trong)")
D["trai"] = (D.nhom == "trai").astype(int)
bang = []
for t, d in D.groupby("tang"):
    a = int(((d.trai == 1) & d.co_o_sai).sum()); b = int((d.trai == 1).sum()) - a
    c = int(((d.trai == 0) & d.co_o_sai).sum()); e = int((d.trai == 0).sum()) - c
    bang.append(dict(tang=t, trai=a + b, khop=c + e, a=a, b=b, c=c, d=e))
B = pd.DataFrame(bang)
B["dung"] = (B.trai >= 5) & (B.khop >= 5)
B.to_csv(OUT / "gv_tang.csv", index=False)
print(f"tong tang: {len(B)} | tang dung duoc (tu 5 ban ghi moi ben): {int(B.dung.sum())}")
print(B.sort_values("trai", ascending=False).head(14).to_string(index=False))
U = B[B.dung].copy()
kq = {}
if len(U) < 4 or U.trai.sum() < 60:
    print("\nkhong du theo quy tac rong")
    kq = {k: "KHONG PHAI PHEP THU" for k in ("GV1", "GV2", "GV3", "GV4")}
else:
    a, b, c, d = U.a.values.astype(float), U.b.values.astype(float), U.c.values.astype(float), U.d.values.astype(float)
    n = a + b + c + d
    R_ = a * d / n; S_ = b * c / n
    mh = R_.sum() / S_.sum()
    # Robins Breslow Greenland cho sai so chuan cua log(OR)
    P = (a + d) / n; Q = (b + c) / n
    var = ((P * R_).sum() / (2 * R_.sum() ** 2) + ((P * S_ + Q * R_).sum()) / (2 * R_.sum() * S_.sum())
           + (Q * S_).sum() / (2 * S_.sum() ** 2))
    se = sqrt(var); kc = np.exp(np.log(mh) + np.array([-1.96, 1.96]) * se)
    # kiem dinh Mantel Haenszel (hieu chinh lien tuc)
    E = (a + b) * (a + c) / n
    V = (a + b) * (c + d) * (a + c) * (b + d) / (n ** 2 * (n - 1))
    z = (abs(a.sum() - E.sum()) - 0.5) / sqrt(V.sum())
    p_mh = erfc(z / sqrt(2)) / 2 if a.sum() > E.sum() else 1 - erfc(z / sqrt(2)) / 2
    print(f"\nGV1: ti so chenh Mantel Haenszel {mh:.3f} (khoang 95 phan tram {kc[0]:.3f} toi {kc[1]:.3f}) | z {z:.3f} | p mot phia {p_mh:.4f}")
    print(f"     so tang dung: {len(U)} | ban ghi trai trong do {int(U.trai.sum())} | ban ghi khop {int(U.khop.sum())}")
    kq["GV1"] = "DAT" if (mh > 1 and p_mh < 0.05) else "TRUOT"
    print(f"GV2: ti so chenh tho cua dem 51 la 1,92 | Mantel Haenszel {mh:.3f} -> {'nho hon' if mh < 1.92 else 'khong nho hon'}")
    kq["GV2"] = "DAT" if mh < 1.92 else "TRUOT"
    # Breslow Day (khong hieu chinh Tarone)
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
    print(f"GV3: Breslow Day chi binh phuong {X2:.3f} ({len(U) - 1} bac tu do) | p {p_bd:.4f}")
    kq["GV3"] = "DAT" if p_bd >= 0.05 else "TRUOT"
    U = U.assign(or_tang=[(a[i] * d[i]) / (b[i] * c[i]) if b[i] * c[i] > 0 else np.inf for i in range(len(U))])
    tren = int((U.or_tang > 1).sum()); duoi = int((U.or_tang < 1).sum())
    print(f"GV4: tang co ti so chenh tren 1: {tren} | duoi 1: {duoi} | bang 1 hoac khong tinh duoc: {len(U) - tren - duoi}")
    print(U[["tang", "trai", "khop", "a", "c", "or_tang"]].sort_values("trai", ascending=False).to_string(index=False))
    kq["GV4"] = "DAT" if tren > duoi else "TRUOT"
    U.to_csv(OUT / "gv_tang_dung.csv", index=False)
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gv_ket_qua.csv", header=["ket_qua"])
