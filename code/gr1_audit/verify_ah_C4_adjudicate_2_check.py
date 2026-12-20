# -*- coding: utf-8 -*-
"""Phan xu C4 (AH9), phan 2: kiem lai chinh cac phep tinh cua phan 1 va lam min con so 'dung'.

  /c/Python313/python.exe code/gr1_audit/verify_ah_C4_adjudicate_2_check.py \
      > results/gr1_audit_20261208/verify_ah_C4_adjudicate_2_check_console.txt

Doc bang o do phan 1 ghi ra (verify_ah_C4_adjudicate_cells.csv; da doi chieu trung tung gia tri voi
ah_cum_khang.csv cua ban goc va ah_lineage_cells.csv cua kiem toan).

  A. Thu quy hoach dong (p chinh xac cua tong hang) bang liet ke vet can tren vi du nho, va bang mo phong.
  B. Phep Mann Whitney muc BO GEN co giu dung muc sai lam loai I khong (cung phep hoan vi khoi nhu phan 1).
  C. Chay them hoan vi de uoc luong p hieu chuan cua thong ke muc O cua ban goc (phan 1 chi cho can tren).
  D. Theo tung thuoc: trong mot thuoc moi bo gen chi gop mot o, nen khong con lap bo gen.
"""
import itertools
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, norm, rankdata

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250)
GOC = Path(__file__).resolve().parents[2]
RA = GOC / "results/gr1_audit_20261208"
T0 = time.time()

D = pd.read_csv(RA / "verify_ah_C4_adjudicate_cells.csv")
D2 = D[D.loai.isin(["khong_gene", "co_gene"])].reset_index(drop=True)
kg = D2[D2.loai == "khong_gene"].ti_le.values
cg = D2[D2.loai == "co_gene"].ti_le.values
P_O = float(mannwhitneyu(kg, cg, alternative="less").pvalue)
print(f"bang o: {len(D2)} o ({len(kg)} khong gene, {len(cg)} co gene); p muc o = {P_O:.3g}")


def dem_tong_hang(hang2, k):
    """dp[s] = so tap con co k phan tu ma tong hang nhan doi bang s."""
    S = int(np.sort(hang2)[-k:].sum())
    dp = np.zeros((k + 1, S + 1))
    dp[0, 0] = 1.0
    for w in hang2:
        for j in range(k, 0, -1):
            dp[j, w:] += dp[j - 1, :S + 1 - w]
    return dp[k]


# ------------------------------------------------------------------ A
print("\n" + "=" * 100)
print("A. THU QUY HOACH DONG")
rng = np.random.default_rng(3)
ok = True
for lan in range(5):
    v = np.round(rng.random(13), 1)                      # co hoa
    h2 = np.rint(2 * rankdata(v)).astype(int)
    k = 4
    dp = dem_tong_hang(h2, k)
    vet = np.zeros(len(dp))
    for tap in itertools.combinations(range(len(v)), k):
        vet[int(h2[list(tap)].sum())] += 1
    ok &= bool((dp == vet).all())
print(f"  5 vi du nho (13 chon 4, co hoa), so voi liet ke vet can: trung khit = {ok}")

a = D2[D2.loai == "khong_gene"].groupby("genome").ti_le.mean()
b = D2[D2.loai == "co_gene"].groupby("genome").ti_le.mean()
gia_tri = np.concatenate([a.values, b.values])
nA, nT = len(a), len(gia_tri)
hang = rankdata(gia_tri)
h2 = np.rint(2 * hang).astype(int)
dp = dem_tong_hang(h2, nA)
tong = math.comb(nT, nA)
qs = int(h2[:nA].sum())
p_cx = dp[:qs + 1].sum() / tong
print(f"  du lieu that: {nA} trong {nT} khoi; tong hang nhan doi quan sat {qs}; p chinh xac = {p_cx:.4g}")
# so voi mo phong o cac nguong vua phai
B = 2_000_000
tong_mp = np.empty(B)
vt = 0
while vt < B:
    lo = min(50000, B - vt)
    chon = np.argpartition(rng.random((lo, nT)), nA, axis=1)[:, :nA]
    tong_mp[vt:vt + lo] = h2[chon].sum(axis=1)
    vt += lo
for q in (1e-2, 1e-3, 1e-4, 1e-5):
    cdf = np.cumsum(dp) / tong
    nguong = int(np.searchsorted(cdf, q, side="right") - 1)   # tong lon nhat co cdf <= q
    print(f"    nguong tong <= {nguong}: quy hoach dong {cdf[nguong]:.4g}; mo phong {B:,} lan {(tong_mp <= nguong).mean():.4g}")
print(f"    so lan mo phong co tong <= quan sat: {int((tong_mp <= qs).sum())} tren {B:,} (ky vong {p_cx * B:.3f})")

# ------------------------------------------------------------------ B
print("\n" + "=" * 100)
print("B. MANN WHITNEY MUC BO GEN (14 so voi 125 gia tri) CO GIU MUC SAI LAM LOAI I KHONG")
_, dem = np.unique(gia_tri, return_counts=True)
tie = float((dem ** 3 - dem).sum())
nB = nT - nA
sd = math.sqrt(nA * nB / 12.0 * ((nT + 1) - tie / (nT * (nT - 1))))
U = tong_mp / 2.0 - nA * (nA + 1) / 2.0
p_mp = norm.cdf((U - nA * nB / 2.0 + 0.5) / sd)
p_qs = float(norm.cdf((qs / 2.0 - nA * (nA + 1) / 2.0 - nA * nB / 2.0 + 0.5) / sd))
print(f"  p tiem can quan sat (tu viet) = {p_qs:.3g}; scipy = {mannwhitneyu(a.values, b.values, alternative='less').pvalue:.3g}")
for q in (0.05, 0.01, 0.001, 1e-4):
    print(f"    danh nghia {q:g}: thuc te {(p_mp < q).mean():.4g}  (ti so {(p_mp < q).mean() / q:.2f})")
print("  -> o muc bo gen phep kiem dung muc (ti so quanh 1), khac han phep kiem muc o (phan 1: 17 lan o 0,001; 780 lan o 1e-6)")

# ------------------------------------------------------------------ C
print("\n" + "=" * 100)
print("C. P HIEU CHUAN CUA THONG KE MUC O CUA BAN GOC, hoan vi nhan giua 139 khoi (bo gen x nhom)")
gt = D2.ti_le.values
hg = rankdata(gt)
_, dm = np.unique(gt, return_counts=True)
TIE = float((dm ** 3 - dm).sum())
NN = len(gt)
ma, vtk = np.unique((D2.genome + "|" + D2.loai).values, return_inverse=True)
m_k = np.bincount(vtk).astype(float)
r_k = np.bincount(vtk, weights=hg)
laA = np.array([x.endswith("|khong_gene") for x in ma])
soA = int(laA.sum())


def z_tu_tong(n1, R1):
    n2 = NN - n1
    return (R1 - n1 * (n1 + 1) / 2.0 - n1 * n2 / 2.0 + 0.5) / np.sqrt(n1 * n2 / 12.0 * ((NN + 1) - TIE / (NN * (NN - 1))))


z_qs = float(z_tu_tong(m_k[laA].sum(), r_k[laA].sum()))
print(f"  z quan sat = {z_qs:.4f} -> p = {norm.cdf(z_qs):.3g} (phai bang {P_O:.3g})")
rng = np.random.default_rng(20261210)
TONG, GIOI_HAN = 60_000_000, 420.0
da, trung, z_min = 0, 0, 0.0
t1 = time.time()
while da < TONG and time.time() - t1 < GIOI_HAN:
    chon = np.argpartition(rng.random((50000, len(ma))), soA, axis=1)[:, :soA]
    z = z_tu_tong(m_k[chon].sum(axis=1), r_k[chon].sum(axis=1))
    trung += int((z <= z_qs + 1e-12).sum())
    z_min = min(z_min, float(z.min()))
    da += 50000
tren = -math.log(0.05) / da if trung == 0 else float("nan")
print(f"  {da:,} lan hoan vi trong {time.time() - t1:.0f} giay: so lan thong ke <= quan sat = {trung}; "
      f"uoc luong p hieu chuan = {(trung + 1) / (da + 1):.3g}; z nho nhat gap {z_min:.4f} (p muc o {norm.cdf(z_min):.3g})")
if trung == 0:
    print(f"  khong lan nao -> can tren 95% cua p hieu chuan = {tren:.3g}")
else:
    # khoang Poisson chinh xac 95%
    from scipy.stats import chi2
    lo_ = chi2.ppf(0.025, 2 * trung) / 2 / da
    hi_ = chi2.ppf(0.975, 2 * (trung + 1)) / 2 / da
    print(f"  khoang 95% (Poisson) cua p hieu chuan: [{lo_:.3g}; {hi_:.3g}]")
print(f"  so voi p muc o {P_O:.3g}: lech khoang {math.log10(max((trung + 1) / (da + 1), 1e-300) / P_O):.1f} bac thap phan")

# ------------------------------------------------------------------ D
print("\n" + "=" * 100)
print("D. THEO TUNG THUOC (moi bo gen gop dung mot o trong mot thuoc)")
rows = []
for d, sub in D2.groupby("thuoc"):
    x = sub[sub.loai == "khong_gene"]
    y = sub[sub.loai == "co_gene"]
    assert sub.genome.is_unique
    rows.append(dict(thuoc=d, n_kg=len(x), n_cg=len(y), cum_kg=x.cum.nunique(), cum_cg=y.cum.nunique(),
                     tv_kg=round(float(x.ti_le.median()), 4), tv_cg=round(float(y.ti_le.median()), 4),
                     lon_nhat_kg=round(float(x.ti_le.max()), 4),
                     p_mot_phia=float(mannwhitneyu(x.ti_le, y.ti_le, alternative="less").pvalue) if len(x) else np.nan,
                     san=1 / math.comb(len(x) + len(y), len(x))))
print(pd.DataFrame(rows).to_string(index=False, float_format=lambda v: f"{v:.3g}"))
print(f"\nthoi gian chay: {time.time() - T0:.0f} giay")
