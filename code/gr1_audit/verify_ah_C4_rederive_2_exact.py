# -*- coding: utf-8 -*-
# verify_ah_C4_rederive_2_exact.py
# Tiep verify_ah_C4_rederive_1_units.py: p CHINH XAC o muc bo gen (quy hoach dong tren tong hang),
# hoan vi nhieu lan hon cho thong ke muc o, va giai thich vi sao phep hoan vi cua kiem toan vien ra 2e-4 toi 4e-4.
# Doc bang o do chinh tep 1 ghi ra (verify_ah_C4_rederive_1_cells.csv), khong doc tep cua ban goc hay cua kiem toan vien.
import sys, os, math, time
import numpy as np
import pandas as pd
from scipy.stats import rankdata, mannwhitneyu, norm

sys.stdout.reconfigure(encoding="utf-8")
R = "C:/Users/naryl/Downloads/salmonella/salmonella/"
OUT = R + "results/gr1_audit_20261208/"
t0 = time.time()
AB = pd.read_csv(OUT + "verify_ah_C4_rederive_1_cells.csv")
A = AB[AB.nhom == "khong_gene"]; B = AB[AB.nhom == "co_gene"]
assert len(A) == 29 and len(B) == 491
N = len(AB)


def p_chinh_xac_tong_hang(v, laA):
    """So tap con co |A| phan tu trong M don vi co tong hang giua <= quan sat, chia C(M, |A|). So nguyen lon, chinh xac."""
    M = len(v); m = int(laA.sum())
    r2 = np.rint(rankdata(v) * 2).astype(int)           # hang giua nhan 2 de thanh so nguyen
    Wq = int(r2[laA].sum()); Smax = int(np.sort(r2)[-m:].sum())
    cnt = [np.zeros(Smax + 1, dtype=object) for _ in range(m + 1)]
    for k in range(m + 1):
        cnt[k][:] = 0
    cnt[0][0] = 1
    for i in range(M):
        r = int(r2[i])
        for k in range(min(i + 1, m), 0, -1):
            cnt[k][r:] = cnt[k][r:] + cnt[k - 1][:Smax + 1 - r]
    tong = int(sum(cnt[m])); assert tong == math.comb(M, m)
    cuc = int(sum(cnt[m][:Wq + 1]))
    return cuc, tong, cuc / tong


print("=" * 100)
print("PHAN 6. p chinh xac muc bo gen (don vi = khoi bo gen x nhom, 14 so voi 125)")
print("=" * 100)
blk = AB.groupby(["spec", "nhom"]).agg(n_o=("rate", "size"), tv=("rate", "median"), tb=("rate", "mean"),
                                         nho=("rate", "min"), lon=("rate", "max"), cum=("cum", "first")).reset_index()
laA = (blk.nhom == "khong_gene").values
print(f"so khoi: {len(blk)} | khong gene {int(laA.sum())} | co gene {int((~laA).sum())}")
for cot, ten in (("tv", "trung vi cac o cua bo gen"), ("tb", "trung binh cac o cua bo gen"), ("lon", "o cao nhat cua bo gen")):
    cuc, tong, p = p_chinh_xac_tong_hang(blk[cot].values, laA)
    pa = mannwhitneyu(blk[cot][laA], blk[cot][~laA], alternative="less", method="asymptotic").pvalue
    print(f"  tom tat = {ten}: p hoan vi CHINH XAC cua tong hang = {cuc} / {tong} = {p:.3g} | tiem can = {pa:.3g}")
# bo bo gen lai 2016AM-3908 (co mat o ca hai nhom) cho sach
for cot in ("tv",):
    b2 = blk[blk.spec != "2016AM-3908"]
    la2 = (b2.nhom == "khong_gene").values
    cuc, tong, p = p_chinh_xac_tong_hang(b2[cot].values, la2)
    print(f"  bo bo gen co mat o ca hai nhom ({int(la2.sum())} so voi {int((~la2).sum())}), tom tat = tv: p chinh xac = {p:.3g}")
# gop cac bo gen khong gene co so hieu mau lien nhau (cach nhau khong qua 2, cung nam) thanh mot su kien
kg = blk[laA].copy()
kg["nam"] = kg.spec.str.slice(0, 4); kg["so"] = kg.spec.str.extract(r"-(\d+)$")[0].astype(int)
kg = kg.sort_values(["nam", "so"]).reset_index(drop=True)
sk = [0]
for i in range(1, len(kg)):
    sk.append(sk[-1] + (0 if (kg.nam[i] == kg.nam[i - 1] and kg.so[i] - kg.so[i - 1] <= 2) else 1))
kg["su_kien"] = sk
print("  bo gen khong gene va su kien (so hieu mau lien nhau gop lai):")
print(kg[["spec", "cum", "n_o", "tv", "su_kien"]].to_string(index=False))
ev = kg.groupby("su_kien").tv.max().values                      # lay gia tri cao nhat cua su kien (bat loi nhat)
v2 = np.concatenate([ev, blk.tv[~laA].values]); la2 = np.r_[np.ones(len(ev), bool), np.zeros(int((~laA).sum()), bool)]
cuc, tong, p = p_chinh_xac_tong_hang(v2, la2)
print(f"  gop thanh {len(ev)} su kien so voi {int((~laA).sum())} bo gen co gene: p chinh xac = {p:.3g}")

print()
print("=" * 100)
print("PHAN 7. Thong ke muc o (tong hang cua 29 so voi 491 o), nhung hoan vi nhan theo khoi bo gen: 40 trieu lan")
print("=" * 100)
hang = rankdata(AB.rate.values)
_, dem = np.unique(AB.rate.values, return_counts=True)
sua = 1 - (dem ** 3 - dem).sum() / (N ** 3 - N)
AB["hang"] = hang
kb = AB.groupby(["spec", "nhom"]).agg(Rb=("hang", "sum"), nb=("hang", "size")).reset_index()
lA = (kb.nhom == "khong_gene").values; Rb = kb.Rb.values; nb = kb.nb.values; M = len(kb); mA = int(lA.sum())


def z_tu(W, nA):
    return (W - nA * (N + 1) / 2.0) / np.sqrt(nA * (N - nA) * (N + 1) / 12.0 * sua)


z_qs = z_tu(Rb[lA].sum(), nb[lA].sum())
rng = np.random.default_rng(8122026)
LAN = 40_000_000; KHUC = 200_000; trung = 0; zmin = 0.0
for _ in range(LAN // KHUC):
    idx = np.argpartition(rng.random((KHUC, M), dtype=np.float32), mA, axis=1)[:, :mA]
    z = z_tu(Rb[idx].sum(axis=1), nb[idx].sum(axis=1))
    trung += int((z <= z_qs + 1e-12).sum()); zmin = min(zmin, float(z.min()))
print(f"z quan sat = {z_qs:.3f}; z nho nhat gap trong {LAN:,} lan hoan vi = {zmin:.3f}")
print(f"so lan z <= quan sat: {trung} -> p = {(trung + 1) / (LAN + 1):.3g} (can tren 95% neu 0 lan trung: {3 / LAN:.2g})")

print()
print("=" * 100)
print("PHAN 8. Vi sao phep hoan vi cua kiem toan vien ra 2e-4 toi 4e-4: thong ke la TRUNG VI GOP cua nhom")
print("=" * 100)
per_blk = {k: v.rate.values for k, v in AB.groupby(["spec", "nhom"])}
keys = list(per_blk.keys()); iA = [i for i, k in enumerate(keys) if k[1] == "khong_gene"]
obs_blk = float(np.median(np.concatenate([per_blk[keys[i]] for i in iA])))
per_g = {k: v.rate.values for k, v in AB.groupby("spec")}
gk = sorted(per_g.keys()); gA = sorted(set(A.spec))
obs_g = float(np.median(np.concatenate([per_g[k] for k in gA])))
print(f"trung vi gop cua 29 o khong gene (dung nhom): {obs_blk:.4f} | neu gop ca 6 o co gene cua 2016AM-3908 vao: {obs_g:.4f} ({sum(len(per_g[k]) for k in gA)} o)")
rng = np.random.default_rng(20261208)
LAN8 = 200_000; c1 = c2 = 0
vals_b = [per_blk[k] for k in keys]; vals_g = [per_g[k] for k in gk]
for _ in range(LAN8):
    pick = rng.choice(len(keys), size=len(iA), replace=False)
    c1 += np.median(np.concatenate([vals_b[j] for j in pick])) <= obs_blk + 1e-12
    pick = rng.choice(len(gk), size=len(gA), replace=False)
    c2 += np.median(np.concatenate([vals_g[j] for j in pick])) <= obs_g + 1e-12
print(f"hoan vi {LAN8:,} lan, thong ke = trung vi gop:")
print(f"  theo khoi (139 khoi, quan sat {obs_blk:.4f}): {c1} lan -> p = {(c1 + 1) / (LAN8 + 1):.3g}")
print(f"  theo bo gen nhu kiem toan vien (138 bo gen, quan sat {obs_g:.4f}): {c2} lan -> p = {(c2 + 1) / (LAN8 + 1):.3g}")
print("  trung vi gop chi doi hoi mot nua so o cua nhom nam o dong nhay, nen no yeu hon tong hang; ca hai deu hop le.")

print()
print("=" * 100)
print("PHAN 9. Trong cung mot cum: hai loai o co khac nhau khong")
print("=" * 100)
for c in sorted(set(A.cum)):
    a = A[A.cum == c]; b = B[B.cum == c]
    if len(b):
        chung = sorted(set(a.drug) & set(b.drug))
        cung = all(abs(a[a.drug == dr].rate.iloc[0] - b[b.drug == dr].rate.iloc[0]) < 1e-12 for dr in chung)
        print(f"  cum {c}: khong gene {len(a)} o ({a.spec.nunique()} bo gen) tv {a.rate.median():.4f} | co gene {len(b)} o ({b.spec.nunique()} bo gen) tv {b.rate.median():.4f}"
              f" | thuoc chung {chung}: ti le bang nhau tung thuoc = {cung}")
    else:
        print(f"  cum {c}: khong gene {len(a)} o tv {a.rate.median():.4f} | khong co o co gene")
ab2 = AB[AB.cum.isin([174, 219])]
a = ab2[ab2.nhom == "khong_gene"].rate; b = ab2[ab2.nhom == "co_gene"].rate
print(f"  chi hai cum lon 174 va 219: khong gene n={len(a)} tv={a.median():.4f} | co gene n={len(b)} tv={b.median():.4f}"
      f" | Mann Whitney mot phia (khong gene thap hon) p = {mannwhitneyu(a, b, alternative='less').pvalue:.3g}")
print(f"\nxong, {time.time() - t0:.0f} giay")
