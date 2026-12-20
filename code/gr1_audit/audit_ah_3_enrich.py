"""Kiem toan dot AH, phan 3: phep lam giau accessory (C6, du doan AH5) va 'suc phat hien'.

  /c/Python313/python.exe code/gr1_audit/audit_ah_3_enrich.py > results/gr1_audit_20261208/ah_3_enrich_console.txt

Tinh lai bang sieu boi vector hoa (khong goi fisher_exact tung cot nhu ban goc), roi:
  (1) lap lai dung giao thuc cua script goc (mot phia, doi chung la MOI bo gen nhay);
  (2) chay dung giao thuc DA CHOT TRUOC (hai phia, doi chung la bo gen nhay CUNG NAM);
  (3) mo rong ra ca 18.125 cot (ban goc chi kiem 4.073 cot co tan suat 1% toi 99%);
  (4) do suc phat hien that: can bao nhieu bo gen nhom A mang mot cot thi moi qua nguong; doi chung duong.
"""
import sys
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, hypergeom

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_ah_load as L  # noqa: E402

L.utf8()
g = L.nap_noi_bo()
X = L.nap_ho(g)
T = L.sau_lop(g)
CAT1 = L.danh_muc_sua()
Xacc, genes, _ = L.nap_accessory(g)
kt = set(T.index[T.nFN > 0])
la20 = np.array([k in kt for k in g.index])
nfam = X.sum(axis=1).values

freq = Xacc.mean(axis=0)
band = np.where((freq >= 0.01) & (freq <= 0.99))[0]
print(f"accessory: {Xacc.shape}; cot trong dai 1%-99%: {len(band)}; cot duoi 1%: {int((freq < 0.01).sum())}; cot tren 99%: {int((freq > 0.99).sum())}")
print(f"  mot cot muon vao dai phai co o it nhat {int(np.ceil(0.01 * len(g)))} bo gen va vang o it nhat {int(np.ceil(0.01 * len(g)))} bo gen")
ALPHA_BAND = 0.05 / len(band)
ALPHA_ALL = 0.05 / Xacc.shape[1]
print(f"  nguong Bonferroni: tren dai {ALPHA_BAND:.3g}; tren ca {Xacc.shape[1]} cot {ALPHA_ALL:.3g}")


def p_mot_phia(a1, b1, nA, nB):
    """P(X >= a1) sieu boi: lam giau o nhom A."""
    return hypergeom.sf(a1 - 1, nA + nB, a1 + b1, nA)


def p_hai_phia(a1, b1, nA, nB):
    """Fisher hai phia: tong xac suat cac bang khong 'co kha nang' hon bang quan sat."""
    N = nA + nB; K = a1 + b1
    pobs = hypergeom.pmf(a1, N, K, nA)
    tot = np.zeros(len(a1))
    for x in range(nA + 1):
        px = hypergeom.pmf(x, N, K, nA)
        tot += np.where(px <= pobs * (1 + 1e-7), px, 0.0)
    return np.minimum(tot, 1.0)


def kiem(A, B, cols, ten=""):
    nA, nB = int(A.sum()), int(B.sum())
    a1 = Xacc[A][:, cols].sum(axis=0).astype(int); b1 = Xacc[B][:, cols].sum(axis=0).astype(int)
    p1 = p_mot_phia(a1, b1, nA, nB)
    p2 = p_hai_phia(a1, b1, nA, nB)
    return dict(nA=nA, nB=nB, a1=a1, b1=b1, p1=p1, p2=p2)


NHOM = {}
for d in L.PRIMARY:
    c = g[f"{d}_c"].values
    r = L.luat(X, CAT1, d)
    NHOM[d] = dict(A=(c == "R") & la20 & ~r, B=(c == "S"), R_co_gene=(c == "R") & r)

# ------------------------------------------------------------------ (1) lap lai script goc
print("\n" + "=" * 100)
print("(1) LAP LAI GIAO THUC CUA part_ah.py: mot phia, B = moi bo gen nhay, cot trong dai")
rows = []
for d in L.PRIMARY:
    A, B = NHOM[d]["A"], NHOM[d]["B"]
    if A.sum() < 3:
        rows.append(dict(thuoc=d, nA=int(A.sum()), nB=int(B.sum()))); continue
    k = kiem(A, B, band)
    j = int(np.argmin(k["p1"]))
    # doi chieu mot cot bang fisher_exact cua scipy
    chk = fisher_exact([[k["a1"][j], k["nA"] - k["a1"][j]], [k["b1"][j], k["nB"] - k["b1"][j]]], alternative="greater")[1]
    rows.append(dict(thuoc=d, nA=k["nA"], nB=k["nB"], n_qua=int((k["p1"] < ALPHA_BAND).sum()), p_nho_nhat=float(k["p1"].min()),
                     cot=genes[band][j], a=int(k["a1"][j]), b=int(k["b1"][j]), scipy_p=chk,
                     p_tot_nhat=1 / comb(k["nA"] + k["nB"], k["nA"])))
E1 = pd.DataFrame(rows)
print(E1.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
print("   (ban goc: p nho nhat AMP 0,000171; CHL 0,008485; FIS 0,007892; TET 0,009015; 0 cot qua; p tot nhat 6,53e-28 toi 5,29e-09)")

# ------------------------------------------------------------------ (2) giao thuc da chot truoc
print("\n" + "=" * 100)
print("(2) GIAO THUC DA CHOT TRUOC (PREREGISTRATION_AH.md): Fisher HAI PHIA, doi chung la bo gen nhay CUNG NAM")
rows = []
yr = g.year.values
for d in L.PRIMARY:
    A, B = NHOM[d]["A"], NHOM[d]["B"]
    if A.sum() < 3:
        continue
    nam_A = sorted(set(yr[A]))
    Bn = B & np.isin(yr, nam_A)
    for ten, Bx in (("moi nam (nhu script goc)", B), (f"cung nam {nam_A}", Bn)):
        k = kiem(A, Bx, band)
        j2 = int(np.argmin(k["p2"]))
        rows.append(dict(thuoc=d, doi_chung=ten, nA=k["nA"], nB=k["nB"],
                         qua_mot_phia=int((k["p1"] < ALPHA_BAND).sum()), p1_min=float(k["p1"].min()),
                         qua_hai_phia=int((k["p2"] < ALPHA_BAND).sum()), p2_min=float(k["p2"].min()),
                         cot_p2=genes[band][j2], a=int(k["a1"][j2]), b=int(k["b1"][j2])))
    # phan tang theo nam: chi nam co ca A va B, hoan vi nhan trong nam cho thong ke tong a1 (mot phia) -> xap xi bang
    # tich chap sieu boi; o day chi bao so A moi nam de nguoi doc thay
    rows.append(dict(thuoc=d, doi_chung="(A theo nam: " + str(pd.Series(yr[A]).value_counts().sort_index().to_dict()) + ")"))
E2 = pd.DataFrame(rows)
print(E2.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

# ------------------------------------------------------------------ (3) ca 18.125 cot
print("\n" + "=" * 100)
print("(3) MO RA CA 18.125 COT (ban goc bo 12.710 cot hiem duoi 1% va 1.342 cot tren 99%)")
allc = np.arange(Xacc.shape[1])
rows = []
for d in L.PRIMARY:
    A, B = NHOM[d]["A"], NHOM[d]["B"]
    if A.sum() < 3:
        continue
    k = kiem(A, B, allc)
    j1 = int(np.argmin(k["p1"])); j2 = int(np.argmin(k["p2"]))
    hiem = freq < 0.01
    # cot hiem ma nhom A mang tu 2 bo gen tro len
    nhieu = np.where(hiem & (k["a1"] >= 2))[0]
    rows.append(dict(thuoc=d, nA=k["nA"], nB=k["nB"], qua1_nguong_dai=int((k["p1"] < ALPHA_BAND).sum()),
                     qua1_nguong_tat_ca=int((k["p1"] < ALPHA_ALL).sum()), p1_min=float(k["p1"].min()),
                     cot_p1=genes[j1], a=int(k["a1"][j1]), b=int(k["b1"][j1]), tan_suat=round(float(freq[j1]), 4),
                     qua2_nguong_dai=int((k["p2"] < ALPHA_BAND).sum()), p2_min=float(k["p2"].min()),
                     cot_hiem_A_tu_2=len(nhieu), a_max_cot_hiem=int(k["a1"][hiem].max())))
E3 = pd.DataFrame(rows)
print(E3.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

# gop: 16 bo gen 0 ho (va 17 bo gen mang 34 o) so voi bo gen khong khang gi va 0 ho
print("\n  gop khong chia thuoc: bo gen khang ma 0 ho gene so voi bo gen khong khang gi (6 lop) va 0 ho gene")
khang = (T.nR > 0).values
A16 = khang & (nfam == 0)
B0 = (~khang) & (nfam == 0)
for ten, Bx in (("moi nam", B0), ("cung thoi ky 2015-2016 (A chi lay 2015-2016)", B0 & g.old.values)):
    Ax = A16 if ten == "moi nam" else (A16 & g.old.values)
    for nhan, cols in (("dai", band), ("tat ca", allc)):
        k = kiem(Ax, Bx, cols)
        j1 = int(np.argmin(k["p1"])); j2 = int(np.argmin(k["p2"]))
        al = ALPHA_BAND if nhan == "dai" else ALPHA_ALL
        print(f"    {ten} | {nhan}: nA {k['nA']}, nB {k['nB']}; qua mot phia {int((k['p1'] < al).sum())} (p min {k['p1'].min():.3g}, cot {genes[cols][j1]} "
              f"{int(k['a1'][j1])}/{k['nA']} so voi {int(k['b1'][j1])}/{k['nB']}); qua hai phia {int((k['p2'] < al).sum())} (p min {k['p2'].min():.3g}, "
              f"cot {genes[cols][j2]} {int(k['a1'][j2])}/{k['nA']} so voi {int(k['b1'][j2])}/{k['nB']})")

# ------------------------------------------------------------------ (4) suc phat hien
print("\n" + "=" * 100)
print("(4) 'PHEP KIEM CO DU SUC': p tot nhat chi la bang cuc doan nhat. Suc phat hien that the nao?")
print("  (4a) mot cot KHONG co o bo gen nhay nao (b = 0): can bao nhieu bo gen nhom A mang thi qua nguong 1,23e-05?")
for d in L.PRIMARY:
    A, B = NHOM[d]["A"], NHOM[d]["B"]
    nA, nB = int(A.sum()), int(B.sum())
    if nA < 3:
        continue
    out = []
    for b in (0, int(round(0.01 * nB)), int(round(0.05 * nB))):
        need = next((a for a in range(1, nA + 1) if p_mot_phia(np.array([a]), np.array([b]), nA, nB)[0] < ALPHA_BAND), None)
        out.append(f"b={b}: can a >= {need}")
    # rang buoc dai: cot phai co o >= 12 bo gen ca cohort. Kich ban 'co o moi bo gen nhom A, khong o bo gen nhay nao'
    con_lai = int(np.ceil(0.01 * len(g))) - nA
    print(f"     {d}: nA {nA}, nB {nB} | " + "; ".join(out) +
          (f" | kich ban 'tat ca A, khong B' chi nam TRONG dai neu cot con co o >= {con_lai} bo gen khang-co-gene/I khac" if con_lai > 0
           else " | kich ban 'tat ca A, khong B' nam trong dai"))
print("  (4b) doi chung duong: lay ngau nhien nA bo gen KHANG CO GENE cua chinh thuoc ay lam nhom A, cung nhom B, cung nguong.")
print("       Neu phep kiem 'co suc' thi no phai thay co che da biet (cot accessory di cung gene khang).")
rng = np.random.default_rng(20261208)
for d in L.PRIMARY:
    A, B, RG = NHOM[d]["A"], NHOM[d]["B"], NHOM[d]["R_co_gene"]
    nA = int(A.sum())
    if nA < 3:
        continue
    pool = np.where(RG)[0]
    hits, nhit = 0, []
    Bcnt = Xacc[B][:, band].sum(axis=0).astype(int); nB = int(B.sum())
    for _ in range(300):
        pick = rng.choice(pool, size=nA, replace=False)
        a1 = Xacc[pick][:, band].sum(axis=0).astype(int)
        p1 = p_mot_phia(a1, Bcnt, nA, nB)
        q = int((p1 < ALPHA_BAND).sum())
        nhit.append(q); hits += q > 0
    print(f"     {d}: nA {nA}; {hits}/300 lan co it nhat mot cot qua Bonferroni; so cot qua trung vi {int(np.median(nhit))} "
          f"(nho nhat {min(nhit)}, lon nhat {max(nhit)})")
print("  (4c) nhung co che KHONG chung nhau: neu moi bo gen nhom A co mot co che rieng (cot rieng), phep kiem khong the thay.")
for d in L.PRIMARY:
    A = NHOM[d]["A"]
    if A.sum() < 3:
        continue
    sub = Xacc[A]
    rieng = (sub.sum(axis=0) >= 1) & (Xacc.sum(axis=0) == sub.sum(axis=0))   # cot chi co trong nhom A
    print(f"     {d}: so cot chi xuat hien trong nhom A (khong o bo gen nao khac cua cohort): {int(rieng.sum())}; "
          f"lon nhat duoc {int(sub[:, rieng].sum(axis=0).max()) if rieng.sum() else 0} bo gen nhom A cung mang")
# cot rieng cua 16 bo gen 0 ho
sub = Xacc[A16]
rieng = (sub.sum(axis=0) >= 1) & (Xacc.sum(axis=0) == sub.sum(axis=0))
print(f"  16 bo gen khang ma 0 ho: so cot accessory chi xuat hien o chung: {int(rieng.sum())}; cot nhieu nhat co o "
      f"{int(sub[:, rieng].sum(axis=0).max()) if rieng.sum() else 0} trong 16 bo gen")
if rieng.sum():
    top = np.argsort(-sub[:, rieng].sum(axis=0))[:10]
    print("     ten cot:", [(genes[np.where(rieng)[0][j]], int(sub[:, rieng].sum(axis=0)[j])) for j in top])
E1.to_csv(L.OUT / "ah_enrich_original_protocol.csv", index=False)
E2.to_csv(L.OUT / "ah_enrich_prereg_protocol.csv", index=False)
E3.to_csv(L.OUT / "ah_enrich_all_columns.csv", index=False)
