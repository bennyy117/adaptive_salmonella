# -*- coding: utf-8 -*-
# verify_ah_C6_rederive_2_enrich.py
# Tinh lai C6 bang DUONG THU BA: so hoc huu ti chinh xac (math.comb + so nguyen lon),
# khong dung scipy.fisher_exact (ban goc) va khong dung hypergeom vec to hoa (kiem toan).
# Moi thu dung lai tu du lieu tho: source_samples.csv, SAMN2GCA.txt, accessory_original.npz,
# unified_family_amr.csv. Khong import cat.py / common.py / part_ah*.py / audit_ah_*.py.
#
# Dinh nghia chot truoc (PREREGISTRATION_AH.md, dong 47 den 49):
#   voi moi thuoc, so tung cot accessory trong dai giua cac bo gen mang o khong gene voi cac
#   bo gen nhay thuoc ay CUNG NAM; Fisher chinh xac HAI PHIA; Bonferroni tren so cot trong dai; 0,05.
import sys, time, itertools
sys.stdout.reconfigure(encoding="utf-8")
from math import comb
from fractions import Fraction
import numpy as np, pandas as pd

R = "C:/Users/naryl/Downloads/salmonella/salmonella/"
OUT = R + "results/gr1_audit_20261208/"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
FAM_SUA = {
    "AMP": ["blaTEM","blaCARB","blaOXA","blaSHV","blaCMY","blaCTX-M","blaHERA","blaDHA","blaACC","blaNDM","blaVIM","blaKPC"],
    "AUG": ["blaCMY","blaDHA","blaACC","blaNDM","blaVIM","blaKPC"],
    "AXO": ["blaCTX-M","blaSHV","blaCMY","blaFOX","blaDHA","blaACC","blaNDM","blaVIM","blaKPC"],   # da bo blaHERA
    "FOX": ["blaCMY","blaFOX","blaDHA","blaACC","blaNDM","blaVIM","blaKPC"],
    "CHL": ["floR","cat","cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
}
t0 = time.time()

# ---------------- nap ----------------
src = pd.read_csv(R + "data/gr1_gcn/source_samples.csv", dtype=str)
mp = pd.read_csv(R + "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str)
src = src.merge(mp, left_on="NCBI Accession Number", right_on="BioSample", how="left", validate="one_to_one")
src["nam"] = src["Data Year"].str.replace("*", "", regex=False).astype(int)
z = np.load(R + "data/gr1_gcn/accessory_original.npz", allow_pickle=True)
genomes = [str(g) for g in z["genomes"]]
genes = np.array([str(g) for g in z["genes"]])
X = z["X"].astype(np.int64)
src = src.set_index("GenBank").loc[genomes]
fam = pd.read_csv(R + "results/gr1_reannot_20261120/unified_family_amr.csv", dtype={"key": str})
fam = fam[fam["cohort"] == "internal"].set_index("key").drop(columns=["cohort"]).loc[genomes].astype(int)
nam = src["nam"].to_numpy()
n_ho = fam.sum(axis=1).to_numpy()

tan_suat = X.mean(axis=0)
dai = (tan_suat >= 0.01) & (tan_suat <= 0.99)
n_dai = int(dai.sum())
n_hiem = int((tan_suat < 0.01).sum()); n_gan_loi = int((tan_suat > 0.99).sum())
so_mang = X.sum(axis=0)
print(f"ma tran accessory: {X.shape[0]} bo gen x {X.shape[1]} cot")
print(f"cot trong dai 1 den 99 phan tram: {n_dai} | cot duoi 1 phan tram: {n_hiem} | cot tren 99 phan tram: {n_gan_loi}")
print(f"cot trong dai: so bo gen mang nho nhat = {int(so_mang[dai].min())}, lon nhat = {int(so_mang[dai].max())}; cot hiem: so mang lon nhat = {int(so_mang[tan_suat < 0.01].max())}")
NGUONG = 0.05 / n_dai
print(f"nguong Bonferroni tren dai = 0,05 / {n_dai} = {NGUONG:.4e}; tren ca {X.shape[1]} cot = {0.05 / X.shape[1]:.4e}")

# ---------------- nhom A, nhom B ----------------
khang = {d: (src[d + " Concl"].fillna("") == "R").to_numpy() for d in DRUGS}
nhay = {d: (src[d + " Concl"].fillna("") == "S").to_numpy() for d in DRUGS}
goi = {d: (fam[[f for f in FAM_SUA[d] if f in fam.columns]].sum(axis=1) > 0).to_numpy() for d in DRUGS}
sot = {d: khang[d] & ~goi[d] for d in DRUGS}
# 4 o AUG nam trong bo gen mang blaCARB (co gene, chi la danh muc khong noi blaCARB -> AUG): khong phai "o khong gene".
# "O khong gene" cua de bai = 34 o trong 17 bo gen. Tu du lieu: 33 o trong 16 bo gen mang 0 ho gene, cong 1 o CHL
# cua bo gen 2016AM-3908 (mang blaCMY, sul, tet nhung khong mang ho phenicol nao).
la_carb = (fam["blaCARB"].to_numpy() == 1)
A34 = {d: sot[d] & ~((d == "AUG") & la_carb) for d in DRUGS}
A38 = {d: sot[d].copy() for d in DRUGS}
A_trong = {d: sot[d] & (n_ho == 0) for d in DRUGS}
print("\nso bo gen moi thuoc:")
print(f"{'thuoc':6s}{'khang':>7s}{'nhay':>7s}{'bo sot(38)':>12s}{'khong gene(34)':>16s}{'trong ho gene(33)':>19s}   nam cua nhom khong gene")
for d in DRUGS:
    ys = sorted(pd.Series(nam[A34[d]]).value_counts().to_dict().items())
    print(f"{d:6s}{int(khang[d].sum()):7d}{int(nhay[d].sum()):7d}{int(A38[d].sum()):12d}{int(A34[d].sum()):16d}{int(A_trong[d].sum()):19d}   {ys}")
print("tong:", sum(int(A38[d].sum()) for d in DRUGS), sum(int(A34[d].sum()) for d in DRUGS), sum(int(A_trong[d].sum()) for d in DRUGS),
      "| so bo gen khac nhau trong 34 o:", int(np.any([A34[d] for d in DRUGS], axis=0).sum()))

# ---------------- so hoc chinh xac ----------------
_cache = {}
def fisher_chinh_xac(N, K, n, a):
    """Bang 2x2: N bo gen, K bo gen mang cot, n bo gen nhom A, a bo gen nhom A mang cot.
    Tra ve (p_lon_hon, p_hai_phia, p_nho_hon) duoi dang Fraction, tinh bang so nguyen."""
    key = (N, K, n, a)
    if key in _cache: return _cache[key]
    lo = max(0, n - (N - K)); hi = min(n, K)
    tu = {x: comb(K, x) * comb(N - K, n - x) for x in range(lo, hi + 1)}
    mau = comb(N, n)
    assert sum(tu.values()) == mau
    pg = Fraction(sum(v for x, v in tu.items() if x >= a), mau)
    pl = Fraction(sum(v for x, v in tu.items() if x <= a), mau)
    p2 = Fraction(sum(v for x, v in tu.items() if v <= tu[a]), mau)
    _cache[key] = (pg, p2, pl)
    return _cache[key]

def quet(A, B, cot):
    """Quet cac cot (mat na cot) voi nhom A va nhom B (mat na bo gen). Tra ve bang ket qua."""
    nA = int(A.sum()); nB = int(B.sum()); N = nA + nB
    a = X[A][:, cot].sum(axis=0); b = X[B][:, cot].sum(axis=0)
    pg = np.empty(len(a)); p2 = np.empty(len(a)); pl = np.empty(len(a))
    for i, (ai, bi) in enumerate(zip(a.tolist(), b.tolist())):
        g, t, l = fisher_chinh_xac(N, ai + bi, nA, ai)
        pg[i] = float(g); p2[i] = float(t); pl[i] = float(l)
    return pd.DataFrame(dict(gene=genes[cot], a=a, b=b, nA=nA, nB=nB, p_lon=pg, p_hai=p2, p_nho=pl))

def tom(tab, nguong, cot_p):
    i = int(np.argmin(tab[cot_p].to_numpy()))
    r = tab.iloc[i]
    return int((tab[cot_p] <= nguong).sum()), float(r[cot_p]), f"{r['gene']} ({int(r['a'])}/{int(r['nA'])} so voi {int(r['b'])}/{int(r['nB'])})"

ket_qua = []
def bao(ten, d, A, B, cot, nguong_ds):
    nA = int(A.sum()); nB = int(B.sum())
    if nA == 0 or nB == 0:
        print(f"  {d}: nA = {nA}, nB = {nB}: bo qua"); return None
    tab = quet(A, B, cot)
    tot_nhat = float(Fraction(1, comb(nA + nB, nA)))
    dong = dict(giao_thuc=ten, thuoc=d, nA=nA, nB=nB, so_cot=int(cot.sum()), p_tot_nhat_co_the=tot_nhat)
    s = f"  {d}: nA = {nA:2d}, nB = {nB:4d}, so cot = {int(cot.sum())}, p tot nhat co the = {tot_nhat:.3e}"
    for ng_ten, ng in nguong_ds:
        for cp, cten in [("p_lon", "mot phia (lam giau)"), ("p_hai", "hai phia")]:
            k, pm, mo = tom(tab, ng, cp)
            dong[f"so_cot_dat[{cten}|{ng_ten}]"] = k
            dong[f"p_nho_nhat[{cten}]"] = pm
            dong[f"cot_p_nho_nhat[{cten}]"] = mo
    k1, pm1, mo1 = tom(tab, nguong_ds[0][1], "p_lon"); k2, pm2, mo2 = tom(tab, nguong_ds[0][1], "p_hai")
    print(s)
    print(f"       mot phia: so cot dat = {[dong[f'so_cot_dat[mot phia (lam giau)|{n}]'] for n, _ in nguong_ds]}, p nho nhat = {pm1:.4e} tai {mo1}")
    print(f"       hai phia: so cot dat = {[dong[f'so_cot_dat[hai phia|{n}]'] for n, _ in nguong_ds]}, p nho nhat = {pm2:.4e} tai {mo2}")
    ket_qua.append(dong)
    return tab

ng_dai = [("0,05/4073", NGUONG)]
ng_ca = [("0,05/4073", NGUONG), ("0,05/18125", 0.05 / X.shape[1])]
tat_ca_cot = np.ones(X.shape[1], bool)

print("\n=== (1) Giao thuc ma con so trong SUMMARY goi y: A = bo gen mang o khong gene (34 o), B = nhay thuoc ay MOI NAM, cot trong dai ===")
tabs_goc = {}
for d in DRUGS:
    tabs_goc[d] = bao("B moi nam | dai", d, A34[d], nhay[d], dai, ng_dai)

print("\n=== (2) Giao thuc CHOT TRUOC: B = nhay thuoc ay, CUNG NAM voi nhom A (gop cac nam co mat trong A), hai phia la phep chinh ===")
tabs_cn = {}
for d in DRUGS:
    ys = np.unique(nam[A34[d]])
    tabs_cn[d] = bao("B cung nam | dai", d, A34[d], nhay[d] & np.isin(nam, ys), dai, ng_dai)

print("\n=== (3) Nhu (1) va (2) nhung tren CA 18.125 cot (hai nguong) ===")
for d in ["AMP", "CHL", "FIS", "TET"]:
    bao("B moi nam | ca 18125 cot", d, A34[d], nhay[d], tat_ca_cot, ng_ca)
for d in ["AMP", "CHL", "FIS", "TET"]:
    ys = np.unique(nam[A34[d]])
    bao("B cung nam | ca 18125 cot", d, A34[d], nhay[d] & np.isin(nam, ys), tat_ca_cot, ng_ca)

print("\n=== (4) Bien the nhom A: moi o bo sot (38 o, AUG co 5 bo gen) va chi bo gen mang 0 ho gene (33 o) ===")
for d in ["AUG"]:
    bao("A = 38 o | B moi nam | dai", d, A38[d], nhay[d], dai, ng_dai)
    ys = np.unique(nam[A38[d]])
    bao("A = 38 o | B cung nam | dai", d, A38[d], nhay[d] & np.isin(nam, ys), dai, ng_dai)
for d in ["CHL"]:
    bao("A = 0 ho gene | B moi nam | dai", d, A_trong[d], nhay[d], dai, ng_dai)

# ---------------- gop 16 / 17 bo gen ----------------
print("\n=== (5) Gop: 17 bo gen mang o khong gene (hoac 16 bo gen mang 0 ho gene) so voi bo gen nhay CA 7 thuoc va mang 0 ho gene ===")
A17 = np.any([A34[d] for d in DRUGS], axis=0)
A16 = A17 & (n_ho == 0)
nhay_het = np.all([nhay[d] for d in DRUGS], axis=0)
B_sach = nhay_het & (n_ho == 0)
print(f"  so bo gen nhay ca 7 thuoc = {int(nhay_het.sum())}; trong do mang 0 ho gene = {int(B_sach.sum())}")
bao("gop 17 | B nhay ca 7 thuoc, 0 ho gene | dai", "GOP17", A17, B_sach, dai, ng_dai)
bao("gop 16 | B nhay ca 7 thuoc, 0 ho gene | dai", "GOP16", A16, B_sach, dai, ng_dai)
bao("gop 16 | B nhay ca 7 thuoc, 0 ho gene | ca 18125 cot", "GOP16", A16, B_sach, tat_ca_cot, ng_ca)
ys = np.unique(nam[A16])
bao("gop 16 | B nhay ca 7 thuoc, 0 ho gene, cung nam | dai", "GOP16", A16, B_sach & np.isin(nam, ys), dai, ng_dai)

pd.DataFrame(ket_qua).to_csv(OUT + "verify_ah_C6_rederive_enrich.csv", index=False)

# luu bang tung cot cua giao thuc (1) va (2) cho 4 thuoc
luu = []
for d in ["AMP", "CHL", "FIS", "TET"]:
    t1 = tabs_goc[d].copy(); t1.insert(0, "giao_thuc", "B moi nam"); t1.insert(0, "thuoc", d)
    t2 = tabs_cn[d].copy(); t2.insert(0, "giao_thuc", "B cung nam"); t2.insert(0, "thuoc", d)
    luu += [t1.nsmallest(10, "p_lon"), t2.nsmallest(10, "p_hai")]
pd.concat(luu).to_csv(OUT + "verify_ah_C6_rederive_top_columns.csv", index=False)

# ---------------- doi chieu con so chot ----------------
print("\n=== Doi chieu voi con so de bai ===")
kq = pd.DataFrame(ket_qua)
g = kq[kq["giao_thuc"] == "B moi nam | dai"].set_index("thuoc")
for d in ["AMP", "CHL", "FIS", "TET"]:
    print(f"  {d}: p nho nhat mot phia = {g.at[d, 'p_nho_nhat[mot phia (lam giau)]']:.3e} | hai phia = {g.at[d, 'p_nho_nhat[hai phia]']:.3e} | p tot nhat co the = {g.at[d, 'p_tot_nhat_co_the']:.3e}")
print(f"  thoi gian: {time.time() - t0:.1f} giay")
