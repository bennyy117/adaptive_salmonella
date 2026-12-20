# -*- coding: utf-8 -*-
# verify_ah_C4_rederive_1_units.py
# Kiem lai tuyen bo C4 (AH9) cua dot AH bang duong thu ba, KHONG dung part_ah3.py va KHONG dung audit_ah_*.py.
# Cau hoi: so trung vi 0,0262 (n 29) va 0,8182 (n 491) co dung khong, va p = 7,58e-16 co con nghia
# khi don vi doc lap la bo gen hay cum dong chu khong phai o.
# Chi doc tep tho qua verify_ah_C4_rederive_0_load.py. Khong ghi de tep nao co san.
import sys, os, math, itertools, time
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, rankdata, norm, fisher_exact, hypergeom

sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_ah_C4_rederive_0_load import nap, DRUGS, R

OUT = R + "results/gr1_audit_20261208/"
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500); pd.set_option("display.max_columns", 60)
t0 = time.time()

d, fams = nap()
CARB_AUG = None  # se xac dinh tu du lieu, khong go tay


def bang_o(d, K, bo_chinh_no=True):
    """Moi dong la mot o khang (bo gen x thuoc). rate = ti le khang thuoc ay trong cac bo gen
    cung cum co nhan; bo_chinh_no=True thi khong tinh chinh bo gen do (ho hang)."""
    cl = d["cluster_K%d" % K].values
    rows = []
    for drug in DRUGS:
        y = d["y_" + drug].values; g = d["goi_" + drug].values
        for i in np.where(y == 1)[0]:
            same = (cl == cl[i]) & ~np.isnan(y)
            if bo_chinh_no:
                same = same.copy(); same[i] = False
            n = int(same.sum()); k = int(np.nansum(y[same]))
            rows.append((d["Specimen ID"].values[i], drug, int(g[i]), int(cl[i]), n, k,
                         (k / n) if n else np.nan, int(d["n_ho"].values[i]), int(d["nam"].values[i])))
    return pd.DataFrame(rows, columns=["spec", "drug", "goi", "cum", "n_ho_hang", "k_khang", "rate", "n_ho", "nam"])


def gan_nhom(t, d):
    """khong_gene = o khang ma luat sua noi khong, tru 4 o AUG cua bo gen mang blaCARB (4 o con lai cua C8).
    co_gene = o khang ma luat noi co."""
    carb = set(d.loc[d["blaCARB"] > 0, "Specimen ID"])
    la_carb_aug = (t.goi == 0) & (t.drug == "AUG") & t.spec.isin(carb)
    t = t.copy()
    t["nhom"] = np.where(t.goi == 1, "co_gene", np.where(la_carb_aug, "carb_aug", "khong_gene"))
    return t


print("=" * 100)
print("PHAN 1. Dung lai con so cua C4 tu tep tho (K300, ti le tinh tren ho hang cung cum, it nhat 5 ho hang co nhan)")
print("=" * 100)
t = gan_nhom(bang_o(d, 300), d)
print("so o khang:", len(t), "| theo nhom:", t.nhom.value_counts().to_dict())
print("so bo gen mang o khong gene:", t[t.nhom == "khong_gene"].spec.nunique(),
      "| so bo gen mang 4 o carb_aug:", t[t.nhom == "carb_aug"].spec.nunique())
tt = t[t.n_ho_hang >= 5].copy()
A = tt[tt.nhom == "khong_gene"].copy(); B = tt[tt.nhom == "co_gene"].copy()
p_o = mannwhitneyu(A.rate, B.rate, alternative="less").pvalue
p_o2 = mannwhitneyu(A.rate, B.rate, alternative="two-sided").pvalue
print(f"o khong gene: n = {len(A)}, trung vi = {A.rate.median():.4f}")
print(f"o co gene   : n = {len(B)}, trung vi = {B.rate.median():.4f}")
print(f"Mann Whitney muc o, mot phia (khong gene thap hon): p = {p_o:.3g} | hai phia: p = {p_o2:.3g}")
print("so o bi quy tac 5 ho hang loai: khong gene", int((t.nhom == "khong_gene").sum()) - len(A), "tren", int((t.nhom == "khong_gene").sum()),
      "| co gene", int((t.nhom == "co_gene").sum()) - len(B), "tren", int((t.nhom == "co_gene").sum()))
print("nam o khong gene bi loai:")
print(t[(t.nhom == "khong_gene") & (t.n_ho_hang < 5)][["spec", "drug", "cum", "n_ho_hang", "k_khang", "rate"]].to_string(index=False))
print("trung vi theo thuoc:")
print(tt[tt.nhom != "carb_aug"].groupby(["drug", "nhom"]).rate.agg(["size", "median"]).unstack().round(4).to_string())

print()
print("=" * 100)
print("PHAN 2. Cau truc phu thuoc: o -> bo gen -> cum")
print("=" * 100)
for ten, X in (("khong gene", A), ("co gene", B)):
    print(f"{ten}: {len(X)} o | {X.spec.nunique()} bo gen | {X.cum.nunique()} cum | {X.rate.round(12).nunique()} gia tri ti le khac nhau"
          f" | {X.groupby(['cum', 'drug']).ngroups} cap (cum, thuoc)")
print("bo gen co mat o ca hai nhom:", sorted(set(A.spec) & set(B.spec)))
print("o khong gene theo cum:")
print(A.groupby("cum").agg(o=("spec", "size"), bo_gen=("spec", "nunique"), tv=("rate", "median"), lon_nhat=("rate", "max")).round(4).to_string())
gB = B.groupby("cum").agg(o=("spec", "size"), bo_gen=("spec", "nunique"), tv=("rate", "median")).sort_values("o", ascending=False)
print("o co gene theo cum:")
print(gB.round(4).to_string())
print(f"ba cum lon nhat cua nhom co gene chiem {gB.o.head(3).sum()} tren {len(B)} o = {gB.o.head(3).sum() / len(B):.3f}")
cumA = set(A.cum)
Bin = B[B.cum.isin(cumA)]; Bout = B[~B.cum.isin(cumA)]
print(f"o co gene nam TRONG cac cum cua o khong gene: n = {len(Bin)}, trung vi = {Bin.rate.median():.4f}, lon nhat = {Bin.rate.max():.4f}")
print(f"o co gene nam NGOAI cac cum ay            : n = {len(Bout)}, trung vi = {Bout.rate.median():.4f}")
if len(Bin):
    print(f"Mann Whitney muc o TRONG cung cac cum (khong gene so voi co gene), mot phia: p = "
          f"{mannwhitneyu(A.rate, Bin.rate, alternative='less').pvalue:.3g}  (neu hieu la chuyen cua cum thi o day phai mat)")
# phuong sai cua ti le do cum va do (cum, thuoc) giai thich
AB = pd.concat([A, B], ignore_index=True)
tong = ((AB.rate - AB.rate.mean()) ** 2).sum()
for khoa in (["cum"], ["cum", "drug"], ["spec"]):
    trong = AB.groupby(khoa).rate.transform(lambda x: ((x - x.mean()) ** 2).sum() / len(x)).sum()
    print(f"phan phuong sai cua ti le do {'+'.join(khoa)} giai thich: {1 - trong / tong:.4f} (so nhom {AB.groupby(khoa).ngroups})")

print()
print("=" * 100)
print("PHAN 3. Cung thong ke, don vi doc lap khac nhau")
print("=" * 100)
# 3a. muc bo gen: moi khoi = (bo gen, nhom); tom tat = trung vi ti le cua cac o trong khoi
blk = AB.groupby(["spec", "nhom"]).agg(n_o=("rate", "size"), tv=("rate", "median"), tb=("rate", "mean"), lon=("rate", "max"),
                                         cum=("cum", "first")).reset_index()
bA = blk[blk.nhom == "khong_gene"]; bB = blk[blk.nhom == "co_gene"]
print(f"3a. khoi (bo gen x nhom): khong gene {len(bA)} | co gene {len(bB)} | tong {len(blk)}")
for cot in ("tv", "tb"):
    pa = mannwhitneyu(bA[cot], bB[cot], alternative="less", method="asymptotic").pvalue
    print(f"    Mann Whitney muc bo gen tren {cot} cua khoi (tiem can, co sua trung hang), mot phia: p = {pa:.3g}"
          f" | trung vi {bA[cot].median():.4f} so voi {bB[cot].median():.4f}")

# 3b. hoan vi nhan 'khong gene' giua cac khoi, giu nguyen thong ke muc o (tong hang cua o)
N = len(AB)
hang = rankdata(AB.rate.values)                     # hang giua cua tat ca 520 o
AB["hang"] = hang
_, dem = np.unique(AB.rate.values, return_counts=True)
sua_trung = 1 - (dem ** 3 - dem).sum() / (N ** 3 - N)


def z_tu(W, nA):
    return (W - nA * (N + 1) / 2.0) / np.sqrt(nA * (N - nA) * (N + 1) / 12.0 * sua_trung)


kb = AB.groupby(["spec", "nhom"]).agg(Rb=("hang", "sum"), nb=("hang", "size")).reset_index()
laA = (kb.nhom == "khong_gene").values
Rb = kb.Rb.values; nb = kb.nb.values
z_qs = z_tu(Rb[laA].sum(), nb[laA].sum())
print(f"3b. thong ke muc o: z = {z_qs:.3f} -> p chuan mot phia neu coi o doc lap = {norm.cdf(z_qs):.3g} (khop voi PHAN 1)")
# xap xi chuan cua phan phoi hoan vi muc khoi (kieu Rosner Glynn Lee: tong hang theo cum, phuong sai hoan vi)
Db = Rb - nb * (N + 1) / 2.0
M = len(kb); mA = int(laA.sum())
var_blk = mA * (1 - mA / M) * Db.var(ddof=1)
z_blk = Db[laA].sum() / math.sqrt(var_blk)
print(f"    cung tong hang ay, phuong sai tinh theo hoan vi {M} khoi (rut {mA}): z = {z_blk:.3f} -> p chuan mot phia = {norm.cdf(z_blk):.3g}")
print(f"    ti so phuong sai (he so thiet ke cua tong hang) = {var_blk / (nb[laA].sum() * (N - nb[laA].sum()) * (N + 1) / 12.0 * sua_trung):.2f}")

rng = np.random.default_rng(20261208)
LAN = 4_000_000; KHUC = 100_000
dem_z = 0; dem_W = 0; dem_med = 0
v_blk_tv = blk.set_index(["spec", "nhom"]).loc[list(zip(kb.spec, kb.nhom)), "tv"].values
hang_blk = rankdata(v_blk_tv)
W_blk_qs = hang_blk[laA].sum()
for _ in range(LAN // KHUC):
    u = rng.random((KHUC, M))
    idx = np.argpartition(u, mA, axis=1)[:, :mA]
    W = Rb[idx].sum(axis=1); nA = nb[idx].sum(axis=1)
    dem_z += int((z_tu(W, nA) <= z_qs + 1e-12).sum())
    dem_W += int((hang_blk[idx].sum(axis=1) <= W_blk_qs + 1e-9).sum())
print(f"    hoan vi nhan giua {M} khoi, {LAN:,} lan: so lan z muc o <= quan sat = {dem_z} -> p = {(dem_z + 1) / (LAN + 1):.3g}")
print(f"    hoan vi nhan giua {M} khoi, {LAN:,} lan: so lan tong hang MUC KHOI <= quan sat = {dem_W} -> p = {(dem_W + 1) / (LAN + 1):.3g}")
print(f"    (san cua phep hoan vi nay la 1/{LAN + 1:,} = {1 / (LAN + 1):.2g}; 0 lan trung nghia la p that nho hon san)")

# 3c. mot phep chinh xac muc bo gen, nguong 0,5 = da so ho hang nhay thuoc (nguong tu nhien, khong chon theo du lieu)
for nguong in (0.5, 0.1):
    a1 = int((bA.tv < nguong).sum()); b1 = int((bB.tv < nguong).sum())
    p_f = fisher_exact([[a1, len(bA) - a1], [b1, len(bB) - b1]], alternative="greater")[1]
    print(f"3c. khoi co trung vi ti le duoi {nguong}: khong gene {a1}/{len(bA)} | co gene {b1}/{len(bB)} | Fisher mot phia p = {p_f:.3g}")

# 3d. muc cum: don vi = (cum, nhom); liet ke het C(13,4) cach
cb = AB.groupby(["cum", "nhom"]).agg(tv=("rate", "median"), tb=("rate", "mean"), o=("rate", "size")).reset_index()
cA = (cb.nhom == "khong_gene").values
print(f"3d. don vi (cum x nhom): khong gene {int(cA.sum())} | co gene {int((~cA).sum())}")
print(cb.round(4).to_string(index=False))
for cot in ("tv", "tb"):
    hg = rankdata(cb[cot].values); Wq = hg[cA].sum(); tot = 0; ext = 0
    for S in itertools.combinations(range(len(cb)), int(cA.sum())):
        tot += 1
        if hg[list(S)].sum() <= Wq + 1e-9:
            ext += 1
    pa = mannwhitneyu(cb[cot][cA], cb[cot][~cA], alternative="less", method="asymptotic").pvalue
    print(f"    tong hang tren {cot}: liet ke du {tot} cach, {ext} cach cuc doan bang hoac hon -> p chinh xac = {ext / tot:.4f}"
          f" | tiem can = {pa:.4f} | san = {1 / tot:.4f}")
# muc cum, moi cum mot don vi (cum co ca hai nhom thi tinh la cum 'co o khong gene')
c1 = AB.groupby("cum").agg(co_kg=("nhom", lambda x: int((x == "khong_gene").any())), tv=("rate", "median"), tb=("rate", "mean"),
                           o=("rate", "size")).reset_index()
print("    moi cum mot don vi:")
print(c1.round(4).to_string(index=False))
hg = rankdata(c1.tb.values); m1 = int(c1.co_kg.sum()); Wq = hg[c1.co_kg.values == 1].sum(); tot = ext = 0
for S in itertools.combinations(range(len(c1)), m1):
    tot += 1
    if hg[list(S)].sum() <= Wq + 1e-9:
        ext += 1
print(f"    {m1} cum co o khong gene so voi {len(c1) - m1} cum con lai, tong hang tren ti le trung binh: p chinh xac = {ext / tot:.4f} (san {1 / tot:.4f})")

# 3e. tung thuoc mot: trong mot thuoc moi bo gen chi co mot o, nen o = bo gen
print("3e. tung thuoc (o = bo gen trong cung mot thuoc):")
for drug in DRUGS:
    a = A[A.drug == drug].rate; b = B[B.drug == drug].rate
    if len(a) >= 1 and len(b) >= 1:
        pa = mannwhitneyu(a, b, alternative="less", method="asymptotic").pvalue
        a1 = int((a < 0.5).sum()); b1 = int((b < 0.5).sum())
        pf = fisher_exact([[a1, len(a) - a1], [b1, len(b) - b1]], alternative="greater")[1]
        print(f"    {drug}: khong gene n={len(a):2d} (so cum {A[A.drug == drug].cum.nunique()}) tv={a.median():.4f} | co gene n={len(b):3d} tv={b.median():.4f}"
              f" | MW mot phia p={pa:.3g} | duoi 0,5: {a1}/{len(a)} so voi {b1}/{len(b)}, Fisher p={pf:.3g}")

print()
print("=" * 100)
print("PHAN 4. Dang dem muc bo gen tren TAT CA bo gen khang (khong can quy tac 5 ho hang)")
print("=" * 100)
co_khang = np.zeros(len(d), bool)
for drug in DRUGS:
    co_khang |= (d["y_" + drug].values == 1)
bg_kg = set(t[t.nhom == "khong_gene"].spec)
la_kg = d["Specimen ID"].isin(bg_kg).values
sz = d["cluster_K300"].value_counts()
hai_lon = list(sz.index[:2])
print("hai cum K300 lon nhat:", {int(c): int(sz[c]) for c in hai_lon}, "| tong bo gen khang:", int(co_khang.sum()))
for c in hai_lon:
    m = (d["cluster_K300"] == c).values
    print(f"  cum {c}: {int(m.sum())} bo gen, {int((m & co_khang).sum())} khang it nhat mot thuoc ({(m & co_khang).sum() / m.sum():.3f})")
trong = d["cluster_K300"].isin(hai_lon).values
a1 = int((la_kg & trong).sum()); a0 = int(la_kg.sum()) - a1
k1 = int((co_khang & ~la_kg & trong).sum()); k0 = int((co_khang & ~la_kg).sum()) - k1
s1 = int((~co_khang & trong).sum()); s0 = int((~co_khang).sum()) - s1
print(f"bo gen mang o khong gene trong hai cum lon: {a1}/{a1 + a0} = {a1 / (a1 + a0):.3f}")
print(f"bo gen khang khac trong hai cum lon       : {k1}/{k1 + k0} = {k1 / (k1 + k0):.3f}")
print(f"bo gen nhay het trong hai cum lon         : {s1}/{s1 + s0} = {s1 / (s1 + s0):.3f}")
print(f"Fisher (khong gene so voi khang khac), mot phia: p = {fisher_exact([[a1, a0], [k1, k0]], alternative='greater')[1]:.3g}"
      f" | hai phia: p = {fisher_exact([[a1, a0], [k1, k0]])[1]:.3g}")
print(f"Fisher (khong gene so voi nhay het), hai phia : p = {fisher_exact([[a1, a0], [s1, s0]])[1]:.3g}")
print(f"trong hai cum lon, trong so bo gen khang: {a1}/{a1 + k1} = {a1 / (a1 + k1):.3f} la bo gen khong gene;"
      f" ngoai hai cum: {a0}/{a0 + k0} = {a0 / (a0 + k0):.3f}")

print()
print("=" * 100)
print("PHAN 5. Do nhay theo muc cat cum K va theo cach tinh ti le")
print("=" * 100)
rows = []
for K in (10, 20, 30, 50, 100, 150, 200, 300):
    for loo in (True, False):
        for toi_thieu in (1, 5):
            x = gan_nhom(bang_o(d, K, loo), d)
            x = x[x.n_ho_hang >= toi_thieu + (0 if loo else 1)]   # tinh ca chinh no thi can them 1
            a = x[x.nhom == "khong_gene"]; b = x[x.nhom == "co_gene"]
            p = mannwhitneyu(a.rate, b.rate, alternative="less").pvalue
            # muc bo gen
            ba = a.groupby("spec").rate.median(); bb = b.groupby("spec").rate.median()
            pg = mannwhitneyu(ba, bb, alternative="less", method="asymptotic").pvalue
            rows.append(dict(K=K, bo_chinh_no=loo, it_nhat_ho_hang=toi_thieu, n_khong_gene=len(a), tv_khong_gene=round(a.rate.median(), 4),
                             n_co_gene=len(b), tv_co_gene=round(b.rate.median(), 4), p_muc_o=p, bg_khong_gene=len(ba), bg_co_gene=len(bb),
                             p_muc_bo_gen=pg, cum_khong_gene=a.cum.nunique(), cum_co_gene=b.cum.nunique()))
sens = pd.DataFrame(rows)
print(sens.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
sens.to_csv(OUT + "verify_ah_C4_rederive_1_do_nhay.csv", index=False)
AB.drop(columns=["hang"]).to_csv(OUT + "verify_ah_C4_rederive_1_cells.csv", index=False)
blk.to_csv(OUT + "verify_ah_C4_rederive_1_genomes.csv", index=False)
print()
print(f"xong, {time.time() - t0:.0f} giay")
