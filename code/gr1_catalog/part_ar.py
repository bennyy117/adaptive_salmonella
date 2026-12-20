"""Dot AR: kieu hinh bat thuong co phai la kieu gene cua mau dung canh khong (dem thu sau).

  python code/gr1_catalog/part_ar.py > results/gr1_catalog_20261208/part_ar_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AR.md.
"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
D7 = K.PRIMARY
SEED, REPS = 20261210, 10000

s, Xacc, _ = C.load()
Xf, Y, _, _ = K.load_internal()
Xf = Xf.reindex(s.index); Y = Y.reindex(s.index)
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
raw = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
m = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t").set_index("BioSample").GenBank
raw["genome"] = raw["NCBI Accession Number"].map(m)
raw = raw.set_index("genome").reindex(s.index)
n = len(s)

# kieu hinh va kieu gene tren bay thuoc
P = np.zeros((n, 7), bool); G = np.zeros((n, 7), bool)
for i, d in enumerate(D7):
    P[:, i] = (s[f"{d}_c"] == "R").to_numpy()
    G[:, i] = K.rule_pred(Xf, cat_sua, d)
# bo thuoc mo rong: STR va GEN
tok = s.pat.to_numpy()
P_str = np.array(["S" in t for t in tok]); P_gen = np.array(["Gen" in t for t in tok])
G_str = (Xf[["aadA", "aph"]].sum(axis=1) > 0).to_numpy()
G_gen = K.rule_pred(Xf, cat_sua, "GEN")
P9 = np.column_stack([P, P_str, P_gen]); G9 = np.column_stack([G, G_str, G_gen])
so_ho = Xf.sum(axis=1).to_numpy()
zero = so_ho == 0
Z = np.where(P.any(axis=1) & zero)[0]
print(f"cohort {n} bo gen | khong mang ho nao {int(zero.sum())} | Z16 {len(Z)}")
assert len(Z) == 16

mm = s["Specimen ID"].str.extract(r"^(\d{4}AM)-(\d+)$")
pre = mm[0].to_numpy(); num = pd.to_numeric(mm[1]).to_numpy()
reg = raw["Region Name"].to_numpy()
k150 = s.k150.to_numpy()
cols = C.band(Xacc); Xb = Xacc[:, cols].astype(np.int16)


def nbrs(i, k):
    if pd.isna(pre[i]):
        return np.array([], int)
    j = np.where((pre == pre[i]) & (np.abs(num - num[i]) <= k))[0]
    return j[j != i]


def key(row):
    return tuple(np.where(row)[0])


def has_match(i, U, Gm, k, cover=False):
    for j in nbrs(i, k):
        g = Gm[j]
        if not g.any():
            continue
        if (cover and np.all(g[U])) or (not cover and np.array_equal(g, U)):
            return True
    return False


def T_of(positions, Us, Gm, k, cover=False):
    return sum(has_match(i, U, Gm, k, cover) for i, U in zip(positions, Us))


# ------------------------------------------------------------------ bang 16 bo gen
print("\n" + "=" * 30, "bang 16 bo gen Z16 va mau dung canh trong vong 2 so")
rows = []
for g in Z:
    U = P[g]
    for j in nbrs(g, 2):
        dist = int(np.abs(Xb[g] - Xb[j]).sum())
        rows.append(dict(z16=s.at[s.index[g], "Specimen ID"], U="".join(D7[i][0:3] + " " for i in key(U)).strip(),
                         mau_canh=s.at[s.index[j], "Specimen ID"], lech=int(abs(num[j] - num[g])),
                         kieu_gene=" ".join(D7[i] for i in key(G[j])), kieu_hinh=" ".join(D7[i] for i in key(P[j])),
                         so_ho=int(so_ho[j]), cum_g=int(k150[g]), cum_j=int(k150[j]), khoang_cach=dist,
                         trung_dung=bool(G[j].any() and np.array_equal(G[j], U)),
                         trung_phu=bool(G[j].any() and np.all(G[j][U])),
                         trung_dung_9=bool(G9[j].any() and np.array_equal(G9[j], P9[g])),
                         vung_g=reg[g], vung_j=reg[j]))
B = pd.DataFrame(rows)
B.to_csv(OUT / "ar_mau_dung_canh.csv", index=False)
print(B.drop(columns=["vung_g", "vung_j"]).to_string(index=False))

# ------------------------------------------------------------------ phan bo rong
rng = np.random.default_rng(SEED)
strata_pre = {}
for g in Z:
    strata_pre.setdefault(pre[g], []).append(g)
pool_pre = {p: np.where(zero & (pre == p))[0] for p in strata_pre}
strata_reg = {}
for g in Z:
    strata_reg.setdefault((pre[g], reg[g]), []).append(g)
pool_reg = {pr: np.where(zero & (pre == pr[0]) & (reg == pr[1]))[0] for pr in strata_reg}


def draws(strata, pools, reps):
    out = []
    for _ in range(reps):
        pos, Us = [], []
        for st, gs in strata.items():
            ch = rng.choice(pools[st], size=len(gs), replace=False)
            pos += list(ch); Us += [g for g in gs]
        out.append((pos, Us))
    return out


# bang tra: voi moi mau U (theo bo gen Z16) va moi vi tri ung vien, co trung khong
def lookup(Pm, Gm, k, cover=False):
    tab = {}
    cand = np.where(zero)[0]
    for g in Z:
        U = Pm[g]
        tab[g] = {i: has_match(i, U, Gm, k, cover) for i in cand}
    return tab


res = []
null_pre = draws(strata_pre, pool_pre, REPS)
null_reg = draws(strata_reg, pool_reg, REPS)
for ten_bo, Pm, Gm in (("bay thuoc", P, G), ("chin thuoc", P9, G9)):
    for k in (1, 2, 5):
        for cover in (False, True):
            if ten_bo == "chin thuoc" and cover:
                continue
            tab = lookup(Pm, Gm, k, cover)
            T_obs = sum(tab[g][g] for g in Z)
            for ten_rong, nl in (("cung tien to", null_pre), ("cung tien to va vung", null_reg)):
                Tn = np.array([sum(tab[g][i] for i, g in zip(pos, Us)) for pos, Us in nl])
                p = (int((Tn >= T_obs).sum()) + 1) / (REPS + 1)
                res.append(dict(bo_thuoc=ten_bo, cua_so=k, kieu="phu" if cover else "dung", rong=ten_rong,
                                T=T_obs, tb_rong=round(float(Tn.mean()), 3),
                                p95_rong=float(np.percentile(Tn, 95)), p=round(p, 4)))
R = pd.DataFrame(res)
R.to_csv(OUT / "ar_hoan_vi.csv", index=False)
print("\n" + "=" * 30, "T quan sat va phan bo rong")
print(R.to_string(index=False))


def get(bo, k, kieu, rong):
    return R[(R.bo_thuoc == bo) & (R.cua_so == k) & (R.kieu == kieu) & (R.rong == rong)].iloc[0]


r1 = get("bay thuoc", 2, "dung", "cung tien to")
print(f"\nAR1 du doan: T vuot phan bo rong chinh, p duoi 0,05 -> T {int(r1["T"])}, trung binh rong "
      f"{r1.tb_rong}, p {r1.p} -> {'dat' if r1.p < 0.05 else 'TRUOT'}")

# AR2
trung = B[B.trung_dung]
gm = trung.groupby("z16").apply(lambda x: bool((x.cum_j != x.cum_g).any()), include_groups=False)
if int(r1["T"]) >= 2:
    k2 = int(gm.sum())
    print(f"AR2 du doan: tu mot nua bo gen Z16 co mau trung dung khac dong -> {k2} tren {len(gm)} -> "
          f"{'dat' if k2 >= len(gm) / 2 else 'TRUOT'}")
else:
    print("AR2 du doan: khong danh gia duoc (T duoi 2)")
print("  cac cap trung dung:")
print(trung[["z16", "U", "mau_canh", "lech", "kieu_gene", "kieu_hinh", "cum_g", "cum_j", "khoang_cach"]]
      .to_string(index=False) if len(trung) else "  (khong co)")

# AR3: trung MIC dung voi mau co mang gene
MIC = s[[f"{d}_mic" for d in D7]].to_numpy(dtype=float)
ar3 = []
for g in Z:
    for j in nbrs(g, 2):
        if so_ho[j] > 0 and np.allclose(MIC[g], MIC[j]):
            ar3.append((s.at[s.index[g], "Specimen ID"], s.at[s.index[j], "Specimen ID"]))
print(f"AR3 du doan: it nhat mot bo gen Z16 trung MIC dung voi mau co gene dung canh -> {len(ar3)} cap "
      f"{ar3} -> {'dat' if ar3 else 'TRUOT'}")

r4 = get("chin thuoc", 2, "dung", "cung tien to")
print(f"AR4 du doan: T chin thuoc vuot phan bo rong chinh, p duoi 0,05 -> T {int(r4['T'])}, trung binh "
      f"{r4.tb_rong}, p {r4.p} -> {'dat' if r4.p < 0.05 else 'TRUOT'}")

# AR5: dau dao chieu
old = s.year.to_numpy() <= 2016
FP = (G & ~P & (np.column_stack([(s[f"{d}_c"] == "S").to_numpy() for d in D7]))).any(axis=1)
nb = set()
for g in Z:
    nb |= {j for j in nbrs(g, 2) if so_ho[j] > 0}
nb = np.array(sorted(nb), int)
mask_nb = np.zeros(n, bool); mask_nb[nb] = True
con_lai = old & (so_ho > 0) & ~mask_nb
a, b = int(FP[mask_nb].sum()), int(mask_nb.sum())
c, d_ = int(FP[con_lai].sum()), int(con_lai.sum())
p5 = fisher_exact([[a, b - a], [c, d_ - c]])[1]
print(f"AR5 du doan: mau co gene dung canh khong nhieu o bao nham hon phan con lai cua 2015 va 2016 -> "
      f"{a} tren {b} so voi {c} tren {d_}, Fisher hai phia p {p5:.3g} -> "
      f"{'dat' if (p5 > 0.05 or a / max(b, 1) <= c / max(d_, 1)) else 'TRUOT'}")

r6 = get("bay thuoc", 2, "dung", "cung tien to va vung")
if r1.p < 0.05:
    print(f"AR6 du doan: T vuot phan bo rong cung vung, p duoi 0,05 -> p {r6.p} -> "
          f"{'dat' if r6.p < 0.05 else 'TRUOT'}")
else:
    print(f"AR6 du doan: khong cham (AR1 truot); de tham khao, p cung vung {r6.p}")

# ------------------------------------------------------------------ phai bao
print("\n" + "=" * 30, "vector MIC cua bon chuoi")
ao = pd.read_csv(OUT / "ao_s20.csv").set_index("genome")
for ch in ("C1", "C2", "C3", "C4"):
    ix = [i for i, g in enumerate(s.index) if ao.chuoi.get(g) == ch]
    lo, hi = min(num[ix]) - 2, max(num[ix]) + 2
    blk = [i for i in range(n) if pre[i] == pre[ix[0]] and lo <= num[i] <= hi]
    blk = sorted(blk, key=lambda i: num[i])
    print(f"--- {ch}")
    for i in blk:
        tag = "Z16" if i in Z else ("   " if so_ho[i] == 0 else "gen")
        print(f"  {s.at[s.index[i], 'Specimen ID']} {tag} vung {str(reg[i]).replace('Region ', ''):>2} "
              f"cum {k150[i]:>3} MIC {' '.join(f'{v:g}' for v in MIC[i])} | kieu hinh "
              f"{' '.join(D7[t] for t in key(P[i])) or '-'} | kieu gene {' '.join(D7[t] for t in key(G[i])) or '-'}")

print("\n" + "=" * 30, "mo ta, khong cham: luong giai trinh tu nam 2016")
y16 = s.year.to_numpy() == 2016
nhanh = (raw["WGS ID"].to_numpy() != raw["Specimen ID"].to_numpy())
zz = np.zeros(n, bool); zz[Z] = True
for ten, mk in (("giai trinh tu ngay (WGS ID khac so mau)", y16 & nhanh), ("hoi cuu (WGS ID bang so mau)", y16 & ~nhanh)):
    print(f"  {ten}: {int(mk.sum())} bo gen, Z16 {int((zz & mk).sum())}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham: chi tiet cac cap trung")
dil = lambda a, b: int(np.round(np.abs(np.log2(a) - np.log2(b))).sum())
for k in (2, 5):
    print(f"--- cua so {k}: cac bo gen Z16 co mau dung canh trung dung tren bay thuoc")
    for g in Z:
        for j in nbrs(g, k):
            if G[j].any() and np.array_equal(G[j], P[g]):
                print(f"  {s.at[s.index[g], 'Specimen ID']} (cum {k150[g]}, MIC {' '.join(f'{v:g}' for v in MIC[g])}) "
                      f"<- {s.at[s.index[j], 'Specimen ID']} (cum {k150[j]}, {int(so_ho[j])} ho, MIC "
                      f"{' '.join(f'{v:g}' for v in MIC[j])}), lech {int(abs(num[j] - num[g]))} so, "
                      f"tong lech MIC {dil(MIC[g], MIC[j])} bac pha loang, khoang cach {int(np.abs(Xb[g] - Xb[j]).sum())} gene")

# phan bo rong cho AR3: trung MIC dung voi mau co gene trong vong 2 so
cand = np.where(zero)[0]
mic_tab = {g: {i: any(so_ho[j] > 0 and np.allclose(MIC[g], MIC[j]) for j in nbrs(i, 2)) for i in cand} for g in Z}
obs3 = sum(mic_tab[g][g] for g in Z)
Tn3 = np.array([sum(mic_tab[g][i] for i, g in zip(pos, Us)) for pos, Us in null_pre])
print(f"\nAR3 voi phan bo rong (hau nghiem): {obs3} bo gen, trung binh rong {Tn3.mean():.3f}, "
      f"p {(int((Tn3 >= obs3).sum()) + 1) / (REPS + 1):.4f}")
# trung trong vong mot bac pha loang moi thuoc
mic1 = {g: {i: any(so_ho[j] > 0 and G[j].any() and np.array_equal(G[j], P[g]) and
                   np.all(np.abs(np.log2(MIC[g]) - np.log2(MIC[j])) <= 1) for j in nbrs(i, 2)) for i in cand} for g in Z}
obs1 = sum(mic1[g][g] for g in Z)
Tn1 = np.array([sum(mic1[g][i] for i, g in zip(pos, Us)) for pos, Us in null_pre])
print(f"trung kieu gene dung VA MIC trong vong mot bac moi thuoc: {obs1} bo gen, trung binh rong {Tn1.mean():.3f}, "
      f"p {(int((Tn1 >= obs1).sum()) + 1) / (REPS + 1):.4f}")

print("\n--- bon bo gen chi khang NAL, trong ho gene, 2015 va 2016 (dot AN): mau dung canh trong vong 2 so")
nal_p = np.array(["Nal" in t for t in tok])
qnal = (Xf[["qnr", "gyrA", "parC", "oqx"]].sum(axis=1) > 0).to_numpy()
for i in np.where(nal_p & zero & ~P.any(axis=1) & (s.year.to_numpy() <= 2016))[0]:
    for j in nbrs(i, 2):
        print(f"  {s.at[s.index[i], 'Specimen ID']} <- {s.at[s.index[j], 'Specimen ID']}: kieu hinh "
              f"{''.join(tok[j]) or '-'} | mang ho quinolone {bool(qnal[j])} | so ho {int(so_ho[j])}")

print("\n" + "=" * 30, "HAU NGHIEM, khong cham: chi phan thong tin MOI (bo hai bo gen da biet truoc)")
# Hai giai thoai da khai trong ban chot (2016AM-2416 va 2417 trung 2016AM-2415) mot minh da cho p chung 0,03
# duoi phan bo rong chinh, nen AR1, AR4, AR6 gan nhu chac dat truoc khi chay. Phep nay chi dung 14 bo gen con lai.
biet = {i for i in Z if s.at[s.index[i], "Specimen ID"] in ("2016AM-2416", "2016AM-2417")}
Z14 = [g for g in Z if g not in biet]
tab14 = lookup(P, G, 2)
obs14 = sum(tab14[g][g] for g in Z14)
rng14 = np.random.default_rng(SEED + 1)
st14 = {}
for g in Z14:
    st14.setdefault(pre[g], []).append(g)
Tn14 = []
for _ in range(REPS):
    t_ = 0
    for p_, gs in st14.items():
        ch = rng14.choice(pool_pre[p_], size=len(gs), replace=False)
        t_ += sum(tab14[g][i] for i, g in zip(ch, gs))
    Tn14.append(t_)
Tn14 = np.array(Tn14)
p14 = (int((Tn14 >= obs14).sum()) + 1) / (REPS + 1)
print(f"14 bo gen: T {obs14}, trung binh rong {Tn14.mean():.3f}, p {p14:.4f}")
# phan bo rong chinh tren ca 16 bo gen, de biet hai giai thoai mot minh da cho p bao nhieu
Tn16 = np.array([sum(tab14[g][i] for i, g in zip(pos, Us)) for pos, Us in null_pre])
print(f"de so: neu chi biet hai giai thoai (T bang 2 tren 16), p da la {(int((Tn16 >= 2).sum()) + 1) / (REPS + 1):.4f}")
