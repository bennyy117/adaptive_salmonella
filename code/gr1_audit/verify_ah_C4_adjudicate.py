# -*- coding: utf-8 -*-
"""Phan xu khieu nai cua kiem toan ve C4 (dot AH, du doan AH9: dong cua o khong gene).

  /c/Python313/python.exe code/gr1_audit/verify_ah_C4_adjudicate.py \
      > results/gr1_audit_20261208/verify_ah_C4_adjudicate_console.txt

Cau phai xu: ban goc bao 'trung vi 0,0262 (n 29) so voi 0,8182 (n 491), Mann Whitney mot phia
p = 7,58e-16'. Kiem toan noi so tinh dung nhung phep kiem coi 520 o la doc lap trong khi chung
la 14 va 125 bo gen nam trong vai cum, nen p bi phong len.

Duong di rieng cua tep nay: doc thang tep tho. KHONG import cat.py, common.py, cohort.py,
canon.py, verify.py, audit_ah_*.py hay verify_ah_C4_rederive_*.py. Danh muc goc duoc doc nhu
VAN BAN tu canon.py (ast.literal_eval), khong chay mo-dun. Cac tep da luu cua ban goc
(ah_cells.csv, ah_cum_khang.csv) va cua kiem toan (ah_lineage_cells.csv) chi dung de DOI CHIEU
sau khi da tinh xong.
"""
import ast
import math
import os
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, norm, rankdata

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 60)
pd.set_option("display.max_rows", 400)

GOC = Path(__file__).resolve().parents[2]
RA = GOC / "results/gr1_audit_20261208"
RC = GOC / "results/gr1_catalog_20261208"
BAY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
T0 = time.time()


def tieu_de(x):
    print("\n" + "=" * 110)
    print(x)
    print("=" * 110)


# ------------------------------------------------------------------------------------------
# 0. NAP DU LIEU THO
# ------------------------------------------------------------------------------------------
tieu_de("0. NAP DU LIEU THO (khong qua helper nao cua ban goc hay cua kiem toan)")

src = pd.read_csv(GOC / "data/gr1_gcn/source_samples.csv", dtype=str, keep_default_na=False)
assert len(src) == 1167
mp = pd.read_csv(GOC / "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str, keep_default_na=False)
assert list(mp.columns) == ["BioSample", "GenBank"] and mp.BioSample.is_unique and mp.GenBank.is_unique
src["gid"] = src["NCBI Accession Number"].map(dict(zip(mp.BioSample, mp.GenBank)))
assert src.gid.notna().all() and src.gid.is_unique
src = src.set_index("gid")
N = len(src)

# danh muc goc: doc van ban canon.py, lay dung khoi FAM_DRUG = {...}
van_ban = (GOC / "code/seqgraph_pipeline/canon.py").read_text(encoding="utf-8")
m = re.search(r"^FAM_DRUG\s*=\s*(\{.*?^\})", van_ban, flags=re.S | re.M)
CAT_GOC = ast.literal_eval(m.group(1))
CAT_SUA = {d: list(v) for d, v in CAT_GOC.items()}
CAT_SUA["AXO"].remove("blaHERA")
CAT_SUA["CIP"].remove("gyrA")
CAT_SUA["GEN"].remove("aph")
CAT_SUA["GEN"].append("ant")
print("danh muc sua, 7 thuoc chinh:", {d: CAT_SUA[d] for d in BAY})

uni = pd.read_csv(GOC / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str, keep_default_na=False)
fam = uni[uni.cohort == "internal"].drop(columns="cohort").set_index("key").astype(int)
assert fam.index.is_unique and set(fam.index) == set(src.index) and fam.shape[1] == 30
fam = fam.loc[src.index]
print(f"bo gen noi bo: {N}; ma tran ho gene: {fam.shape}")

# nhan va loi goi cua luat
NHAN = {d: src[f"{d} Concl"].values for d in BAY}
for d in BAY:
    assert set(NHAN[d]) <= {"S", "I", "R"}
LUAT = {}
for d in BAY:
    cols = [f for f in CAT_SUA[d] if f in fam.columns]
    LUAT[d] = fam[cols].values.sum(axis=1) > 0

# 20 bo gen: dinh nghia 06/12 (results/gr1_residual_20261206/PREREGISTRATION.md, bang 'Dinh nghia dung chung')
det = [([] if x.startswith("No ") else x.split()) for x in src["Resistance Determinants"]]


def tach(x):
    if x.startswith("No "):
        return []
    y = x.replace("Cip(I/R)", "Cip")
    tk = re.findall(r"[A-Z][a-z]*", y)
    assert "".join(tk) == y, x
    return tk


tok = [tach(x) for x in src["Resistance Pattern"]]


def co(i, bt):
    return any(re.search(bt, t) for t in det[i])


R_ = {d: NHAN[d] == "R" for d in BAY}
fn = np.zeros((N, 6), bool)
for i in range(N):
    fn[i, 0] = (R_["AMP"][i] and not co(i, r"^bla")) or (R_["AXO"][i] and not co(i, r"^blaCMY|^blaCTX|^blaSHV|^blaFOX"))
    fn[i, 1] = R_["CHL"][i] and not co(i, r"^floR|^cmlA|^catA")
    fn[i, 2] = R_["FIS"][i] and not co(i, r"^sul")
    fn[i, 3] = R_["TET"][i] and not co(i, r"^tet\(")
    fn[i, 4] = ("Gen" in tok[i]) and not co(i, r"^aac\(3\)|^ant\(2''\)")
    fn[i, 5] = ("Cot" in tok[i]) and not co(i, r"^dfrA")
la20 = fn.any(axis=1)
print(f"bo gen co it nhat mot lop khang ma cot determinant khong giai thich (6 lop): {int(la20.sum())}  (ban goc: 20)")

# cum dong: tep ma ban goc dung (folds.csv, cot cluster_L300) va tep nguon (lineage_clusters.csv)
fo = pd.read_csv(GOC / "results/gr1_gcn/lineage_20261116/folds.csv", dtype=str).set_index("genome_id")
lc = pd.read_csv(GOC / "results/seqgraph_data/lineage_clusters.csv", dtype=str).set_index("genome_id")
assert set(fo.index) == set(src.index) == set(lc.index)
CUM = {K: lc[f"cluster_K{K}"].loc[src.index].astype(int).values for K in (50, 100, 150, 200, 300)}
k300_goc = fo.cluster_L300.loc[src.index].astype(int).values
print("cluster_L300 (folds.csv) trung cluster_K300 (lineage_clusters.csv):", bool((k300_goc == CUM[300]).all()))
kich = pd.Series(k300_goc).value_counts()
print(f"so cum K300: {kich.size}; nam cum lon nhat: {kich.head(5).to_dict()}; "
      f"hai cum lon nhat chua {int(kich.iloc[:2].sum())} bo gen = {kich.iloc[:2].sum() / N:.1%}")
print("cach dung cum (doc code/seqgraph_pipeline/lineage_cluster.py): khoang cach Hamming tren core SNP, "
      "lien ket trung binh, cat thanh K cum -> KHONG dung noi dung accessory hay gene khang.")


# ------------------------------------------------------------------------------------------
# 1. BANG O VA TI LE KHANG CUA DONG, TINH LAI
# ------------------------------------------------------------------------------------------
def bang_o(cum, toi_thieu):
    """Moi o khang: ti le khang (cung thuoc) cua cac bo gen CUNG cum, bo chinh no, chi tinh bo gen co nhan S/R."""
    out = []
    for d in BAY:
        c = NHAN[d]
        co_nhan = (c == "S") | (c == "R")
        n_nhan = pd.Series(cum[co_nhan]).value_counts()
        n_R = pd.Series(cum[c == "R"]).value_counts()
        for i in np.where(c == "R")[0]:
            n = int(n_nhan[cum[i]]) - 1
            k = int(n_R[cum[i]]) - 1
            if LUAT[d][i]:
                loai = "co_gene"
            elif la20[i]:
                loai = "khong_gene"
            else:
                loai = "khac"
            out.append((d, src.index[i], int(cum[i]), loai, n, (k / n) if n else np.nan))
    T = pd.DataFrame(out, columns=["thuoc", "genome", "cum", "loai", "n_anh", "ti_le"])
    return T, T[T.n_anh >= toi_thieu].reset_index(drop=True)


def mw_less(a, b):
    return float(mannwhitneyu(a, b, alternative="less").pvalue)


tieu_de("1. TINH LAI DUNG GIAO THUC CUA part_ah3.py (cum K300, tu 5 bo gen cung cum co nhan, bo chinh no)")
TALL, D = bang_o(k300_goc, 5)
print("so o khang theo loai (truoc khi loc cum):", TALL.loai.value_counts().to_dict(),
      "| tong", len(TALL), "(ban goc: 883 co gene, 34 khong gene, 4 khac, 921 o)")
tk = D.groupby("loai").ti_le.agg(n="size", trung_vi="median", q25=lambda v: v.quantile(.25), q75=lambda v: v.quantile(.75))
print(tk.round(4).to_string())
kg = D[D.loai == "khong_gene"].ti_le.values
cg = D[D.loai == "co_gene"].ti_le.values
P_O = mw_less(kg, cg)
print(f"Mann Whitney mot phia, don vi = O: p = {P_O:.3g}   (ban goc: 7,58e-16; kiem toan: 7,58e-16)")
print(f"so o bi loai boi dieu kien 'tu 5 bo gen cung cum co nhan': khong gene {int(((TALL.loai == 'khong_gene') & (TALL.n_anh < 5)).sum())} "
      f"tren {int((TALL.loai == 'khong_gene').sum())}; co gene {int(((TALL.loai == 'co_gene') & (TALL.n_anh < 5)).sum())} "
      f"tren {int((TALL.loai == 'co_gene').sum())} = {((TALL.loai == 'co_gene') & (TALL.n_anh < 5)).sum() / (TALL.loai == 'co_gene').sum():.1%}")

# doi chieu voi tep da luu cua ban goc va cua kiem toan
og = pd.read_csv(RC / "ah_cum_khang.csv")
khop = len(og) == len(D)
for (d, l), sub in D.groupby(["thuoc", "loai"]):
    o2 = og[(og.thuoc == d) & (og.loai == l)]
    khop &= len(o2) == len(sub) and np.allclose(np.sort(o2.ti_le.values), np.sort(sub.ti_le.values), atol=1e-12) \
        and (np.sort(o2.n_cum.values) == np.sort(sub.n_anh.values)).all()
print(f"doi chieu ah_cum_khang.csv cua ban goc ({len(og)} dong): trung tung gia tri theo (thuoc, loai) = {bool(khop)}")
oc = pd.read_csv(RC / "ah_cells.csv")
mm = TALL.merge(oc[["genome", "thuoc", "loai"]], on=["genome", "thuoc"], how="outer", suffixes=("", "_goc"), indicator=True)
print(f"doi chieu ah_cells.csv cua ban goc ({len(oc)} o): ghep du = {bool((mm._merge == 'both').all())}, "
      f"loai trung = {bool((mm.loai == mm.loai_goc).all())}")
try:
    au = pd.read_csv(RA / "ah_lineage_cells.csv")
    m2 = D.merge(au, on=["genome", "thuoc"], how="outer", suffixes=("", "_kt"), indicator=True)
    print(f"doi chieu ah_lineage_cells.csv cua kiem toan ({len(au)} o): ghep du = {bool((m2._merge == 'both').all())}, "
          f"ti le trung = {bool(np.allclose(m2.ti_le, m2.ti_le_kt, atol=1e-12))}, cum trung = {bool((m2.cum == m2.cum_kt).all())}")
except Exception as e:  # noqa: BLE001
    print("khong doc duoc tep cua kiem toan:", e)

# ------------------------------------------------------------------------------------------
# 2. CAU TRUC PHU THUOC CUA 29 + 491 O
# ------------------------------------------------------------------------------------------
tieu_de("2. 520 O NAY CO DOC LAP KHONG: dem bo gen, cum, gia tri khac nhau")
D2 = D[D.loai.isin(["khong_gene", "co_gene"])].reset_index(drop=True)
for l in ("khong_gene", "co_gene"):
    sub = D2[D2.loai == l]
    so_o = sub.groupby("genome").size()
    print(f"  {l}: {len(sub)} o | {sub.genome.nunique()} bo gen | {sub.cum.nunique()} cum | "
          f"{sub.groupby(['cum', 'thuoc']).ngroups} cap (cum, thuoc) | {sub.ti_le.round(9).nunique()} gia tri khac nhau | "
          f"so o moi bo gen: trung vi {so_o.median():.0f}, lon nhat {so_o.max()}")
    print(f"      so o theo cum: {sub.cum.value_counts().to_dict()}")
cgc = D2[D2.loai == "co_gene"].cum.value_counts()
print(f"  ba cum nhieu o co gene nhat {list(cgc.index[:3])} chiem {cgc.iloc[:3].sum() / cgc.sum():.1%} so o co gene; "
      f"kich thuoc cac cum: { {int(c): int(kich[c]) for c in cgc.index} }")
chung = set(D2[D2.loai == "khong_gene"].genome) & set(D2[D2.loai == "co_gene"].genome)
print(f"  bo gen co o o CA HAI nhom: {sorted(chung)} -> so bo gen khac nhau: {D2.genome.nunique()}")
ckg = set(D2[D2.loai == "khong_gene"].cum)
trong = D2[(D2.loai == "co_gene") & D2.cum.isin(ckg)]
ngoai = D2[(D2.loai == "co_gene") & ~D2.cum.isin(ckg)]
print(f"  o CO gene nam trong chinh cac cum chua o khong gene {sorted(ckg)}: {len(trong)} o, trung vi {trong.ti_le.median():.4f}; "
      f"o co gene o cac cum khac: {len(ngoai)} o, trung vi {ngoai.ti_le.median():.4f}")
print("  theo tung cum chung, trung vi ti le cua hai loai o:")
print(D2[D2.cum.isin(ckg)].pivot_table(index="cum", columns="loai", values="ti_le", aggfunc=["size", "median"]).round(4).to_string())
# phan phuong sai cua ti_le nam GIUA cac cum (eta binh phuong)
tb = D2.ti_le.mean()
ss_tong = float(((D2.ti_le - tb) ** 2).sum())
ss_giua = float(D2.groupby("cum").ti_le.apply(lambda v: len(v) * (v.mean() - tb) ** 2).sum())
ss_giua_ct = float(D2.groupby(["cum", "thuoc"]).ti_le.apply(lambda v: len(v) * (v.mean() - tb) ** 2).sum())
print(f"  phan phuong sai cua ti_le nam giua cac cum: {ss_giua / ss_tong:.4f}; giua cac cap (cum, thuoc): {ss_giua_ct / ss_tong:.6f} "
      f"-> gia tri cua mot o gan nhu do cap (cum, thuoc) quyet dinh, khong do o hay bo gen")

# ------------------------------------------------------------------------------------------
# 3. DON VI DUNG: BO GEN
# ------------------------------------------------------------------------------------------
tieu_de("3. GOP VE BO GEN (mot gia tri moi bo gen cho moi nhom)")


def khoi(Dx, ham):
    a = Dx[Dx.loai == "khong_gene"].groupby("genome").ti_le.agg(ham)
    b = Dx[Dx.loai == "co_gene"].groupby("genome").ti_le.agg(ham)
    return a, b


KQ3 = {}
for ten, ham in (("trung binh", "mean"), ("trung vi", "median")):
    a, b = khoi(D2, ham)
    p = mw_less(a.values, b.values)
    KQ3[ten] = p
    print(f"  mot gia tri moi bo gen = {ten} cac o cua no: {len(a)} so voi {len(b)} bo gen; trung vi {a.median():.4f} so voi {b.median():.4f}; "
          f"Mann Whitney mot phia p = {p:.3g}")
a_max, _ = khoi(D2, "max")
_, b_min = khoi(D2, "min")
p_xau = mw_less(a_max.values, b_min.values)
print(f"  truong hop bat loi nhat (o khong gene lay gia tri LON nhat cua bo gen, o co gene lay gia tri NHO nhat): p = {p_xau:.3g}")
P_BG = KQ3["trung binh"]
print(f"  => p muc bo gen {P_BG:.3g} so voi p muc o {P_O:.3g}: lech {math.log10(P_BG / P_O):.2f} bac thap phan")

# p chinh xac cua tong hang muc bo gen (hoan vi nhan giua 139 khoi), bang quy hoach dong
a, b = khoi(D2, "mean")
gia_tri = np.concatenate([a.values, b.values])
hang2 = np.rint(2 * rankdata(gia_tri)).astype(int)        # hang giua nhan doi -> so nguyen
quan_sat = int(hang2[:len(a)].sum())
S = int(np.sort(hang2)[-len(a):].sum())
dp = np.zeros((len(a) + 1, S + 1))
dp[0, 0] = 1.0
for w in hang2:
    for k in range(len(a), 0, -1):
        dp[k, w:] += dp[k - 1, :S + 1 - w]
tong_cach = math.comb(len(gia_tri), len(a))
assert abs(dp[len(a)].sum() / tong_cach - 1) < 1e-9
P_BG_CX = float(dp[len(a), :quan_sat + 1].sum() / tong_cach)
print(f"  p CHINH XAC cua tong hang (chon {len(a)} trong {len(gia_tri)} khoi, {tong_cach:.3e} cach): {P_BG_CX:.3g}; "
      f"san thap nhat co the dat = {1 / tong_cach:.3g}")
print(f"     tong hang nhan doi quan sat {quan_sat}; nho nhat co the {int(np.sort(hang2)[:len(a)].sum())}; "
      f"so khoi co gia tri <= gia tri lon nhat cua nhom khong gene ({a.max():.4f}): {int((gia_tri <= a.max()).sum())}")

# ------------------------------------------------------------------------------------------
# 4. PHEP KIEM MUC O CO GIU DUOC MUC SAI LAM LOAI I KHONG, KHI NHAN 'KHONG GENE' LA NGAU NHIEN GIUA CAC BO GEN
# ------------------------------------------------------------------------------------------
tieu_de("4. HIEU CHUAN THONG KE CUA CHINH BAN GOC: hoan vi nhan giua cac khoi (bo gen x nhom), giu nguyen o trong khoi")
gt = D2.ti_le.values
hang = rankdata(gt)
_, dem = np.unique(gt, return_counts=True)
TIE = float((dem ** 3 - dem).sum())
NN = len(gt)


def p_tu_tong(nA, RA):
    """p mot phia (A nho hon B) cua Mann Whitney tiem can, co sua hoa va sua lien tuc, nhu scipy."""
    nB = NN - nA
    U = RA - nA * (nA + 1) / 2.0
    sd = np.sqrt(nA * nB / 12.0 * ((NN + 1) - TIE / (NN * (NN - 1))))
    return norm.cdf((U - nA * nB / 2.0 + 0.5) / sd)


laA = (D2.loai == "khong_gene").values
p_tu_viet = float(p_tu_tong(int(laA.sum()), float(hang[laA].sum())))
print(f"  cong thuc tu viet tren du lieu that: p = {p_tu_viet:.6g}; scipy: {P_O:.6g}; trung = {bool(abs(p_tu_viet / P_O - 1) < 1e-9)}")


def hoan_vi(nhan_khoi, la_A_khoi, so_lan, hat):
    """nhan_khoi: ma khoi cua tung o. Chon ngau nhien so khoi bang so khoi A, moi o di theo khoi cua no."""
    ma, vt = np.unique(nhan_khoi, return_inverse=True)
    m_k = np.bincount(vt).astype(float)
    r_k = np.bincount(vt, weights=hang)
    so_A = int(la_A_khoi.sum())
    p_qs = float(p_tu_tong(m_k[la_A_khoi].sum(), r_k[la_A_khoi].sum()))
    rng = np.random.default_rng(hat)
    dem_cuc = 0
    duoi = {0.05: 0, 0.001: 0, 1e-6: 0}
    nho_nhat = 1.0
    con = so_lan
    while con > 0:
        lo = min(con, 50000)
        chon = np.argpartition(rng.random((lo, len(ma))), so_A, axis=1)[:, :so_A]
        nA = m_k[chon].sum(axis=1)
        RA_ = r_k[chon].sum(axis=1)
        p = p_tu_tong(nA, RA_)
        dem_cuc += int((p <= p_qs * (1 + 1e-9)).sum())
        for a_ in duoi:
            duoi[a_] += int((p < a_).sum())
        nho_nhat = min(nho_nhat, float(p.min()))
        con -= lo
    return dict(so_khoi=len(ma), so_A=so_A, p_qs=p_qs, dem=dem_cuc, so_lan=so_lan, duoi=duoi, nho_nhat=nho_nhat)


B = 3_000_000
# (a) khoi = (bo gen, nhom): phep dong nhat cho dung 29 so voi 491 o cua ban goc
khoi_a = (D2.genome + "|" + D2.loai).values
ma_a = np.unique(khoi_a)
kq = hoan_vi(khoi_a, np.array([x.endswith("|khong_gene") for x in ma_a]), B, 20261208)
print(f"  (a) khoi = bo gen x nhom: {kq['so_khoi']} khoi, {kq['so_A']} khoi mang nhan khong gene; p muc o quan sat = {kq['p_qs']:.3g}")
print(f"      {kq['so_lan']:,} lan hoan vi: so lan p muc o <= quan sat: {kq['dem']} -> p hieu chuan = {(kq['dem'] + 1) / (kq['so_lan'] + 1):.3g} "
      f"(san cua mo phong {1 / (kq['so_lan'] + 1):.3g}); p muc o nho nhat gap trong mo phong: {kq['nho_nhat']:.3g}")
print("      muc sai lam loai I cua phep kiem muc O khi nhan duoc gan ngau nhien cho bo gen (danh nghia -> thuc te):")
for a_, c_ in kq["duoi"].items():
    print(f"        danh nghia {a_:g}: thuc te {c_ / kq['so_lan']:.4g}  (phong len {c_ / kq['so_lan'] / a_:.1f} lan)")
KQ_A = kq
# (b) khoi = bo gen nguyen ven (bo gen co o o ca hai nhom dua ca 7 o sang nhom khong gene)
khoi_b = D2.genome.values
ma_b = np.unique(khoi_b)
gen_kg = set(D2[D2.loai == "khong_gene"].genome)
kq = hoan_vi(khoi_b, np.array([x in gen_kg for x in ma_b]), B, 20261209)
print(f"  (b) khoi = bo gen nguyen ven: {kq['so_khoi']} bo gen, {kq['so_A']} mang nhan; p muc o quan sat (35 so voi 485 o) = {kq['p_qs']:.3g}")
print(f"      {kq['so_lan']:,} lan hoan vi: so lan p <= quan sat: {kq['dem']} -> p hieu chuan = {(kq['dem'] + 1) / (kq['so_lan'] + 1):.3g}; "
      f"p nho nhat gap: {kq['nho_nhat']:.3g}")
for a_, c_ in kq["duoi"].items():
    print(f"        danh nghia {a_:g}: thuc te {c_ / kq['so_lan']:.4g}  (phong len {c_ / kq['so_lan'] / a_:.1f} lan)")
KQ_B = kq

# (c) lap lai phep hoan vi cua kiem toan: thong ke = trung vi ti le cua moi o thuoc cac bo gen duoc chon
per = [v.ti_le.values for _, v in D2.groupby("genome")]
ten = [k for k, _ in D2.groupby("genome")]
vt_kg = [i for i, k in enumerate(ten) if k in gen_kg]
qs = float(np.median(np.concatenate([per[i] for i in vt_kg])))
rng = np.random.default_rng(7)
dem_tv = 0
LAN = 100000
for _ in range(LAN):
    pick = rng.choice(len(per), size=len(vt_kg), replace=False)
    dem_tv += np.median(np.concatenate([per[j] for j in pick])) <= qs
print(f"  (c) thong ke cua kiem toan (trung vi cua nhom, {len(per)} bo gen, chon {len(vt_kg)}): quan sat {qs:.4f}; "
      f"{LAN:,} lan -> p = {(dem_tv + 1) / (LAN + 1):.3g}   (kiem toan: 0,00035 voi 20.000 lan; 0,000225 voi 200.000 lan)")

# ------------------------------------------------------------------------------------------
# 5. MUC CUM
# ------------------------------------------------------------------------------------------
tieu_de("5. MUC CUM")
ac = D2[D2.loai == "khong_gene"].groupby("cum").ti_le.mean()
bc = D2[D2.loai == "co_gene"].groupby("cum").ti_le.mean()
p_cum = mw_less(ac.values, bc.values)
print(f"  lap lai kiem toan: moi cum mot gia tri cho moi nhom: {len(ac)} so voi {len(bc)} cum; trung vi {ac.median():.4f} so voi {bc.median():.4f}; "
      f"Mann Whitney mot phia p = {p_cum:.3g}; san chinh xac 1/C({len(ac) + len(bc)},{len(ac)}) = {1 / math.comb(len(ac) + len(bc), len(ac)):.3g}")
print(f"  NHUNG hai mau nay khong roi nhau: cum co mat o CA HAI nhom: {sorted(set(ac.index) & set(bc.index))} "
      f"(trong {len(set(ac.index) | set(bc.index))} cum khac nhau) -> phep Mann Whitney hai mau doc lap cung khong hop le o muc nay")
# bang cum: so bo gen khang khong gene / co gene va ti le khang chung cua cum
cum_tb = []
for c in sorted(set(D2.cum)):
    sub = D2[D2.cum == c]
    cum_tb.append(dict(cum=c, kich_thuoc=int(kich[c]), bg_khong_gene=sub[sub.loai == "khong_gene"].genome.nunique(),
                       bg_co_gene=sub[sub.loai == "co_gene"].genome.nunique(),
                       o_khong_gene=int((sub.loai == "khong_gene").sum()), o_co_gene=int((sub.loai == "co_gene").sum()),
                       ti_le_tb=round(float(sub.ti_le.mean()), 4)))
CT = pd.DataFrame(cum_tb)
print(CT.to_string(index=False))
# bootstrap theo cum: boc lai cac cum co o duoc phan tich, tinh lai hieu hai trung vi
rng = np.random.default_rng(11)
ds = sorted(set(D2.cum))
kg_cum = {c: D2[(D2.cum == c) & (D2.loai == "khong_gene")].ti_le.values for c in ds}
cg_cum = {c: D2[(D2.cum == c) & (D2.loai == "co_gene")].ti_le.values for c in ds}
hieu, rong = [], 0
for _ in range(20000):
    boc = rng.choice(ds, size=len(ds), replace=True)
    x = np.concatenate([kg_cum[c] for c in boc])
    y = np.concatenate([cg_cum[c] for c in boc])
    if len(x) == 0 or len(y) == 0:
        rong += 1
        continue
    hieu.append(np.median(y) - np.median(x))
hieu = np.array(hieu)
print(f"  bootstrap theo CUM ({len(ds)} cum, 20.000 lan; mo ta, khong chot truoc): {rong} lan mot nhom rong; "
      f"hieu trung vi (co gene tru khong gene) quan sat {np.median(cg) - np.median(kg):.4f}; "
      f"phan vi 2,5 / 50 / 97,5 = {np.percentile(hieu, 2.5):.4f} / {np.percentile(hieu, 50):.4f} / {np.percentile(hieu, 97.5):.4f}; "
      f"ti le lan boc co hieu <= 0,10: {(hieu <= 0.10).mean():.4f}; hieu <= 0: {(hieu <= 0).mean():.4f}")

# ------------------------------------------------------------------------------------------
# 6. DANG DEM MA KIEM TOAN DE NGHI
# ------------------------------------------------------------------------------------------
tieu_de("6. DANG DEM: bo gen nam trong hai cum lon nhat (174, 219)")
co_R = np.zeros(N, bool)
sot = np.zeros(N, bool)
for d in BAY:
    co_R |= R_[d]
    sot |= R_[d] & ~LUAT[d]
la17 = la20 & sot
lon = np.isin(k300_goc, list(kich.index[:2]))
print(f"  bo gen co it nhat mot o khang (7 thuoc): {int(co_R.sum())}; bo gen co o luat bo sot: {int(sot.sum())}; "
      f"trong 20 bo gen: {int(la17.sum())}; so o cua chung: {int(sum((R_[d] & ~LUAT[d] & la20).sum() for d in BAY))}")
t1 = [[int((la17 & lon).sum()), int((la17 & ~lon).sum())], [int((co_R & ~la17 & lon).sum()), int((co_R & ~la17 & ~lon).sum())]]
print(f"  17 bo gen: {t1[0][0]} trong hai cum lon, {t1[0][1]} ngoai; {sum(t1[1])} bo gen khang khac: {t1[1][0]} trong, {t1[1][1]} ngoai; "
      f"Fisher hai phia p = {fisher_exact(t1)[1]:.3g}, mot phia p = {fisher_exact(t1, alternative='greater')[1]:.3g}")
t2 = [t1[0], [int((~co_R & lon).sum()), int((~co_R & ~lon).sum())]]
print(f"  bo gen nhay ca 7 thuoc: {t2[1][0]} tren {sum(t2[1])} = {t2[1][0] / sum(t2[1]):.1%} trong hai cum lon; 17 bo gen: {t1[0][0] / 17:.1%}; "
      f"Fisher hai phia p = {fisher_exact(t2)[1]:.3g}")
print(f"  cum cua 17 bo gen: {pd.Series(k300_goc[la17]).value_counts().to_dict()}")
kgA = TALL[TALL.loai == "khong_gene"]
print(f"  5 o khong gene bi loai vi cum nho: {kgA[kgA.n_anh < 5][['thuoc', 'cum', 'n_anh', 'ti_le']].round(4).to_dict('records')}")
print(f"  trong 29 o giu lai: {int((kg <= 0.10).sum())} o co dong duoi 10% khang, lon nhat {kg.max():.4f}")

# ------------------------------------------------------------------------------------------
# 7. DO NHAY: MUC CAT CUM VA SO BO GEN TOI THIEU
# ------------------------------------------------------------------------------------------
tieu_de("7. DO NHAY voi muc cat cum K va so bo gen cung cum toi thieu")
dn = []
for K in (50, 100, 150, 200, 300):
    for mn in (1, 5, 10):
        _, Dk = bang_o(CUM[K], mn)
        x = Dk[Dk.loai == "khong_gene"].ti_le.values
        y = Dk[Dk.loai == "co_gene"].ti_le.values
        xa, yb = khoi(Dk, "mean")
        dn.append(dict(K=K, toi_thieu=mn, n_kg=len(x), n_cg=len(y), tv_kg=round(float(np.median(x)), 4), tv_cg=round(float(np.median(y)), 4),
                       p_o=mw_less(x, y), bg_kg=len(xa), bg_cg=len(yb), p_bo_gen=mw_less(xa.values, yb.values),
                       cum_kg=Dk[Dk.loai == "khong_gene"].cum.nunique(), cum_cg=Dk[Dk.loai == "co_gene"].cum.nunique()))
DN = pd.DataFrame(dn)
print(DN.to_string(index=False, float_format=lambda v: f"{v:.3g}"))

# ------------------------------------------------------------------------------------------
# 8. THU TU THOI GIAN (X1 cua kiem toan): nhom khong gene da in ra truoc khi AH9 duoc viet?
# ------------------------------------------------------------------------------------------
tieu_de("8. THU TU THOI GIAN cua cac tep (mtime) va noi dung tep ah_lineage.csv do part_ah2 ghi")
for p in ("results/gr1_catalog_20261208/part_ah2_console.txt", "results/gr1_catalog_20261208/ah_lineage.csv",
          "results/gr1_catalog_20261208/PREREGISTRATION_AH.md", "code/gr1_catalog/part_ah3.py",
          "results/gr1_catalog_20261208/ah_cum_khang.csv", "results/gr1_catalog_20261208/part_ah3_console.txt"):
    print(f"  {time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(os.path.getmtime(GOC / p)))}  {p}")
al = pd.read_csv(RC / "ah_lineage.csv")
du = al[al.n_co_nhan >= 5]
print(f"  ah_lineage.csv (part_ah2, 'mo ta, khong chot truoc'): {len(al)} o khong gene, {len(du)} o co cum tu 5 bo gen co nhan, "
      f"trung vi ti_le_khang_cum = {du.ti_le_khang_cum.median():.4f}, lon nhat {du.ti_le_khang_cum.max():.4f}")
print("  -> nhanh 'khong gene' cua AH9 (29 o, trung vi 0,0262) da nam tren man hinh truoc lan sua cuoi cua tep chot truoc.")

# ------------------------------------------------------------------------------------------
# 9. TOM TAT
# ------------------------------------------------------------------------------------------
tieu_de("9. TOM TAT PHAN XU")
print(f"  so cua ban goc tai lap: trung vi {np.median(kg):.4f} (n {len(kg)}) so voi {np.median(cg):.4f} (n {len(cg)}), p muc o {P_O:.3g}")
print(f"  don vi doc lap thuc: {D2[D2.loai == 'khong_gene'].genome.nunique()} so voi {D2[D2.loai == 'co_gene'].genome.nunique()} bo gen, "
      f"trong {D2[D2.loai == 'khong_gene'].cum.nunique()} va {D2[D2.loai == 'co_gene'].cum.nunique()} cum")
print(f"  p muc bo gen: Mann Whitney tiem can {P_BG:.3g}; chinh xac {P_BG_CX:.3g}; "
      f"thong ke cua ban goc hieu chuan bang hoan vi khoi: {(KQ_A['dem'] + 1) / (KQ_A['so_lan'] + 1):.3g}; "
      f"thong ke trung vi cua kiem toan: {(dem_tv + 1) / (LAN + 1):.3g}")
print(f"  nguong chot truoc p < 0,001: muc bo gen {'DAT' if max(P_BG, P_BG_CX) < 0.001 else 'TRUOT'}; "
      f"muc cum khong the dat (san {1 / math.comb(len(ac) + len(bc), len(ac)):.3g} > 0,001)")
print(f"  thoi gian chay: {time.time() - T0:.1f} giay")
D.to_csv(RA / "verify_ah_C4_adjudicate_cells.csv", index=False)
DN.to_csv(RA / "verify_ah_C4_adjudicate_sensitivity.csv", index=False)
