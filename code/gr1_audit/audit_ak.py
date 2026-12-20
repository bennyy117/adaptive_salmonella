"""Kiem toan doc lap dot AK (ho claim 'ak'), phan 1: tinh lai C1 toi C6 bang duong rieng.

  /c/Python313/python.exe code/gr1_audit/audit_ak.py > results/gr1_audit_20261208/ak_console.txt

Vai: trong tai ben ngoai. KHONG import cat.py, common.py, cohort.py, canon.py, verify.py.
Doc thang tep tho bang dtype=str, tu viet vong cham, tu viet phep xep lop CLSI tu ban ghi
BV-BRC tho (external_amr_raw.csv) de kiem ca buoc suy nhan chu khong chi con so cuoi.
Khong sua tep nao co san. Chi ghi vao code/gr1_audit/ va results/gr1_audit_20261208/.
"""
import sys
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats, optimize

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 80)
pd.set_option("display.max_rows", 400)

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"
OUT.mkdir(parents=True, exist_ok=True)

D6 = ["AMP", "AXO", "CHL", "FIS", "FOX", "TET"]
D10 = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET", "CIP", "NAL", "GEN"]
# Danh muc GOC, chep tay tu code/seqgraph_pipeline/canon.py (kiem lai bang cach doc van ban tep o duoi)
CAT_GOC = {
    "AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA", "blaDHA",
            "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AUG": ["blaCMY", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM",
            "blaKPC", "blaHERA"],
    "FOX": ["blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "CHL": ["floR", "cat", "cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
    "CIP": ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"],
    "NAL": ["qnr", "gyrA", "parC", "oqx"],
    "GEN": ["aac", "aph"],
}
# Danh muc SUA theo de bai: bo blaHERA khoi AXO, bo gyrA khoi CIP, bo aph khoi GEN, them ant vao GEN
CAT_SUA = {d: list(v) for d, v in CAT_GOC.items()}
CAT_SUA["AXO"].remove("blaHERA")
CAT_SUA["CIP"].remove("gyrA")
CAT_SUA["GEN"].remove("aph")
CAT_SUA["GEN"].append("ant")


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, mid - half), min(1.0, mid + half))


def hyper_tail_ge(x, K, n, N):
    """P(X >= x), X ~ sieu boi: N ca the, K 'su kien', rut n. Cong so nguyen chinh xac."""
    tot = math.comb(N, n)
    s = 0
    for t in range(x, min(K, n) + 1):
        s += math.comb(K, t) * math.comb(N - K, n - t)
    return s / tot


def binom_tail_ge(x, n, p):
    return float(sum(math.comb(n, t) * p ** t * (1 - p) ** (n - t) for t in range(x, n + 1)))


def mc_dong_nhat(k, n, B=400000, seed=20261208):
    """Phep kiem dong nhat chinh xac Monte Carlo cho bang r x 2, hai le co dinh.

    k[i] su kien trong n[i] ca the cua nhom i. Thong ke: chi binh phuong Pearson.
    Rut sieu boi nhieu chieu (K su kien roi ngau nhien vao cac nhom theo co nhom).
    """
    k = np.asarray(k, dtype=np.int64)
    n = np.asarray(n, dtype=np.int64)
    K, N = int(k.sum()), int(n.sum())
    e1 = n * K / N
    e0 = n * (N - K) / N

    def stat(kk):
        return ((kk - e1) ** 2 / e1 + ((n - kk) - e0) ** 2 / e0).sum(axis=-1)

    rng = np.random.default_rng(seed)
    sim = rng.multivariate_hypergeometric(n, K, size=B)
    s0 = float(stat(k))
    s = stat(sim)
    return s0, float((np.sum(s >= s0 - 1e-9) + 1) / (B + 1))


def bb_fit(k, n):
    """Uoc luong hop ly cuc dai cua beta nhi thuc (a, b) tren cac nhom (k_i, n_i)."""
    k = np.asarray(k)
    n = np.asarray(n)

    def nll(t):
        a, b = np.exp(t)
        return -float(np.sum(stats.betabinom.logpmf(k, n, a, b)))

    best = None
    for s0 in [(-1.0, 3.0), (0.0, 4.0), (-3.0, 0.0), (1.0, 5.0), (-2.0, 2.0), (-4.0, -1.0)]:
        r = optimize.minimize(nll, s0, method="Nelder-Mead",
                              options=dict(xatol=1e-9, fatol=1e-11, maxiter=8000, maxfev=8000))
        if best is None or r.fun < best.fun:
            best = r
    a, b = np.exp(best.x)
    return float(a), float(b), float(best.fun)


def gach(t):
    print("\n" + "=" * 100)
    print(t)
    print("=" * 100)


# ====================================================================================== A. NAP
gach("A. NAP TEP THO VA KIEM TRA TOAN VEN")
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
FAM = [c for c in uni.columns if c not in ("cohort", "key")]
assert len(FAM) == 30, len(FAM)
assert not uni.duplicated(["cohort", "key"]).any()
XE = uni[uni.cohort == "external"].set_index("key")[FAM].astype(int)
XI = uni[uni.cohort == "internal"].set_index("key")[FAM].astype(int)
assert set(np.unique(XE.values)) <= {0, 1} and set(np.unique(XI.values)) <= {0, 1}
print(f"ma tran ho: ngoai {XE.shape}, noi bo {XI.shape}; gia tri chi 0/1; khoa khong trung")
print(f"khoa ngoai neu doc bang so thuc thi sap {int(pd.to_numeric(XE.index.to_series()).duplicated().sum())} cap "
      f"(vi du 149539.349 va 149539.3490) -> o day giu chuoi")

LAB_ALL = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv",
                      dtype=str).set_index("genome_id")
SRC_ALL = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv",
                      dtype=str).set_index("genome_id")
META_ALL = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
META_ALL = META_ALL.rename(columns={META_ALL.columns[0]: "genome_id"}).set_index("genome_id")
for nm, fr in (("nhan", LAB_ALL), ("nguon", SRC_ALL), ("meta", META_ALL)):
    assert fr.index.is_unique, nm
assert (LAB_ALL.index == SRC_ALL.index).all()
assert XE.index.isin(LAB_ALL.index).all() and XE.index.isin(META_ALL.index).all()
LAB = LAB_ALL.loc[XE.index]
SRC = SRC_ALL.loc[XE.index]
META = META_ALL.loc[XE.index]
print(f"bang nhan {LAB_ALL.shape}, bang nguon {SRC_ALL.shape}, meta {META_ALL.shape}; "
      f"giao voi ma tran ho: {len(XE)} bo gen; {len(LAB_ALL) - len(XE)} bo gen co nhan ma khong co ma tran")
print("gia tri nhan:", sorted(set(pd.unique(LAB[D10].values.ravel())) - {np.nan}),
      "| gia tri nguon:", sorted(set(pd.unique(SRC[D10].values.ravel())) - {np.nan}))
# o co nguon ma khong co nhan, hoac nguoc lai
lech = int(((SRC[D10].notna()) != (LAB[D10].notna())).values.sum())
print(f"o ma 'co nguon' khac 'co nhan': {lech}")
ZERO_E = XE.sum(axis=1) == 0
print(f"bo gen ngoai mang 0 ho: {int(ZERO_E.sum())} tren {len(XE)} ({ZERO_E.mean():.1%})")

# kiem danh muc chep tay voi van ban canon.py (khong import)
txt = (ROOT / "code/seqgraph_pipeline/canon.py").read_text(encoding="utf-8")
ns = {}
exec(txt[txt.index("FAM_DRUG = {"):], ns)   # chi doan dict FAM_DRUG o cuoi tep
assert {d: list(v) for d, v in ns["FAM_DRUG"].items()} == CAT_GOC, "danh muc goc chep tay lech canon.py"
print("danh muc goc chep tay trung FAM_DRUG trong canon.py")

# ============================================================= B. TU SUY LAI NHAN TU BAN GHI THO
gach("B. TU SUY LAI NHAN VA NGUON NHAN TU external_amr_raw.csv (duong doc lap voi part_d.py)")
RAW = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
AB = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO",
      "chloramphenicol": "CHL", "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET",
      "ciprofloxacin": "CIP", "nalidixic acid": "NAL", "gentamicin": "GEN"}
rw = RAW[RAW.antibiotic.isin(AB)].copy()
rw["drug"] = rw.antibiotic.map(AB)
print("ban ghi 10 thuoc theo cot evidence:", rw.evidence.fillna("(trong)").value_counts().to_dict())
may = rw.evidence == "Computational Method"
# (1) kieu hinh do phong thi nghiem ghi san (S/R), moi ban ghi KHONG phai Computational
ph = rw[~may & rw.resistant_phenotype.isin(["Resistant", "Susceptible"])].copy()
ph["y"] = (ph.resistant_phenotype == "Resistant").astype(float)
gph = ph.groupby(["genome_id", "drug"]).y.mean()
lab_ph = gph.map(lambda m: np.nan if m == 0.5 else float(m > 0.5)).unstack()
# (2) MIC do that, ban ghi Laboratory Method, don vi mg/L, gia tri so
# nguong CLSI M100 (S toi da, R toi thieu), mg/L
BP = {"AMP": (8, 32), "AUG": (8, 32), "AXO": (1, 4), "CHL": (8, 32), "FIS": (256, 512),
      "FOX": (8, 32), "TET": (4, 16)}
mic = rw[(rw.evidence == "Laboratory Method") & (rw.measurement_unit == "mg/L") & rw.drug.isin(BP)].copy()
mic["v"] = pd.to_numeric(mic.measurement_value, errors="coerce")
mic = mic[mic.v.notna()].copy()
mic["sign"] = mic.measurement_sign.fillna("")


def xep_lop(sign, v, smax, rmin):
    # khoang chua MIC that tren day pha loang gap doi
    if sign == ">":
        lo, hi = 2 * v, math.inf
    elif sign == ">=":
        lo, hi = v, math.inf
    elif sign == "<=":
        lo, hi = 0.0, v
    elif sign == "<":
        lo, hi = 0.0, v / 2
    else:                      # '', '=', '==': gia tri chinh xac
        lo, hi = v, v
    if lo >= rmin:
        return "R"
    if hi <= smax:
        return "S"
    if lo > smax and hi < rmin:
        return "I"
    return "?"


mic["cls"] = [xep_lop(s, v, *BP[d]) for s, v, d in zip(mic.sign, mic.v, mic.drug)]
gm = mic.groupby(["genome_id", "drug"]).cls.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "xung_dot")
MICCLS = gm.unstack()          # lop S/I/R/?/xung_dot theo o, CA AUG
print("o MIC lab theo lop (moi bo gen co ban ghi, 7 thuoc):",
      {k: int((MICCLS == k).values.sum()) for k in ("S", "I", "R", "?", "xung_dot")})

my_ph = lab_ph.reindex(index=XE.index, columns=D6)
my_cls = MICCLS.reindex(index=XE.index, columns=D6)
my_y = my_cls.replace({"R": 1.0, "S": 0.0, "I": np.nan, "?": np.nan, "xung_dot": np.nan}).astype(float)
my_src = pd.DataFrame(np.where(my_ph.notna(), "kieu_hinh", np.where(my_y.notna(), "MIC", "")),
                      index=XE.index, columns=D6)
my_lab = my_ph.where(my_ph.notna(), my_y)
f_src = SRC[D6].fillna("")
f_lab = LAB[D6].apply(pd.to_numeric)
print("so o (2.518 bo gen x 6 thuoc) ma NGUON em tu suy khac tep:", int((my_src != f_src).values.sum()))
print("so o ma NHAN em tu suy khac tep:",
      int(((my_lab != f_lab) & ~(my_lab.isna() & f_lab.isna())).values.sum()))

# nhom 'kieu_hinh' trong tep nguon thuc ra la gi: lab hay may?
kh = (f_src == "kieu_hinh")
n_kh = int(kh.values.sum())
key_lab = set(zip(ph.genome_id, ph.drug))
ph_LM = rw[(rw.evidence == "Laboratory Method") & rw.resistant_phenotype.isin(["Resistant", "Susceptible"])]
key_LM = set(zip(ph_LM.genome_id, ph_LM.drug))
ph_may = rw[may & rw.resistant_phenotype.isin(["Resistant", "Susceptible"])]
key_may = set(zip(ph_may.genome_id, ph_may.drug))
c_lab = c_LM = c_chi_may = 0
for d in D6:
    for g in kh.index[kh[d].to_numpy()]:
        c_lab += (g, d) in key_lab
        c_LM += (g, d) in key_LM
        c_chi_may += ((g, d) in key_may) and ((g, d) not in key_lab)
print(f"o 'kieu_hinh' (6 thuoc, 2.518 bo gen): {n_kh}; co ban ghi KHONG phai may kem S/R: {c_lab}; "
      f"trong do evidence = 'Laboratory Method': {c_LM}; chi co ban ghi may: {c_chi_may}")
tm = ph[ph.set_index(["genome_id", "drug"]).index.isin(
    [(g, d) for d in D6 for g in kh.index[kh[d].to_numpy()]])]
print("  phuong phap do cua cac ban ghi ay:",
      tm.laboratory_typing_method.fillna("(trong)").value_counts().to_dict())
print("  tieu chuan doc:", tm.testing_standard.fillna("(trong)").str.slice(0, 20).value_counts().to_dict())
# ti le o chi-may trong bang nhan CU (seqgraph_data/external_labels.csv) de doi chieu con so 75,9
used = pd.read_csv(ROOT / "results/seqgraph_data/external_labels.csv", dtype=str)
used = used.rename(columns={used.columns[0]: "genome_id"}).set_index("genome_id")
lab10 = lab_ph.reindex(index=used.index, columns=D10)
co = used[D10].notna()
print(f"bang nhan CU (external_labels.csv): {int(co.values.sum())} o co nhan; trong do khong co kieu hinh lab "
      f"(chi may): {int((co & lab10.isna()).values.sum())} = {(co & lab10.isna()).values.sum() / co.values.sum():.4f}")
print("-> 75,9 phan tram la ti le o chi-may cua bang nhan CU, KHONG phai cua nhom 'kieu_hinh' trong tep nguon.")

# AUG: co MIC do that khong?
aug_cls = MICCLS.reindex(index=XE.index)["AUG"]
aug_ph = lab_ph.reindex(index=XE.index)["AUG"]
print(f"AUG trong 2.518 bo gen: {int(aug_cls.notna().sum())} bo gen co MIC lab; "
      f"{int((aug_cls.notna() & aug_ph.isna()).sum())} trong do khong co kieu hinh ghi san; lop CLSI cua nhom nay:",
      aug_cls[aug_ph.isna()].value_counts().to_dict())

# ================================================================================ C1
gach("C1. O CO NGUON 'MIC': SO O, SO O KHANG, SEROVAR")
HAS = (f_src == "MIC") & f_lab.notna()            # o MIC co nhan
R = HAS & (f_lab == 1.0)
S = HAS & (f_lab == 0.0)
CALL = pd.DataFrame({d: XE[[f for f in CAT_SUA[d] if f in FAM]].sum(axis=1) > 0 for d in D6})
FN = R & ~CALL
FP = S & CALL
t1 = pd.DataFrame(dict(o=HAS.sum(), R=R.sum(), R_trong=R[ZERO_E].sum(), FN=FN.sum(),
                       FN_trong=FN[ZERO_E].sum(), FP=FP.sum()))
print(t1.to_string())
print("TONG:", t1.sum().to_dict())
anyMIC = HAS.any(axis=1)
anyR = R.any(axis=1)
sv = META.serovar
print(f"bo gen co it nhat mot o MIC: {int(anyMIC.sum())}; so serovar: {sv[anyMIC].nunique()}")
print("o khang theo serovar:", R.sum(axis=1).groupby(sv).sum().to_dict())
print("AUG co o nguon 'MIC' trong tep:", int((SRC["AUG"] == "MIC").sum()),
      "| CIP:", int((SRC["CIP"] == "MIC").sum()))
orig = pd.read_csv(ROOT / "results/gr1_catalog_20261208/ak_by_drug.csv")
print("so voi ak_by_drug.csv cua ban goc: ",
      "KHOP" if (orig.set_index("thuoc").loc[D6].to_numpy() == t1.loc[D6].to_numpy()).all() else "LECH")

# tu do lai phep 'soat danh muc' (n_don >= 10; p_don <= 0,25 thi bo; p_don >= 0,75 va p_nen < 0,25 thi them)
print("\nkiem phu: phep soat danh muc tren cohort ngoai (moi nhan trong tep, 10 thuoc) co ra dung danh muc sua khong")
de_nghi = []
for d in D10:
    y = pd.to_numeric(LAB[d]).dropna()
    Xd = XE.loc[y.index]
    listed = [f for f in CAT_GOC[d] if f in FAM]
    any_l = Xd[listed].sum(axis=1) > 0
    p_nen = float(y[~any_l].mean()) if (~any_l).sum() else float("nan")
    for f in FAM:
        oth = [h for h in listed if h != f]
        solo = (Xd[f] == 1) & (Xd[oth].sum(axis=1) == 0)
        n = int(solo.sum())
        if n < 10:
            continue
        p = float(y[solo].mean())
        if f in listed and p <= 0.25:
            de_nghi.append((d, f, "BO", n, round(p, 3)))
        if f not in listed and p >= 0.75 and p_nen < 0.25:
            de_nghi.append((d, f, "THEM", n, round(p, 3)))
print("  de nghi:", de_nghi)

# ================================================================================ C2
gach("C2. O LUAT BO SOT THUOC BO GEN TRONG HO GENE; TI LE BO SOT TRUOC VA SAU")
nFN, nFNz, nR, nRz = int(FN.values.sum()), int(FN[ZERO_E].values.sum()), int(R.values.sum()), int(R[ZERO_E].values.sum())
print(f"bo sot {nFN} tren {nR} o khang = {nFN / nR:.4f}  Wilson [{wilson(nFN, nR)[0]:.4f}; {wilson(nFN, nR)[1]:.4f}]")
print(f"trong so ay thuoc bo gen 0 ho: {nFNz} = {nFNz / nFN:.4f}")
print(f"dat sang mot ben: {nFN - nFNz} tren {nR - nRz} = {(nFN - nFNz) / (nR - nRz):.4f}  "
      f"Wilson [{wilson(nFN - nFNz, nR - nRz)[0]:.4f}; {wilson(nFN - nFNz, nR - nRz)[1]:.4f}]")
giam = 1 - ((nFN - nFNz) / (nR - nRz)) / (nFN / nR)
print(f"muc giam ti le bo sot: {giam:.4f}")
print(f"AK2 (tu mot nua): {nFNz}/{nFN} = {nFNz / nFN:.4f}; neu bot MOT o trong ho: {(nFNz - 1)}/{nFN - 1} = "
      f"{(nFNz - 1) / (nFN - 1):.4f}; neu mot o trong ho thanh o co ho: {nFNz - 1}/{nFN} = {(nFNz - 1) / nFN:.4f}")
g1 = 1 - ((nFN - nFNz + 1) / (nR - nRz + 1)) / (nFN / nR)
print(f"AK3 (giam tu mot nua): {giam:.4f}; neu mot o trong ho thanh o co ho: {g1:.4f}")
# theo bo gen
fn_g = FN.sum(axis=1)
r_g = R.sum(axis=1)
gen_fn = fn_g > 0
print(f"so BO GEN co it nhat mot o bo sot: {int(gen_fn.sum())}; trong do mang 0 ho: {int((gen_fn & ZERO_E).sum())} "
      f"= {(gen_fn & ZERO_E).sum() / gen_fn.sum():.4f}")
print("so o bo sot moi bo gen 0 ho:", fn_g[gen_fn & ZERO_E].to_dict())
# bo tung bo gen 0 ho ra roi tinh lai AK2, AK3
rows = []
for g in fn_g.index[gen_fn & ZERO_E]:
    a = nFNz - int(fn_g[g]); b = nFN - int(fn_g[g]); rr = nR - int(r_g[g])
    red = 1 - ((b - a) / (rr - a)) / (b / rr)
    rows.append(dict(bo_gen=g, serovar=sv[g], so_o=int(fn_g[g]), AK2=round(a / b, 4), AK3=round(red, 4)))
print("bo tung bo gen 0 ho ra:")
print(pd.DataFrame(rows).to_string(index=False))
# bootstrap theo bo gen (don vi doc lap la bo gen, khong phai o)
rng = np.random.default_rng(20261208)
idx = np.where(anyR.to_numpy())[0]
fnv = fn_g.to_numpy()[idx]; fnzv = (fn_g * ZERO_E).to_numpy()[idx]
rv = r_g.to_numpy()[idx]; rzv = (r_g * ZERO_E).to_numpy()[idx]
B = 20000
pick = rng.integers(0, len(idx), size=(B, len(idx)))
bFN = fnv[pick].sum(1); bFNz = fnzv[pick].sum(1); bR = rv[pick].sum(1); bRz = rzv[pick].sum(1)
share = bFNz / np.maximum(bFN, 1)
red = 1 - ((bFN - bFNz) / (bR - bRz)) / (bFN / bR)
print(f"bootstrap theo bo gen (B = {B}): ti le o bo sot thuoc bo gen 0 ho, khoang 95% "
      f"[{np.quantile(share, .025):.3f}; {np.quantile(share, .975):.3f}], P(>= 0,5) = {(share >= 0.5).mean():.3f}")
print(f"                                 muc giam ti le bo sot, khoang 95% "
      f"[{np.quantile(red, .025):.3f}; {np.quantile(red, .975):.3f}], P(>= 0,5) = {(red >= 0.5).mean():.3f}")
# danh muc goc thay vi danh muc sua
CALL0 = pd.DataFrame({d: XE[[f for f in CAT_GOC[d] if f in FAM]].sum(axis=1) > 0 for d in D6})
FN0 = R & ~CALL0
print(f"voi danh muc GOC: bo sot {int(FN0.values.sum())}, thuoc bo gen 0 ho {int(FN0[ZERO_E].values.sum())}")
print("16 o bo sot con lai (bo gen co it nhat mot ho):")
for g in fn_g.index[gen_fn & ~ZERO_E]:
    print(f"  {g} {sv[g]:<12} {META.year[g]}  khang: {[d for d in D6 if R.at[g, d]]}  bo sot: "
          f"{[d for d in D6 if FN.at[g, d]]}  ho: {[f for f in FAM if XE.at[g, f] == 1]}")

# ================================================================================ C3
gach("C3. TI LE KHANG CUA SEROVAR (bo chinh bo gen dang xet), O KHONG GENE so voi O CO GENE")
rows = []
for d in D6:
    for s_ in sorted(sv.unique()):
        ms = (sv == s_).to_numpy()
        n_sd = int(HAS[d].to_numpy()[ms].sum()); r_sd = int(R[d].to_numpy()[ms].sum())
        for g in XE.index[ms & R[d].to_numpy()]:
            n_anh = n_sd - 1
            if n_anh < 10:
                continue
            loai = "khong_gene" if (ZERO_E[g] and not CALL.at[g, d]) else ("co_gene" if CALL.at[g, d] else "khac")
            rows.append(dict(thuoc=d, genome=g, serovar=s_, n_anh=n_anh, ti_le=(r_sd - 1) / n_anh, loai=loai))
L = pd.DataFrame(rows)
print(f"so o khang co du 10 anh em: {len(L)} (tren {nR})")
print(L.groupby("loai").ti_le.agg(n="size", trung_vi="median", q25=lambda v: v.quantile(.25),
                                  q75=lambda v: v.quantile(.75)).round(4).to_string())
kg = L[L.loai == "khong_gene"].ti_le.to_numpy(); cg = L[L.loai == "co_gene"].ti_le.to_numpy()
p1 = stats.mannwhitneyu(kg, cg, alternative="less").pvalue
p2 = stats.mannwhitneyu(kg, cg, alternative="two-sided").pvalue
print(f"Mann Whitney tren O: mot phia p = {p1:.3g}; hai phia p = {p2:.3g} (n {len(kg)} so voi {len(cg)})")
o_goc = pd.read_csv(ROOT / "results/gr1_catalog_20261208/ak_serovar_rate.csv")
print("so voi ak_serovar_rate.csv:", "KHOP" if (len(o_goc) == len(L) and np.allclose(
    np.sort(o_goc.ti_le.to_numpy()), np.sort(L.ti_le.to_numpy()))) else "LECH")
print(f"so gia tri ti_le KHAC NHAU trong ca {len(L)} o: {L.ti_le.round(10).nunique()} "
      f"(toi da 8 serovar x 6 thuoc = 48 gia tri nen); 17 o khong gene thuoc {L[L.loai == 'khong_gene'].genome.nunique()} bo gen, "
      f"{L[L.loai == 'khong_gene'].serovar.nunique()} serovar")
print(L[L.loai == "khong_gene"].sort_values(["genome", "thuoc"]).to_string(index=False))
# (i) gop ve BO GEN: trung binh ti_le tren cac o khang cua bo gen
Lg = L.groupby("genome").agg(tb=("ti_le", "mean"), co_gene=("loai", lambda v: (v == "co_gene").any()),
                             khong=("loai", lambda v: (v == "khong_gene").any()))
a_ = Lg.tb[Lg.khong].to_numpy(); b_ = Lg.tb[Lg.co_gene & ~Lg.khong].to_numpy()
print(f"gop ve BO GEN: {len(a_)} bo gen 0 ho (trung vi {np.median(a_):.4f}) so voi {len(b_)} bo gen co gene "
      f"(trung vi {np.median(b_):.4f}); Mann Whitney mot phia p = "
      f"{stats.mannwhitneyu(a_, b_, alternative='less').pvalue:.3g}, hai phia p = "
      f"{stats.mannwhitneyu(a_, b_, alternative='two-sided').pvalue:.3g}")
# (ii) hoan vi theo bo gen: 9 bo gen bat ky trong so bo gen co khang, thong ke = trung vi ti_le cua cac o cua chung
per_g = {g: q.ti_le.to_numpy() for g, q in L.groupby("genome")}
keys = np.array(sorted(per_g))
obs_med = float(np.median(kg)); obs_mean = float(np.mean(kg))
rng = np.random.default_rng(20261209)
Bp = 100000
cnt_med = cnt_mean = 0
for _ in range(Bp):
    ch = rng.choice(len(keys), size=len(a_), replace=False)
    v = np.concatenate([per_g[keys[i]] for i in ch])
    cnt_med += np.median(v) <= obs_med + 1e-12
    cnt_mean += v.mean() <= obs_mean + 1e-12
print(f"hoan vi theo bo gen (B = {Bp}; rut 9 bo gen co khang bat ky): P(trung vi <= {obs_med:.4f}) = "
      f"{(cnt_med + 1) / (Bp + 1):.3g}; P(trung binh <= {obs_mean:.4f}) = {(cnt_mean + 1) / (Bp + 1):.3g}")
# (iii) phan bo serovar cua 9 bo gen so voi hai mo hinh
ser = sorted(sv.unique())
tabS = pd.DataFrame(dict(
    n_MIC=anyMIC.groupby(sv).sum(), n_khang=anyR.groupby(sv).sum(), khang_0ho=(anyR & ZERO_E).groupby(sv).sum(),
    n_0ho=(anyMIC & ZERO_E).groupby(sv).sum())).loc[ser]
tabS["tren_bo_gen_khang"] = (tabS.khang_0ho / tabS.n_khang).round(4)
tabS["tren_bo_gen_0ho"] = (tabS.khang_0ho / tabS.n_0ho).round(4)
tabS["ky_vong_theo_khang"] = (tabS.khang_0ho.sum() * tabS.n_khang / tabS.n_khang.sum()).round(2)
tabS["ky_vong_theo_0ho"] = (tabS.khang_0ho.sum() * tabS.n_0ho / tabS.n_0ho.sum()).round(2)
print("\ntheo serovar (cohort ngoai, nhan MIC):")
print(tabS.to_string())
print("TONG:", tabS[["n_MIC", "n_khang", "khang_0ho", "n_0ho"]].sum().to_dict())
tabS.to_csv(OUT / "ak_theo_serovar.csv")

# ================================================================================ C4
gach("C4. BO GEN CO KHANG MA MANG 0 HO: NGOAI so voi NOI BO; Fisher, nhi thuc, va cac phep mang bat dinh")
ae, be = int((anyR & ZERO_E).sum()), int(anyR.sum())
ce, de = int((anyMIC & ~anyR & ZERO_E).sum()), int((anyMIC & ~anyR).sum())
print(f"NGOAI: bo gen co nhan MIC {int(anyMIC.sum())}; co khang it nhat mot trong sau thuoc {be}; "
      f"trong do 0 ho {ae} = {ae / be:.4f} Wilson [{wilson(ae, be)[0]:.4f}; {wilson(ae, be)[1]:.4f}]")
print(f"       khong khang gi {de}; trong do 0 ho {ce}")
# noi bo, doc thang source_samples.csv
s = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
mp = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str)
assert mp.BioSample.is_unique and mp.GenBank.is_unique
s["gid"] = s["NCBI Accession Number"].map(mp.set_index("BioSample").GenBank)
assert s.gid.notna().all() and s.gid.is_unique and set(s.gid) == set(XI.index)
s = s.set_index("gid").loc[XI.index]
s["nam"] = s["Data Year"].str.replace("*", "", regex=False).astype(int)
print("NOI BO: gia tri cot Concl:", {d: s[f"{d} Concl"].value_counts(dropna=False).to_dict() for d in D6})
RI = pd.DataFrame({d: (s[f"{d} Concl"] == "R") for d in D6})
II = pd.DataFrame({d: (s[f"{d} Concl"] == "I") for d in D6})
anyRI = RI.any(axis=1)
ZERO_I = XI.sum(axis=1) == 0
ai, bi = int((anyRI & ZERO_I).sum()), int(anyRI.sum())
print(f"NOI BO: {len(s)} bo gen; mang 0 ho {int(ZERO_I.sum())}; o khang sau thuoc {int(RI.values.sum())}; "
      f"bo gen khang (chi R, I khong tinh) {bi}; trong do 0 ho {ai} = {ai / bi:.4f} "
      f"Wilson [{wilson(ai, bi)[0]:.4f}; {wilson(ai, bi)[1]:.4f}]")
r7 = anyRI | (s["AUG Concl"] == "R")
print(f"  do nhay dinh nghia: them AUG -> {int(r7.sum())} bo gen khang, 0 ho {int((r7 & ZERO_I).sum())}; "
      f"tinh ca I la khong nhay (R hoac I) -> {int((RI | II).any(axis=1).sum())} bo gen, 0 ho "
      f"{int(((RI | II).any(axis=1) & ZERO_I).sum())}")
pat_R = ~s["Resistance Pattern"].str.startswith("No ")
print(f"  theo cot Resistance Pattern (bat ky khang nao, ca STR, GEN, NAL...): {int(pat_R.sum())} bo gen, "
      f"0 ho {int((pat_R & ZERO_I).sum())}")
nodet = s["Resistance Determinants"].fillna("").str.startswith("No ")
print(f"  doi chieu chu giai NARMS: trong {ai} bo gen khang 0 ho, cot Resistance Determinants ghi "
      f"'No determinants' o {int((anyRI & ZERO_I & nodet).sum())}")

tab = [[ai, bi - ai], [ae, be - ae]]
f1 = stats.fisher_exact(tab, alternative="greater")[1]
f2 = stats.fisher_exact(tab, alternative="two-sided")[1]
f1_tay = hyper_tail_ge(ai, ai + ae, bi, bi + be)
print(f"\nFisher mot phia (noi bo cao hon): scipy {f1:.3g}; cong tay sieu boi {f1_tay:.3g}; hai phia {f2:.3g}")
p0 = ae / be
bt = stats.binomtest(ai, bi, p0, alternative="greater").pvalue
print(f"nhi thuc mot phia, coi muc nen {p0:.5f} la DA BIET: scipy {bt:.3g}; cong tay {binom_tail_ge(ai, bi, p0):.3g}")
print(f"ky vong {bi * p0:.2f}; quan sat {ai}; thua {ai - bi * p0:.2f}")
print("cac phep MANG bat dinh cua muc nen (9 tren 805 la uoc luong, khong phai hang so):")
lo9, hi9 = stats.beta.ppf([.025, .975], [ae, ae + 1], [be - ae + 1, be - ae])   # Clopper Pearson
print(f"  khoang Clopper Pearson cua muc nen: [{lo9:.5f}; {hi9:.5f}] -> ky vong noi bo tu {bi * lo9:.2f} toi {bi * hi9:.2f}")
print(f"  nhi thuc tai can tren cua muc nen: p = {binom_tail_ge(ai, bi, hi9):.3g}")
print(f"  beta nhi thuc du bao (tien nghiem Jeffreys cho muc nen): P(X >= {ai}) = "
      f"{stats.betabinom.sf(ai - 1, bi, ae + 0.5, be - ae + 0.5):.3g}")
print(f"  beta nhi thuc du bao (tien nghiem deu): P(X >= {ai}) = "
      f"{stats.betabinom.sf(ai - 1, bi, ae + 1, be - ae + 1):.3g}")
try:
    bo = stats.boschloo_exact(tab, alternative="greater", n=64)
    print(f"  Boschloo chinh xac khong dieu kien, mot phia: p = {bo.pvalue:.3g}")
    bo2 = stats.boschloo_exact(tab, alternative="two-sided", n=64)
    print(f"  Boschloo hai phia: p = {bo2.pvalue:.3g}")
except Exception as e:                                  # noqa: BLE001
    print("  Boschloo khong chay duoc:", e)

print("\n--- muc nen 9 tren 805 co phai MOT ti le khong: dong nhat giua tam serovar")
k_ = tabS.khang_0ho.to_numpy(); nR_ = tabS.n_khang.to_numpy(); n0_ = tabS.n_0ho.to_numpy()
st_a, p_a = mc_dong_nhat(k_, nR_)
st_b, p_b = mc_dong_nhat(k_, n0_)
print(f"mau so = bo gen CO KHANG (cach cua ban goc): {dict(zip(ser, [f'{a}/{b}' for a, b in zip(k_, nR_)]))}")
print(f"   chi binh phuong {st_a:.1f}, p Monte Carlo chinh xac = {p_a:.3g}")
print(f"mau so = bo gen MANG 0 HO:                    {dict(zip(ser, [f'{a}/{b}' for a, b in zip(k_, n0_)]))}")
print(f"   chi binh phuong {st_b:.1f}, p Monte Carlo chinh xac = {p_b:.3g}")
ent = ser.index("Enteritidis")
print(f"Enteritidis: {k_[ent]} tren {nR_[ent]} bo gen khang = {k_[ent] / nR_[ent]:.4f} "
      f"Wilson [{wilson(k_[ent], nR_[ent])[0]:.4f}; {wilson(k_[ent], nR_[ent])[1]:.4f}]; "
      f"bay serovar con lai {k_.sum() - k_[ent]} tren {nR_.sum() - nR_[ent]} = "
      f"{(k_.sum() - k_[ent]) / (nR_.sum() - nR_[ent]):.4f}")
print(f"   Fisher Enteritidis so voi bay serovar con lai, hai phia p = "
      f"{stats.fisher_exact([[k_[ent], nR_[ent] - k_[ent]], [k_.sum() - k_[ent], nR_.sum() - nR_[ent] - (k_.sum() - k_[ent])]])[1]:.3g}")
a_bb, b_bb, _ = bb_fit(k_, nR_)
print(f"beta nhi thuc khop tren tam serovar (mau so bo gen khang): a = {a_bb:.4f}, b = {b_bb:.4f}, "
      f"trung binh {a_bb / (a_bb + b_bb):.4f}, he so tuong quan noi nhom {1 / (a_bb + b_bb + 1):.4f}")
print(f"   du bao cho mot serovar MOI co {bi} bo gen khang: P(X >= {ai}) = {stats.betabinom.sf(ai - 1, bi, a_bb, b_bb):.3g}")
rates = k_ / nR_
print(f"   hang cua noi bo ({ai / bi:.4f}) trong tam ti le serovar ngoai {np.round(np.sort(rates), 4).tolist()}: "
      f"co {int((rates >= ai / bi).sum())} serovar ngoai cao hon hoac bang")

print("\n--- doi mau so: ti le 'kieu hinh khang' trong cac bo gen MANG 0 HO")
n0e = int((anyMIC & ZERO_E).sum()); n0i = int(ZERO_I.sum())
print(f"NGOAI: {ae} tren {n0e} = {ae / n0e:.4f} Wilson [{wilson(ae, n0e)[0]:.4f}; {wilson(ae, n0e)[1]:.4f}]")
print(f"NOI BO: {ai} tren {n0i} = {ai / n0i:.4f} Wilson [{wilson(ai, n0i)[0]:.4f}; {wilson(ai, n0i)[1]:.4f}]")
print(f"   ky vong noi bo o muc ngoai: {n0i * ae / n0e:.1f}; quan sat {ai}; chenh {ai - n0i * ae / n0e:+.1f}")
tb = [[ai, n0i - ai], [ae, n0e - ae]]
print(f"   Fisher hai phia p = {stats.fisher_exact(tb)[1]:.3g}; mot phia (noi bo cao hon) p = "
      f"{stats.fisher_exact(tb, alternative='greater')[1]:.3g}")
print("--- mau so thu ba: tren MOI bo gen co nhan")
nE, nI = int(anyMIC.sum()), len(s)
print(f"NGOAI {ae}/{nE} = {ae / nE:.4f}; NOI BO {ai}/{nI} = {ai / nI:.4f}; Fisher hai phia p = "
      f"{stats.fisher_exact([[ai, nI - ai], [ae, nE - ae]])[1]:.3g}")
print("--- mo hinh ghep nham ngau nhien: ky vong ty le voi N x ti le khang x ti le 0 ho")
sE = ae / (nE * (be / nE) * (n0e / nE)); sI = ai / (nI * (bi / nI) * (n0i / nI))
print(f"NGOAI: ti le ghep nham suy ra {sE:.4f}; NOI BO: {sI:.4f}; ti so {sI / sE:.2f}")

# ================================================================================ C5
gach("C5. THEO THOI KY CUA COHORT NOI BO")
cu = (s.nam <= 2016)
print("so bo gen theo nam:", s.nam.value_counts().sort_index().to_dict())
rowsE = []
for ten, m_ in (("2015 toi 2016", cu), ("2017 toi 2022", ~cu)):
    a = int((anyRI & ZERO_I & m_).sum()); b = int((anyRI & m_).sum()); z0 = int((ZERO_I & m_).sum()); n_ = int(m_.sum())
    lo, hi = wilson(a, b)
    f_r = stats.fisher_exact([[a, b - a], [ae, be - ae]])[1]
    f_0 = stats.fisher_exact([[a, z0 - a], [ae, n0e - ae]])[1]
    rowsE.append(dict(thoi_ky=ten, n=n_, khang=b, khang_0ho=a, ti_le=round(a / b, 4), lo=round(lo, 4), hi=round(hi, 4),
                      ky_vong_muc_ngoai=round(b * ae / be, 2), boi_so_muc_ngoai=round((a / b) / (ae / be), 2),
                      Fisher2_tren_khang=f_r, n_0ho=z0, tren_0ho=round(a / z0, 4),
                      ky_vong_theo_0ho=round(z0 * ae / n0e, 2), boi_so_theo_0ho=round((a / z0) / (ae / n0e), 3),
                      Fisher2_tren_0ho=f_0))
E = pd.DataFrame(rowsE)
print(E.to_string(index=False))
E.to_csv(OUT / "ak_theo_thoi_ky.csv", index=False)
a1, b1, a2, b2 = E.khang_0ho[0], E.khang[0], E.khang_0ho[1], E.khang[1]
print(f"ti so hai thoi ky noi bo: ({a1}/{b1}) / ({a2}/{b2}) = {(a1 / b1) / (a2 / b2):.2f}; "
      f"ti so thoi ky cu voi muc nen ngoai: {(a1 / b1) / (ae / be):.2f}")
print(f"Fisher hai phia giua hai thoi ky noi bo, mau so bo gen khang: p = "
      f"{stats.fisher_exact([[a1, b1 - a1], [a2, b2 - a2]])[1]:.3g}; mau so bo gen 0 ho: p = "
      f"{stats.fisher_exact([[a1, E.n_0ho[0] - a1], [a2, E.n_0ho[1] - a2]])[1]:.3g}")
print(f"du bao beta nhi thuc (khop tam serovar) cho thoi ky cu: P(X >= {a1} | n = {b1}) = "
      f"{stats.betabinom.sf(a1 - 1, b1, a_bb, b_bb):.3g}")
print(f"so voi Enteritidis ngoai cohort ({k_[ent]}/{nR_[ent]}): Fisher hai phia thoi ky cu p = "
      f"{stats.fisher_exact([[a1, b1 - a1], [k_[ent], nR_[ent] - k_[ent]]])[1]:.3g}")

# ================================================================================ C6
gach("C6. NAM VA SEROVAR CUA CHIN BO GEN NGOAI")
nine = XE.index[(anyR & ZERO_E).to_numpy()]
T9 = pd.DataFrame(dict(serovar=sv[nine], nam=META.year[nine], mlst=META.mlst[nine],
                       o_khang=[",".join(d for d in D6 if R.at[g, d]) for g in nine]))
print(T9.to_string())
yy = pd.to_numeric(T9.nam, errors="coerce").dropna().astype(int)
vc = yy.value_counts().sort_index()
print("phan bo nam:", vc.to_dict(), f"| nam dong nhat {vc.max()}/{vc.sum()} = {vc.max() / vc.sum():.4f}")
print("serovar:", T9.serovar.value_counts().to_dict(), f"| so serovar {T9.serovar.nunique()}")
goc9 = pd.read_csv(ROOT / "results/gr1_catalog_20261208/ak_genomes.csv", dtype=str)
print("so voi ak_genomes.csv:", "KHOP" if set(goc9.genome) == set(nine) else "LECH")
yrM = pd.to_numeric(META.year, errors="coerce")
print("nam cua bo gen co nhan MIC:", yrM[anyMIC].value_counts().sort_index().astype(int).rename(index=int).to_dict())
# mot lo manh nhu noi bo co bi bo lot khong: mo phong 9 bo gen rut tu phan bo nam cua bo gen 0 ho co nhan MIC
pool = yrM[anyMIC & ZERO_E].dropna().astype(int).to_numpy()
rng = np.random.default_rng(7)
mx = np.array([np.bincount(rng.choice(pool, 9, replace=False) - pool.min()).max() for _ in range(20000)])
print(f"neu 9 bo gen rut ngau nhien tu {len(pool)} bo gen 0 ho co nam: nam dong nhat chiem trung binh "
      f"{(mx / 9).mean():.3f}; P(nam dong nhat >= 2 bo gen) = {(mx >= 2).mean():.3f}; P(>= 5, tuc qua mot nua) = {(mx >= 5).mean():.4f}")
pe = nR_[ent] / nR_.sum()
print(f"tap trung theo SEROVAR: Enteritidis {k_[ent]}/9; neu 9 bo gen rai theo bo gen khang (ti le Enteritidis "
      f"{pe:.4f}) thi P(X >= {k_[ent]}) = {binom_tail_ge(int(k_[ent]), 9, pe):.3g}; neu rai theo bo gen 0 ho "
      f"(ti le {n0_[ent] / n0_.sum():.4f}) thi P(X >= {k_[ent]}) = {binom_tail_ge(int(k_[ent]), 9, n0_[ent] / n0_.sum()):.3g}")
ye = yrM[(sv == "Enteritidis") & anyMIC & ZERO_E].dropna().astype(int).to_numpy()
obs4 = np.sort(yy[T9.serovar[yy.index] == "Enteritidis"].to_numpy())
span = int(obs4.max() - obs4.min())
sp = np.array([np.ptp(rng.choice(ye, 4, replace=False)) for _ in range(50000)])
print(f"bon bo gen Enteritidis thuoc cac nam {obs4.tolist()} (do rong {span} nam); rut 4 tu {len(ye)} bo gen "
      f"Enteritidis 0 ho: P(do rong <= {span}) = {(sp <= span).mean():.4f}  [quan sat sau khi xem so, khong chot truoc]")
print("\nXONG phan 1.")
