"""Kiem toan doc lap dot AK, phan 2: cac phep thu do nhay (tap o, dinh nghia, mau so).

  /c/Python313/python.exe code/gr1_audit/audit_ak_part2.py > results/gr1_audit_20261208/ak_part2_console.txt

Khong import cat.py, common.py, cohort.py, canon.py, verify.py. Doc thang tep tho.
Moi con so o day la phep thu them cua nguoi kiem, khong phai con so cua ban goc.
"""
import sys
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 80)
pd.set_option("display.max_rows", 400)
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"

D6 = ["AMP", "AXO", "CHL", "FIS", "FOX", "TET"]
D7 = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
CAT = {   # danh muc SUA, bay thuoc chinh (AUG khong doi so voi goc)
    "AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA", "blaDHA",
            "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AUG": ["blaCMY", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "FOX": ["blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "CHL": ["floR", "cat", "cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
}
BP = {"AMP": (8, 32), "AUG": (8, 32), "AXO": (1, 4), "CHL": (8, 32), "FIS": (256, 512),
      "FOX": (8, 32), "TET": (4, 16)}


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, mid - half), min(1.0, mid + half))


def gach(t):
    print("\n" + "=" * 100)
    print(t)
    print("=" * 100)


def xep_lop(sign, v, smax, rmin):
    if sign == ">":
        lo, hi = 2 * v, math.inf
    elif sign == ">=":
        lo, hi = v, math.inf
    elif sign == "<=":
        lo, hi = 0.0, v
    elif sign == "<":
        lo, hi = 0.0, v / 2
    else:
        lo, hi = v, v
    if lo >= rmin:
        return "R"
    if hi <= smax:
        return "S"
    if lo > smax and hi < rmin:
        return "I"
    return "?"


# ------------------------------------------------------------------------------------- nap
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
FAM = [c for c in uni.columns if c not in ("cohort", "key")]
XE = uni[uni.cohort == "external"].set_index("key")[FAM].astype(int)
XI = uni[uni.cohort == "internal"].set_index("key")[FAM].astype(int)
LAB_ALL = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv",
                      dtype=str).set_index("genome_id")
SRC_ALL = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv",
                      dtype=str).set_index("genome_id")
META_ALL = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
META_ALL = META_ALL.rename(columns={META_ALL.columns[0]: "genome_id"}).set_index("genome_id")
LAB = LAB_ALL.loc[XE.index]; SRC = SRC_ALL.loc[XE.index]; META = META_ALL.loc[XE.index]
sv = META.serovar
ZERO_E = XE.sum(axis=1) == 0
REL = sorted({f for d in D6 for f in CAT[d] if f in FAM})
NOREL_E = XE[REL].sum(axis=1) == 0
CALL = pd.DataFrame({d: XE[[f for f in CAT[d] if f in FAM]].sum(axis=1) > 0 for d in D7})

RAW = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
AB = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO",
      "chloramphenicol": "CHL", "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET"}
rw = RAW[RAW.antibiotic.isin(AB)].copy()
rw["drug"] = rw.antibiotic.map(AB)
mic = rw[(rw.evidence == "Laboratory Method") & (rw.measurement_unit == "mg/L")].copy()
mic["v"] = pd.to_numeric(mic.measurement_value, errors="coerce")
mic = mic[mic.v.notna()].copy()
mic["cls"] = [xep_lop(s, v, *BP[d]) for s, v, d in zip(mic.measurement_sign.fillna(""), mic.v, mic.drug)]
MICCLS_ALL = mic.groupby(["genome_id", "drug"]).cls.agg(
    lambda x: x.iloc[0] if x.nunique() == 1 else "xung_dot").unstack()
MICCLS = MICCLS_ALL.reindex(index=XE.index, columns=D7)
ph = rw[(rw.evidence != "Computational Method") & rw.resistant_phenotype.isin(["Resistant", "Susceptible"])]
typ = ph.groupby(["genome_id", "drug"]).laboratory_typing_method.agg(
    lambda x: "|".join(sorted(set(x.fillna("(trong)"))))).unstack().reindex(index=XE.index, columns=D7)

f_src = SRC[D6].fillna("")
f_lab = LAB[D6].apply(pd.to_numeric)


def ak(HAS, Y, ten, drugs=D6, zero=ZERO_E, ak4=True):
    """Tinh lai cac con so AK1 toi AK5 tren mot tap o bat ky. HAS, Y: bang bool/so theo (bo gen, thuoc)."""
    R = HAS & (Y == 1.0)
    FN = R & ~CALL[drugs]
    FP = HAS & (Y == 0.0) & CALL[drugs]
    nR, nFN = int(R.values.sum()), int(FN.values.sum())
    nRz, nFNz = int(R[zero].values.sum()), int(FN[zero].values.sum())
    anyL, anyR = HAS.any(axis=1), R.any(axis=1)
    b, a = int(anyR.sum()), int((anyR & zero).sum())
    n0 = int((anyL & zero).sum())
    red = 1 - ((nFN - nFNz) / (nR - nRz)) / (nFN / nR)
    out = dict(tap=ten, bo_gen=int(anyL.sum()), o=int(HAS.values.sum()), o_khang=nR, bo_sot=nFN, bo_sot_0ho=nFNz,
               AK2_ti_le=round(nFNz / nFN, 4), truoc=round(nFN / nR, 4),
               sau=round((nFN - nFNz) / (nR - nRz), 4), AK3_giam=round(red, 4),
               bg_khang=b, bg_khang_0ho=a, AK1_AK6=round(a / b, 4), bg_0ho=n0, tren_0ho=round(a / n0, 4) if n0 else np.nan,
               bao_nham=int(FP.values.sum()))
    if ak4:
        rows = []
        for d in drugs:
            for s_ in sorted(sv.unique()):
                ms = (sv == s_).to_numpy()
                n_sd = int(HAS[d].to_numpy()[ms].sum()); r_sd = int(R[d].to_numpy()[ms].sum())
                if n_sd - 1 < 10:
                    continue
                for g in XE.index[ms & R[d].to_numpy()]:
                    loai = "khong" if (zero[g] and not CALL.at[g, d]) else ("co" if CALL.at[g, d] else "khac")
                    rows.append((g, d, s_, (r_sd - 1) / (n_sd - 1), loai))
        L = pd.DataFrame(rows, columns=["g", "d", "s", "ti_le", "loai"])
        kg = L.ti_le[L.loai == "khong"].to_numpy(); cg = L.ti_le[L.loai == "co"].to_numpy()
        out.update(AK4_tv_khong=round(float(np.median(kg)), 4), AK4_tv_co=round(float(np.median(cg)), 4),
                   AK4_p1=float(stats.mannwhitneyu(kg, cg, alternative="less").pvalue), AK4_n=len(kg))
        yr = pd.to_numeric(META.year[anyR & zero], errors="coerce").dropna()
        vc = yr.value_counts()
        out.update(AK5_nam_dong_nhat=round(float(vc.max() / vc.sum()), 4) if len(vc) else np.nan)
        out["_L"] = L
    return out


# ============================================================================== S1
gach("S1. DOI TAP O: chi 'MIC' (ban goc) | moi o co MIC lab do that | them ca kieu hinh lab ghi san")
HAS_mic = (f_src == "MIC") & f_lab.notna()
base = ak(HAS_mic, f_lab, "chi nguon MIC (ban goc)")
# moi o co MIC lab xep lop duoc S/R, ke ca o da co chu S/R ghi san
ym = MICCLS[D6].replace({"R": 1.0, "S": 0.0, "I": np.nan, "?": np.nan, "xung_dot": np.nan}).astype(float)
allmic = ak(ym.notna(), ym, "moi o co MIC lab (CLSI)")
HAS_lab = f_lab.notna()
alllab = ak(HAS_lab, f_lab, "moi o lab: MIC + kieu hinh ghi san")
HAS_kh = (f_src == "kieu_hinh") & f_lab.notna()
kh = ak(HAS_kh, f_lab, "chi kieu hinh lab ghi san")
# kieu hinh ghi san, tach theo phuong phap do
broth = HAS_kh & (typ[D6] == "Broth dilution")
khb = ak(HAS_mic | broth, f_lab, "MIC + kieu hinh broth dilution")
khb_only = ak(broth, f_lab, "chi kieu hinh broth dilution", ak4=False)
nonb = HAS_kh & ~(typ[D6] == "Broth dilution")
khn_only = ak(nonb, f_lab, "chi kieu hinh agar/disk/khac", ak4=False)
T = pd.DataFrame([{k: v for k, v in r.items() if k != "_L"} for r in (base, allmic, alllab, kh, khb, khb_only, khn_only)])
print(T.set_index("tap").T.to_string())
T.to_csv(OUT / "ak_do_nhay_tap_o.csv", index=False)
print("\nso bo gen co ca MIC lab lan chu S/R ghi san (bi ban goc xep vao 'kieu_hinh' va loai):",
      int((ym.notna().any(axis=1) & HAS_kh.any(axis=1)).sum()))
print("trong cac o co CA HAI nguon, lop CLSI tu MIC trung chu ghi san:",
      f"{int(((ym == f_lab) & HAS_kh & ym.notna()).values.sum())} tren {int((HAS_kh & ym.notna()).values.sum())}")
for r in (base, allmic, alllab, khb):
    a, b = r["bo_sot_0ho"], r["bo_sot"]
    print(f"  {r['tap']:<40} AK2 {a}/{b} = {a / b:.4f} -> {'dat' if a / b >= 0.5 else 'TRUOT'}; "
          f"AK3 giam {r['AK3_giam']:.4f} -> {'dat' if r['AK3_giam'] >= 0.5 else 'TRUOT'}; "
          f"AK1/AK6 {r['bg_khang_0ho']}/{r['bg_khang']} = {r['AK1_AK6']:.4f}; AK4 p = {r['AK4_p1']:.3g}; "
          f"AK5 {r['AK5_nam_dong_nhat']}")

# ============================================================================== S2
gach("S2. AUG: ban goc noi 'AUG khong co o MIC nao'. Ban ghi tho co MIC lab cua AUG; xep lop CLSI roi them vao")
aug = MICCLS["AUG"]
micgen = HAS_mic.any(axis=1)
ya = aug.replace({"R": 1.0, "S": 0.0, "I": np.nan, "?": np.nan, "xung_dot": np.nan}).astype(float)
ya = ya.where(micgen)                       # chi bo gen thuoc nhom MIC cua ban goc
print("AUG, bo gen nhom MIC: lop CLSI", aug[micgen].value_counts(dropna=False).to_dict())
Ra = (ya == 1.0); FNa = Ra & ~CALL["AUG"]
print(f"AUG: o co nhan {int(ya.notna().sum())}; khang {int(Ra.sum())}; luat bo sot {int(FNa.sum())}; "
      f"trong do bo gen 0 ho {int((FNa & ZERO_E).sum())}; bao nham {int(((ya == 0.0) & CALL['AUG']).sum())}")
print("  bo gen AUG bo sot:", [(g, sv[g], [f for f in FAM if XE.at[g, f]]) for g in XE.index[FNa.to_numpy()]])
Y7 = f_lab.where(HAS_mic).copy(); Y7["AUG"] = ya; Y7 = Y7[D7]
r7 = ak(Y7.notna(), Y7, "nhom MIC, BAY thuoc (them AUG)", drugs=D7)
print({k: v for k, v in r7.items() if k != "_L"})
print(f"  AK2 {r7['bo_sot_0ho']}/{r7['bo_sot']} = {r7['AK2_ti_le']} -> {'dat' if r7['AK2_ti_le'] >= 0.5 else 'TRUOT'}; "
      f"AK3 giam {r7['AK3_giam']} -> {'dat' if r7['AK3_giam'] >= 0.5 else 'TRUOT'}")

# ============================================================================== S3
gach("S3. DOI DINH NGHIA 'trong ho gene': 0 tren 30 cot  so voi  khong mang ho nao LIEN QUAN sau thuoc")
print("ho lien quan (co trong danh muc cua it nhat mot trong sau thuoc):", REL)
print("ti le mang ho theo serovar, cac ho KHONG lien quan nhung pho bien (ngoai cohort, 2.518 bo gen):")
print((XE[["fosA", "aph", "aadA", "aac", "gyrA"]].groupby(sv).mean() * 100).round(1).to_string())
print("ti le bo gen 0 ho theo serovar (%):", (ZERO_E.groupby(sv).mean() * 100).round(1).to_dict())
rn = ak(HAS_mic, f_lab, "nhom MIC, khong ho lien quan", zero=NOREL_E)
print({k: v for k, v in rn.items() if k != "_L"})
Rm = HAS_mic & (f_lab == 1.0)
anyR = Rm.any(axis=1); anyL = HAS_mic.any(axis=1)
ser = sorted(sv.unique())
tb = pd.DataFrame(dict(n_khang=anyR.groupby(sv).sum(), khang_0ho=(anyR & ZERO_E).groupby(sv).sum(),
                       khang_khong_lq=(anyR & NOREL_E).groupby(sv).sum(), n_0ho=(anyL & ZERO_E).groupby(sv).sum(),
                       n_khong_lq=(anyL & NOREL_E).groupby(sv).sum())).loc[ser]
print(tb.to_string()); print("TONG", tb.sum().to_dict())

# noi bo
s = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
mp = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str).set_index("BioSample").GenBank
s["gid"] = s["NCBI Accession Number"].map(mp)
s = s.set_index("gid").loc[XI.index]
s["nam"] = s["Data Year"].str.replace("*", "", regex=False).astype(int)
ZERO_I = XI.sum(axis=1) == 0
NOREL_I = XI[REL].sum(axis=1) == 0
RI = pd.DataFrame({d: s[f"{d} Concl"] == "R" for d in D7})
SI = pd.DataFrame({d: s[f"{d} Concl"] == "S" for d in D7})
CALLI = pd.DataFrame({d: XI[[f for f in CAT[d] if f in FAM]].sum(axis=1) > 0 for d in D7})
anyRI = RI[D6].any(axis=1)
cu = s.nam <= 2016
ae, be = int((anyR & ZERO_E).sum()), int(anyR.sum())
an, n0e, nne = int((anyR & NOREL_E).sum()), int((anyL & ZERO_E).sum()), int((anyL & NOREL_E).sum())
print(f"\nNGOAI: khang {be}; 0 ho {ae}; khong ho lien quan {an}; bo gen 0 ho {n0e}; bo gen khong ho lien quan {nne}")
rows = []
for ten, m_ in (("ca cohort", np.ones(len(s), bool)), ("2015 toi 2016", cu.to_numpy()), ("2017 toi 2022", ~cu.to_numpy())):
    b = int((anyRI & m_).sum()); a0 = int((anyRI & ZERO_I & m_).sum()); a1 = int((anyRI & NOREL_I & m_).sum())
    z0 = int((ZERO_I & m_).sum()); z1 = int((NOREL_I & m_).sum())
    rows.append(dict(noi_bo=ten, n=int(m_.sum()), khang=b, khang_0ho=a0, khang_khong_lq=a1, n_0ho=z0, n_khong_lq=z1,
                     tren_khang_0ho=round(a0 / b, 4), tren_khang_lq=round(a1 / b, 4),
                     tren_0ho=round(a0 / z0, 4), tren_khong_lq=round(a1 / z1, 4),
                     F2_khang_lq=stats.fisher_exact([[a1, b - a1], [an, be - an]])[1],
                     F2_tren_khong_lq=stats.fisher_exact([[a1, z1 - a1], [an, nne - an]])[1]))
print(pd.DataFrame(rows).to_string(index=False))
print(f"NGOAI theo dinh nghia 'khong ho lien quan': tren bo gen khang {an}/{be} = {an / be:.4f}; "
      f"tren bo gen khong ho lien quan {an}/{nne} = {an / nne:.4f}")
print("noi bo theo nam (bo gen khang sau thuoc; trong do 0 ho; bo gen 0 ho):")
print(pd.DataFrame(dict(n=s.groupby("nam").size(), khang=anyRI.groupby(s.nam).sum(),
                        khang_0ho=(anyRI & ZERO_I).groupby(s.nam).sum(), n_0ho=ZERO_I.groupby(s.nam).sum())).T.to_string())

# ============================================================================== S4
gach("S4. CHON MAU: 41 bo gen co nhan MIC nhung khong co trong ma tran ho; va muc nen khi bo tung serovar")
out_idx = LAB_ALL.index[~LAB_ALL.index.isin(XE.index)]
so = SRC_ALL.loc[out_idx, D6].fillna(""); lo = LAB_ALL.loc[out_idx, D6].apply(pd.to_numeric)
hm = (so == "MIC") & lo.notna()
print(f"bo gen ngoai ma tran: {len(out_idx)}; co o MIC: {int(hm.any(axis=1).sum())}; co o MIC khang: "
      f"{int((hm & (lo == 1.0)).any(axis=1).sum())}; serovar:",
      META_ALL.serovar[out_idx[(hm & (lo == 1.0)).any(axis=1).to_numpy()]].value_counts().to_dict())
det = pd.read_csv(ROOT / "results/seqgraph_data/external_determ.csv", dtype=str)
det = det.rename(columns={det.columns[0]: "genome_id"}).set_index("genome_id").apply(pd.to_numeric, errors="coerce").fillna(0)
prev = (det > 0).mean().sort_values(ascending=False)
print("cot NDARO pho bien nhat:", prev.head(4).round(3).to_dict())
NDARO_LQ = [c for c in det.columns if c in ("CARB", "CMY", "CTX-M", "CatA1", "CmlA", "FloR", "HER", "NDM", "OXA-10",
                                             "OXA-2", "OXA-48", "SHV", "TEM", "Tet", "VIM", "ampC", "bla", "blaCTX-M",
                                             "blaTEM", "catA", "floR", "folP", "sul1", "sul2", "tet(A)", "tet(B)")]
nd_norel = (det[NDARO_LQ] > 0).sum(axis=1) == 0
# do khop cua phep thay the nay tren 1.409 bo gen nhom MIC co ma tran
mg = XE.index[anyL.to_numpy()]
print("doi chieu tren bo gen nhom MIC co ma tran: (khong ho lien quan theo ma tran) x (theo NDARO):")
print(pd.crosstab(NOREL_E[mg].rename("ma_tran"), nd_norel.reindex(mg).rename("NDARO")).to_string())
rg = out_idx[(hm & (lo == 1.0)).any(axis=1).to_numpy()]
print(f"trong {len(rg)} bo gen ngoai ma tran co o MIC khang: khong mang determinant NDARO lien quan nao: "
      f"{int(nd_norel.reindex(rg).sum())}")
for g in rg[nd_norel.reindex(rg).to_numpy()]:
    print("   ", g, META_ALL.serovar[g], META_ALL.year[g], "khang:", [d for d in D6 if hm.at[g, d] and lo.at[g, d] == 1.0],
          "NDARO:", [c for c in det.columns if det.at[g, c] > 0])
print("\nmuc nen 'tren bo gen khang' khi bo tung serovar ngoai (va ky vong cho 248 bo gen noi bo):")
for s_ in ser:
    k = int(tb.khang_0ho.sum() - tb.khang_0ho[s_]); n = int(tb.n_khang.sum() - tb.n_khang[s_])
    print(f"   bo {s_:<12} {k}/{n} = {k / n:.4f} -> ky vong {248 * k / n:.2f}; nhi thuc P(X>=16) = "
          f"{stats.binom.sf(15, 248, k / n):.3g}")

# ============================================================================== S5
gach("S5. AK4 co phai chi la Enteritidis khong")
L = base["_L"]
for ten, q in (("ca tam serovar", L), ("bo Enteritidis", L[L.s != "Enteritidis"]), ("chi Enteritidis", L[L.s == "Enteritidis"])):
    kg = q.ti_le[q.loai == "khong"].to_numpy(); cg = q.ti_le[q.loai == "co"].to_numpy()
    if len(kg) and len(cg):
        print(f"{ten:<16} o khong gene n = {len(kg)} trung vi {np.median(kg):.4f} | o co gene n = {len(cg)} trung vi "
              f"{np.median(cg):.4f} | Mann Whitney mot phia p = {stats.mannwhitneyu(kg, cg, alternative='less').pvalue:.3g}")
print("o khong gene theo serovar:", L[L.loai == "khong"].groupby("s").size().to_dict(),
      "| bo gen:", L[L.loai == "khong"].groupby("s").g.nunique().to_dict())
# phan tang theo thuoc (van Elteren don gian: cong thong ke U chuan hoa theo thuoc) de go nhieu do tron thuoc
zs = []
for d in D6:
    q = L[L.d == d]
    kg = q.ti_le[q.loai == "khong"].to_numpy(); cg = q.ti_le[q.loai == "co"].to_numpy()
    if len(kg) == 0:
        continue
    u = stats.mannwhitneyu(kg, cg, alternative="less", method="asymptotic")
    zs.append((d, len(kg), len(cg), float(np.median(kg)), float(np.median(cg)), u.pvalue))
print("theo tung thuoc (o khong gene, o co gene, trung vi, p mot phia):")
for r in zs:
    print(f"   {r[0]} n {r[1]:>2} so voi {r[2]:>4}; trung vi {r[3]:.4f} so voi {r[4]:.4f}; p = {r[5]:.3g}")

# ============================================================================== S6
gach("S6. SO CUNG DINH NGHIA giua hai cohort: sau thuoc, tieu chi '0 ho', chi R")
FNI = RI & ~CALLI
for ten, dr in (("sau thuoc", D6), ("bay thuoc (them AUG)", D7)):
    nR = int(RI[dr].values.sum()); nFN = int(FNI[dr].values.sum()); nFNz = int(FNI[dr][ZERO_I].values.sum())
    nRz = int(RI[dr][ZERO_I].values.sum())
    print(f"NOI BO, {ten}: o khang {nR}; bo sot {nFN}; thuoc bo gen 0 ho {nFNz} = {nFNz / nFN:.4f}; "
          f"truoc {nFN / nR:.4f}; sau {(nFN - nFNz)}/{nR - nRz} = {(nFN - nFNz) / (nR - nRz):.4f}")
nR6 = int(RI[D6].values.sum()); nFN6 = int(FNI[D6].values.sum()); nFNz6 = int(FNI[D6][ZERO_I].values.sum())
print(f"NGOAI (nhom MIC), sau thuoc: bo sot {base['bo_sot']}; thuoc bo gen 0 ho {base['bo_sot_0ho']} = {base['AK2_ti_le']}; "
      f"truoc {base['truoc']}; sau {base['sau']}")
print(f"ti le o bo sot thuoc bo gen 0 ho, ngoai {base['bo_sot_0ho']}/{base['bo_sot']} so voi noi bo {nFNz6}/{nFN6}: "
      f"Fisher hai phia p = {stats.fisher_exact([[base['bo_sot_0ho'], base['bo_sot'] - base['bo_sot_0ho']], [nFNz6, nFN6 - nFNz6]])[1]:.3g}")
print(f"so voi con so AH trong bang cua SUMMARY (34 tren 38): Fisher hai phia p = "
      f"{stats.fisher_exact([[17, 16], [34, 4]])[1]:.3g}")
print(f"ti le bo sot sau khi dat sang mot ben, ngoai 16/1493 so voi noi bo AH 4/870: Fisher hai phia p = "
      f"{stats.fisher_exact([[16, 1493 - 16], [4, 870 - 4]])[1]:.3g}; ti so {(16 / 1493) / (4 / 870):.2f}")
print(f"   Wilson ngoai [{wilson(16, 1493)[0]:.4f}; {wilson(16, 1493)[1]:.4f}], noi bo [{wilson(4, 870)[0]:.4f}; {wilson(4, 870)[1]:.4f}]")

# ============================================================================== S7
gach("S7. MUC TRUNG GIAN (I): tinh I la 'khong nhay' thi con so doi the nao")
cm = MICCLS[D6].where(HAS_mic.any(axis=1), np.nan)
print("nhom MIC ngoai, lop CLSI theo o:", {k: int((cm == k).values.sum()) for k in ("S", "I", "R", "?", "xung_dot")})
nsE = cm.isin(["R", "I"]).any(axis=1)
print(f"NGOAI: bo gen co it nhat mot o R hoac I: {int(nsE.sum())}; trong do 0 ho {int((nsE & ZERO_E).sum())} = "
      f"{(nsE & ZERO_E).sum() / nsE.sum():.4f}  (chi R: {ae}/{be})")
II = pd.DataFrame({d: s[f"{d} Concl"] == "I" for d in D6})
nsI = (RI[D6] | II).any(axis=1)
for ten, m_ in (("ca cohort", np.ones(len(s), bool)), ("2015 toi 2016", cu.to_numpy()), ("2017 toi 2022", ~cu.to_numpy())):
    print(f"NOI BO {ten}: R hoac I {int((nsI & m_).sum())}; trong do 0 ho {int((nsI & ZERO_I & m_).sum())}; "
          f"chi I (khong R nao) va 0 ho: {int((nsI & ~anyRI & ZERO_I & m_).sum())}")

# ============================================================================== S8
gach("S8. MIC cua 17 o khong gene ngoai cohort: o tran bang hay sat nguong")
nine = XE.index[(anyR & ZERO_E).to_numpy()]
q = mic[mic.genome_id.isin(nine) & mic.drug.isin(D6)].drop_duplicates(["genome_id", "drug", "measurement_sign", "v"])
q = q[[(Rm.at[g, d]) for g, d in zip(q.genome_id, q.drug)]]
q = q.assign(R_min=[BP[d][1] for d in q.drug])
q["so_voi_nguong"] = np.where(q.measurement_sign == ">", "vuot tran bang (>)", np.where(q.v == q.R_min, "DUNG nguong R", "tren nguong"))
print(q[["genome_id", "drug", "measurement_sign", "v", "R_min", "so_voi_nguong", "vendor"]].sort_values(["genome_id", "drug"]).to_string(index=False))
print(q.so_voi_nguong.value_counts().to_dict())
print("\nXONG phan 2.")
