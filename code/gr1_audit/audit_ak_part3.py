"""Kiem toan doc lap dot AK, phan 3: vai con so con thieu cho ban ket luan.

  /c/Python313/python.exe code/gr1_audit/audit_ak_part3.py > results/gr1_audit_20261208/ak_part3_console.txt

Khong import helper nao cua du an. Doc thang tep tho.
"""
import sys
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250)
ROOT = Path(__file__).resolve().parents[2]
D6 = ["AMP", "AXO", "CHL", "FIS", "FOX", "TET"]
CAT = {"AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA"],
       "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaFOX"], "FOX": ["blaCMY", "blaFOX"],
       "CHL": ["floR", "cat", "cmlA"], "FIS": ["sul"], "TET": ["tet"]}   # chi cac ho co cot trong ma tran


def gach(t):
    print("\n" + "=" * 100)
    print(t)
    print("=" * 100)


def mc_dong_nhat(k, n, B=400000, seed=20261208):
    k = np.asarray(k, dtype=np.int64); n = np.asarray(n, dtype=np.int64)
    K, N = int(k.sum()), int(n.sum())
    e1 = n * K / N; e0 = n * (N - K) / N
    st = lambda kk: ((kk - e1) ** 2 / e1 + ((n - kk) - e0) ** 2 / e0).sum(axis=-1)   # noqa: E731
    sim = np.random.default_rng(seed).multivariate_hypergeometric(n, K, size=B)
    s0 = float(st(k))
    return s0, float((np.sum(st(sim) >= s0 - 1e-9) + 1) / (B + 1))


uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
FAM = [c for c in uni.columns if c not in ("cohort", "key")]
XE = uni[uni.cohort == "external"].set_index("key")[FAM].astype(int)
XI = uni[uni.cohort == "internal"].set_index("key")[FAM].astype(int)
LAB = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv",
                  dtype=str).set_index("genome_id").loc[XE.index]
SRC = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv",
                  dtype=str).set_index("genome_id").loc[XE.index]
META = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
META = META.rename(columns={META.columns[0]: "genome_id"}).set_index("genome_id").loc[XE.index]
sv = META.serovar
Y = LAB[D6].apply(pd.to_numeric)
HAS = (SRC[D6] == "MIC") & Y.notna()
R = HAS & (Y == 1.0)
CALL = pd.DataFrame({d: XE[CAT[d]].sum(axis=1) > 0 for d in D6})
FN = R & ~CALL
ZERO = XE.sum(axis=1) == 0
REL = sorted({f for d in D6 for f in CAT[d]})
NOREL = XE[REL].sum(axis=1) == 0
anyR = R.any(axis=1); anyL = HAS.any(axis=1)
assert int(R.values.sum()) == 1510 and int(FN.values.sum()) == 33 and int(FN[ZERO].values.sum()) == 17

gach("P3.1 Dong nhat giua tam serovar duoi dinh nghia 'khong ho lien quan'")
ser = sorted(sv.unique())
k = (anyR & NOREL).groupby(sv).sum().loc[ser].to_numpy()
nR = anyR.groupby(sv).sum().loc[ser].to_numpy()
nN = (anyL & NOREL).groupby(sv).sum().loc[ser].to_numpy()
print("tren bo gen khang:", dict(zip(ser, [f"{a}/{b}" for a, b in zip(k, nR)])), "-> chi2, p =", mc_dong_nhat(k, nR))
print("tren bo gen khong ho lien quan:", dict(zip(ser, [f"{a}/{b}" for a, b in zip(k, nN)])), "-> chi2, p =", mc_dong_nhat(k, nN))
print("sieu boi: P(>= 4 trong 9 bo gen rut tu 805 bo gen khang la Enteritidis, co 17) =",
      f"{stats.hypergeom.sf(3, 805, 17, 9):.3g}")

gach("P3.2 Ti le bo sot sau khi dat sang mot ben: ngoai so voi noi bo, cung dinh nghia")
print(f"sau thuoc, tieu chi 0 ho: ngoai 16/1493 = {16 / 1493:.4f}; noi bo 1/818 = {1 / 818:.4f}; ti so "
      f"{(16 / 1493) / (1 / 818):.1f}; Fisher hai phia p = {stats.fisher_exact([[16, 1477], [1, 817]])[1]:.3g}")
print(f"bay thuoc (them AUG tu MIC tho, CLSI): ngoai 30/1615 = {30 / 1615:.4f}; noi bo 5/888 = {5 / 888:.4f}; ti so "
      f"{(30 / 1615) / (5 / 888):.1f}; Fisher hai phia p = {stats.fisher_exact([[30, 1585], [5, 883]])[1]:.3g}")
print(f"bay thuoc ngoai 30/1615 so voi con so AH 4/870 = {4 / 870:.4f}: ti so {(30 / 1615) / (4 / 870):.1f}; "
      f"Fisher hai phia p = {stats.fisher_exact([[30, 1585], [4, 866]])[1]:.3g}")
print(f"ti le o bo sot thuoc bo gen 0 ho, bay thuoc: ngoai 18/48 = {18 / 48:.4f}; noi bo 33/38 = {33 / 38:.4f}; "
      f"Fisher hai phia p = {stats.fisher_exact([[18, 30], [33, 5]])[1]:.3g}")

gach("P3.3 Khoang tin cay theo BO GEN (bootstrap cum) cho ti le bo sot cua luat tren nhom MIC")
rng = np.random.default_rng(11)
idx = np.where(anyR.to_numpy())[0]
fn = FN.sum(axis=1).to_numpy()[idx]; rr = R.sum(axis=1).to_numpy()[idx]; z = ZERO.to_numpy()[idx]
B = 20000
pick = rng.integers(0, len(idx), size=(B, len(idx)))
m0 = fn[pick].sum(1) / rr[pick].sum(1)
m1 = (fn * ~z)[pick].sum(1) / (rr * ~z)[pick].sum(1)
print(f"tinh ca: 33/1510 = 0.0219; khoang 95% theo bo gen [{np.quantile(m0, .025):.4f}; {np.quantile(m0, .975):.4f}] "
      f"(Wilson theo o [0.0156; 0.0305])")
print(f"dat sang mot ben: 16/1493 = 0.0107; khoang 95% theo bo gen [{np.quantile(m1, .025):.4f}; {np.quantile(m1, .975):.4f}] "
      f"(Wilson theo o [0.0066; 0.0173])")

gach("P3.4 Muc trung gian: noi bo thoi ky moi so voi ngoai neu tinh ca I")
print(f"noi bo 2017 toi 2022, R hoac I: 9/136 = {9 / 136:.4f}; ngoai 20/816 = {20 / 816:.4f}; Fisher hai phia p = "
      f"{stats.fisher_exact([[9, 127], [20, 796]])[1]:.3g}")
print(f"noi bo 2015 toi 2016, R hoac I: 19/124 = {19 / 124:.4f}; Fisher hai phia so voi ngoai p = "
      f"{stats.fisher_exact([[19, 105], [20, 796]])[1]:.3g}")

gach("P3.5 Doi chieu ak2_hai_cohort.csv (noi bo, theo thuoc) voi duong rieng")
s = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
mp = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str).set_index("BioSample").GenBank
s["gid"] = s["NCBI Accession Number"].map(mp)
s = s.set_index("gid").loc[XI.index]
ZI = XI.sum(axis=1) == 0
mine = pd.DataFrame({d: dict(R=int((s[f"{d} Concl"] == "R").sum()),
                             R_trong=int(((s[f"{d} Concl"] == "R") & ZI).sum())) for d in D6}).T
goc = pd.read_csv(ROOT / "results/gr1_catalog_20261208/ak2_hai_cohort.csv")
gi = goc[goc.cohort == "noi bo"].set_index("thuoc")[["R", "R_trong"]].loc[D6]
ge = goc[goc.cohort == "ngoai"].set_index("thuoc")[["R", "R_trong"]].loc[D6]
print("noi bo:", "KHOP" if (gi.to_numpy() == mine.loc[D6].to_numpy()).all() else "LECH", mine.T.to_dict())
me = pd.DataFrame(dict(R=R.sum(), R_trong=R[ZERO].sum())).loc[D6]
print("ngoai:", "KHOP" if (ge.to_numpy() == me.to_numpy()).all() else "LECH")
print(f"tren TUNG O: ngoai {int(me.R_trong.sum())}/{int(me.R.sum())} = {me.R_trong.sum() / me.R.sum():.4f}; "
      f"noi bo {int(mine.R_trong.sum())}/{int(mine.R.sum())} = {mine.R_trong.sum() / mine.R.sum():.4f}")

gach("P3.6 Xu huong theo nam cua ti le 'khang ma 0 ho' trong bo gen 0 ho, cohort ngoai (nhom MIC)")
yr = pd.to_numeric(META.year, errors="coerce")
for a, b in ((2002, 2007), (2008, 2010), (2011, 2013), (2014, 2016)):
    m = (yr >= a) & (yr <= b)
    print(f"  {a} toi {b}: bo gen 0 ho {int((anyL & ZERO & m).sum())}; trong do co khang {int((anyR & ZERO & m).sum())}; "
          f"bo gen khang {int((anyR & m).sum())}")

gach("P3.7 Ho so MIC day du cua 590.15276 (bo gen 0 ho, o khang duy nhat la AXO) va o bo sot them khi nhan ca o co chu S/R")
RAW = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
q = RAW[(RAW.genome_id == "590.15276") & (RAW.evidence == "Laboratory Method")]
print(q[["antibiotic", "measurement_sign", "measurement_value", "measurement_unit", "laboratory_typing_method"]]
      .sort_values("antibiotic").to_string(index=False))
print("-> AXO = 4 dung nguong R (>= 4) trong khi AMP = 2 va FOX = 2 la nhay: khang ceftriaxone ma nhay ampicillin la "
      "to hop kho xay ra ve sinh hoc; o nay la o duy nhat khien bo gen nay duoc dem la 'co khang'.")
BP = {"AMP": (8, 32), "AXO": (1, 4), "CHL": (8, 32), "FIS": (256, 512), "FOX": (8, 32), "TET": (4, 16)}
AB = {"ampicillin": "AMP", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
      "cefoxitin": "FOX", "tetracycline": "TET"}
m = RAW[(RAW.evidence == "Laboratory Method") & (RAW.measurement_unit == "mg/L") & RAW.antibiotic.isin(AB)].copy()
m["drug"] = m.antibiotic.map(AB)
m["v"] = pd.to_numeric(m.measurement_value, errors="coerce")
m = m[m.v.notna()].copy()
sg = m.measurement_sign.fillna("")
lo = np.where(sg == ">", 2 * m.v, np.where(sg.isin(["<=", "<"]), 0.0, m.v))
m["Rmic"] = [bool(l >= BP[d][1]) for l, d in zip(lo, m.drug)]
rm = m.groupby(["genome_id", "drug"]).Rmic.all().unstack().reindex(index=XE.index, columns=D6)
rm = rm.where(rm.notna(), False).astype(bool)
letter = (SRC[D6] == "kieu_hinh")
extra = rm & letter & ~CALL
print("o co chu S/R ghi san, MIC lab xep R, luat khong goi (o bo sot them khi nhan ca cac o nay):")
for g in extra.index[extra.any(axis=1)]:
    print("  ", g, sv[g], META.year[g], [d for d in D6 if extra.at[g, d]], "ho:", [f for f in FAM if XE.at[g, f] == 1],
          "0 ho:", bool(ZERO[g]))
fl = pd.to_numeric(XE.index.to_series())
amb = set(fl.index[fl.duplicated(keep=False)])
print(f"khoa sap neu doc bang so thuc: {len(amb)} bo gen; trong do thuoc nhom MIC: {len(amb & set(XE.index[anyL.to_numpy()]))}")

gach("P3.8 Mau so bo gen 0 ho, bo tung serovar ngoai: ky vong cho noi bo va hai thoi ky")
n0 = (anyL & ZERO).groupby(sv).sum()
k0 = (anyR & ZERO).groupby(sv).sum()
for s_ in sorted(sv.unique()):
    kk = int(k0.sum() - k0[s_]); nn = int(n0.sum() - n0[s_])
    print(f"   bo {s_:<12} ngoai {kk}/{nn} = {kk / nn:.4f} -> ky vong noi bo (916 bo gen 0 ho) {916 * kk / nn:.1f}; "
          f"thoi ky cu (344) {344 * kk / nn:.1f}; thoi ky moi (572) {572 * kk / nn:.1f}")
print(f"   ca tam serovar  ngoai {int(k0.sum())}/{int(n0.sum())} -> noi bo {916 * k0.sum() / n0.sum():.1f} (quan sat 16); "
      f"thoi ky cu {344 * k0.sum() / n0.sum():.1f} (quan sat 15); thoi ky moi {572 * k0.sum() / n0.sum():.1f} (quan sat 1)")
gach("P3.9 AK4 theo cach doc khac cua 'o khong gene': MOI o luat bo sot (33 o), khong chi o cua bo gen 0 ho")
rows = []
for d in D6:
    for s_ in sorted(sv.unique()):
        ms = (sv == s_).to_numpy()
        n_sd = int(HAS[d].to_numpy()[ms].sum()); r_sd = int(R[d].to_numpy()[ms].sum())
        for g in XE.index[ms & R[d].to_numpy()]:
            rows.append((g, d, (r_sd - 1) / (n_sd - 1), bool(CALL.at[g, d]), bool(ZERO[g])))
Lc = pd.DataFrame(rows, columns=["g", "d", "ti_le", "goi", "zero"])
fn_all = Lc.ti_le[~Lc.goi].to_numpy(); cg = Lc.ti_le[Lc.goi].to_numpy(); khac = Lc.ti_le[~Lc.goi & ~Lc.zero].to_numpy()
print(f"moi o bo sot: n = {len(fn_all)}, trung vi {np.median(fn_all):.4f}; o co gene n = {len(cg)}, trung vi {np.median(cg):.4f}; "
      f"Mann Whitney mot phia p = {stats.mannwhitneyu(fn_all, cg, alternative='less').pvalue:.3g}, hai phia p = "
      f"{stats.mannwhitneyu(fn_all, cg).pvalue:.3g}")
print(f"16 o bo sot cua bo gen CO ho ('khac'): trung vi {np.median(khac):.4f}; Mann Whitney mot phia so voi o co gene p = "
      f"{stats.mannwhitneyu(khac, cg, alternative='less').pvalue:.3g}")
gach("P3.10 Ti le 'khang ma 0 ho tren bo gen khang' di theo ti le bo gen khang cua serovar")
tb = pd.DataFrame(dict(n=anyL.groupby(sv).sum(), khang=anyR.groupby(sv).sum(), khang_0ho=(anyR & ZERO).groupby(sv).sum(),
                       n_0ho=(anyL & ZERO).groupby(sv).sum()))
tb["ti_le_khang"] = (tb.khang / tb.n).round(3)
tb["0ho_tren_khang"] = (tb.khang_0ho / tb.khang).round(4)
tb["ti_so_0ho_tren_khang"] = (tb.n_0ho / tb.khang).round(2)
print(tb.sort_values("ti_le_khang").to_string())
print(f"noi bo Typhimurium: ti le bo gen khang 248/1167 = {248 / 1167:.3f}; 0 ho tren khang 16/248 = {16 / 248:.4f}; "
      f"so bo gen 0 ho tren moi bo gen khang 916/248 = {916 / 248:.2f}  (ngoai, nhom MIC: 400/805 = {400 / 805:.2f})")
thap = tb[tb.ti_le_khang <= 0.30]; cao = tb[tb.ti_le_khang > 0.30]
a, b = int(thap.khang_0ho.sum()), int(thap.khang.sum())
c, e = int(cao.khang_0ho.sum()), int(cao.khang.sum())
print(f"serovar ngoai co ti le bo gen khang <= 30% ({list(thap.index)}): {a}/{b} = {a / b:.4f}; "
      f"Fisher hai phia so voi noi bo 16/248: p = {stats.fisher_exact([[16, 232], [a, b - a]])[1]:.3g}")
print(f"serovar ngoai co ti le bo gen khang > 30% ({list(cao.index)}): {c}/{e} = {c / e:.4f}")
rho = stats.spearmanr(tb.ti_le_khang, tb["0ho_tren_khang"])
print(f"Spearman giua ti le bo gen khang cua serovar va ti le 0 ho tren khang (8 serovar): rho = {rho.statistic:.3f}, p = {rho.pvalue:.3g}")
print("phan ra Bayes: P(0 ho | khang) = P(khang | 0 ho) x (so bo gen 0 ho / so bo gen khang)")
print(f"   ngoai: {9 / 400:.4f} x {400 / 805:.3f} = {9 / 805:.4f};   noi bo: {16 / 916:.4f} x {916 / 248:.3f} = {16 / 248:.4f}")
print("\nXONG phan 3.")
