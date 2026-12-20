"""docs_b, buoc 4: nhung con so tren deck 61, 62, 63 va ban chi muc ma KHONG co trong console hay CSV
nao cua hai thu muc ket qua (hoac co nhung dinh nghia hai cot khac nhau), tinh lai tu tep tho.

  /c/Python313/python.exe code/gr1_audit/audit_docs_b_04_dulieu.py > results/gr1_audit_20261208/docs_b_04_dulieu_console.txt

Khong goi cat.py, common.py, cohort.py. Khong huan luyen mo hinh nao tren ma tran 4.073 cot o day
(chi mot hoi quy logistic 30 cot cho o Montevideo, vai giay).
"""
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom, fisher_exact, mannwhitneyu
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_docs_b_lib as L  # noqa: E402

warnings.filterwarnings("ignore")
L.utf8()
P = L.PRIMARY


def sec(t):
    print("\n" + "=" * 30, t)


# =============================================================================== NOI BO
s, Xacc, genes, fam = L.load_internal_raw()
Y, TOK = L.internal_labels(s)
cat0, cat1 = L.catalog_original(), L.catalog_revised()
old = (s.nam.values <= 2016)
print(f"noi bo: {len(s)} bo gen | cu {int(old.sum())} | moi {int((~old).sum())} | ma tran ho {fam.shape} | accessory {Xacc.shape}")
assert len(s) == 1167 and fam.shape[1] == 30

sec("A. noi bo: o khang, luat bo sot, tung thuoc (danh muc sua)")
R = {d: (Y[d] == 1).to_numpy() for d in P}
OK = {d: Y[d].notna().to_numpy() for d in P}
RULE = {d: L.rule(fam, cat1, d) for d in P}
rows = []
for d in P:
    rows.append(dict(thuoc=d, co_nhan=int(OK[d].sum()), R=int(R[d].sum()), I_hoac_trong=int((~OK[d]).sum()),
                     R_cu=int((R[d] & old).sum()), R_moi=int((R[d] & ~old).sum()),
                     FN=int((R[d] & ~RULE[d]).sum()), FN_cu=int((R[d] & ~RULE[d] & old).sum()),
                     FN_moi=int((R[d] & ~RULE[d] & ~old).sum()),
                     FP=int((OK[d] & ~R[d] & RULE[d]).sum())))
A = pd.DataFrame(rows)
print(A.to_string(index=False))
print(f"gop: R {A.R.sum()} (cu {A.R_cu.sum()}, moi {A.R_moi.sum()}) | luat bo sot {A.FN.sum()} "
      f"(cu {A.FN_cu.sum()}, moi {A.FN_moi.sum()}) | bao nham {A.FP.sum()}")

# --- 20 bo gen "khang ma determinant NARMS khong giai thich" (dinh nghia 06/12, viet lai)
det = s["Resistance Determinants"].fillna("").map(lambda x: [] if x.startswith("No ") or not x else x.split())
nodet = s["Resistance Determinants"].fillna("").str.startswith("No ").to_numpy()


def has(tokens, pat):
    return any(re.search(pat, t) for t in tokens)


ampR = (s["AMP Concl"] == "R").to_numpy(); axoR = (s["AXO Concl"] == "R").to_numpy()
gAMP = det.map(lambda t: has(t, r"^bla")).to_numpy()
gAXO = det.map(lambda t: has(t, r"^blaCMY|^blaCTX|^blaSHV|^blaFOX")).to_numpy()
cls_R = {"BL": ampR | axoR}
cls_FN = {"BL": (ampR & ~gAMP) | (axoR & ~gAXO)}
for c, d, pat in (("C", "CHL", r"^floR|^cmlA|^catA"), ("Su", "FIS", r"^sul"), ("T", "TET", r"^tet\(")):
    r_ = (s[f"{d} Concl"] == "R").to_numpy(); g_ = det.map(lambda t, p=pat: has(t, p)).to_numpy()
    cls_R[c] = r_; cls_FN[c] = r_ & ~g_
for c, tok, pat in (("Gen", "Gen", r"^aac\(3\)|^ant\(2''\)"), ("Cot", "Cot", r"^dfrA")):
    r_ = TOK.map(lambda v, t=tok: t in v).to_numpy(); g_ = det.map(lambda t, p=pat: has(t, p)).to_numpy()
    cls_R[c] = r_; cls_FN[c] = r_ & ~g_
nFN = sum(v.astype(int) for v in cls_FN.values())
nRcls = sum(v.astype(int) for v in cls_R.values())
kt = nFN > 0
print(f"\nbo gen co it nhat mot lop khang ma determinant khong giai thich: {int(kt.sum())} "
      f"(cu {int((kt & old).sum())}, moi {int((kt & ~old).sum())}) | nam: {dict(pd.Series(s.nam.values[kt]).value_counts().sort_index())}")
print(f"  trong so ay cot determinant trong hoan toan: {int((kt & nodet).sum())}")

nfam = fam.to_numpy().sum(axis=1)
khang7 = np.zeros(len(s), bool)
khang6 = np.zeros(len(s), bool)
for d in P:
    khang7 |= R[d]
    if d != "AUG":
        khang6 |= R[d]
khang_cls = nRcls > 0

sec("B. ba cach dinh nghia 'bo gen co khang', va so bo gen mang 0 ho gene")
for ten, m in (("khang it nhat mot LOP (BL, C, Su, T, Gen, Cot)", khang_cls),
               ("khang it nhat mot trong 7 thuoc chinh", khang7),
               ("khang it nhat mot trong 6 thuoc chung voi cohort ngoai (khong AUG)", khang6)):
    print(f"  {ten}: {int(m.sum())} bo gen | mang 0 ho gene: {int((m & (nfam == 0)).sum())} "
          f"| cu {int((m & old).sum())} / trong {int((m & old & (nfam == 0)).sum())} "
          f"| moi {int((m & ~old).sum())} / trong {int((m & ~old & (nfam == 0)).sum())}")
print(f"  ca cohort mang 0 ho gene: {int((nfam == 0).sum())} tren {len(s)} = {(nfam == 0).mean():.4f}")
print(f"  trong 20 bo gen: mang 0 ho gene {int((kt & (nfam == 0)).sum())}; "
      f"bo gen co khang NGOAI 20 bo gen ay: {int((khang_cls & ~kt).sum())}, mang 0 ho gene {int((khang_cls & ~kt & (nfam == 0)).sum())}")
p_f = fisher_exact([[int((kt & (nfam == 0)).sum()), int(kt.sum()) - int((kt & (nfam == 0)).sum())],
                    [int((khang_cls & ~kt & (nfam == 0)).sum()), int((khang_cls & ~kt).sum()) - int((khang_cls & ~kt & (nfam == 0)).sum())]],
                   alternative="greater")[1]
print(f"  Fisher mot phia (20 bo gen so voi bo gen khang khac): p = {p_f:.3g}")

sec("C. 38 o luat bo sot: thuoc ve bo gen nao, va 'dat sang mot ben' thuc ra bo di bao nhieu o")
cells = []
for d in P:
    for i in np.where(R[d])[0]:
        cells.append(dict(g=s.index[i], thuoc=d, cu=bool(old[i]), luat=bool(RULE[d][i]), kt=bool(kt[i]),
                          trong_ho=bool(nfam[i] == 0), nodet=bool(nodet[i]), n_ho=int(nfam[i]),
                          mic=float(s[f"{d} Rslt"].iloc[i])))
C = pd.DataFrame(cells)
FN = C[~C.luat]
print(f"o khang {len(C)} | luat bo sot {len(FN)}")
print(f"  (i)  o bo sot thuoc 20 bo gen 'determinant khong giai thich': {int(FN.kt.sum())} o, "
      f"{FN[FN.kt].g.nunique()} bo gen (cu {FN[FN.kt & FN.cu].g.nunique()}, moi {FN[FN.kt & ~FN.cu].g.nunique()})")
print(f"  (ii) o bo sot thuoc bo gen mang 0 ho gene:                    {int(FN.trong_ho.sum())} o, "
      f"{FN[FN.trong_ho].g.nunique()} bo gen")
ngoai = FN[FN.kt & ~FN.trong_ho]
print("  o thuoc (i) ma KHONG thuoc (ii):")
for _, r in ngoai.iterrows():
    fams = [c for c in fam.columns if fam.at[r.g, c] > 0]
    print(f"     {r.g} | {r.thuoc} | nam {int(s.nam[r.g])} | mang {r.n_ho} ho gene {fams} | determinant: {s['Resistance Determinants'][r.g]}")
tot_kt = int(C.kt.sum())
print(f"  tong o KHANG cua 20 bo gen ay: {tot_kt} (luat bo sot {int((C.kt & ~C.luat).sum())}, luat goi DUNG {int((C.kt & C.luat).sum())})")
print(f"  921 tru {tot_kt} = {len(C) - tot_kt}  <-- mau so 870 cua deck 62 la bo ca {tot_kt} o, khong phai 34 o")
k4 = len(FN) - int(FN.kt.sum())
for ten, k, n in (("deck 62: bo ca 51 o khang cua 20 bo gen", k4, len(C) - tot_kt),
                  ("dung nhu nhan cua bang: chi bo 34 o luat bo sot", k4, len(C) - int(FN.kt.sum())),
                  ("cung dinh nghia voi cot ngoai cohort: bo o cua bo gen mang 0 ho gene",
                   len(FN) - int(FN.trong_ho.sum()), len(C) - int(C.trong_ho.sum()))):
    lo, hi = L.wilson(k, n)
    print(f"  {ten}: {k} tren {n} = {k / n:.4f} [{lo:.4f}; {hi:.4f}]")
print(f"  ti le o bo sot nam trong nhom: dinh nghia (i) {FN.kt.mean():.4f} ({int(FN.kt.sum())}/{len(FN)}) | "
      f"dinh nghia (ii) {FN.trong_ho.mean():.4f} ({int(FN.trong_ho.sum())}/{len(FN)})")
print("  o bo sot theo thoi ky va loai:")
print(pd.crosstab(np.where(FN.kt, "thuoc 20 bo gen", "bo gen khac"), np.where(FN.cu, "cu", "moi")).to_string())
con4 = FN[~FN.kt]
print("  bon o con lai:")
for _, r in con4.iterrows():
    print(f"     {r.g} | {r.thuoc} | MIC {r.mic} | blaCARB {int(fam.at[r.g, 'blaCARB'])} | {'cu' if r.cu else 'moi'}")

sec("D. bang nong do: nguong, gia tri cao nhat tung thu, ti le o khang nam o tran")
for d in P:
    mic = pd.to_numeric(s[f"{d} Rslt"], errors="coerce")
    rr = (s[f"{d} Concl"] == "R").to_numpy()
    thap = float(mic[rr].min()); tran = float(mic.max())
    kg = (C.thuoc == d) & C.kt & ~C.luat
    print(f"  {d}: thap nhat con khang {thap:g} | cao nhat tung thu {tran:g} | o khang o tran {float((mic[rr] == tran).mean()):.4f} "
          f"| o khong gene {int(kg.sum())}, trong do o tran {int((C[kg].mic == tran).sum())}, gia tri {sorted(set(C[kg].mic))}")
kgall = C[C.kt & ~C.luat]
tr = {d: float(pd.to_numeric(s[f'{d} Rslt'], errors='coerce').max()) for d in P}
print(f"  tong: {int(sum((kgall.thuoc == d).sum() for d in P))} o khong gene, o tran {int(sum(((kgall.thuoc == d) & (kgall.mic == tr[d])).sum() for d in P))}")

sec("E. blaCARB va AUG")
carb = fam["blaCARB"].to_numpy() > 0
print(f"  mang blaCARB: {int(carb.sum())} | AMP: {dict(s['AMP Concl'][carb].value_counts())} | AUG: {dict(s['AUG Concl'][carb].fillna('trong').value_counts())}")
cat_c = {k: list(v) for k, v in cat1.items()}; cat_c["AUG"] = cat_c["AUG"] + ["blaCARB"]
r0 = L.rule(fam, cat1, "AUG"); r1 = L.rule(fam, cat_c, "AUG")
print(f"  AUG truoc khi them: bo sot {int((R['AUG'] & ~r0).sum())}, bao nham {int((OK['AUG'] & ~R['AUG'] & r0).sum())} | "
      f"sau: bo sot {int((R['AUG'] & ~r1).sum())}, bao nham {int((OK['AUG'] & ~R['AUG'] & r1).sum())}")

sec("F. read tho 29/11 (results/gr1_reads_20261129/per_genome.csv) tren 20 bo gen")
pg = pd.read_csv(L.ROOT / "results/gr1_reads_20261129/per_genome.csv")
spec = s["Specimen ID"]
m20 = spec[kt]
sub = pg[pg.specimen.isin(set(m20))]
print(f"  20 bo gen: co mat trong mau doc read {sub.specimen.nunique()} | nhom: {dict(sub.group.value_counts())} | status: {dict(sub.status.value_counts())}")
ok_r = sub[sub.reads.notna() & (sub.status == 'ok')] if "status" in sub else sub[sub.reads.notna()]
co = sub[sub.reads.notna()]
print(f"  co du lieu read: {len(co)} | reads: {sorted(set(co.reads))} | do sau nhiem sac the: nho nhat {co.chrom_depth.min():.1f}, trung vi {co.chrom_depth.median():.1f}, lon nhat {co.chrom_depth.max():.1f}")
z = co[(co.n_expected_full.fillna(0) == 0) & (co.n_expected_low.fillna(0) == 0)]
print(f"  n_expected_full = 0 va n_expected_low = 0: {len(z)} tren {len(co)}")
print(f"  ngoai le: {co[~co.specimen.isin(z.specimen)][['specimen', 'year', 'expected', 'n_expected_full', 'n_expected_low', 'acquired_full']].to_string(index=False)}")
thieu = sorted(set(m20) - set(pg.specimen))
print(f"  bo gen trong 20 ma khong co trong mau doc read: {thieu} | nodet cua chung: {[bool(nodet[list(spec).index(x)]) for x in thieu]}")

sec("G. CIP noi bo: giu hay bo qnr")
yc = Y["CIP"].to_numpy() == 1
catq = {k: list(v) for k, v in cat1.items()}; catq["CIP"] = [f for f in catq["CIP"] if f != "qnr"]
a0 = L.rule(fam, cat1, "CIP"); a1 = L.rule(fam, catq, "CIP")
print(f"  {len(yc)} o co nhan, {int(yc.sum())} khang | giu qnr: bo sot {int((yc & ~a0).sum())}, bao nham {int((~yc & a0).sum())} "
      f"| bo qnr: bo sot {int((yc & ~a1).sum())}, bao nham {int((~yc & a1).sum())}")
i_fp0, i_fp1, i_fn1 = int((~yc & a0).sum()), int((~yc & a1).sum()), int((yc & ~a1).sum())

# =============================================================================== NGOAI
Xe, Ye, Se, Me = L.load_external_raw()
print(f"\nngoai: {len(Xe)} bo gen | ma tran ho {Xe.shape} | co nam {int(Me.nam.notna().sum())} | nam {int(Me.nam.min())} toi {int(Me.nam.max())}")
assert Xe.shape[1] == 30

sec("H. nhan ngoai theo nguon: MIC do that so voi kieu hinh cua nguon (deck 63 slide 2)")
rows = []
for d in L.DRUGS10:
    lab = Ye[d].notna()
    mic = lab & (Se[d] == "MIC")
    rows.append(dict(thuoc=d, co_nhan=int(lab.sum()), MIC=int(mic.sum()), khac=int((lab & ~mic).sum()),
                     R_MIC=int((mic & (Ye[d] == 1)).sum()), R_khac=int((lab & ~mic & (Ye[d] == 1)).sum()),
                     nguon_khac=sorted(set(Se[d][lab & ~mic].dropna()))))
H = pd.DataFrame(rows)
print(H.to_string(index=False))
six = ["AMP", "AXO", "CHL", "FIS", "FOX", "TET"]
print(f"  sau thuoc co MIC (bay thuoc chinh tru AUG): o MIC moi thuoc tu {H[H.thuoc.isin(six)].MIC.min()} toi {H[H.thuoc.isin(six)].MIC.max()} "
      f"(trung binh {H[H.thuoc.isin(six)].MIC.mean():.0f}) | o KHAC moi thuoc tu {H[H.thuoc.isin(six)].khac.min()} toi {H[H.thuoc.isin(six)].khac.max()} "
      f"(trung binh {H[H.thuoc.isin(six)].khac.mean():.0f}) | o khang MIC tong {H[H.thuoc.isin(six)].R_MIC.sum()}")

sec("I. phep lap AK: luat tren o MIC, bo gen trong ho gene")
nfe = Xe.to_numpy().sum(axis=1)
Rm = {d: ((Se[d] == "MIC") & (Ye[d] == 1)).to_numpy() for d in six}
Lm = {d: ((Se[d] == "MIC") & Ye[d].notna()).to_numpy() for d in six}
ru = {d: L.rule(Xe, cat1, d) for d in six}
Rt = sum(int(Rm[d].sum()) for d in six); FNt = sum(int((Rm[d] & ~ru[d]).sum()) for d in six)
FN0 = sum(int((Rm[d] & ~ru[d] & (nfe == 0)).sum()) for d in six); R0 = sum(int((Rm[d] & (nfe == 0)).sum()) for d in six)
cok = np.zeros(len(Xe), bool); conhan = np.zeros(len(Xe), bool)
for d in six:
    cok |= Rm[d]; conhan |= Lm[d]
print(f"  o khang MIC {Rt} | luat bo sot {FNt} = {FNt / Rt:.4f} | trong do thuoc bo gen mang 0 ho gene {FN0} = {FN0 / FNt:.4f}")
print(f"  dat sang mot ben: {FNt - FN0} tren {Rt - R0} = {(FNt - FN0) / (Rt - R0):.4f} | giam {1 - ((FNt - FN0) / (Rt - R0)) / (FNt / Rt):.4f}")
print(f"  bo gen co nhan MIC {int(conhan.sum())} | co khang {int(cok.sum())} | trong so ay mang 0 ho gene {int((cok & (nfe == 0)).sum())} = {(cok & (nfe == 0)).sum() / cok.sum():.4f}")
nine = Xe.index[cok & (nfe == 0)]
print(f"  chin bo gen ay: nam {dict(Me.nam[nine].astype(int).value_counts().sort_index())} | serovar {dict(Me.serovar[nine].value_counts())}")
print(f"  ca cohort ngoai mang 0 ho gene: {int((nfe == 0).sum())} tren {len(Xe)}")
# trung vi ti le khang cua serovar (bo chinh bo gen dang xet), o khong gene so voi o co gene
vals = {"khong": [], "co": []}
bythuoc = {}
for d in six:
    for sv in sorted(Me.serovar.dropna().unique()):
        m = (Me.serovar == sv).to_numpy() & Lm[d]
        n = int(m.sum()); k = int((m & Rm[d]).sum())
        for i in np.where(m & Rm[d])[0]:
            v = (k - 1) / (n - 1) if n > 1 else np.nan
            if not ru[d][i] and nfe[i] == 0:
                vals["khong"].append(v); bythuoc.setdefault(d, []).append(v)
            elif ru[d][i]:
                vals["co"].append(v)
print(f"  ti le khang cua serovar (bo chinh no): o khong gene n {len(vals['khong'])} trung vi {np.median(vals['khong']):.4f} | "
      f"o co gene n {len(vals['co'])} trung vi {np.median(vals['co']):.4f} | Mann Whitney mot phia p = "
      f"{mannwhitneyu(vals['khong'], vals['co'], alternative='less').pvalue:.3g}")
print(f"  o khong gene theo thuoc: { {d: (len(v), round(float(np.median(v)), 4)) for d, v in bythuoc.items()} }")
print(f"  so o khong gene nam trong serovar co ti le khang tu 0,20: {int((np.array(vals['khong']) >= 0.20).sum())} tren {len(vals['khong'])}")

sec("J. muc nen: phep tinh cua deck 63 slide 4 va cua ban chi muc")
k_e, n_e = int((cok & (nfe == 0)).sum()), int(cok.sum())
p0 = k_e / n_e
for ten, m in (("noi bo, ca hai thoi ky", khang6), ("noi bo, 2015 toi 2016", khang6 & old), ("noi bo, 2017 toi 2022", khang6 & ~old)):
    n = int(m.sum()); k = int((m & (nfam == 0)).sum())
    lo, hi = L.wilson(k, n)
    pb = float(binom.sf(k - 1, n, p0))
    pf = fisher_exact([[k, n - k], [k_e, n_e - k_e]], alternative="greater")[1]
    print(f"  {ten}: {k} tren {n} = {k / n:.4f} [{lo:.4f}; {hi:.4f}] | ky vong o muc nen {n * p0:.2f} | quan sat/ky vong {k / (n * p0):.1f} lan "
          f"| nhi thuc mot phia (coi muc nen la DA BIET) p = {pb:.3g} | Fisher voi cohort ngoai (muc nen la UOC LUONG) p = {pf:.3g}")
lo, hi = L.wilson(k_e, n_e)
print(f"  muc nen ngoai cohort: {k_e} tren {n_e} = {p0:.4f} [{lo:.4f}; {hi:.4f}]")
k_o, n_o = int((khang6 & old & (nfam == 0)).sum()), int((khang6 & old).sum())
k_n, n_n = int((khang6 & ~old & (nfam == 0)).sum()), int((khang6 & ~old).sum())
print(f"  ti so 2015-2016 so voi MUC NEN NGOAI COHORT: {(k_o / n_o) / p0:.1f} lan")
print(f"  ti so 2015-2016 so voi NUA 2017-2022 CUA CHINH NOI BO: {(k_o / n_o) / (k_n / n_n):.1f} lan   <-- 'muoi sau lan' la con so nay")
print(f"  ti so noi bo ca cohort so voi ngoai cohort: {(16 / 248) / p0:.2f} lan ('thap hon sau lan')")

sec("K. Anatum, tetracycline (deck 61 slide 4; ban chi muc muc AG va 'Con treo' so 2)")
an = (Me.serovar == "Anatum").to_numpy() & Me.nam.notna().to_numpy()
med = float(np.median(Me.nam[an]))
print(f"  Anatum co nam: {int(an.sum())} | trung vi nam {med:g}")
tet_lab = Ye["TET"].notna().to_numpy(); tetR = (Ye["TET"] == 1).to_numpy()
rt = L.rule(Xe, cat1, "TET"); gt = Xe["tet"].to_numpy() > 0
for ten, m in (("nua som (nam <= trung vi)", an & (Me.nam.to_numpy() <= med)), ("nua muon (nam > trung vi)", an & (Me.nam.to_numpy() > med))):
    mm = m & tet_lab
    yrs = Me.nam[mm].astype(int)
    print(f"  {ten}: {int(m.sum())} bo gen, co nhan TET {int(mm.sum())} | nam {int(yrs.min())} toi {int(yrs.max())} | khang {int((mm & tetR).sum())} "
          f"= {(mm & tetR).sum() / mm.sum():.4f} | mang gene tet (moi bo gen co nhan) {int((mm & gt).sum())} | "
          f"mang gene tet TRONG SO KHANG {int((mm & tetR & gt).sum())} | luat bo sot {int((mm & tetR & ~rt).sum())} | luat bao nham {int((mm & ~tetR & rt).sum())}")
    print(f"      phan bo nam (co nhan TET): {dict(yrs.value_counts().sort_index())}")
m16 = an & tet_lab & (Me.nam.to_numpy() == 2016)
print(f"  rieng nam 2016, co nhan TET: {int(m16.sum())} bo gen, khang {int((m16 & tetR).sum())} = {(m16 & tetR).sum() / max(m16.sum(), 1):.4f}")
m16a = an & (Me.nam.to_numpy() == 2016)
print(f"  rieng nam 2016, moi bo gen Anatum: {int(m16a.sum())}")
print(f"  nguon nhan TET cua Anatum nua muon: {dict(Se['TET'][an & (Me.nam.to_numpy() > med) & tet_lab].value_counts())} | nua som: {dict(Se['TET'][an & (Me.nam.to_numpy() <= med) & tet_lab].value_counts())}")

sec("L. CIP ngoai cohort va dong `ant` (deck 63 slide 6 va 7)")
yl = Ye["CIP"].notna().to_numpy(); yr_ = (Ye["CIP"] == 1).to_numpy()
b0 = L.rule(Xe, cat1, "CIP"); b1 = L.rule(Xe, catq, "CIP")
e_fp0, e_fp1, e_fn1 = int((yl & ~yr_ & b0).sum()), int((yl & ~yr_ & b1).sum()), int((yr_ & ~b1).sum())
print(f"  CIP ngoai: {int(yl.sum())} o co nhan, {int(yr_.sum())} khang | giu qnr: bo sot {int((yr_ & ~b0).sum())}, bao nham {e_fp0} | bo qnr: bo sot {e_fn1}, bao nham {e_fp1}")
others = [f for f in cat1["CIP"] if f != "qnr" and f in Xe.columns]
solo = (Xe["qnr"].to_numpy() > 0) & ~(Xe[others].to_numpy().max(axis=1) > 0) & yl
print(f"  bo gen ngoai mang mot minh qnr (co nhan CIP): {int(solo.sum())}, khang {int((solo & yr_).sum())}")
print(f"  bao nham hai cohort: giu qnr {e_fp0} + {i_fp0} = {e_fp0 + i_fp0} | bo qnr {e_fp1} + {i_fp1} = {e_fp1 + i_fp1} "
      f"| so bao nham BOT DI = {e_fp0 + i_fp0 - e_fp1 - i_fp1} | so o bo sot THEM = {e_fn1 + i_fn1}")
gl = Ye["GEN"].notna().to_numpy(); gR = (Ye["GEN"] == 1).to_numpy()
oth = [f for f in cat0["GEN"] if f != "ant" and f in Xe.columns]            # danh muc GOC: aac, aph
solo_ant = (Xe["ant"].to_numpy() > 0) & ~(Xe[oth].to_numpy().max(axis=1) > 0) & gl
t = pd.DataFrame(dict(serovar=Me.serovar[solo_ant], khang=gR[solo_ant]))
print(f"  mang mot minh `ant` (khong aac, khong aph), co nhan GEN: {int(solo_ant.sum())}, khang {int((solo_ant & gR).sum())}")
print(t.groupby("serovar").khang.agg(["size", "sum"]).to_string())

sec("M. Montevideo, sulfisoxazole: diem cua mo hinh (deck 61 slide 9; khong co trong console nao)")
fl = Ye["FIS"].notna().to_numpy(); fR = (Ye["FIS"] == 1).to_numpy()
mv = (Me.serovar == "Montevideo").to_numpy() & fl
trn = (Me.serovar != "Montevideo").to_numpy() & Me.serovar.notna().to_numpy() & fl
lr = LogisticRegression(C=1.0, max_iter=3000, random_state=0).fit(Xe.to_numpy()[trn], fR[trn].astype(int))
pm = lr.predict_proba(Xe.to_numpy()[mv])[:, 1]
sul = Xe["sul"].to_numpy()[mv] > 0; yy = fR[mv]
print(f"  Montevideo co nhan FIS {int(mv.sum())} | khang {int(yy.sum())} | mang sul {int(sul.sum())} | luat bo sot {int((yy & ~sul).sum())} | luat bao nham {int((~yy & sul).sum())}")
print(f"  diem cua 4 bo gen mang sul ma nhay: {np.round(np.sort(pm[sul & ~yy]), 3).tolist()}")
print(f"  diem cua {int(yy.sum())} bo gen khang: nho nhat {pm[yy].min():.3f}, lon nhat {pm[yy].max():.3f} | tat ca: {np.round(np.sort(pm[yy]), 3).tolist()}")
nother = (Xe.drop(columns='sul').to_numpy()[mv] > 0).sum(axis=1)
print(f"  so ho gene KHAC: nhom nhay mang sul {sorted(nother[sul & ~yy].tolist())} | nhom khang {sorted(nother[yy].tolist())} ({int(yy.sum())} gia tri)")
print(f"  so bo gen nhay mang sul co diem CAO HON bo gen khang thap nhat: {int((pm[sul & ~yy] > pm[yy].min()).sum())} tren {int((sul & ~yy).sum())}")

sec("N. AE3: AUC trong nhom KHONG mang sul, tung o va gop (du doan chot truoc: duoi 0,70)")
aucs = []; pool_p, pool_y = [], []
for sv in sorted(Me.serovar.dropna().unique()):
    te = (Me.serovar == sv).to_numpy() & fl
    if te.sum() == 0 or fR[te].sum() < 10 or (~fR[te]).sum() < 10:
        continue
    tr_ = (Me.serovar != sv).to_numpy() & Me.serovar.notna().to_numpy() & fl
    p_ = LogisticRegression(C=1.0, max_iter=3000, random_state=0).fit(Xe.to_numpy()[tr_], fR[tr_].astype(int)).predict_proba(Xe.to_numpy()[te])[:, 1]
    ns = ~(Xe["sul"].to_numpy()[te] > 0)
    y_ = fR[te][ns]
    a = roc_auc_score(y_, p_[ns]) if 0 < y_.sum() < len(y_) else np.nan
    aucs.append(a); pool_p += list(p_[ns]); pool_y += list(y_)
    print(f"  {sv}: khong mang sul n {int(ns.sum())}, khang {int(y_.sum())}, AUC {a if np.isnan(a) else round(a, 4)}")
print(f"  gop diem cua sau mo hinh khac nhau roi tinh mot AUC (cach cua part_ae): {roc_auc_score(pool_y, pool_p):.4f} (n {len(pool_y)}, khang {int(sum(pool_y))})")
print(f"  trung binh AUC cua cac o tinh duoc: {np.nanmean(aucs):.4f} (so o tinh duoc {int(np.sum(~np.isnan(aucs)))})")
