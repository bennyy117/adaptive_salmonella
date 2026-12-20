# -*- coding: utf-8 -*-
"""audit docs_a, buoc 40: tinh lai doc lap cac con so dau de cua deck 57 va may cau cua slide.

Duong doc lap: doc thang cac tep tho (unified_family_amr.csv, bang nhan, meta, source_samples.csv),
KHONG import cat.py, common.py hay cohort.py. Danh muc goc doc bang ast tu van ban canon.py.
Kiem tren duong: kich thuoc, khoa trung, thu tu chi so, NaN.
"""
import sys, re, ast
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from sklearn.linear_model import LogisticRegression
sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60); pd.set_option("display.max_rows", 300)
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET", "CIP", "NAL", "GEN"]
N_MIN, P_SAI, P_THIEU, P_NEN = 10, 0.25, 0.75, 0.25


def keyed(p):
    f = pd.read_csv(p, dtype=str); f = f.set_index(f.columns[0]); f.index.name = "genome_id"; return f


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, mid - half), min(1.0, mid + half)


# ---------------- danh muc goc tu van ban canon.py
src = (ROOT / "code/seqgraph_pipeline/canon.py").read_text(encoding="utf-8")
FAM_DRUG = ast.literal_eval(src[src.index("FAM_DRUG = ") + len("FAM_DRUG = "):].strip())
print("danh muc goc:", {d: len(v) for d, v in FAM_DRUG.items()}, "| tong cap", sum(len(v) for v in FAM_DRUG.values()))

# ---------------- cohort ngoai
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
X = uni[uni.cohort == "external"].set_index("key").drop(columns="cohort").apply(pd.to_numeric).astype(int)
Y = keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv").apply(pd.to_numeric, errors="coerce")
SRC = keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv")
meta = keyed(ROOT / "results/seqgraph_data/external_meta.csv")
assert not X.index.duplicated().any() and not Y.index.duplicated().any() and not meta.index.duplicated().any()
idx = [k for k in X.index if k in Y.index and k in meta.index]
X = X.loc[idx]; Y = Y.loc[idx, DRUGS]; SRC = SRC.loc[idx, DRUGS]; sero = meta.serovar.loc[idx]
assert (X.index == Y.index).all() and (X.index == sero.index).all()
print(f"cohort ngoai: {len(X)} bo gen, {X.shape[1]} ho, {sero.nunique()} serovar | nhan theo thuoc {Y.notna().sum().to_dict()}")
print("khang theo thuoc:", (Y == 1).sum().to_dict())
print("nguon nhan (MIC so voi kieu hinh ghi san cua phong thi nghiem) theo thuoc:")
print(pd.DataFrame({d: SRC[d].where(Y[d].notna()).value_counts() for d in DRUGS}).fillna(0).astype(int).to_string())


def listed(cat, d):
    return [f for f in cat[d] if f in X.columns]


def rule(Xm, cat, d):
    fs = [f for f in cat[d] if f in Xm.columns]
    return (Xm[fs].sum(axis=1) > 0).to_numpy() if fs else np.zeros(len(Xm), bool)


def audit(rows, cat):
    """tra ve bang moi cap (ho, thuoc) co tap don khong rong, tinh tren cac bo gen `rows`."""
    out = []
    for d in DRUGS:
        y = Y.loc[rows, d].dropna()
        if len(y) == 0:
            continue
        Xd = X.loc[y.index]; L = listed(cat, d)
        anyl = Xd[L].sum(axis=1) > 0
        nen = y[~anyl]
        for f in X.columns:
            oth = [g for g in L if g != f]
            solo = (Xd[f] > 0) & (Xd[oth].sum(axis=1) == 0)
            n = int(solo.sum())
            if n == 0:
                continue
            k = int(y[solo].sum())
            out.append(dict(thuoc=d, ho=f, trong=f in cat[d], n_don=n, R_don=k, p_don=k / n, n_nen=len(nen), R_nen=int(nen.sum()),
                            p_nen=float(nen.mean()) if len(nen) else np.nan))
    a = pd.DataFrame(out)
    a["liet_sai"] = a.trong & (a.n_don >= N_MIN) & (a.p_don <= P_SAI)
    a["thieu"] = (~a.trong) & (a.n_don >= N_MIN) & (a.p_don >= P_THIEU) & (a.p_nen < P_NEN)
    return a


def revise(a, cat):
    new = {d: list(v) for d, v in cat.items()}
    for r in a[a.liet_sai].itertuples():
        new[r.thuoc].remove(r.ho)
    for r in a[a.thieu].itertuples():
        new[r.thuoc].append(r.ho)
    return new


def score(rows, cat):
    tot = dict(FN=0, FP=0, TP=0, TN=0); per = {}
    for d in DRUGS:
        y = Y.loc[rows, d].dropna()
        if len(y) == 0:
            continue
        p = rule(X.loc[y.index], cat, d); t = (y == 1).to_numpy()
        c = dict(TP=int((t & p).sum()), FN=int((t & ~p).sum()), FP=int((~t & p).sum()), TN=int((~t & ~p).sum()))
        per[d] = c
        for k in tot:
            tot[k] += c[k]
    return tot, per


print("\n" + "=" * 30, "A. slide 2 (method): bon cap, nen")
A = audit(X.index, FAM_DRUG)
for f, d in (("blaHERA", "AXO"), ("gyrA", "CIP"), ("aph", "GEN"), ("ant", "GEN")):
    r = A[(A.ho == f) & (A.thuoc == d)].iloc[0]
    lo, hi = wilson(r.R_don, r.n_don)
    print(f"  ({f}, {d}): n_don {r.n_don} | R_don {r.R_don} | p_don {r.p_don:.5f} | Wilson [{lo:.4f}; {hi:.4f}] | liet_sai {r.liet_sai} | thieu {r.thieu}")
nen = A.groupby("thuoc").agg(n_nen=("n_nen", "first"), R_nen=("R_nen", "first"), p_nen=("p_nen", "first")).reindex(DRUGS)
nen["phan_tram"] = (100 * nen.p_nen).round(2)
print(nen.to_string())
print(f"  nen khang tu {100 * nen.p_nen.min():.2f} toi {100 * nen.p_nen.max():.2f} phan tram tren 10 thuoc (slide: 0,1 toi 1,9)")
print("  cap liet sai:", [(r.ho, r.thuoc) for r in A[A.liet_sai].itertuples()], "| cap thieu:", [(r.ho, r.thuoc) for r in A[A.thieu].itertuples()])
# 'ba cap dau khong phan biet duoc voi nen': so tap don voi nen bang Fisher hai phia
for f, d in (("blaHERA", "AXO"), ("gyrA", "CIP"), ("aph", "GEN")):
    r = A[(A.ho == f) & (A.thuoc == d)].iloc[0]
    _, p = fisher_exact([[r.R_don, r.n_don - r.R_don], [r.R_nen, r.n_nen - r.R_nen]])
    print(f"  Fisher hai phia, ({f}, {d}) {r.R_don}/{r.n_don} so voi nen {r.R_nen}/{r.n_nen}: p = {p:.4g}")
# 16 ca khang trong tap don cua aph mang gi
y = Y["GEN"].dropna(); Xd = X.loc[y.index]
solo_aph = (Xd["aph"] > 0) & (Xd["aac"] == 0)
print(f"  tap don (aph, GEN): {int(solo_aph.sum())} bo gen, {int(y[solo_aph].sum())} khang | trong so khang, mang ant: {int(((y == 1) & solo_aph & (Xd['ant'] > 0)).sum())}"
      f" | trong tap don, mang ant: {int((solo_aph & (Xd['ant'] > 0)).sum())}")
sa2 = solo_aph & (Xd["ant"] == 0)
lo, hi = wilson(int(y[sa2].sum()), int(sa2.sum()))
print(f"  aph ma khong aac, khong ant: {int(sa2.sum())} bo gen, {int(y[sa2].sum())} khang = {y[sa2].mean():.4f} [{lo:.4f}; {hi:.4f}]")
# nguon nhan cua bon tap don
for f, d in (("blaHERA", "AXO"), ("gyrA", "CIP"), ("aph", "GEN"), ("ant", "GEN")):
    yy = Y[d].dropna(); Xd2 = X.loc[yy.index]; oth = [g for g in listed(FAM_DRUG, d) if g != f]
    solo = (Xd2[f] > 0) & (Xd2[oth].sum(axis=1) == 0)
    print(f"  nguon nhan cua tap don ({f}, {d}): {SRC.loc[yy.index[solo.to_numpy()], d].value_counts().to_dict()}")

print("\n" + "=" * 30, "B. slide 3 va 5: luat goc, luat sua trong mau, luat sua ngoai mau (giu lai mot serovar)")
tot0, per0 = score(X.index, FAM_DRUG)
print("  luat goc, gop 10 thuoc:", tot0, f"| bo sot {tot0['FN'] / (tot0['FN'] + tot0['TP']):.4f} | bao nham {tot0['FP'] / (tot0['FP'] + tot0['TN']):.4f} | F1 {2 * tot0['TP'] / (2 * tot0['TP'] + tot0['FN'] + tot0['FP']):.4f}")
print(f"  GEN duoi luat goc: goi khang {per0['GEN']['TP'] + per0['GEN']['FP']} lan, sai {per0['GEN']['FP']} (slide: 575 va 337)")
cat_in = revise(A, FAM_DRUG)
tot_in, _ = score(X.index, cat_in)
print("  luat sua TRONG mau:", tot_in)
agg = dict(FN=0, FP=0, TP=0, TN=0); agg0 = dict(FN=0, FP=0, TP=0, TN=0); cats = {}; flags = []
for s in sorted(sero.unique()):
    tr = sero.index[sero != s]; te = sero.index[sero == s]
    a = audit(tr, FAM_DRUG); c = revise(a, FAM_DRUG); cats[s] = c
    flags.append((s, sorted((r.ho, r.thuoc) for r in a[a.liet_sai].itertuples()), sorted((r.ho, r.thuoc) for r in a[a.thieu].itertuples())))
    t1, _ = score(te, c); t0, _ = score(te, FAM_DRUG)
    for k in agg:
        agg[k] += t1[k]; agg0[k] += t0[k]
for s, a_, b_ in flags:
    print(f"    giu lai {s}: liet sai {a_} | thieu {b_}")
f1 = lambda t: 2 * t["TP"] / (2 * t["TP"] + t["FN"] + t["FP"])
print(f"  gop ngoai mau, danh muc goc: FN {agg0['FN']} FP {agg0['FP']} | bo sot {agg0['FN'] / (agg0['FN'] + agg0['TP']):.4f} | bao nham {agg0['FP'] / (agg0['FP'] + agg0['TN']):.4f} | F1 {f1(agg0):.4f}")
print(f"  gop ngoai mau, danh muc sua: FN {agg['FN']} FP {agg['FP']} | bo sot {agg['FN'] / (agg['FN'] + agg['TP']):.4f} | bao nham {agg['FP'] / (agg['FP'] + agg['TN']):.4f} | F1 {f1(agg):.4f}")
print("  (slide 5: goc 87 o 0,0353 | 511 o 0,0360 | 0,8883; sua 89 o 0,0361 | 95 o 0,0067 | 0,9627)")

print("\n" + "=" * 30, "C. slide 9 (nothing_left): phep quet them mot ho")


def f1_rows(rows, cat, d):
    y = Y.loc[rows, d].dropna()
    if len(y) == 0 or y.sum() == 0:
        return np.nan
    p = rule(X.loc[y.index], cat, d); t = (y == 1).to_numpy()
    tp = (t & p).sum(); fn = (t & ~p).sum(); fp = (~t & p).sum()
    return 2 * tp / max(2 * tp + fn + fp, 1)


def best_add(rows, cat, d):
    base = f1_rows(rows, cat, d); best, bf = None, base
    for f in X.columns:
        if f in cat[d]:
            continue
        c2 = {k: (v + [f] if k == d else v) for k, v in cat.items()}
        v = f1_rows(rows, c2, d)
        if not np.isnan(v) and v > bf + 1e-12:
            best, bf = f, v
    return best, base, bf


print("  (1) CHON VA CHAM TREN TOAN BO DU LIEU (dung nghia dong thu ba cua bang tren slide), bat dau tu danh muc SUA:")
for d in DRUGS:
    b, base, bf = best_add(X.index, cat_in, d)
    if not np.isnan(base):
        print(f"      {d}: F1 {base:.4f} -> {bf:.4f} | loi {bf - base:+.4f} | ho {b}")
print("  (2) chon va cham tren toan bo du lieu, bat dau tu danh muc GOC:")
for d in DRUGS:
    b, base, bf = best_add(X.index, FAM_DRUG, d)
    if not np.isnan(base):
        print(f"      {d}: F1 {base:.4f} -> {bf:.4f} | loi {bf - base:+.4f} | ho {b}")
print("  (3) chon tren bay serovar, cham tren serovar thu tam, bat dau tu danh muc GOC (day moi la nguon cua 0,0156):")
gains = []
for s in sorted(sero.unique()):
    tr = sero.index[sero != s]; te = sero.index[sero == s]
    b, base_tr, _ = best_add(tr, FAM_DRUG, "GEN")
    b0 = f1_rows(te, FAM_DRUG, "GEN")
    b1 = b0 if b is None else f1_rows(te, {k: (v + [b] if k == "GEN" else v) for k, v in FAM_DRUG.items()}, "GEN")
    gains.append(b1 - b0)
    print(f"      GEN, giu lai {s}: ho chon {b} | F1 {b0:.4f} -> {b1:.4f} | loi {b1 - b0:+.4f}")
print(f"      loi trung binh 8 serovar, GEN: {np.mean(gains):+.4f}  (slide ghi 0,0156 voi nhan 'chon va cham tren toan bo du lieu')")

print("\n" + "=" * 30, "D. slide 10 (fis)")
y = Y["FIS"].dropna(); Xd = X.loc[y.index]; sul = Xd["sul"] > 0; r = y == 1
print(f"  FIS: {len(y)} nhan | {int(r.sum())} khang | mang sul {int(sul.sum())} | khang khong sul {int((r & ~sul).sum())} | sul khong khang {int((~r & sul).sum())}")
other = Xd.drop(columns="sul").sum(axis=1)
miss = r & ~sul; bg = ~r & ~sul
print(f"  so ho gene khac mang theo: 11 ca bo sot trung binh {other[miss].mean():.3f}, trung vi {other[miss].median()} | nen (khong sul, khong khang, n {int(bg.sum())}) trung binh {other[bg].mean():.3f}, trung vi {other[bg].median()}")
print(f"  so bo gen khong mang ho nao: bo sot {int((other[miss] == 0).sum())}/11 | nen {int((other[bg] == 0).sum())}/{int(bg.sum())} = {(other[bg] == 0).mean():.3f}")
print("  them mot ho vao sul, cuu duoc bao nhieu trong 11 ca (dem thang):")
res = []
for f in X.columns:
    if f == "sul":
        continue
    call = sul | (Xd[f] > 0)
    res.append((f, int((miss & (Xd[f] > 0)).sum()), int((~r & call).sum())))
res = sorted(res, key=lambda t: -t[1])
print("     ", [(f, k, f"FP {fp}") for f, k, fp in res if k > 0], "| so ho cuu duoc it nhat mot ca:", sum(1 for _, k, _ in res if k > 0))

print("\n" + "=" * 30, "E. slide 6 (internal): cohort noi bo, doc thang source_samples.csv")
s = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
m = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t").set_index("BioSample").GenBank
s["gid"] = s["NCBI Accession Number"].map(m)
assert s.gid.notna().all() and s.gid.is_unique
s = s.set_index("gid")
Xi = uni[uni.cohort == "internal"].set_index("key").drop(columns="cohort").apply(pd.to_numeric).astype(int)
assert set(Xi.index) == set(s.index), "khoa noi bo khong khop"
Xi = Xi.loc[s.index]
Yi = pd.DataFrame(index=s.index, columns=DRUGS, dtype=float)
for d in ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]:
    c = s[f"{d} Concl"]
    Yi[d] = np.where(c == "R", 1.0, np.where(c == "S", 0.0, np.nan))
tok = s["Resistance Pattern"].map(lambda x: [] if x.startswith("No ") else re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x))
for d, t in (("GEN", "Gen"), ("NAL", "Nal"), ("CIP", "Cip")):
    Yi[d] = tok.map(lambda p, t=t: float(t in p))
print(f"  {len(Xi)} bo gen | nhan {Yi.notna().sum().to_dict()} | khang {(Yi == 1).sum().to_dict()}")
print("  token Cip(I/R) (khong tinh la khang):", int(tok.map(lambda p: "Cip(I/R)" in p).sum()), "bo gen")


def score_i(cat):
    tot = dict(FN=0, FP=0, TP=0); per = {}
    for d in DRUGS:
        yy = Yi[d].dropna(); fs = [f for f in cat[d] if f in Xi.columns]
        p = (Xi.loc[yy.index, fs].sum(axis=1) > 0).to_numpy(); t = (yy == 1).to_numpy()
        per[d] = dict(TP=int((t & p).sum()), FN=int((t & ~p).sum()), FP=int((~t & p).sum()), call=pd.Series(p, index=yy.index), t=pd.Series(t, index=yy.index))
        for k in tot:
            tot[k] += per[d][k]
    return tot, per


ti0, pi0 = score_i(FAM_DRUG); ti1, pi1 = score_i(cat_in)
print(f"  danh muc goc: FN {ti0['FN']} FP {ti0['FP']} | danh muc sua: FN {ti1['FN']} FP {ti1['FP']}  (slide: 46 va 162; 46 va 66)")
for nm, pp in (("goc", pi0), ("sua", pi1)):
    g = pp["GEN"]; print(f"  GEN {nm}: FN {g['FN']} FP {g['FP']} TP {g['TP']} | F1 {2 * g['TP'] / (2 * g['TP'] + g['FN'] + g['FP']):.4f}")
gone = new = newfn = 0
for d in DRUGS:
    a0, a1, t = pi0[d]["call"], pi1[d]["call"], pi0[d]["t"]
    gone += int((a0 & ~a1 & ~t).sum()); new += int((~a0 & a1 & ~t).sum()); newfn += int((a0 & ~a1 & t).sum())
print(f"  bao nham bien mat (o) {gone} | bao nham MOI {new} | ca khang bi bo sot MOI {newfn} | rong {gone - new}  (slide: 'chin muoi sau o bao nham bien mat')")

print("\n" + "=" * 30, "F. deck 60 slide 9 (still): 60 so voi 50 o cohort ngoai, voi danh muc LOSO thay cho danh muc trong mau")


def topk(p, k):
    out = np.zeros(len(p), bool)
    if k > 0:
        out[np.argsort(-p, kind="stable")[:k]] = True
    return out


rowsF = []
for d in DRUGS:
    ya = Y[d].dropna()
    for sv in sorted(sero.unique()):
        te = ya.index[(sero.loc[ya.index] == sv).to_numpy()]
        if len(te) == 0:
            continue
        yte = ya.loc[te].astype(int).to_numpy()
        if yte.sum() < 10 or (1 - yte).sum() < 10:
            continue
        tr = ya.index[(sero.loc[ya.index] != sv).to_numpy()]; ytr = ya.loc[tr].astype(int).to_numpy()
        if len(np.unique(ytr)) < 2:
            continue
        p = LogisticRegression(C=1.0, max_iter=3000).fit(X.loc[tr].to_numpy(), ytr).predict_proba(X.loc[te].to_numpy())[:, 1]
        t = yte == 1
        r_in = rule(X.loc[te], cat_in, d); r_lo = rule(X.loc[te], cats[sv], d)
        m_in = topk(p, int(r_in.sum())); m_lo = topk(p, int(r_lo.sum()))
        rowsF.append(dict(thuoc=d, serovar=sv, R=int(t.sum()), FN05=int((t & (p < .5)).sum()), FP05=int((~t & (p >= .5)).sum()),
                          FN_luat_trong_mau=int((t & ~r_in).sum()), FP_luat_trong_mau=int((~t & r_in).sum()), FN_khop_trong_mau=int((t & ~m_in).sum()),
                          FN_luat_loso=int((t & ~r_lo).sum()), FP_luat_loso=int((~t & r_lo).sum()), FN_khop_loso=int((t & ~m_lo).sum()), FP_khop_loso=int((~t & m_lo).sum())))
F = pd.DataFrame(rowsF); g = F.drop(columns=["thuoc", "serovar"]).sum()
print(f"  {len(F)} o | ca khang {int(g.R)}")
print(f"  mo hinh o nguong 0,5: bo sot {int(g.FN05)} | bao nham {int(g.FP05)}")
print(f"  danh muc sua TRONG mau (cach cua part_ab): luat bo sot {int(g.FN_luat_trong_mau)} | mo hinh khop ngan sach {int(g.FN_khop_trong_mau)}  (slide: 50 va 60)")
print(f"  danh muc sua NGOAI mau (LOSO, nhu slide 5 cua deck 57 doi hoi): luat bo sot {int(g.FN_luat_loso)}, bao nham {int(g.FP_luat_loso)} | mo hinh khop ngan sach {int(g.FN_khop_loso)}, bao nham {int(g.FP_khop_loso)}")
d05_in = g.FN05 - g.FN_luat_trong_mau; dk_in = g.FN_khop_trong_mau - g.FN_luat_trong_mau
d05_lo = g.FN05 - g.FN_luat_loso; dk_lo = g.FN_khop_loso - g.FN_luat_loso
print(f"  cho thua: trong mau {int(d05_in)} -> {int(dk_in)} o ({100 * (1 - dk_in / d05_in):.1f} phan tram la nguong) | LOSO {int(d05_lo)} -> {int(dk_lo)} o ({100 * (1 - dk_lo / d05_lo):.1f} phan tram la nguong)")
print("  cac o ma hai danh muc khac nhau:")
print(F[(F.FN_luat_trong_mau != F.FN_luat_loso) | (F.FP_luat_trong_mau != F.FP_luat_loso)].to_string(index=False))
F.to_csv(ROOT / "results/gr1_audit_20261208/docs_a_40_ab_loso.csv", index=False)
