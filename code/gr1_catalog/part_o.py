"""Bo sung O (LAM SAU, khong chot truoc): danh muc o muc allele.

  python code/gr1_catalog/part_o.py > results/gr1_catalog_20261208/part_o_console.txt
"""
import re
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from scipy.stats import fisher_exact
import cat as K

K.utf8()
rng = np.random.default_rng(20261208)
sys.path.insert(0, str(K.ROOT / "code/gr1_reannot"))
from build_unified import parse, family   # noqa: E402

Xf, Y, serovar = K.load_external()
Xfi, Yi, s_int, _ = K.load_internal()
raw = pd.read_csv(K.ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def allele_matrix(coh, index):
    r = raw[raw.cohort == coh].set_index("key")
    syms = {}
    for k, cell in r.AMR_genotypes.fillna("").items():
        syms[k] = {t for t in parse(cell) if family(t)}
    vocab = sorted(set().union(*syms.values()))
    A = pd.DataFrame(0, index=index, columns=vocab, dtype=np.uint8)
    for k in index:
        for t in syms.get(k, ()):
            A.at[k, t] = 1
    return A


A = allele_matrix("external", Xf.index)
Ai = allele_matrix("internal", Xfi.index)
print(f"ma tran allele: ngoai {A.shape}, noi bo {Ai.shape}")
FAM_OF = {c: family(c) for c in A.columns}

print("=" * 30, "O1 ti le khang gentamicin theo dung to hop allele aminoglycoside mang theo")
print("(khong dung 'tap don tung allele' nhu dot J: aph(3'')-Ib va aph(6)-Id la strA va strB, nam")
print(" cung mot operon nen gan nhu luon di cap, lam tap don tung allele sap ve vai bo gen.)")
amg = [c for c in A.columns if FAM_OF[c] in ("aac", "aph", "ant", "aadA")]
y = Y["GEN"].dropna()
Ad = A.loc[y.index, amg]
pat = Ad.apply(lambda r: " + ".join(sorted(c for c in amg if r[c])) or "(khong mang gi)", axis=1)
rows = []
for p, idx in pat.groupby(pat).groups.items():
    n = len(idx); k = int(y.loc[idx].sum())
    lo, hi = K.wilson(k, n)
    rows.append(dict(to_hop=p, n=n, R=k, p_khang=k / n, lo=lo, hi=hi,
                     luat_goc_goi_khang=bool(re.search(r"^aac|^aph| aac| aph", p)),
                     luat_sua_goi_khang=bool(re.search(r"^aac|^ant| aac| ant", p))))
O1 = pd.DataFrame(rows).sort_values("n", ascending=False)
print(O1[O1.n >= 10].round(4).to_string(index=False))
print(f"({len(O1)} to hop, {int((O1.n >= 10).sum())} to hop co tu 10 bo gen)")
O1.round(4).to_csv(K.OUT / "o1_gen_allele_patterns.csv", index=False)

print("=" * 30, "O2 luat allele cho gentamicin, viet tu co che")
GEN_ALLELE = r"^aac\(3\)|^aac\(6'\)-II|^ant\(2''\)"
print("luat:", GEN_ALLELE)
print("allele khop:", [c for c in A.columns if re.search(GEN_ALLELE, c)])
print("allele thuoc aac hoac aph ma KHONG khop (tuc luat allele bo ra):",
      [c for c in amg if FAM_OF[c] in ("aac", "aph") and not re.search(GEN_ALLELE, c)])


def sc(yv, pv):
    yb = yv.to_numpy() > 0
    tp = int((yb & pv).sum()); fn = int((yb & ~pv).sum()); fp = int((~yb & pv).sum()); tn = int((~yb & ~pv).sum())
    return dict(n=len(yv), R=int(yb.sum()), FN=fn, FP=fp,
                bo_sot=round(fn / max(tp + fn, 1), 4), bao_nham=round(fp / max(fp + tn, 1), 4),
                f1=round(2 * tp / max(2 * tp + fn + fp, 1), 4))


a_full = K.audit(Xf, Y, K.CN.FAM_DRUG)
cat_sua = K.revise(a_full, K.CN.FAM_DRUG)
rows = []
for coh, Xc, Ac, Yc in (("ngoai", Xf, A, Y), ("noi bo", Xfi, Ai, Yi)):
    yv = Yc["GEN"].dropna()
    cols = [c for c in Ac.columns if re.search(GEN_ALLELE, c)]
    p_all = (Ac.loc[yv.index, cols].to_numpy().max(axis=1) > 0) if cols else np.zeros(len(yv), bool)
    for name, p in (("luat ho goc", K.rule_pred(Xc.loc[yv.index], K.CN.FAM_DRUG, "GEN")),
                    ("luat ho sua", K.rule_pred(Xc.loc[yv.index], cat_sua, "GEN")),
                    ("luat allele", p_all)):
        rows.append(dict(cohort=coh, luat=name, **sc(yv, p)))
O2 = pd.DataFrame(rows)
print(O2.to_string(index=False)); O2.to_csv(K.OUT / "o2_gen_three_rules.csv", index=False)

print("-" * 20, "kiem gia thuyet aac(6')-Ib khong gay khang gentamicin")
for coh, Ac, Yc in (("ngoai", A, Yi if False else Y), ("noi bo", Ai, Yi)):
    ib = [c for c in Ac.columns if re.search(r"^aac\(6'\)-Ib", c)]
    if not ib:
        print(f"  {coh}: khong co allele aac(6')-Ib"); continue
    carr = Ac[ib].to_numpy().max(axis=1) > 0
    other = [c for c in Ac.columns if FAM_OF.get(c, family(c)) in ("aac", "aph", "ant") and c not in ib]
    solo = carr & (Ac[other].to_numpy().max(axis=1) == 0)
    yv = Yc["GEN"].reindex(Ac.index)
    m = solo & yv.notna().to_numpy()
    print(f"  {coh}: {int(carr.sum())} bo gen mang aac(6')-Ib | mang mot minh va co nhan: {int(m.sum())}"
          f" | khang: {int(yv[m].sum()) if m.sum() else 0}")

print("=" * 30, "O3 mo hinh hoc tren ma tran allele, giu lai mot serovar")


ap_tb = K.ap_tiebreak


def boot(v, n=2000):
    v = np.asarray(v, float)
    d = rng.choice(v, size=(n, len(v)), replace=True).mean(axis=1)
    return float(v.mean()), float(np.quantile(d, .025)), float(np.quantile(d, .975))


SEROVARS = sorted(serovar.dropna().unique())
rows = []
for d in K.DRUGS:
    y_all = Y[d].dropna()
    for held in SEROVARS:
        te = y_all.index[serovar.reindex(y_all.index) == held]
        if len(te) == 0:
            continue
        yte = y_all.loc[te].astype(int).to_numpy()
        if yte.sum() < 10 or (1 - yte).sum() < 10:
            continue
        tr = y_all.index[serovar.reindex(y_all.index) != held]
        ytr = y_all.loc[tr].astype(int).to_numpy()
        if len(np.unique(ytr)) < 2:
            continue
        p_fam = LogisticRegression(C=1.0, max_iter=3000).fit(Xf.loc[tr], ytr).predict_proba(Xf.loc[te])[:, 1]
        p_all = LogisticRegression(C=1.0, max_iter=3000).fit(A.loc[tr], ytr).predict_proba(A.loc[te])[:, 1]
        r_sua = K.rule_pred(Xf.loc[te], cat_sua, d).astype(float)
        if d == "GEN":
            cols = [c for c in A.columns if re.search(GEN_ALLELE, c)]
            r_best = (A.loc[te, cols].to_numpy().max(axis=1) > 0).astype(float)
        else:
            r_best = r_sua
        rows.append(dict(thuoc=d, serovar=held, n=len(te), R=int(yte.sum()),
                         ap_LR_ho=average_precision_score(yte, p_fam),
                         ap_LR_allele=average_precision_score(yte, p_all),
                         ap_luat_sua=ap_tb(yte, r_sua), ap_luat_tot=ap_tb(yte, r_best)))
O3 = pd.DataFrame(rows)
O3.round(4).to_csv(K.OUT / "o3_allele_lr.csv", index=False)
for name, a, b in (("LR ho tru luat sua", O3.ap_LR_ho, O3.ap_luat_sua),
                   ("LR allele tru luat sua", O3.ap_LR_allele, O3.ap_luat_sua),
                   ("LR allele tru luat tot nhat", O3.ap_LR_allele, O3.ap_luat_tot),
                   ("LR allele tru LR ho", O3.ap_LR_allele, O3.ap_LR_ho)):
    m, lo, hi = boot((a - b).to_numpy())
    print(f"{name}: {m:+.4f} [{lo:+.4f}; {hi:+.4f}] | chua 0: {lo <= 0 <= hi}")
print("theo thuoc:")
for d in sorted(O3.thuoc.unique()):
    sub = O3[O3.thuoc == d]
    m1, l1, h1 = boot((sub.ap_LR_ho - sub.ap_luat_sua).to_numpy())
    m2, l2, h2 = boot((sub.ap_LR_allele - sub.ap_luat_tot).to_numpy())
    print(f"  {d}: o {len(sub)} | LR ho tru luat ho sua {m1:+.4f} [{l1:+.4f}; {h1:+.4f}]"
          f" | LR allele tru luat tot nhat {m2:+.4f} [{l2:+.4f}; {h2:+.4f}]")

print("=" * 30, "O4 ho nao la ho tron")
print("Chi xet cap (thuoc, ho) ma ho DANG duoc liet cho thuoc do. Cac cap khac co khac biet giua")
print("allele cung la chuyen binh thuong cua dong kem gene, khong phai loi danh muc.")
rows = []
for d in K.DRUGS:
    yv = Y[d].dropna(); Ad = A.loc[yv.index]
    for f in sorted(set(K.CN.FAM_DRUG[d])):
        al = [c for c in Ad.columns if FAM_OF[c] == f]
        if len(al) < 2:
            continue
        sub = []
        for c in al:
            others = [g for g in Ad.columns if FAM_OF[g] == f and g != c]
            solo = (Ad[c].to_numpy() > 0) & (Ad[others].to_numpy().max(axis=1) == 0)
            if solo.sum() >= 10:
                sub.append((c, int(solo.sum()), int(yv.to_numpy()[solo].sum())))
        if len(sub) < 2:
            continue
        hi = max(sub, key=lambda x: x[2] / x[1]); lo = min(sub, key=lambda x: x[2] / x[1])
        if hi[0] == lo[0]:
            continue
        _, p = fisher_exact([[hi[2], hi[1] - hi[2]], [lo[2], lo[1] - lo[2]]])
        rows.append(dict(thuoc=d, ho=f, n_allele_du=len(sub), allele_cao=hi[0], p_cao=round(hi[2] / hi[1], 4), n_cao=hi[1],
                         allele_thap=lo[0], p_thap=round(lo[2] / lo[1], 4), n_thap=lo[1], p_fisher=p))
O4 = pd.DataFrame(rows).sort_values("p_fisher")
print(O4.round(6).to_string(index=False))
print(f"({len(O4)} cap (thuoc, ho liet cho thuoc do) co tu 2 allele du luc; "
      f"{int((O4.p_fisher < 0.05).sum())} cap khac biet p duoi 0,05)")
O4.round(6).to_csv(K.OUT / "o4_mixed_families.csv", index=False)
