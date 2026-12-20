"""Kiem toan doc lap dot AF (khang dinh C3, C4, C5).

  /c/Python313/python.exe code/gr1_audit/audit_ae_af_2_af.py > results/gr1_audit_20261208/ae_af_2_af_console.txt

Duong doc lap: doc tep tho (source_samples.csv, SAMN2GCA.txt, accessory_original.npz,
unified_family_amr.csv, nhan ngoai), tu viet vong lap cham diem, tu kiem hoa o bien top-k.
Khong goi cat.py / common.py / verify.py. n_jobs=1.
"""
import time
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
import audit_ae_af_common as A

A.utf8()
T0 = time.time()
CAT = A.catalog_revised()
NCONV = {"L1": 0, "L2": 0}


def fit(pen, Xtr, ytr, seed=0, **kw):
    """Dung cau hinh cua ban goc; dem canh bao hoi tu thay vi giau."""
    if pen == "L1":
        par = dict(penalty="l1", C=1.0, solver="liblinear", random_state=seed)
    else:
        par = dict(penalty="l2", C=1.0, max_iter=3000, random_state=0)
    par.update(kw)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        mdl = LogisticRegression(**par).fit(Xtr, ytr)
    if any(issubclass(x.category, ConvergenceWarning) for x in w):
        NCONV[pen] += 1
    return mdl


print("=" * 100)
print("PHAN 0. Cohort noi bo: nap tho, kiem hinh dang")
print("=" * 100)
I = A.load_internal()
year = I["year"]; old = year <= 2016
Xacc = I["Xacc"]; Y = I["Y"]; Xfam = I["Xfam"]
freq = Xacc.mean(axis=0)
band = (freq >= 0.01) & (freq <= 0.99)
M = Xacc[:, band].astype(np.float64)
print(f"{len(year)} bo gen | accessory {Xacc.shape[1]} cot, trong dai 1-99 phan tram: {int(band.sum())} cot "
      f"(ban goc 4073) | cu (2015-2016) {int(old.sum())} | moi (2017-2022) {int((~old).sum())}")
print("nam:", dict(zip(*np.unique(year, return_counts=True))))
print("so I bi bo theo thuoc:", {d: int((I['Yraw'][d] == 'I').sum()) for d in A.PRIMARY})
print("khang theo thuoc, cu:", {d: int((Y[d][old] == 1).sum()) for d in A.PRIMARY},
      "tong", int(sum((Y[d][old] == 1).sum() for d in A.PRIMARY)),
      "| moi:", {d: int((Y[d][~old] == 1).sum()) for d in A.PRIMARY},
      "tong", int(sum((Y[d][~old] == 1).sum() for d in A.PRIMARY)))


def era_scores(pen, Mx, Ylab, seed=0, **kw):
    """dict (thuoc, thoi ky kiem) -> te (chi so), t (bool), r (luat), p (diem), mdl."""
    out = {}
    for d in A.PRIMARY:
        yv = Ylab[d].to_numpy(); ok = ~np.isnan(yv)
        rule = A.rule_calls(Xfam, CAT, d)
        for e, m_ in (("cu", old), ("moi", ~old)):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            mdl = fit(pen, Mx[tr], yv[tr].astype(int), seed=seed, **kw)
            out[(d, e)] = dict(te=te, t=yv[te] == 1, r=rule[te], p=mdl.predict_proba(Mx[te])[:, 1], mdl=mdl)
    return out


def budget_table(S):
    rows = []
    for (d, e), v in S.items():
        t, r, p = v["t"], v["r"], v["p"]
        k = int(r.sum())
        khop = A.topk_stable(p, k)
        goc = np.zeros(len(p), bool)
        if k > 0:
            goc[np.argsort(-p)[:k]] = True          # dung cach cua ban goc (quicksort)
        lo, ex, hi, ntie, need = A.fn_tie_range(p, t, k)
        rows.append(dict(thuoc=d, thoi_ky=e, n=len(t), R=int(t.sum()), goi_luat=k,
                         FN_luat=int((t & ~r).sum()), FP_luat=int((~t & r).sum()),
                         FN_05=int((t & (p < .5)).sum()), FP_05=int((~t & (p >= .5)).sum()),
                         FN_khop=int((t & ~khop).sum()), FP_khop=int((~t & khop).sum()),
                         FN_khop_goc=int((t & ~goc).sum()),
                         FN_min=lo, FN_kyvong=round(ex, 2), FN_max=hi, hoa_o_bien=ntie, can_lay=need))
    return pd.DataFrame(rows)


print()
print("=" * 100)
print("PHAN 1 (C3). L1 khop ngan sach cua luat so voi luat, chia theo thoi ky")
print("=" * 100)
S1 = era_scores("L1", M, Y)
S2 = era_scores("L2", M, Y)
print(f"canh bao hoi tu: L1 {NCONV['L1']}/14 lan fit, L2 {NCONV['L2']}/14 | {time.time() - T0:.0f}s")
B1 = budget_table(S1); B2 = budget_table(S2)
print("L1, tung thuoc:")
print(B1.to_string(index=False))
orig = pd.read_csv(A.ROOT / "results/gr1_era_20261208/af_internal.csv")
o1 = orig[orig.phat == "L1"].set_index(["thuoc", "thoi_ky"])
cmp_cols = ["n", "R", "goi_luat", "FN_luat", "FP_luat", "FN_05", "FP_05", "FN_khop", "FP_khop"]
mine = B1.set_index(["thuoc", "thoi_ky"])
diff = (mine[cmp_cols] != o1.loc[mine.index, cmp_cols])
print(f"so sanh voi af_internal.csv (L1): so o lech = {int(diff.to_numpy().sum())} tren {diff.size}")
o2 = orig[orig.phat == "L2"].set_index(["thuoc", "thoi_ky"]); mine2 = B2.set_index(["thuoc", "thoi_ky"])
diff2 = (mine2[cmp_cols] != o2.loc[mine2.index, cmp_cols])
print(f"so sanh voi af_internal.csv (L2): so o lech = {int(diff2.to_numpy().sum())} tren {diff2.size}")
if diff2.to_numpy().sum():
    print(pd.concat([mine2[cmp_cols][diff2.any(axis=1)], o2.loc[mine2.index, cmp_cols][diff2.any(axis=1)]],
                    axis=1, keys=["toi", "goc"]).to_string())
for nm, B in (("L1", B1), ("L2", B2)):
    g = B.groupby("thoi_ky")[["R", "FN_luat", "FP_luat", "FN_05", "FP_05", "FN_khop", "FP_khop", "FN_khop_goc",
                              "FN_min", "FN_kyvong", "FN_max"]].sum()
    print(f"\n{nm} gop bay thuoc:"); print(g.to_string())
print("BAN GOC: L1 khop ngan sach bo sot 42 (cu) va 57 (moi); luat 29 va 9; L2 67 va 81")

# gia tri p cho chenh lech: McNemar tren o (o cua mot bo gen KHONG doc lap) va kiem theo bo gen
print("\n--- chenh lech co vuot nhieu khong: dem theo O va theo BO GEN")
for e in ("cu", "moi"):
    only_model = only_rule = 0
    gen_m, gen_r = {}, {}
    for d in A.PRIMARY:
        v = S1[(d, e)]; t, r, p = v["t"], v["r"], v["p"]
        kh = A.topk_stable(p, int(r.sum()))
        a = t & ~kh & r      # mo hinh bo sot, luat bat duoc
        b = t & kh & ~r      # luat bo sot, mo hinh bat duoc
        only_model += int(a.sum()); only_rule += int(b.sum())
        for i in v["te"][a]:
            gen_m[i] = gen_m.get(i, 0) + 1
        for i in v["te"][b]:
            gen_r[i] = gen_r.get(i, 0) + 1
    pm = stats.binomtest(only_rule, only_model + only_rule, 0.5).pvalue if only_model + only_rule else np.nan
    gm = set(gen_m) - set(gen_r); gr = set(gen_r) - set(gen_m); gb = set(gen_m) & set(gen_r)
    pg = stats.binomtest(len(gr), len(gm) + len(gr), 0.5).pvalue if len(gm) + len(gr) else np.nan
    print(f"{e}: o chi mo hinh bo sot {only_model} | o chi luat bo sot {only_rule} | McNemar chinh xac theo o p={pm:.2g} "
          f"|| bo gen chi mo hinh sot {len(gm)}, chi luat sot {len(gr)}, ca hai {len(gb)} | dau theo bo gen p={pg:.2g}")

# do nhay: hat liblinear, do hoi tu, dai tan suat chi tinh tren tap huan luyen, I tinh la nhay
print("\n--- do nhay cua 42 va 57")
res = []
for seed in range(10):
    Bs = budget_table(era_scores("L1", M, Y, seed=seed)).groupby("thoi_ky")[["FN_khop", "FN_min", "FN_max"]].sum()
    res.append((seed, int(Bs.at["cu", "FN_khop"]), int(Bs.at["moi", "FN_khop"])))
print("10 hat liblinear (hat, cu, moi):", res)
n0 = NCONV["L1"]
St = era_scores("L1", M, Y, tol=1e-8, max_iter=20000)
Bt = budget_table(St).groupby("thoi_ky")[["FN_khop", "FN_min", "FN_max", "FN_05"]].sum()
print(f"liblinear tol=1e-8 max_iter=20000 (canh bao hoi tu them: {NCONV['L1'] - n0}): "
      f"cu {int(Bt.at['cu', 'FN_khop'])} [{int(Bt.at['cu', 'FN_min'])};{int(Bt.at['cu', 'FN_max'])}] | "
      f"moi {int(Bt.at['moi', 'FN_khop'])} [{int(Bt.at['moi', 'FN_min'])};{int(Bt.at['moi', 'FN_max'])}]")
print("so cot L1 giu lai (he so khac 0), tung o:", {f"{d}/{e}": int((v["mdl"].coef_[0] != 0).sum()) for (d, e), v in S1.items()})
# dai tan suat tinh rieng tren tap huan luyen
rows = []
for d in A.PRIMARY:
    yv = Y[d].to_numpy(); ok = ~np.isnan(yv); rule = A.rule_calls(Xfam, CAT, d)
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        f_tr = Xacc[np.where(~m_)[0]].mean(axis=0)
        bt = (f_tr >= 0.01) & (f_tr <= 0.99)
        mdl = fit("L1", Xacc[tr][:, bt].astype(float), yv[tr].astype(int))
        p = mdl.predict_proba(Xacc[te][:, bt].astype(float))[:, 1]
        t = yv[te] == 1; r = rule[te]
        rows.append(dict(thoi_ky=e, cot=int(bt.sum()), FN_khop=int((t & ~A.topk_stable(p, int(r.sum()))).sum())))
bb = pd.DataFrame(rows).groupby("thoi_ky").agg(cot=("cot", "first"), FN_khop=("FN_khop", "sum"))
print("dai tan suat tinh CHI tren thoi ky huan luyen:", bb.to_dict("index"))
# I tinh la nhay (thay vi bo)
Y_I = I["Yraw"].replace({"R": 1.0, "S": 0.0, "I": 0.0}).astype(float)
BI = budget_table(era_scores("L1", M, Y_I)).groupby("thoi_ky")[["R", "FN_luat", "FP_luat", "FN_khop", "FP_khop"]].sum()
print("I tinh la NHAY (khong bo):"); print(BI.to_string())
Y_IR = I["Yraw"].replace({"R": 1.0, "S": 0.0, "I": 1.0}).astype(float)
BIR = budget_table(era_scores("L1", M, Y_IR)).groupby("thoi_ky")[["R", "FN_luat", "FP_luat", "FN_khop", "FP_khop"]].sum()
print("I tinh la KHANG:"); print(BIR.to_string())
print(f"{time.time() - T0:.0f}s")

print()
print("=" * 100)
print("PHAN 2 (C5). Luat cong mo hinh: giu moi o luat goi khang, them k o diem cao nhat trong nhom luat goi nhay")
print("=" * 100)


def union_orig(S, mult):
    """Cach cua ban goc: k RIENG TUNG THUOC = mult x so o luat bao nham cua thuoc do."""
    rows = []
    for (d, e), v in S.items():
        t, r, p = v["t"], v["r"], v["p"]
        k = mult * int((~t & r).sum())
        neg = np.where(~r)[0]
        add = neg[A.topk_stable(p[neg], k)] if len(neg) else np.array([], int)
        u = r.copy(); u[add] = True
        rows.append(dict(thuoc=d, thoi_ky=e, k=k, luat_bo_sot=int((t & ~r).sum()), vot=int((t & ~r & u).sum()),
                         them_bao_nham=int((~t & ~r & u).sum())))
    return pd.DataFrame(rows)


for mult in (1, 5):
    U = union_orig(S1, mult)
    g = U.groupby("thoi_ky")[["k", "luat_bo_sot", "vot", "them_bao_nham"]].sum()
    print(f"\ncach ban goc, he so {mult} (L1):"); print(g.to_string())
    if mult == 1:
        print("phan bo k theo thuoc (he so 1):")
        print(U.pivot(index="thuoc", columns="thoi_ky", values=["k", "luat_bo_sot"]).to_string())
print("BAN GOC: vot 0 o voi k = 4 va k = 20 (thoi ky cu), k = 7 va 35 (thoi ky moi)")
U1 = union_orig(S1, 1)
for e in ("cu", "moi"):
    z = U1[U1.thoi_ky == e]
    print(f"{e}: so o luat bo sot nam o thuoc co k = 0: {int(z[z.k == 0].luat_bo_sot.sum())} tren {int(z.luat_bo_sot.sum())} "
          f"| thuoc co k > 0: {z[z.k > 0].thuoc.tolist()}")

print("\n--- hang cua tung o luat bo sot trong nhom luat goi nhay (1 = diem cao nhat), L1")
rank_rows = []
for (d, e), v in S1.items():
    t, r, p = v["t"], v["r"], v["p"]
    neg = np.where(~r)[0]
    pn = p[neg]; tn = t[neg]
    for j in np.where(tn)[0]:
        rank_rows.append(dict(thuoc=d, thoi_ky=e, bo_gen=I["genomes"][v["te"][neg[j]]], diem=pn[j],
                              hang_tot_nhat=int((pn > pn[j]).sum()) + 1, hang_xau_nhat=int((pn >= pn[j]).sum()),
                              so_o_luat_goi_nhay=len(neg)))
RK = pd.DataFrame(rank_rows)
for e in ("cu", "moi"):
    z = RK[RK.thoi_ky == e]
    print(f"\nthoi ky kiem = {e}: {len(z)} o luat bo sot")
    for d in A.PRIMARY:
        zz = z[z.thuoc == d].sort_values("hang_tot_nhat")
        if len(zz):
            print(f"  {d}: n nhom luat goi nhay {int(zz.so_o_luat_goi_nhay.iloc[0])} | hang (tot nhat-xau nhat): "
                  + ", ".join(f"{a}" if a == b else f"{a}-{b}" for a, b in zip(zz.hang_tot_nhat, zz.hang_xau_nhat))
                  + f" | diem cao nhat {zz.diem.max():.4f}")
RK.round(6).to_csv(A.OUT / "ae_af_2_af_union_ranks.csv", index=False)


def union_pooled(S, e, k):
    """k o diem cao nhat GOP ca bay thuoc trong nhom luat goi nhay (dung chu cua ban chot truoc: k o ca thoi ky)."""
    ps, ts = [], []
    for d in A.PRIMARY:
        v = S[(d, e)]; neg = ~v["r"]
        ps.append(v["p"][neg]); ts.append(v["t"][neg])
    ps = np.concatenate(ps); ts = np.concatenate(ts)
    lo, ex, hi, ntie, need = A.fn_tie_range(ps, ts, k)
    R = int(ts.sum())
    return R, R - hi, R - ex, R - lo, len(ps)


def union_equal(S, e, k):
    """k o CHO MOI THUOC (ngan sach bang nhau giua cac thuoc)."""
    vmin = vmax = 0; R = 0; add = 0
    for d in A.PRIMARY:
        v = S[(d, e)]; neg = ~v["r"]
        lo, ex, hi, _, _ = A.fn_tie_range(v["p"][neg], v["t"][neg], k)
        r_ = int(v["t"][neg].sum()); R += r_; vmin += r_ - hi; vmax += r_ - lo; add += min(k, int(neg.sum()))
    return R, vmin, vmax, add


print("\n--- cac cach phan bo ngan sach KHAC (kiem toan them), so o vot duoc [it nhat; nhieu nhat theo cach pha hoa]")
for nm, S in (("L1", S1), ("L2", S2)):
    for e, ks in (("cu", (4, 20, 29, 50, 100)), ("moi", (7, 35, 50, 100))):
        txt = []
        for k in ks:
            R, vlo, vex, vhi, n = union_pooled(S, e, k)
            txt.append(f"k={k}: {vlo}-{vhi}")
        print(f"{nm} {e}: GOP bay thuoc ({n} o luat goi nhay, {R} o luat bo sot) -> " + " | ".join(txt))
    for e, ks in (("cu", (4, 20)), ("moi", (7, 35))):
        txt = []
        for k in ks:
            R, vlo, vhi, add = union_equal(S, e, k)
            txt.append(f"k={k} moi thuoc (tong {add}): {vlo}-{vhi}")
        print(f"{nm} {e}: BANG NHAU moi thuoc -> " + " | ".join(txt))
# AUC cua mo hinh trong nhom luat goi nhay
print("\n--- AUC cua mo hinh trong nhom luat goi nhay (o luat bo sot so voi o nhay that), tung thuoc")
for nm, S in (("L1", S1), ("L2", S2)):
    for e in ("cu", "moi"):
        txt = []; num = den = 0.0
        for d in A.PRIMARY:
            v = S[(d, e)]; neg = ~v["r"]
            P = int(v["t"][neg].sum()); N = int(neg.sum()) - P
            if P:
                a = A.auc_mw(v["t"][neg].astype(int), v["p"][neg])
                txt.append(f"{d} {a:.3f} (R={P})"); num += a * P * N; den += P * N
        print(f"{nm} {e}: " + " | ".join(txt) + f" || phan tang theo thuoc {num / den:.3f}")
# cac o luat bo sot thuoc bao nhieu bo gen, co bao nhieu bo gen trong ho gene
for e in ("cu", "moi"):
    z = RK[RK.thoi_ky == e]
    gs = z.groupby("bo_gen").size()
    nofam = int((Xfam.loc[gs.index].sum(axis=1) == 0).sum())
    print(f"thoi ky {e}: {len(z)} o luat bo sot thuoc {len(gs)} bo gen; {nofam} bo gen trong so do khong mang ho gene nao; "
          f"so o moi bo gen: {sorted(gs.tolist(), reverse=True)}")
print(f"{time.time() - T0:.0f}s")

print()
print("=" * 100)
print("PHAN 3 (C4). Cohort ngoai, 30 cot ho gene, giu lai tung serovar: L1 so voi L2 khi khop ngan sach")
print("=" * 100)
X, Yx, SRC, serovar, meta = A.load_external()
SER = sorted(serovar.dropna().unique())
raw = pd.read_csv(A.ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
bsm = raw[raw.cohort == "external"].set_index("key").biosample_acc.loc[X.index]


def ext_cells(pen, keep=None, seed=0, need=10):
    out = {}
    for d in A.DRUGS10:
        yall = Yx[d].dropna().astype(int)
        if keep is not None:
            yall = yall[yall.index.isin(keep)]
        sv = serovar.loc[yall.index].to_numpy()
        for held in SER:
            te = yall.index[sv == held]; tr = yall.index[sv != held]
            yte = yall.loc[te].to_numpy()
            if len(te) == 0 or yte.sum() < need or (1 - yte).sum() < need or yall.loc[tr].nunique() < 2:
                continue
            mdl = fit(pen, X.loc[tr].to_numpy(float), yall.loc[tr].to_numpy(), seed=seed)
            out[(d, held)] = dict(te=te, t=yte == 1, r=A.rule_calls(X.loc[te], CAT, d),
                                  p=mdl.predict_proba(X.loc[te].to_numpy(float))[:, 1], mdl=mdl)
    return out


def ext_table(S):
    rows = []
    for (d, held), v in S.items():
        t, r, p = v["t"], v["r"], v["p"]
        k = int(r.sum())
        goc = np.zeros(len(p), bool)
        if k > 0:
            goc[np.argsort(-p)[:k]] = True
        st = A.topk_stable(p, k)
        lo, ex, hi, ntie, need = A.fn_tie_range(p, t, k)
        rows.append(dict(thuoc=d, serovar=held, n=len(t), R=int(t.sum()), goi_luat=k, FN_luat=int((t & ~r).sum()),
                         FP_luat=int((~t & r).sum()), FN_khop=int((t & ~goc).sum()), FP_khop=int((~t & goc).sum()),
                         FN_khop_stable=int((t & ~st).sum()), FN_min=lo, FN_kyvong=ex, FN_max=hi, hoa_o_bien=ntie,
                         can_lay=need, FN_05=int((t & (p < .5)).sum()), FP_05=int((~t & (p >= .5)).sum())))
    return pd.DataFrame(rows).set_index(["thuoc", "serovar"])


n1, n2 = NCONV["L1"], NCONV["L2"]
E1 = ext_cells("L1"); E2 = ext_cells("L2")
print(f"canh bao hoi tu them: L1 {NCONV['L1'] - n1}, L2 {NCONV['L2'] - n2} | so o: {len(E1)} (ban goc 41)")
T1 = ext_table(E1); T2 = ext_table(E2)
tot = pd.DataFrame({nm: T[["R", "FN_luat", "FP_luat", "FN_khop", "FP_khop", "FN_khop_stable", "FN_min", "FN_kyvong",
                           "FN_max", "FN_05", "FP_05"]].sum() for nm, T in (("L1", T1), ("L2", T2))}).T
print(tot.round(1).to_string())
print("BAN GOC: L1 FN_khop 79, FP_khop 102, FN_05 95 | L2 FN_khop 60, FP_khop 83, FN_05 126 | luat 50 | R 2350")
oe = pd.read_csv(A.ROOT / "results/gr1_era_20261208/af_external.csv").set_index(["phat", "thuoc", "serovar"])
for nm, T in (("L1", T1), ("L2", T2)):
    o = oe.loc[nm].loc[T.index]
    dd = (T[["R", "FN_luat", "FP_luat", "FN_khop", "FP_khop", "FN_05"]] != o[["R", "FN_luat", "FP_luat", "FN_khop", "FP_khop", "FN_05"]])
    print(f"so sanh voi af_external.csv ({nm}): so o lech = {int(dd.to_numpy().sum())} tren {dd.size}")
dif = (T1.FN_khop - T2.FN_khop)
print("\ncac o ma L1 va L2 khac nhau khi khop ngan sach (FN_khop L1 tru L2):")
print(pd.concat([T1.FN_khop, T2.FN_khop, dif, T1.FN_min, T1.FN_max, T2.FN_min, T2.FN_max, T1.hoa_o_bien, T2.hoa_o_bien],
                axis=1, keys=["L1", "L2", "hieu", "L1_min", "L1_max", "L2_min", "L2_max", "L1_hoa", "L2_hoa"])[dif != 0].to_string())
print(f"tong hieu = {int(dif.sum())} | o L1 te hon {int((dif > 0).sum())}, tot hon {int((dif < 0).sum())}, bang {int((dif == 0).sum())} "
      f"| bo o AMP/Infantis: hieu = {int(dif.drop(('AMP', 'Infantis')).sum())}")
nz = dif[dif != 0]
print(f"kiem dau tren cac o khac nhau: p hai phia = {stats.binomtest(int((nz > 0).sum()), len(nz), 0.5).pvalue:.3f} "
      f"| Wilcoxon tren 41 o: p = {stats.wilcoxon(dif.to_numpy(), zero_method='wilcox').pvalue:.3f}")
print(f"do pha hoa o bien top-k: L1 tong FN trong [{int(T1.FN_min.sum())}; {int(T1.FN_max.sum())}], "
      f"L2 trong [{int(T2.FN_min.sum())}; {int(T2.FN_max.sum())}] -> hieu L1 tru L2 trong "
      f"[{int(T1.FN_min.sum() - T2.FN_max.sum())}; {int(T1.FN_max.sum() - T2.FN_min.sum())}], ky vong "
      f"{T1.FN_kyvong.sum() - T2.FN_kyvong.sum():+.1f}")
print(f"o nguong 0,5: L1 bo sot {int(T1.FN_05.sum())} bao nham {int(T1.FP_05.sum())} | "
      f"L2 bo sot {int(T2.FN_05.sum())} bao nham {int(T2.FP_05.sum())} -> o nguong 0,5 L1 bo sot IT hon L2 "
      f"{int(T2.FN_05.sum() - T1.FN_05.sum())} o")

print("\n--- mo o AMP / Infantis")
v1, v2 = E1[("AMP", "Infantis")], E2[("AMP", "Infantis")]
te = v1["te"]; t = v1["t"]; r = v1["r"]
c1 = pd.Series(v1["mdl"].coef_[0], index=X.columns); c2 = pd.Series(v2["mdl"].coef_[0], index=X.columns)
amp_f = [f for f in CAT["AMP"] if f in X.columns]
print("he so cac ho bla cua AMP (giu lai Infantis):")
print(pd.DataFrame({"L1": c1[amp_f], "L2": c2[amp_f],
                    "n_huan_luyen": [int(X.loc[Yx['AMP'].dropna().index[(serovar.loc[Yx['AMP'].dropna().index] != 'Infantis').to_numpy()], f].sum()) for f in amp_f],
                    "n_Infantis_kiem": [int(X.loc[te, f].sum()) for f in amp_f],
                    "R_Infantis_kiem": [int((X.loc[te, f].to_numpy() > 0)[t].sum()) for f in amp_f]}).round(3).to_string())
print(f"so cot L1 dat ve 0: {int((c1 == 0).sum())}/30 | L2: {int((c2 == 0).sum())}/30")
prof = pd.DataFrame(dict(y=t.astype(int), luat=r.astype(int), pL1=np.round(v1["p"], 4), pL2=np.round(v2["p"], 4),
                         ho=[",".join(c for c in X.columns if X.at[k, c]) for k in te]), index=te)
gp = prof.groupby("ho").agg(n=("y", "size"), R=("y", "sum"), luat=("luat", "first"), pL1=("pL1", "first"),
                            pL2=("pL2", "first")).sort_values("pL1", ascending=False)
print("to hop ho gene trong o AMP/Infantis (xep theo diem L1):"); print(gp.head(25).to_string())
print(f"goi_luat k = {int(r.sum())} | R = {int(t.sum())}")
k = int(r.sum())
for nm, v in (("L1", v1), ("L2", v2)):
    p = v["p"]; vk = np.sort(p)[::-1][k - 1]
    print(f"  {nm}: diem thu k = {vk:.4f} | so bo gen diem > nguong {int((p > vk).sum())}, = nguong {int((p == vk).sum())} "
          f"| khang trong nhom tren nguong {int((t & (p > vk)).sum())}")
# cac o L1 bo sot them thuoc bao nhieu BioSample
st1 = A.topk_stable(v1["p"], k); st2 = A.topk_stable(v2["p"], k)
extra = te[t & ~st1 & st2]
print(f"o L1 bo sot ma L2 bat duoc: {len(extra)} dong = {bsm.loc[extra].nunique()} BioSample | "
      f"to hop ho: {prof.loc[extra, 'ho'].value_counts().to_dict()} | nam: {meta.loc[extra, 'year'].value_counts().to_dict()}")

print("\n--- SAU khu trung BioSample (giu mot dong moi BioSample, uu tien dong 590.* co nhan MIC)")
keep = []
for _, g in bsm.groupby(bsm, sort=False):
    ks = list(g.index)
    keep.append(sorted(ks, key=lambda q: (not q.startswith("590."), q))[0])
print(f"giu {len(keep)} tren {len(bsm)} dong")
D1 = ext_table(ext_cells("L1", keep=set(keep))); D2 = ext_table(ext_cells("L2", keep=set(keep)))
totd = pd.DataFrame({nm: T[["R", "FN_luat", "FP_luat", "FN_khop", "FP_khop", "FN_min", "FN_max", "FN_05", "FP_05"]].sum()
                     for nm, T in (("L1", D1), ("L2", D2))}).T
print(f"so o sau khu trung (loc 10/10): {len(D1)}"); print(totd.to_string())
dd = D1.FN_khop - D2.FN_khop
print("o khac nhau:", {f"{a}/{b}": int(x) for (a, b), x in dd[dd != 0].items()}, "| tong hieu", int(dd.sum()))

print("\n--- do nhay hat liblinear (L1, cohort ngoai): tong FN_khop")
print([(s, int(ext_table(ext_cells("L1", seed=s)).FN_khop.sum())) for s in range(5)])
print(f"\ntong thoi gian {time.time() - T0:.0f}s | canh bao hoi tu tong: {NCONV}")
B1.to_csv(A.OUT / "ae_af_2_af_internal_L1.csv", index=False)
pd.concat([T1, T2], keys=["L1", "L2"]).round(3).to_csv(A.OUT / "ae_af_2_af_external.csv")
