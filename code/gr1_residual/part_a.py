"""Phan A cua PREREGISTRATION.md: bo gen khang ma trong gene la gi.

  python code/gr1_residual/part_a.py > results/gr1_residual_20261206/part_a_console.txt

Khong sua nguong nao so voi tep chot truoc. Moi buoc in ra ten muc (A1..A8) de doi chieu.
"""
import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact, mannwhitneyu

import common as C

C.utf8()
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60); pd.set_option("display.max_colwidth", 70)
OUT = C.OUT
rng = np.random.default_rng(20261206)
s, X, genes = C.load()
t = C.genome_table(s)
N = len(s)

# ------------------------------------------------------------------ A1 kiem ke
print("=" * 30, "A1 kiem ke")
inv = pd.DataFrame([{**dict(lop=c), **{k: int(t[f"{c}_{k}"].sum()) for k in ("R", "G", "FN", "FP")}}
                    for c in C.CLASSES + ["STR"]])
print(inv.to_string(index=False)); inv.to_csv(OUT / "a1_inventory_by_class.csv", index=False)
FN2 = t.index[t.nFN >= 2]; FN1 = t.index[t.nFN == 1]
FP2 = t.index[t.nFP >= 2]; FP1 = t.index[t.nFP == 1]
print(f"bo gen: khop {int(t.khop.sum())} | FN1 {len(FN1)} | FN2+ {len(FN2)} | FP1 {len(FP1)} | FP2+ {len(FP2)}"
      f" | vua FN vua FP {int(((t.nFN > 0) & (t.nFP > 0)).sum())}")
show = s.loc[t.index[(t.nFN > 0) | (t.nFP > 0)], ["Specimen ID", "year", "lag", "k150", "Resistance Pattern", "Resistance Determinants"]].copy()
show["FN"] = t.FNset.reindex(show.index); show["FP"] = t.FPset.reindex(show.index)
show = show.sort_values(["FN", "FP", "year"])
show.to_csv(OUT / "a1_discordant_genomes.csv")
print(show.to_string())
print("STR rieng: FN", int(t.STR_FN.sum()), "FP", int(t.STR_FP.sum()),
      "| FN STR o bo gen khop sau lop:", int((t.STR_FN & t.khop).sum()),
      "| FN STR o bo gen FN2+:", int(t.STR_FN[FN2].sum()))

# ------------------------------------------------------------------ A2 doi xung
print("=" * 30, "A2 doi xung")
a, b = len(FN2), len(FP2)
p = binomtest(a, a + b, 0.5).pvalue if a + b else float("nan")
print(f"FN2+ {a} | FP2+ {b} | nhi thuc hai phia p = {p:.3g} | ti so >= 3: {a >= 3 * b} | bac trao doi xung: {(a >= 3 * b) and (p < 0.05)}")
a1, b1 = len(FN1), len(FP1)
print(f"(mo ta) FN1 {a1} | FP1 {b1} | p = {binomtest(a1, a1 + b1, 0.5).pvalue:.3g}")
print("(mo ta) FP theo lop:", {c: int(t[f'{c}_FP'].sum()) for c in C.CLASSES})
pd.DataFrame([dict(FN2=a, FP2=b, p=p, FN1=a1, FP1=b1)]).to_csv(OUT / "a2_symmetry.csv", index=False)

# ------------------------------------------------------------------ A3 dong
print("=" * 30, "A3 dong cua bo gen bat dong")
k = s.k150.values
clusters = np.unique(k)
p0 = pd.Series(k).value_counts(normalize=True).reindex(clusters).values
cidx = {c: i for i, c in enumerate(clusters)}
kk = np.array([cidx[c] for c in k])


def dist(mask):
    cnt = np.bincount(kk[mask], minlength=len(clusters)).astype(float)
    return (cnt + 1.0 * p0) / (cnt.sum() + 1.0)


GRID = np.linspace(0, 1, 101)


def pi_hat(target_idx, q, p):
    qq, pp = q[kk[target_idx]], p[kk[target_idx]]
    ll = np.array([np.log(g * qq + (1 - g) * pp).sum() for g in GRID])
    return GRID[int(np.argmax(ll))], ll


def run_mixture(name, target_mask, Qmask, Pmask, B=2000, reps=200):
    D = np.where(target_mask)[0]; Q = np.where(Qmask)[0]; P = np.where(Pmask)[0]
    if len(D) == 0:
        print(name, ": tap dich rong"); return None
    q, p = dist(Qmask), dist(Pmask)
    est, ll = pi_hat(D, q, p)
    boot = np.array([pi_hat(rng.choice(D, len(D), replace=True), q, p)[0] for _ in range(B)])
    lo, hi = np.percentile(boot, [2.5, 97.5])
    # doi chung: rut tu Q (bo khoi Q khi uoc luong) va rut tu P
    cq, cp = [], []
    n = min(len(D), max(len(Q) - 5, 1), max(len(P) - 5, 1))
    for _ in range(reps):
        h = rng.choice(Q, n, replace=False); m = Qmask.copy(); m[h] = False
        cq.append(pi_hat(h, dist(m), p)[0])
        h = rng.choice(P, n, replace=False); m = Pmask.copy(); m[h] = False
        cp.append(pi_hat(h, q, dist(m))[0])
    valid = (np.median(cq) >= 0.80) and (np.median(cp) <= 0.20)
    # log ti so hop le tung bo gen (duong = giong Q)
    llr = np.log(q[kk[D]] / p[kk[D]])
    row = dict(tap=name, n=len(D), nQ=len(Q), nP=len(P), pi=est, lo=lo, hi=hi,
               dc_Q_trungvi=float(np.median(cq)), dc_Q_p10=float(np.percentile(cq, 10)),
               dc_P_trungvi=float(np.median(cp)), dc_P_p90=float(np.percentile(cp, 90)),
               hieu_luc=bool(valid), so_giong_Q=int((llr > 0).sum()), so_giong_P=int((llr < 0).sum()))
    print({k_: (round(v, 3) if isinstance(v, float) else v) for k_, v in row.items()})
    return row, llr


khop = t.khop.values
Qm = khop & (t.nR.values >= 2)
Pm = khop & (t.nR.values == 0) & (t.nG.values == 0)
rows = []
r = run_mixture("FN2+", (t.nFN.values >= 2), Qm, Pm)
rows.append(r[0])
d2 = pd.DataFrame(index=FN2)
d2["k150"] = s.k150.reindex(FN2); d2["llr_Q_vs_P"] = np.round(r[1], 3)
# kiem cheo min hon: trong cung cum co bao nhieu bo gen khop mang dung kieu hinh do
patt = s["Resistance Pattern"]
d2["kieu_hinh"] = patt.reindex(FN2)
d2["cum_n"] = [int((k == c).sum()) for c in d2.k150]
d2["cum_khop_cung_kieu_hinh"] = [int(((k == c) & khop & (patt.values == ph)).sum()) for c, ph in zip(d2.k150, d2.kieu_hinh)]
d2["cum_ti_le_khop_co_khang"] = [round(float(((k == c) & khop & (t.nR.values > 0)).sum() / max(((k == c) & khop).sum(), 1)), 3) for c in d2.k150]
d2["toan_cohort_khop_cung_kieu_hinh"] = [int((khop & (patt.values == ph)).sum()) for ph in d2.kieu_hinh]
print(d2.to_string())
# FN1 theo lop, va STR
for c in C.CLASSES:
    m = (t.nFN.values == 1) & t[f"{c}_FN"].values
    if m.sum() >= 5:
        Qc = khop & t[f"{c}_R"].values
        Pc = khop & ~t[f"{c}_R"].values & ~t[f"{c}_G"].values
        r = run_mixture(f"FN1 lop {c}", m, Qc, Pc); rows.append(r[0])
    else:
        print(f"FN1 lop {c}: {int(m.sum())} bo gen, duoi 5, khong uoc luong")
strk = khop & ~t.STR_FP.values
m = t.STR_FN.values & khop
r = run_mixture("FN STR (bo gen khop sau lop)", m, strk & t.STR_R.values & t.STR_G.values,
                strk & ~t.STR_R.values & ~t.STR_G.values); rows.append(r[0])
pd.DataFrame(rows).to_csv(OUT / "a3_lineage_mixture.csv", index=False)
d2.to_csv(OUT / "a3_fn2_lineage_detail.csv")
# phan bo cum cua cac tap (mo ta)
big = [90, 98, 105, 75, 66, 84]
desc = pd.DataFrame({name: [float((k[mask] == c).mean()) for c in big] + [float((~np.isin(k[mask], big)).mean())]
                     for name, mask in (("Q", Qm), ("P", Pm), ("FN2+", t.nFN.values >= 2), ("FN1", t.nFN.values == 1),
                                        ("FN STR", t.STR_FN.values & khop))}, index=[str(c) for c in big] + ["cum khac"]).round(3)
print(desc.to_string()); desc.to_csv(OUT / "a3_cluster_shares.csv")

# ------------------------------------------------------------------ A4 hang xom gan nhat
print("=" * 30, "A4 hang xom gan nhat")
cols = C.band(X)
Xb = X[:, cols].astype(np.int32)
Dm = Xb @ (1 - Xb).T + (1 - Xb) @ Xb.T
np.fill_diagonal(Dm, 10 ** 9)
nn = Dm.argmin(axis=1); nd = Dm.min(axis=1)
old = pd.read_csv(C.LIN / "nearest_neighbour.csv").set_index("genome_id").nearest_distance.reindex(s.index).values
print(f"cot trong dai 1-99%: {len(cols)} | trung vi khoang cach {np.median(nd):.0f} | trung voi bang cu: {(nd == old).mean():.4f}"
      f" | ti le nen trong vong 10: {(nd <= 10).mean():.4f}")
ix = {g: i for i, g in enumerate(s.index)}
for name, idx in (("FN2+", FN2), ("FN1", FN1)):
    ii = [ix[g] for g in idx]
    within = int((nd[ii] <= 10).sum())
    u = mannwhitneyu(nd[ii], nd[khop], alternative="two-sided")
    print(f"{name}: n {len(ii)} | trong vong 10 gene: {within} ({within / max(len(ii), 1):.3f}) | trung vi {np.median(nd[ii]):.0f}"
          f" so voi khop {np.median(nd[khop]):.0f} | MWU p {u.pvalue:.3g}")
nb = pd.DataFrame(index=FN2)
nb["kc"] = [int(nd[ix[g]]) for g in FN2]
nb["hang_xom"] = [s["Specimen ID"].iloc[nn[ix[g]]] for g in FN2]
nb["hx_cung_cum"] = [bool(k[nn[ix[g]]] == k[ix[g]]) for g in FN2]
nb["hx_kieu_hinh"] = [patt.iloc[nn[ix[g]]] for g in FN2]
nb["hx_gene"] = [s["Resistance Determinants"].iloc[nn[ix[g]]] for g in FN2]
nb["kieu_hinh"] = patt.reindex(FN2)
# 10 hang xom gan nhat: bao nhieu la bo gen khop co khang
order = np.argsort(Dm, axis=1)[:, :10]
nb["hx10_khop_co_khang"] = [int((khop[order[ix[g]]] & (t.nR.values[order[ix[g]]] > 0)).sum()) for g in FN2]
nb["hx10_trong_gene_nhay"] = [int(Pm[order[ix[g]]].sum()) for g in FN2]
print(nb.to_string()); nb.to_csv(OUT / "a4_nearest_neighbour_fn2.csv")
ref = pd.DataFrame({"Q": [np.mean([(khop[order[i]] & (t.nR.values[order[i]] > 0)).sum() for i in np.where(Qm)[0]])],
                    "P": [np.mean([(khop[order[i]] & (t.nR.values[order[i]] > 0)).sum() for i in np.where(Pm)[0]])],
                    "FN2+": [nb.hx10_khop_co_khang.mean()]}).round(2)
print("trung binh so hang xom (trong 10) la bo gen khop co khang:", ref.to_dict("records")[0])

# ------------------------------------------------------------------ A5 backbone
print("=" * 30, "A5 backbone cua nguyen to")
ANCH = ["blaCMY-2", "blaCARB-2", "blaTEM-1B", "floR", "tet(A)", "tet(B)", "tet(G)", "sul1", "sul2", "aadA2", "aph(6)-Id"]
score = pd.DataFrame(index=s.index); info = []
for a_ in ANCH:
    car = s.det.map(lambda d_: a_ in d_).values
    c1, c0 = khop & car, khop & ~car
    f1, f0 = X[c1].mean(axis=0), X[c0].mean(axis=0)
    mk = np.where((f1 >= 0.70) & (f0 <= 0.02))[0]
    if len(mk) < 3:
        info.append(dict(moc=a_, n_mang=int(c1.sum()), so_cot=len(mk), dung=False)); continue
    sc = X[:, mk].mean(axis=1); score[a_] = sc
    info.append(dict(moc=a_, n_mang=int(c1.sum()), so_cot=len(mk), dung=True,
                     diem_mang_trungvi=round(float(np.median(sc[c1])), 3), diem_mang_p10=round(float(np.percentile(sc[c1], 10)), 3),
                     diem_P_trungvi=round(float(np.median(sc[Pm])), 3), diem_P_p99=round(float(np.percentile(sc[Pm], 99)), 3),
                     P_tu_050=int((sc[Pm] >= 0.5).sum())))
info = pd.DataFrame(info); print(info.to_string(index=False)); info.to_csv(OUT / "a5_backbone_markers.csv", index=False)
mx = score.max(axis=1); arg = score.idxmax(axis=1)
for name, idx in (("FN2+", FN2), ("FN1", FN1), ("P (doi chung)", s.index[Pm]), ("Q (doi chung)", s.index[Qm])):
    v = mx.reindex(idx)
    print(f"{name}: n {len(v)} | con backbone (diem lon nhat >= 0,50): {int((v >= 0.5).sum())} ({(v >= 0.5).mean():.3f}) | trung vi {v.median():.3f}")
bb = pd.DataFrame({"diem_lon_nhat": mx.reindex(FN2).round(3), "moc": arg.reindex(FN2), "kieu_hinh": patt.reindex(FN2), "k150": s.k150.reindex(FN2)})
bb = bb.join(score.reindex(FN2).round(2))
print(bb.to_string()); bb.to_csv(OUT / "a5_backbone_fn2.csv")
score.round(4).to_csv(OUT / "a5_backbone_scores_all.csv")

# ------------------------------------------------------------------ A6 thoi diem
print("=" * 30, "A6 thoi diem")


def two_by_two(y, g, label):
    a_ = int((y & g).sum()); b_ = int((~y & g).sum()); c_ = int((y & ~g).sum()); d_ = int((~y & ~g).sum())
    odds, pv = fisher_exact([[a_, b_], [c_, d_]])
    lo_ = np.exp(np.log(((a_ + .5) * (d_ + .5)) / ((b_ + .5) * (c_ + .5))) - 1.96 * np.sqrt(1 / (a_ + .5) + 1 / (b_ + .5) + 1 / (c_ + .5) + 1 / (d_ + .5)))
    hi_ = np.exp(np.log(((a_ + .5) * (d_ + .5)) / ((b_ + .5) * (c_ + .5))) + 1.96 * np.sqrt(1 / (a_ + .5) + 1 / (b_ + .5) + 1 / (c_ + .5) + 1 / (d_ + .5)))
    print(f"{label}: hoi cuu {a_}/{a_ + b_} = {a_ / max(a_ + b_, 1):.4f} | ngay {c_}/{c_ + d_} = {c_ / max(c_ + d_, 1):.4f}"
          f" | ti so chenh {odds:.2f} [{lo_:.2f}; {hi_:.2f}] | Fisher p {pv:.3g}")
    return dict(phep=label, hoi_cuu=f"{a_}/{a_ + b_}", ngay=f"{c_}/{c_ + d_}", OR=odds, lo=lo_, hi=hi_, p=pv)


yFN = (t.nFN.values >= 1); yFP = (t.nFP.values >= 1); retro = s.retro.values; yr = s.year.values
tm = [two_by_two(yFN, retro, "(a) co o FN, ca cohort"),
      two_by_two(yFN[yr == 2016], retro[yr == 2016], "(b) co o FN, chi nam 2016"),
      two_by_two(yFP, retro, "(c) co o FP, ca cohort"),
      two_by_two(t.nFN.values >= 2, retro, "(mo ta) FN2+, ca cohort"),
      two_by_two((t.STR_FN & t.khop).values, retro, "(mo ta) FN STR o bo gen khop, ca cohort"),
      two_by_two(t.STR_FP.values, retro, "(mo ta) FP STR, ca cohort")]
pd.DataFrame(tm).to_csv(OUT / "a6_timing.csv", index=False)
by = pd.DataFrame({"n": s.groupby("year").size(), "hoi_cuu": s.groupby("year").retro.sum(),
                   "co_FN": pd.Series(yFN, index=s.index).groupby(s.year).sum(),
                   "FN2+": pd.Series(t.nFN.values >= 2, index=s.index).groupby(s.year).sum(),
                   "co_FP": pd.Series(yFP, index=s.index).groupby(s.year).sum(),
                   "FN_STR": pd.Series(t.STR_FN.values, index=s.index).groupby(s.year).sum(),
                   "FP_STR": pd.Series(t.STR_FP.values, index=s.index).groupby(s.year).sum()})
by["ti_le_FN"] = (by.co_FN / by.n).round(4)
print(by.to_string()); by.to_csv(OUT / "a6_by_year.csv")
print("nam 2016 theo do tre:"); print(pd.crosstab(s.lag[s.year == 2016], pd.Series(yFN, index=s.index)[s.year == 2016]).to_string())

# ------------------------------------------------------------------ A7 muc MIC
print("=" * 30, "A7 muc MIC cua o FN")
gAXO = s.det.map(lambda d_: C.has(d_, C.GENE["AXO"])).values; gT = t.T_G.values
for drug, g, low in (("AXO", gAXO, [4, 8]), ("TET", gT, [16])):
    R = (s[f"{drug}_c"] == "R").values; mic = s[f"{drug}_mic"].values
    fn = R & ~g; tp = R & g
    print(f"{drug}: o FN {int(fn.sum())}, o bac khang thap nhat {int(np.isin(mic[fn], low).sum())} | "
          f"mang gene va khang {int(tp.sum())}, o bac thap nhat {int(np.isin(mic[tp], low).sum())} "
          f"| MIC cua FN: {pd.Series(mic[fn]).value_counts().sort_index().to_dict()}")

# ------------------------------------------------------------------ A8 luat so voi panel co hoc
print("=" * 30, "A8 luat khong hoc so voi panel 71 allele co hoc (L150v)")
RULE5 = {"AMP": r"^bla", "AUG": r"^blaCMY|^blaCARB", "AXO": r"^blaCMY|^blaCTX|^blaSHV", "CHL": r"^floR|^cmlA|^catA", "FOX": r"^blaCMY"}
pe = pd.read_csv(C.LIN / "panel_error_cases.csv")
print("panel:", pe.groupby(["drug", "kind"]).size().unstack(fill_value=0).to_dict())
tot = []
for d_, pat_ in RULE5.items():
    y = (s[f"{d_}_c"] != "S").values
    g = s.det.map(lambda x_: C.has(x_, pat_)).values
    rule_err = pd.Series((y != g), index=s.index)
    pan = pe[pe.drug == d_]
    pan_err = pd.Series(False, index=s.index); pan_err[pan.genome_id.values] = True
    tot.append(dict(thuoc=d_, luat_sai=int(rule_err.sum()), luat_FN=int((y & ~g).sum()), luat_FP=int((~y & g).sum()),
                    panel_sai=int(pan_err.sum()), luat_dung_panel_sai=int((~rule_err & pan_err).sum()),
                    panel_dung_luat_sai=int((rule_err & ~pan_err).sum()), ca_hai_sai=int((rule_err & pan_err).sum())))
tot = pd.DataFrame(tot); tot.loc[len(tot)] = ["tong"] + tot.drop(columns="thuoc").sum().tolist()
print(tot.to_string(index=False)); tot.to_csv(OUT / "a8_rule_vs_trained_panel.csv", index=False)
b_, c_ = int(tot.iloc[-1].luat_dung_panel_sai), int(tot.iloc[-1].panel_dung_luat_sai)
print(f"McNemar chinh xac tren o bat dong: {b_} so voi {c_}, p = {binomtest(b_, b_ + c_, 0.5).pvalue:.3g}")
