"""A15, A16 va A14 sua dinh nghia (ADDENDUM_A_posthoc.md, bo sung lan hai).

  python code/gr1_residual/part_a_posthoc2.py > results/gr1_residual_20261206/part_a_posthoc2_console.txt
"""
import numpy as np
import pandas as pd
import common as C

C.utf8()
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60)
OUT = C.OUT
rng = np.random.default_rng(20261208)
s, X, genes = C.load(); t = C.genome_table(s)
khop = t.khop.values; k = s.k150.values
clusters = np.unique(k); p0 = pd.Series(k).value_counts(normalize=True).reindex(clusters).values
cidx = {c: i for i, c in enumerate(clusters)}; kk = np.array([cidx[c] for c in k])
GRID = np.linspace(0, 1, 101)


def dist(mask):
    cnt = np.bincount(kk[mask], minlength=len(clusters)).astype(float)
    return (cnt + p0) / (cnt.sum() + 1.0)


def pi_hat(idx, q, p):
    qq, pp = q[kk[idx]], p[kk[idx]]
    return GRID[int(np.argmax([np.log(g * qq + (1 - g) * pp).sum() for g in GRID]))]


def mixture(name, target, Qm, Pm):
    D = np.where(target)[0]; Q = np.where(Qm)[0]; P = np.where(Pm)[0]
    q, p = dist(Qm), dist(Pm); est = pi_hat(D, q, p)
    boot = [pi_hat(rng.choice(D, len(D)), q, p) for _ in range(2000)]
    cq, cp = [], []
    for _ in range(200):
        h = rng.choice(Q, len(D), replace=False); m = Qm.copy(); m[h] = False; cq.append(pi_hat(h, dist(m), p))
        h = rng.choice(P, len(D), replace=False); m = Pm.copy(); m[h] = False; cp.append(pi_hat(h, q, dist(m)))
    row = dict(tap=name, n=len(D), nQ=len(Q), nP=len(P), pi=est, lo=float(np.percentile(boot, 2.5)), hi=float(np.percentile(boot, 97.5)),
               dc_Q=float(np.median(cq)), dc_P=float(np.median(cp)), hieu_luc=bool(np.median(cq) >= 0.8 and np.median(cp) <= 0.2))
    print({a: (round(b, 3) if isinstance(b, float) else b) for a, b in row.items()})
    return row


print("=" * 30, "A15 do nhay cua A3 voi tap tham chieu")
Pm = khop & (t.nR.values == 0) & (t.nG.values == 0)
cmy = s.det.map(lambda d: "blaCMY-2" in d).values; carb = s.det.map(lambda d: "blaCARB-2" in d).values
Q1 = khop & (t.nR.values >= 2)
Q2 = khop & (t.nR.values >= 1) & ~cmy & ~carb
empty_fn = (t.nFN.values >= 1) & s.nodet.values
rows = [mixture("FN2+ voi Q goc", t.nFN.values >= 2, Q1, Pm),
        mixture("17 bo gen FN trong, Q goc", empty_fn, Q1, Pm),
        mixture("17 bo gen FN trong, Q2 (khong CMY, khong CARB)", empty_fn, Q2, Pm),
        mixture("FN2+ voi Q2", t.nFN.values >= 2, Q2, Pm)]
pd.DataFrame(rows).to_csv(OUT / "a15_lineage_sensitivity.csv", index=False)
big = [90, 98, 105, 75, 66, 84]
desc = pd.DataFrame({n_: [float((k[m_] == c).mean()) for c in big] + [float((~np.isin(k[m_], big)).mean())]
                     for n_, m_ in (("Q goc", Q1), ("Q2", Q2), ("P", Pm), ("FN trong (17)", empty_fn))},
                    index=[str(c) for c in big] + ["cum khac"]).round(3)
print(desc.to_string()); desc.to_csv(OUT / "a15_cluster_shares.csv")
print("so bo gen: Q2", int(Q2.sum()), "| FN trong", int(empty_fn.sum()))

print("=" * 30, "A16 ti le trong trong so khang, theo thoi ky va nhom cum")
era = np.where(s.year.values <= 2016, "2015-2016", "2017-2022")
grp = np.where(np.isin(k, [90, 98]), "cum 90, 98", np.where(np.isin(k, [75, 105]), "cum 75, 105", "cum khac"))
resist_gene = khop & (t.nR.values >= 1)          # khang va co gene (khop)
resist_empty = (t.nFN.values >= 1) & s.nodet.values  # khang ma bo gen trong
rows = []
for e in ("2015-2016", "2017-2022"):
    for g in ("cum 90, 98", "cum 75, 105", "cum khac"):
        m = (era == e) & (grp == g)
        a, b = int((resist_gene & m).sum()), int((resist_empty & m).sum())
        rows.append(dict(thoi_ky=e, nhom=g, n=int(m.sum()), khang_co_gene=a, khang_ma_trong=b, ti_le_trong=round(b / max(a + b, 1), 4)))
r = pd.DataFrame(rows); print(r.to_string(index=False)); r.to_csv(OUT / "a16_loss_rate_implied.csv", index=False)
# gene cua cac bo gen khang co gene trong cum 90, 98 (plasmid nho hay nguyen to lon)
m = resist_gene & np.isin(k, [90, 98])
print("bo gen khop co khang trong cum 90, 98:", int(m.sum()))
print(s.loc[m, ["year", "Resistance Pattern", "Resistance Determinants"]].assign(k150=k[m]).sort_values("year").to_string())

print("=" * 30, "A14 sua: chi cot bo sot, AUG chi R dung blaCMY")
RULE = {"AMP": (r"^bla", r"^bla"), "AUG": (r"^blaCMY", r"^blaCMY|^blaCARB"), "AXO": (C.GENE["AXO"], C.GENE["AXO"]),
        "CHL": (C.GENE["C"], C.GENE["C"]), "FOX": (r"^blaCMY|^blaFOX", r"^blaCMY|^blaFOX"), "TET": (C.GENE["T"], C.GENE["T"]),
        "FIS": (C.GENE["Su"], C.GENE["Su"])}
rows = []
for d, (pR, pIR) in RULE.items():
    for defn, y, pat in (("chi R", (s[f"{d}_c"] == "R").values, pR), ("gop I vao R", (s[f"{d}_c"] != "S").values, pIR)):
        g = s.det.map(lambda x: C.has(x, pat)).values
        for e in ("2015-2016", "2017-2022"):
            m = era == e
            rows.append(dict(thuoc=d, nhan=defn, thoi_ky=e, ca_duong=int((y & m).sum()), bo_sot=int((y & ~g & m).sum()),
                             bo_sot_la_I=int((y & ~g & m & (s[f"{d}_c"] == "I").values).sum()),
                             bao_nham=int((~y & g & m).sum()), ca_am=int((~y & m).sum())))
r = pd.DataFrame(rows); r["ti_le_bo_sot"] = (r.bo_sot / r.ca_duong.clip(lower=1)).round(4); r["ti_le_bao_nham"] = (r.bao_nham / r.ca_am).round(4)
r.to_csv(OUT / "a14_rule_by_era_fixed.csv", index=False)
print(r.to_string(index=False))
a = r.groupby(["nhan", "thoi_ky"])[["ca_duong", "bo_sot", "bo_sot_la_I", "bao_nham", "ca_am"]].sum()
a["ti_le_bo_sot"] = (a.bo_sot / a.ca_duong).round(4); a["ti_le_bao_nham"] = (a.bao_nham / a.ca_am).round(5); print(a.to_string())
