"""Cac muc hau nghiem A9..A14 cua ADDENDUM_A_posthoc.md.

  python code/gr1_residual/part_a_posthoc.py > results/gr1_residual_20261206/part_a_posthoc_console.txt
"""
import re
import numpy as np
import pandas as pd
from scipy.stats import binomtest, binom

import common as C

C.utf8()
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60); pd.set_option("display.max_colwidth", 80)
OUT = C.OUT
rng = np.random.default_rng(20261207)
s, X, genes = C.load()
t = C.genome_table(s)
khop = t.khop.values
k = s.k150.values
cols = C.band(X); Xb = X[:, cols].astype(np.int32)
Dm = Xb @ (1 - Xb).T + (1 - Xb) @ Xb.T

# ------------------------------------------------------------------ A9 so mau lien nhau
print("=" * 30, "A9 so mau lien nhau")
m = s["Specimen ID"].str.extract(r"^(\d{4}[A-Z]+)-(\d+)")
s["pre"] = m[0].values; s["num"] = m[1].astype(int).values
pre = s.pre.values; num = s.num.values


def stat(mask, window=2):
    idx = np.where(mask)[0]; n = 0
    for i in idx:
        same = idx[(pre[idx] == pre[i]) & (idx != i)]
        if len(same) and (np.abs(num[same] - num[i]) <= window).any():
            n += 1
    return n


def perm_test(mask, name, reps=20000):
    obs = stat(mask); groups = {p_: np.where(pre == p_)[0] for p_ in np.unique(pre)}
    cnt = {p_: int(mask[g].sum()) for p_, g in groups.items()}
    ge = 0; sims = []
    for _ in range(reps):
        mk = np.zeros(len(mask), bool)
        for p_, g in groups.items():
            if cnt[p_]:
                mk[rng.choice(g, cnt[p_], replace=False)] = True
        v = stat(mk); sims.append(v); ge += v >= obs
    pv = (ge + 1) / (reps + 1)
    print(f"{name}: n {int(mask.sum())} | T quan sat {obs} | ky vong duoi hoan vi {np.mean(sims):.3f} (p95 {np.percentile(sims, 95):.0f}) | p {pv:.3g}")
    return dict(tap=name, n=int(mask.sum()), T=obs, ky_vong=float(np.mean(sims)), p=pv)


fn6 = t.nFN.values >= 1
fnall = fn6 | t.STR_FN.values
fp6 = t.nFP.values >= 1
res = [perm_test(fn6, "(i) co o FN sau lop"), perm_test(fnall, "(ii) co o FN ke ca STR"),
       perm_test(fp6, "(doi chung) co o FP sau lop"),
       perm_test(t.STR_FN.values & ~fn6, "(mo ta) chi FN cua STR")]
pd.DataFrame(res).to_csv(OUT / "a9_adjacency.csv", index=False)
# mat do mau cua cohort quanh moi so mau (de biet "lien nhau" hiem den dau)
gap = []
for p_ in np.unique(pre):
    v = np.sort(num[pre == p_]); gap += list(np.diff(v))
gap = np.array(gap)
print(f"khoang cach so mau giua hai bo gen ke nhau cua cohort: trung vi {np.median(gap):.0f}, ti le <= 2: {(gap <= 2).mean():.3f}")
pairs = []
idx = np.where(fnall)[0]
for a_ in idx:
    for b_ in idx:
        if a_ < b_ and pre[a_] == pre[b_] and abs(num[a_] - num[b_]) <= 2:
            pairs.append(dict(a=s["Specimen ID"].iloc[a_], b=s["Specimen ID"].iloc[b_], kc=int(Dm[a_, b_]),
                              cung_cum=bool(k[a_] == k[b_]), cum_a=int(k[a_]), cum_b=int(k[b_]),
                              kieu_hinh_a=s["Resistance Pattern"].iloc[a_], kieu_hinh_b=s["Resistance Pattern"].iloc[b_],
                              gene_a=s["Resistance Determinants"].iloc[a_][:40], gene_b=s["Resistance Determinants"].iloc[b_][:40]))
pairs = pd.DataFrame(pairs); print(pairs.to_string(index=False)); pairs.to_csv(OUT / "a9_adjacent_pairs.csv", index=False)
print("so cap lien nhau:", len(pairs), "| cung mot chung (kc <= 10):", int((pairs.kc <= 10).sum()), "| cung cum:", int(pairs.cung_cum.sum()))
# cac bo gen cohort co so mau ke ben ca FN: co bao nhieu bo gen KHONG bat dong nam xen giua
for p_, lo_, hi_ in (("2015AM", 165, 175), ("2015AM", 357, 366), ("2016AM", 1387, 1397), ("2016AM", 2412, 2421)):
    w = s[(s.pre == p_) & (s.num >= lo_) & (s.num <= hi_)].sort_values("num")
    print(f"-- cohort trong khoang {p_}-{lo_}..{hi_}:")
    print(w[["Specimen ID", "Region Name", "k150", "lag", "Resistance Pattern", "Resistance Determinants"]].to_string(index=False))

# ------------------------------------------------------------------ A10 kieu hinh co ton tai khong
print("=" * 30, "A10 tap khang sau lop co o bo gen khop khong")
Rset = np.array(["".join(c + " " for c in C.CLASSES if t.at[i, f"{c}_R"]).strip() for i in t.index])
FN2 = np.where(t.nFN.values >= 2)[0]
Q = np.where(khop & (t.nR.values >= 2))[0]
rows = []
for i in FN2:
    rows.append(dict(mau=s["Specimen ID"].iloc[i], cum=int(k[i]), tap_khang=Rset[i],
                     khop_cung_tap_toan_cohort=int((khop & (Rset == Rset[i])).sum()),
                     khop_cung_tap_cung_cum=int((khop & (Rset == Rset[i]) & (k == k[i])).sum()),
                     cum_co_bo_gen_khop_khang=int((khop & (k == k[i]) & (t.nR.values >= 2)).sum())))
r10 = pd.DataFrame(rows); print(r10.to_string(index=False)); r10.to_csv(OUT / "a10_pattern_exists.csv", index=False)
base_same = np.mean([((khop & (Rset == Rset[i]) & (k == k[i])).sum() - 1) >= 1 for i in Q])
base_any = np.mean([((khop & (Rset == Rset[i])).sum() - 1) >= 1 for i in Q])
obs_same = int((r10.khop_cung_tap_cung_cum >= 1).sum()); obs_any = int((r10.khop_cung_tap_toan_cohort >= 1).sum())
print(f"ti le nen o Q (bo chinh no): co ban cung tap trong cung cum {base_same:.4f} | o bat ky dau {base_any:.4f}")
print(f"FN2+: co ban cung cum {obs_same}/{len(FN2)}, nhi thuc mot phia p = {binom.cdf(obs_same, len(FN2), base_same):.3g}"
      f" | co ban o bat ky dau {obs_any}/{len(FN2)}, p = {binom.cdf(obs_any, len(FN2), base_any):.3g}")
# kieu hinh cua FN2+ thuoc ve dong nao trong cac bo gen khop
for i in FN2:
    mm = khop & (Rset == Rset[i])
    if mm.sum():
        print(f"  {s['Specimen ID'].iloc[i]} ({Rset[i]}, cum {k[i]}): bo gen khop cung tap nam o cum {pd.Series(k[mm]).value_counts().head(4).to_dict()}")

# ------------------------------------------------------------------ A11 doi xung trong nhom hoi cuu
print("=" * 30, "A11 doi xung ben trong nhom hoi cuu")
retro = s.retro.values
for name, a_, b_ in (("co FN so voi co FP", int((fn6 & retro).sum()), int((fp6 & retro).sum())),
                     ("FN2+ so voi FP2+", int(((t.nFN.values >= 2) & retro).sum()), int(((t.nFP.values >= 2) & retro).sum())),
                     ("(nhom ngay) co FN so voi co FP", int((fn6 & ~retro).sum()), int((fp6 & ~retro).sum()))):
    print(f"{name}: {a_} so voi {b_} | nhi thuc hai phia p = {binomtest(a_, a_ + b_, 0.5).pvalue:.3g}")

# ------------------------------------------------------------------ A12 o FP la gi
print("=" * 30, "A12 o FP")
fp_rows = []
for c in C.CLASSES:
    pat_ = C.GENE["AMP"] if c == "BL" else C.GENE[c]
    for i in np.where(t[f"{c}_FP"].values)[0]:
        g = [x for x in s.det.iloc[i] if re.search(pat_, x)]
        fp_rows.append(dict(lop=c, mau=s["Specimen ID"].iloc[i], nam=int(s.year.iloc[i]), gene_cua_lop=" ".join(g),
                            kieu_hinh=s["Resistance Pattern"].iloc[i], tat_ca_gene=s["Resistance Determinants"].iloc[i]))
fp_rows = pd.DataFrame(fp_rows); print(fp_rows.to_string(index=False)); fp_rows.to_csv(OUT / "a12_fp_cells.csv", index=False)
print(fp_rows.gene_cua_lop.value_counts().to_dict())

# ------------------------------------------------------------------ A13 STR chi tren nam co do
print("=" * 30, "A13 STR, chi 2015 toi 2019")
tested = (s.year.values <= 2019)
R, G = t.STR_R.values, t.STR_G.values
for name, mk in (("ca 8 nam (nhu deck 53)", np.ones(len(s), bool)), ("2015 toi 2019", tested), ("2020 toi 2022", ~tested)):
    tp = int((R & G & mk).sum()); fn = int((R & ~G & mk).sum()); fp = int((~R & G & mk).sum()); tn = int((~R & ~G & mk).sum())
    print(f"{name}: n {int(mk.sum())} | bat dung {tp} | bo sot {fn} | bao nham {fp} | ti le bo sot {fn / max(tp + fn, 1):.4f} | ti le bao nham {fp / max(fp + tn, 1):.4f}")
prof = s.det.map(lambda d_: "+".join(sorted(x for x in d_ if re.search(C.GENE["STR"], x))) or "none")
tab = pd.DataFrame({"n_2015_2019": prof[tested].value_counts(), "khang_2015_2019": prof[tested & R].value_counts(),
                    "n_ca_8_nam": prof.value_counts(), "khang_ca_8_nam": prof[R].value_counts()}).fillna(0).astype(int)
tab["ti_le_2015_2019"] = (tab.khang_2015_2019 / tab.n_2015_2019.clip(lower=1)).round(3)
tab["ti_le_ca_8_nam"] = (tab.khang_ca_8_nam / tab.n_ca_8_nam.clip(lower=1)).round(3)
tab = tab.sort_values("n_ca_8_nam", ascending=False); print(tab.head(14).to_string()); tab.to_csv(OUT / "a13_str_by_profile.csv")
fpS = s[(~R & G & tested)]
print("7 o bao nham that su cua STR (2015 toi 2019):")
print(fpS[["Specimen ID", "year", "Resistance Pattern", "Resistance Determinants"]].to_string(index=False))

# ------------------------------------------------------------------ A14 luat theo thoi ky
print("=" * 30, "A14 luat tra gene theo thoi ky")
RULE7 = {"AMP": r"^bla", "AUG": r"^blaCMY|^blaCARB", "AXO": C.GENE["AXO"], "CHL": C.GENE["C"], "FOX": r"^blaCMY|^blaFOX",
         "TET": C.GENE["T"], "FIS": C.GENE["Su"]}
era = np.where(s.year.values <= 2016, "2015-2016", "2017-2022")
rows = []
for d_, pat_ in RULE7.items():
    g = s.det.map(lambda x_: C.has(x_, pat_)).values
    for defn, y in (("chi R", (s[f"{d_}_c"] == "R").values), ("gop I vao R", (s[f"{d_}_c"] != "S").values)):
        for e in ("2015-2016", "2017-2022"):
            mk = era == e
            fn = int((y & ~g & mk).sum()); pos = int((y & mk).sum()); fp = int((~y & g & mk).sum()); neg = int((~y & mk).sum())
            rows.append(dict(thuoc=d_, nhan=defn, thoi_ky=e, n=int(mk.sum()), ca_duong=pos, bo_sot=fn, bao_nham=fp,
                             ti_le_bo_sot=round(fn / max(pos, 1), 4), ti_le_bao_nham=round(fp / max(neg, 1), 4)))
r14 = pd.DataFrame(rows); r14.to_csv(OUT / "a14_rule_by_era.csv", index=False)
print(r14[r14.nhan == "chi R"].to_string(index=False))
print(r14[r14.nhan == "gop I vao R"].to_string(index=False))
agg = r14.groupby(["nhan", "thoi_ky"])[["ca_duong", "bo_sot", "bao_nham"]].sum()
agg["ti_le_bo_sot_gop"] = (agg.bo_sot / agg.ca_duong).round(4); print(agg.to_string())
# so bo gen (khong phai o) co it nhat mot o FN theo thoi ky, sau lop
print("bo gen co o FN sau lop:", {e: f"{int((fn6 & (era == e)).sum())}/{int((era == e).sum())}" for e in ("2015-2016", "2017-2022")})
