"""Kiem toan dot AH, phan 2: dong (C4, du doan AH9).

  /c/Python313/python.exe code/gr1_audit/audit_ah_2_lineage.py > results/gr1_audit_20261208/ah_2_lineage_console.txt

Cau hoi: 'o khong gene nam trong dong co ti le khang trung vi 2,6%, o co gene 81,8%, Mann Whitney p = 7,58e-16'.
Tinh lai bang vong lap tu viet tren tep tho, roi kiem gia dinh doc lap cua phep Mann Whitney.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_ah_load as L  # noqa: E402

L.utf8()
g = L.nap_noi_bo()
X = L.nap_ho(g)
T = L.sau_lop(g)
CAT1 = L.danh_muc_sua()
kt = set(T.index[T.nFN > 0])
la20 = np.array([k in kt for k in g.index])

# cum K300: doc tu lineage_clusters.csv (nguon), so voi folds.csv (tep ban goc dung)
cl = L.nap_cum(g, "cluster_K300")
fo = pd.read_csv(L.ROOT / "results/gr1_gcn/lineage_20261116/folds.csv", dtype=str).set_index("genome_id")
print("cluster_K300 (lineage_clusters.csv) == cluster_L300 (folds.csv):",
      bool((fo.cluster_L300.astype(int).loc[g.index].values == cl.values).all()))
sz = cl.value_counts()
print(f"so cum K300: {cl.nunique()}; 5 cum lon nhat: {sz.head(5).to_dict()}; so cum tu 6 bo gen tro len: {int((sz >= 6).sum())}; "
      f"so bo gen nam trong hai cum lon nhat: {int(sz.iloc[:2].sum())} ({sz.iloc[:2].sum() / len(g):.1%})")


def bang_o(cum, toi_thieu=5):
    """Moi o khang (R): ti le khang cua cac bo gen CUNG cum, bo chinh no, chi tinh bo gen co nhan S hoac R."""
    rows = []
    cv = cum.values
    for d in L.PRIMARY:
        c = g[f"{d}_c"].values
        co_nhan = (c == "S") | (c == "R")
        R = c == "R"
        r = L.luat(X, CAT1, d)
        for i in np.where(R)[0]:
            anh = (cv == cv[i]) & co_nhan
            anh[i] = False
            n = int(anh.sum())
            loai = "khong_gene" if (la20[i] and not r[i]) else ("co_gene" if r[i] else "khac")
            rows.append(dict(thuoc=d, genome=g.index[i], cum=int(cv[i]), loai=loai, n_anh=n,
                             ti_le=float(R[anh].mean()) if n else np.nan))
    D = pd.DataFrame(rows)
    return D, D[D.n_anh >= toi_thieu].copy()


Dall, D = bang_o(cl)
print("\n" + "=" * 100)
print("C4. TINH LAI THEO DUNG GIAO THUC (cum K300, tu 5 bo gen cung cum co nhan, bo chinh no)")
s_ = D.groupby("loai").ti_le.agg(n="size", trung_vi="median", q25=lambda v: v.quantile(.25), q75=lambda v: v.quantile(.75))
print(s_.round(4).to_string())
kg = D[D.loai == "khong_gene"].ti_le.values; cg = D[D.loai == "co_gene"].ti_le.values
p1 = mannwhitneyu(kg, cg, alternative="less").pvalue
p2 = mannwhitneyu(kg, cg, alternative="two-sided").pvalue
print(f"Mann Whitney mot phia p = {p1:.3g}; hai phia p = {p2:.3g}   (ban goc: n 29 va 491, trung vi 0,0262 va 0,8182, p 7,58e-16)")
print(f"so o bi loai vi cum duoi 5 bo gen co nhan: khong gene {int(((Dall.loai == 'khong_gene') & (Dall.n_anh < 5)).sum())} tren "
      f"{int((Dall.loai == 'khong_gene').sum())}; co gene {int(((Dall.loai == 'co_gene') & (Dall.n_anh < 5)).sum())} tren "
      f"{int((Dall.loai == 'co_gene').sum())} ({((Dall.loai == 'co_gene') & (Dall.n_anh < 5)).sum() / (Dall.loai == 'co_gene').sum():.1%})")
print("theo thuoc (trung vi):")
print(D.pivot_table(index="thuoc", columns="loai", values="ti_le", aggfunc="median").round(4).to_string())
try:
    og = pd.read_csv(L.CATDIR / "ah_cum_khang.csv")
    print(f"so voi ah_cum_khang.csv: so dong {len(og)} vs {len(D)}; trung vi theo loai cua ban goc "
          f"{og.groupby('loai').ti_le.median().round(4).to_dict()}")
except Exception as e:  # noqa: BLE001
    print("khong doc duoc ah_cum_khang.csv:", e)

# ------------------------------------------------------------------ gia dinh doc lap
print("\n" + "=" * 100)
print("C4b. PHEP MANN WHITNEY COI 29 + 491 O LA DOC LAP. CO DUNG KHONG?")
for loai in ("khong_gene", "co_gene"):
    sub = D[D.loai == loai]
    print(f"  {loai}: {len(sub)} o | {sub.genome.nunique()} bo gen | {sub.cum.nunique()} cum | "
          f"{sub.groupby(['cum', 'thuoc']).ngroups} cap (cum, thuoc) | {sub.ti_le.round(6).nunique()} gia tri ti le khac nhau")
print("  o khong gene theo cum:", D[D.loai == "khong_gene"].cum.value_counts().to_dict())
top = D[D.loai == "co_gene"].cum.value_counts()
print(f"  o co gene theo cum (10 cum nhieu nhat): {top.head(10).to_dict()}; ba cum nhieu nhat chiem {top.head(3).sum() / top.sum():.1%}")
print("  kich thuoc cac cum ay:", {int(c): int(sz[c]) for c in list(top.head(10).index)})
# cac o co gene nam trong CHINH cac cum cua o khong gene
ckg = set(D[D.loai == "khong_gene"].cum)
same = D[(D.loai == "co_gene") & D.cum.isin(ckg)]
print(f"  o co gene nam trong chinh cac cum chua o khong gene: {len(same)} o, trung vi ti le {same.ti_le.median():.4f} "
      f"(tuc trong cung cum thi hai loai o co cung ti le, khac biet hoan toan la GIUA cac cum)")

# (i) gop ve bo gen: mot gia tri moi bo gen (trung binh cac o cua no)
def gop(Dx, cap):
    a = Dx[Dx.loai == "khong_gene"].groupby(cap).ti_le.mean().values
    b = Dx[Dx.loai == "co_gene"].groupby(cap).ti_le.mean().values
    return a, b, mannwhitneyu(a, b, alternative="less").pvalue


a, b, p = gop(D, "genome")
print(f"\n  (i) gop ve BO GEN: {len(a)} so voi {len(b)} bo gen; trung vi {np.median(a):.4f} so voi {np.median(b):.4f}; Mann Whitney mot phia p = {p:.3g}")
# (ii) gop ve cum: moi cum mot gia tri cho moi loai
a, b, p = gop(D, "cum")
print(f"  (ii) gop ve CUM: {len(a)} so voi {len(b)} cum; trung vi {np.median(a):.4f} so voi {np.median(b):.4f}; Mann Whitney mot phia p = {p:.3g}")
# so p nho nhat co the dat voi so cum nay
from math import comb
print(f"       san p cua Mann Whitney chinh xac voi {len(a)} va {len(b)} don vi: {1 / comb(len(a) + len(b), len(a)):.3g}")
# (iii) hoan vi nhan 'khong gene' giua cac BO GEN co o khang (giu cau truc o trong bo gen)
rng = np.random.default_rng(20261208)
gen_kg = sorted(set(D[D.loai == "khong_gene"].genome))
gen_all = sorted(set(D[D.loai.isin(["khong_gene", "co_gene"])].genome))
Dp = D[D.loai.isin(["khong_gene", "co_gene"])]
per_g = {k: v.ti_le.values for k, v in Dp.groupby("genome")}
obs = np.median(np.concatenate([per_g[k] for k in gen_kg]))
cnt, B_ = 0, 20000
for _ in range(B_):
    pick = rng.choice(len(gen_all), size=len(gen_kg), replace=False)
    v = np.concatenate([per_g[gen_all[j]] for j in pick])
    cnt += np.median(v) <= obs
print(f"  (iii) hoan vi nhan giua {len(gen_all)} bo gen khang ({len(gen_kg)} bo gen khong gene), thong ke = trung vi ti le cua nhom: "
      f"quan sat {obs:.4f}; p = {(cnt + 1) / (B_ + 1):.3g} (san {1 / (B_ + 1):.3g}, {B_} lan)")
# (iv) hoan vi nhan giua cac CUM: chon ngau nhien cum (co trong so theo so bo gen khang) kho dinh nghia; thay bang
#      phep dem: bao nhieu bo gen khang nam trong 2 cum lon nhat, khong gene so voi co gene
big = set(sz.index[:2])
khang_g = set(Dall.genome)
tab = pd.crosstab(pd.Series([k in set(Dall[Dall.loai == 'khong_gene'].genome) for k in sorted(khang_g)], name="bo_gen_khong_gene"),
                  pd.Series([int(cl[k]) in big for k in sorted(khang_g)], name="trong_2_cum_lon"))
print("  (iv) bo gen co o khang (7 thuoc), khong gene hay khong x nam trong hai cum lon nhat (174 va 219):")
print(tab.to_string())

# ------------------------------------------------------------------ so voi o NHAY
print("\n" + "=" * 100)
print("C4c. DONG CUA O KHONG GENE GIONG DONG CUA AI? (them nhom doi chieu: o NHAY)")
rows = []
cv = cl.values
for d in L.PRIMARY:
    c = g[f"{d}_c"].values
    co_nhan = (c == "S") | (c == "R"); R = c == "R"
    cnt_all = pd.Series(cv[co_nhan]).value_counts(); cnt_R = pd.Series(cv[co_nhan & R]).value_counts()
    for i in np.where(c == "S")[0]:
        n = cnt_all.get(cv[i], 0) - 1
        if n >= 5:
            rows.append(dict(thuoc=d, ti_le=cnt_R.get(cv[i], 0) / n))
S_ = pd.DataFrame(rows)
print(f"  o NHAY (tu 5 bo gen cung cum): n {len(S_)}, trung vi ti le khang cua dong {S_.ti_le.median():.4f}, "
      f"q25 {S_.ti_le.quantile(.25):.4f}, q75 {S_.ti_le.quantile(.75):.4f}")
print(f"  o khong gene: trung vi {np.median(kg):.4f}; o co gene: {np.median(cg):.4f}")
pks = mannwhitneyu(kg, S_.ti_le.values, alternative="two-sided").pvalue
print(f"  o khong gene so voi o nhay: Mann Whitney hai phia p = {pks:.3g} (cung bi nhan ban gia nhu tren, chi de mo ta)")

# ------------------------------------------------------------------ do nhay voi nguong 5 va voi muc cat cum
print("\n" + "=" * 100)
print("C4d. DO NHAY VOI SO BO GEN TOI THIEU VA VOI MUC CAT CUM")
out = []
for K in ("cluster_K50", "cluster_K100", "cluster_K150", "cluster_K200", "cluster_K300"):
    ck = L.nap_cum(g, K)
    for mn in (1, 5, 10):
        _, Dk = bang_o(ck, mn)
        a_ = Dk[Dk.loai == "khong_gene"].ti_le.values; b_ = Dk[Dk.loai == "co_gene"].ti_le.values
        ag, bg, pg_ = gop(Dk, "genome")
        ac, bc, pc_ = gop(Dk, "cum")
        out.append(dict(muc_cat=K, toi_thieu=mn, n_kg=len(a_), n_cg=len(b_), tv_kg=round(float(np.median(a_)), 4),
                        tv_cg=round(float(np.median(b_)), 4), p_o=mannwhitneyu(a_, b_, alternative="less").pvalue,
                        n_bg_kg=len(ag), n_bg_cg=len(bg), p_bo_gen=pg_, n_cum_kg=len(ac), n_cum_cg=len(bc), p_cum=pc_))
SEN = pd.DataFrame(out)
print(SEN.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
SEN.to_csv(L.OUT / "ah_lineage_sensitivity.csv", index=False)
D.to_csv(L.OUT / "ah_lineage_cells.csv", index=False)
