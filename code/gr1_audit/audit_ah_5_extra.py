"""Kiem toan dot AH, phan 5: cac phep kiem bo sung cho C2, C4, C5, C9 va phan AH6 (so cot accessory).

  /c/Python313/python.exe code/gr1_audit/audit_ah_5_extra.py > results/gr1_audit_20261208/ah_5_extra_console.txt
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_ah_load as L  # noqa: E402

L.utf8()
g = L.nap_noi_bo()
X = L.nap_ho(g)
T = L.sau_lop(g)
CAT1 = L.danh_muc_sua()
Xacc, genes, _ = L.nap_accessory(g)
kt = set(T.index[T.nFN > 0])
la20 = np.array([k in kt for k in g.index])
nfam = X.sum(axis=1).values
khang = (T.nR > 0).values
cl = L.nap_cum(g, "cluster_K300").values

# o khang va 17 bo gen mang 34 o
mis = np.zeros(len(g), int); nRc = np.zeros(len(g), int)
for d in L.PRIMARY:
    R = (g[f"{d}_c"] == "R").values
    r = L.luat(X, CAT1, d)
    mis += (R & ~r); nRc += R
la17 = la20 & (mis > 0)
print(f"bo gen co o khang (7 thuoc): {int((nRc > 0).sum())}; bo gen co o luat bo sot: {int((mis > 0).sum())}; trong 20 bo gen: {int(la17.sum())}")

# ------------------------------------------------------------------ C2: o ngoai duong cheo
print("\n" + "=" * 100)
print("C2 (bo sung). Cac bo gen ma hai nguon chu giai lech nhau (cot determinant NARMS so voi ma tran ho NCBI)")
a = g.nodet.values & (nfam > 0)
b = (~g.nodet.values) & (nfam == 0)
for i in np.where(a | b)[0]:
    k = g.index[i]
    print(f"  {k} {g.specimen.iloc[i]} nam {g.year.iloc[i]} kieu hinh [{g.pattern.iloc[i]}] NARMS [{g.determ.iloc[i].strip()}] "
          f"ho NCBI [{' '.join(X.columns[X.iloc[i] > 0])}] trong_20={bool(la20[i])} khang_6lop={bool(khang[i])}")
print("  => trong 248 bo gen khang: so bo gen ma NARMS trong nhung NCBI co ho gene:",
      int((a & khang).sum()), "| NARMS co nhung NCBI 0 ho:", int((b & khang).sum()))
print("  cau mo ta dung: trong 17 bo gen khang ma cot determinant NARMS trong, ma tran NCBI cung bang 0 o "
      f"{int((g.nodet.values & khang & la20 & (nfam == 0)).sum())} bo gen")

# ------------------------------------------------------------------ C4: muc bo gen
print("\n" + "=" * 100)
print("C4 (bo sung). Bo gen khong gene nam o dau: hai cum lon nhat (174: 346 bo gen, 219: 220 bo gen)")
co_R = nRc > 0
big = np.isin(cl, [174, 219])
t = [[int((la17 & big).sum()), int((la17 & ~big).sum())],
     [int((co_R & ~la17 & big).sum()), int((co_R & ~la17 & ~big).sum())]]
print(f"  17 bo gen mang 34 o: {t[0][0]} trong hai cum lon, {t[0][1]} ngoai; {t[1][0] + t[1][1]} bo gen co o khang khac: {t[1][0]} trong, {t[1][1]} ngoai")
print(f"  Fisher hai phia p = {fisher_exact(t)[1]:.3g}; mot phia p = {fisher_exact(t, alternative='greater')[1]:.3g}")
print(f"  bo gen NHAY ca 7 thuoc (khong o khang nao): {int((~co_R & big).sum())} tren {int((~co_R).sum())} "
      f"= {(~co_R & big).sum() / (~co_R).sum():.1%} nam trong hai cum lon; 17 bo gen: {t[0][0] / 17:.1%}")
ts = [[t[0][0], t[0][1]], [int((~co_R & big).sum()), int((~co_R & ~big).sum())]]
print(f"  17 bo gen so voi bo gen nhay: Fisher hai phia p = {fisher_exact(ts)[1]:.3g}  (khong khac bo gen nhay)")

# hoan vi nhan o muc bo gen, 200.000 lan
Dl = pd.read_csv(L.OUT / "ah_lineage_cells.csv")
Dp = Dl[Dl.loai.isin(["khong_gene", "co_gene"])]
per = {k: v.ti_le.values for k, v in Dp.groupby("genome")}
gk = sorted(set(Dp[Dp.loai == "khong_gene"].genome)); ga = sorted(per)
obs = np.median(np.concatenate([per[k] for k in gk]))
rng = np.random.default_rng(1)
B_, cnt = 200000, 0
arr = [per[k] for k in ga]
for _ in range(B_):
    pick = rng.choice(len(ga), size=len(gk), replace=False)
    cnt += np.median(np.concatenate([arr[j] for j in pick])) <= obs
print(f"  hoan vi nhan 'khong gene' giua {len(ga)} bo gen khang, {B_} lan: p = {(cnt + 1) / (B_ + 1):.3g}")

# ------------------------------------------------------------------ C5
print("\n" + "=" * 100)
print("C5 (bo sung). 18 tren 20 so voi cac bo gen khang con lai")
o = g.old.values
t5 = [[int((la20 & o).sum()), int((la20 & ~o).sum())], [int((khang & ~la20 & o).sum()), int((khang & ~la20 & ~o).sum())]]
print(f"  20 bo gen: {t5[0]}; 228 bo gen khang con lai: {t5[1]} ({t5[1][0] / sum(t5[1]):.1%} thuoc 2015-2016)")
print(f"  Fisher mot phia p = {fisher_exact(t5, alternative='greater')[1]:.3g}; hai phia p = {fisher_exact(t5)[1]:.3g}")
t5b = [[int((la20 & o).sum()), int((la20 & ~o).sum())], [int((~la20 & o).sum()), int((~la20 & ~o).sum())]]
print(f"  so voi 1.147 bo gen con lai cua cohort {t5b[1]}: Fisher mot phia p = {fisher_exact(t5b, alternative='greater')[1]:.3g}; "
      f"hai phia p = {fisher_exact(t5b)[1]:.3g}")

# ------------------------------------------------------------------ C9
print("\n" + "=" * 100)
print("C9 (bo sung). Dau vet muc mot read cua ho gene thu nhan trong bang per_family, ca so voi doi chung am")
RD = L.ROOT / "results/gr1_reads_20261129"
pg = pd.read_csv(RD / "per_genome.csv", dtype=str, keep_default_na=False)
ANY = r"^bla|^aadA|^ant\(3''\)|^aph\(3''\)-I|^aph\(6\)-I|^sul|^tet\(|^floR|^cat|^cml|^aac\(3\)|^ant\(2''\)"
sp20 = set(g.specimen[la20]); sp17 = set(g.specimen[la17])
res = []
for _, r in pg[pg.status == "ok"].iterrows():
    d = pd.read_csv(RD / "per_family" / f"{r.run}.csv")
    h = d[d.family.map(lambda x: bool(re.search(ANY, x)))]
    res.append(dict(group=r.group, specimen=r.specimen, co_dau_vet=len(h) > 0, tu_thap_tro_len=int((h.call != "vang").sum()) > 0,
                    read_len_uoc=float((d.breadth * d.length)[d.breadth < 0.35].median()) if (d.breadth < 0.35).any() else np.nan))
Rr = pd.DataFrame(res)
c15 = Rr[(Rr.group == "case") & Rr.specimen.isin(sp20) & (Rr.specimen != "2019AM-1167")]
ng = Rr[Rr.group == "neg"]
print(f"  15 bo gen (khong ke 2019AM-1167): {int(c15.co_dau_vet.sum())} co it nhat mot dong ho gene thu nhan (do phu >= 0,30); "
      f"doi chung am: {int(ng.co_dau_vet.sum())} tren {len(ng)}")
tt = [[int(c15.co_dau_vet.sum()), int((~c15.co_dau_vet).sum())], [int(ng.co_dau_vet.sum()), int((~ng.co_dau_vet).sum())]]
print(f"  Fisher hai phia p = {fisher_exact(tt)[1]:.3g}  (dau vet o muc nen cua doi chung am)")
print(f"  do dai phu cua mot dau vet (breadth x length, cac dong breadth < 0,35): trung vi {Rr.read_len_uoc.median():.0f} nt "
      f"-> mot read ~250 nt; gene dai hon 833 nt (bla 861+, tet 1.200, floR 1.215) thi mot read phu duoi 0,30 va KHONG duoc luu")

# ------------------------------------------------------------------ AH6 (part_ah6): so cot accessory
print("\n" + "=" * 100)
print("part_ah6 (bo sung, khong nam trong C1-C9): so cot accessory trong dai ma moi bo gen mang")
freq = Xacc.mean(axis=0)
band = (freq >= 0.01) & (freq <= 0.99)
n_acc = Xacc[:, band].sum(axis=1)
grp = {"20 bo gen hut gene": la20, "bo gen khang CO ho gene": khang & (nfam > 0) & ~la20, "bo gen khong khang gi": ~khang}
for ten, m in grp.items():
    print(f"  {ten:26s} n {int(m.sum()):4d} trung vi {np.median(n_acc[m]):7.1f}")
print(f"  hut gene so voi khang co ho gene: Mann Whitney hai phia p = {mannwhitneyu(n_acc[la20], n_acc[khang & (nfam > 0) & ~la20]).pvalue:.3g} (ban goc 2,23e-05)")
print(f"  hut gene so voi khong khang gi:   Mann Whitney hai phia p = {mannwhitneyu(n_acc[la20], n_acc[~khang]).pvalue:.3g} (ban goc 0,313)")
z16 = la20 & (nfam == 0)
print(f"  chi 16 bo gen 0 ho: trung vi {np.median(n_acc[z16]):.1f}; so voi khong khang gi p = {mannwhitneyu(n_acc[z16], n_acc[~khang]).pvalue:.3g}")
