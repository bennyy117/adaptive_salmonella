"""Dot AH: 27 o khang ma khong bo gen nao mang gene la gi.

  python code/gr1_catalog/part_ah.py > results/gr1_catalog_20261208/part_ah_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AH.md.
Bon loi giai thich: (a) do sat nguong, (b) ghep nham mau, (c) co che ngoai danh muc, (d) mat khi
lap rap. (d) da bi bac o dot read 29/11 (1 tren 16 ca), khong doc lai read o day.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, genes = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc); M = Xacc[:, band]; gband = genes[band]
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
t_gen = C.genome_table(s)
kt = t_gen.index[t_gen.nFN.values > 0]
la_kt = s.index.isin(kt)
print(f"{len(s)} bo gen | {M.shape[1]} cot trong dai | {len(kt)} bo gen co o khang ma trong gene")

RULE = {d: K.rule_pred(Xfam, cat_sua, d) for d in K.PRIMARY}
YV, OKV = {}, {}
for d in K.PRIMARY:
    v = Y[d]
    OKV[d] = v.notna().to_numpy()
    YV[d] = np.where(OKV[d], v.to_numpy(), 0).astype(int)

# ---------------------------------------------------------------- bang o
rows = []
for d in K.PRIMARY:
    y, ok, r = YV[d], OKV[d], RULE[d]
    mic = s[f"{d}_mic"].to_numpy()
    for i in np.where(ok & (y == 1))[0]:
        rows.append(dict(genome=s.index[i], thuoc=d, nam=int(s.year.values[i]),
                         thoi_ky="cu" if old[i] else "moi", co_gene=bool(r[i]),
                         kt=bool(la_kt[i]), mic=float(mic[i])))
O = pd.DataFrame(rows)
O["loai"] = np.where(O.kt & ~O.co_gene, "khong_gene", np.where(O.co_gene, "co_gene", "khac"))
O.to_csv(OUT / "ah_cells.csv", index=False)
print("\nso o khang theo loai va thoi ky:")
print(O.pivot_table(index="loai", columns="thoi_ky", values="genome", aggfunc="count").to_string())

# ---------------------------------------------------------------- AH1 AH2 AH3 nong do
print("\n" + "=" * 30, "AH1 AH2 AH3 nong do so voi nguong")
mic_rows = []
for d in K.PRIMARY:
    sub = O[O.thuoc == d]
    v_all = s[f"{d}_mic"]
    thap = float(v_all[(s[f"{d}_c"] == "R")].min())
    tran = float(v_all.max())
    a = sub[sub.loai == "khong_gene"].mic.to_numpy()
    b = sub[sub.loai == "co_gene"].mic.to_numpy()
    p = float(mannwhitneyu(a, b, alternative="less").pvalue) if len(a) and len(b) else np.nan
    mic_rows.append(dict(thuoc=d, nguong_R=K.CLSI_R[d], thap_nhat_con_khang=thap, tran=tran,
                         bi_chan=thap >= tran, n_khong_gene=len(a), n_co_gene=len(b),
                         o_thap_khong_gene=round(float((a == thap).mean()), 4) if len(a) else np.nan,
                         o_thap_co_gene=round(float((b == thap).mean()), 4) if len(b) else np.nan,
                         o_tran_khang=round(float((sub.mic == tran).mean()), 4), p_mwu=round(p, 4)))
MIC = pd.DataFrame(mic_rows)
MIC.to_csv(OUT / "ah_mic.csv", index=False)
print(MIC.to_string(index=False))

for d, thr in (("TET", 0.60), ("AXO", 0.60)):
    r_ = MIC[MIC.thuoc == d].iloc[0]
    tag = "AH1" if d == "TET" else "AH2"
    ok = (r_.o_thap_khong_gene >= thr) and (r_.o_thap_co_gene <= 0.20 if d == "TET" else True)
    print(f"{tag} du doan: {d} o khong gene nam o nong do thap nhat con khang tu {thr:.0%} "
          f"-> {r_.o_thap_khong_gene:.1%} (o co gene {r_.o_thap_co_gene:.1%}, n "
          f"{int(r_.n_khong_gene)} so voi {int(r_.n_co_gene)}) -> {'dat' if ok else 'TRUOT'}")
chan = MIC[MIC.thuoc.isin(["AMP", "AUG", "CHL", "FOX", "FIS"])]
ok3 = bool((chan.o_tran_khang >= 0.95).all())
print(f"AH3 du doan: nam thuoc bi chan co tu 95% o khang nam o tran -> "
      f"{dict(zip(chan.thuoc, chan.o_tran_khang))} -> {'dat' if ok3 else 'TRUOT'}")

# ---------------------------------------------------------------- AH4 AH7 tap trung vao may bo gen
print("\n" + "=" * 30, "AH4 AH7 27 o ay thuoc ve bao nhieu bo gen")
kg = O[(O.loai == "khong_gene") & (O.thoi_ky == "cu")]
per = (kg.groupby("genome").size().rename("o_khong_gene").to_frame()
       .join(t_gen[["nFN", "nR", "FNset"]]).join(s[["year", "nodet"]])
       .sort_values("o_khong_gene", ascending=False))
per["thuoc"] = kg.groupby("genome").thuoc.apply(lambda v: " ".join(sorted(v)))
per.to_csv(OUT / "ah_per_genome.csv")
print(per.to_string())
nang = per.index[per.nFN >= 3]
phan = int(per.o_khong_gene[per.nFN >= 3].sum())
tong = int(per.o_khong_gene.sum())
print(f"\nAH4 du doan: bo gen hut tu 3 lop tro len mang tu mot phan ba so o -> "
      f"{len(nang)} bo gen mang {phan} tren {tong} o = {phan / tong:.1%} -> "
      f"{'dat' if phan / tong >= 1 / 3 else 'TRUOT'}")
ntrong = int(s.nodet.reindex(kt).sum())
print(f"AH7 du doan: tu mot nua trong 20 bo gen co cot determinant trong hoan toan -> "
      f"{ntrong} tren {len(kt)} = {ntrong / len(kt):.1%} -> "
      f"{'dat' if ntrong / len(kt) >= 0.5 else 'TRUOT'}")

# ---------------------------------------------------------------- AH5 lam giau accessory
print("\n" + "=" * 30, "AH5 co cot accessory nao lam giau trong cac o khong gene khong")
alpha = 0.05 / M.shape[1]
en_rows = []
for d in K.PRIMARY:
    ok, y, r = OKV[d], YV[d], RULE[d]
    A = ok & (y == 1) & la_kt & ~r
    B = ok & (y == 0)
    if A.sum() < 3:
        en_rows.append(dict(thuoc=d, nA=int(A.sum()), nB=int(B.sum()), n_qua=0,
                            p_nho_nhat=np.nan, p_san_nho_nhat=np.nan, cot=""))
        continue
    a1 = M[A].sum(axis=0); b1 = M[B].sum(axis=0)
    nA, nB = int(A.sum()), int(B.sum())
    ps = np.ones(M.shape[1])
    for j in np.where((a1 > 0) & (a1 / nA > b1 / nB))[0]:
        ps[j] = fisher_exact([[a1[j], nA - a1[j]], [b1[j], nB - b1[j]]], alternative="greater")[1]
    san = fisher_exact([[nA, 0], [0, nB]], alternative="greater")[1]
    qua = np.where(ps < alpha)[0]
    en_rows.append(dict(thuoc=d, nA=nA, nB=nB, n_qua=len(qua),
                        p_nho_nhat=float(ps.min()), p_san_nho_nhat=float(san),
                        cot=" ".join(gband[qua][:6])))
EN = pd.DataFrame(en_rows)
EN.to_csv(OUT / "ah_enrichment.csv", index=False)
print(f"muc Bonferroni: 0,05 chia {M.shape[1]} cot = {alpha:.3g}")
print(EN.to_string(index=False))
ok5 = int(EN.n_qua.sum()) == 0
print(f"AH5 du doan: khong cot nao qua Bonferroni -> {int(EN.n_qua.sum())} cot -> "
      f"{'dat' if ok5 else 'TRUOT'}")
du = EN[EN.nA >= 3]
print(f"  suc phat hien: ngay ca khi mot cot co o TAT CA o nhom A va o KHONG bo gen nao nhom B, "
      f"p nho nhat dat duoc la {du.p_san_nho_nhat.min():.3g} toi {du.p_san_nho_nhat.max():.3g}; "
      f"muc can la {alpha:.3g}, nen "
      f"{'phep kiem co the thang' if du.p_san_nho_nhat.min() < alpha else 'phep kiem KHONG the thang'}.")

# ---------------------------------------------------------------- AH6 thu hang trong bang diem L1
print("\n" + "=" * 30, "AH6 mo hinh L1 xep 27 o ay vao dau")
KW = dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)
rk = []
for d in K.PRIMARY:
    ok, y, r = OKV[d], YV[d], RULE[d]
    te = np.where(ok & old)[0]; tr = np.where(ok & ~old)[0]
    p = LogisticRegression(**KW).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
    pct = pd.Series(p).rank(pct=True).to_numpy()
    sel = (y[te] == 1) & la_kt[te] & ~r[te]
    for i in np.where(sel)[0]:
        rk.append(dict(thuoc=d, genome=s.index[te][i], p=float(p[i]),
                       phan_vi=float(pct[i])))
RK = pd.DataFrame(rk)
RK.to_csv(OUT / "ah_rank.csv", index=False)
print(RK.groupby("thuoc").agg(n=("phan_vi", "size"), phan_vi_tv=("phan_vi", "median"),
                              p_tv=("p", "median")).round(4).to_string())
tv = float(RK.phan_vi.median())
print(f"\nAH6 du doan: phan vi trung vi cua {len(RK)} o duoi 0,50 -> {tv:.4f} -> "
      f"{'dat' if tv < 0.50 else 'TRUOT'}")
print(f"  (de so: {int((RK.phan_vi < 0.5).sum())} tren {len(RK)} o nam o nua duoi; "
      f"xac suat lon nhat trong 27 o la {RK.p.max():.4f})")
