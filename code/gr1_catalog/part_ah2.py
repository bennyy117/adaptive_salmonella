"""Dot AH, phan bo sung: ba du doan AH1, AH2, AH4 truot, nen phai doc tiep theo huong khac.

  python code/gr1_catalog/part_ah2.py > results/gr1_catalog_20261208/part_ah2_console.txt

AH1 va AH2 truot nghia la o khong gene KHONG nam sat nguong; chung nam o nong do cao nhat tung
thu, y nhu o co gene. Vay loi giai thich (a) do sat nguong khong duoc do lieu ung ho. AH5 va AH6
dat nghia la accessory khong thay gi, va phep kiem co du suc. Con lai (b) ghep nham mau. Phan nay
do (b) bang ba duong khac nhau: nam thu mau, so ho gene ma bo gen mang, va dong (lineage).

Khong co du doan chot truoc nao o day. Day la mo ta, va em goi dung ten no.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.values <= 2016
t_gen = C.genome_table(s)
kt = t_gen.index[t_gen.nFN.values > 0]
O = pd.read_csv(OUT / "ah_cells.csv")
kg = O[O.loai == "khong_gene"]

# ---------------------------------------------------------------- 1. nam thu mau
print("=" * 30, "1. 20 bo gen ay thu nam nao")
tb = s.reindex(kt)[["year", "nodet", "k150", "k300"]].copy()
tb["nFN"] = t_gen.nFN.reindex(kt).values
tb["FNset"] = t_gen.FNset.reindex(kt).values
tb["det"] = s.det.reindex(kt).map(lambda v: " ".join(v) if v else "")
print(tb.sort_values("year").to_string())
print("\nphan bo nam:", tb.year.value_counts().sort_index().to_dict())
k = int((tb.year <= 2016).sum())
nen = float(old.mean())
bt = binomtest(k, len(tb), nen, alternative="greater")
print(f"{k} tren {len(tb)} bo gen thuoc 2015 toi 2016; muc nen cua cohort la {nen:.4f}; "
      f"p nhi thuc mot phia = {bt.pvalue:.3g}")
kgen = kg.genome.nunique()
kold = kg[kg.thoi_ky == "cu"].genome.nunique()
print(f"chi tinh bo gen co o ma LUAT bo sot: {kgen} bo gen, {kold} thuoc thoi ky cu")

# ---------------------------------------------------------------- 2. nong do: dem lai cho ro
print("\n" + "=" * 30, "2. 34 o khong gene nam o dau trong bang nong do")
rows = []
for d in sorted(kg.thuoc.unique()):
    v = s[f"{d}_mic"]
    tran = float(v.max())
    a = kg[kg.thuoc == d].mic.to_numpy()
    rows.append(dict(thuoc=d, n=len(a), nguong=K.CLSI_R[d], tran=tran,
                     o_tran=int((a == tran).sum()), gia_tri=" ".join(str(x) for x in sorted(set(a)))))
N = pd.DataFrame(rows)
print(N.to_string(index=False))
print(f"\ntong: {int(N.o_tran.sum())} tren {int(N.n.sum())} o khong gene nam o nong do cao nhat "
      f"tung thu cua thuoc ay")

# ---------------------------------------------------------------- 3. bo gen ay mang bao nhieu ho gene
print("\n" + "=" * 30, "3. bo gen ay mang bao nhieu ho gene AMR trong ma tran da chu giai lai")
nfam = Xfam.sum(axis=1)
tb["n_ho"] = nfam.reindex(kt).values
print(tb[["year", "nFN", "FNset", "n_ho", "nodet"]].sort_values("n_ho").to_string())
print(f"\nso ho gene: 20 bo gen ay trung vi {float(tb.n_ho.median()):.1f}, "
      f"ca cohort trung vi {float(nfam.median()):.1f}")
khong_ho = (nfam == 0)
print(f"bo gen mang 0 ho gene: {int(khong_ho.sum())} tren {len(s)} ca cohort "
      f"({khong_ho.mean():.1%}); trong 20 bo gen ay {int((tb.n_ho == 0).sum())} "
      f"({(tb.n_ho == 0).mean():.1%})")
ft = fisher_exact([[int((tb.n_ho == 0).sum()), len(tb) - int((tb.n_ho == 0).sum())],
                   [int(khong_ho.sum()) - int((tb.n_ho == 0).sum()),
                    len(s) - len(tb) - int(khong_ho.sum()) + int((tb.n_ho == 0).sum())]],
                  alternative="greater")
print(f"Fisher mot phia: p = {ft[1]:.3g}")

# ---------------------------------------------------------------- 4. dong noi gi
print("\n" + "=" * 30, "4. dong (lineage) cua bo gen ay noi gi ve kieu hinh")
rows = []
for _, r in kg.iterrows():
    d = r.thuoc
    yv = Y[d]
    cl = int(s.k300.loc[r.genome])
    anh = (s.k300 == cl) & (s.index != r.genome)
    v = yv[anh.values]
    v = v[v.notna()]
    rows.append(dict(thuoc=d, genome=r.genome, cum=cl, n_cum=int(anh.sum()),
                     n_co_nhan=len(v), ti_le_khang_cum=round(float(v.mean()), 4) if len(v) else np.nan))
L = pd.DataFrame(rows)
L.to_csv(OUT / "ah_lineage.csv", index=False)
print(L.sort_values(["thuoc", "ti_le_khang_cum"]).to_string(index=False))
du = L[L.n_co_nhan >= 5]
print(f"\n{len(du)} tren {len(L)} o co cum tu 5 bo gen co nhan; trong so ay "
      f"{int((du.ti_le_khang_cum <= 0.1).sum())} o co cum duoi 10% khang, "
      f"{int((du.ti_le_khang_cum >= 0.5).sum())} o co cum tu 50% khang")
nen_rows = []
for d in sorted(kg.thuoc.unique()):
    yv = Y[d].dropna()
    nen_rows.append(dict(thuoc=d, ti_le_khang_cohort=round(float(yv.mean()), 4),
                         ti_le_cum_trung_vi=round(float(du[du.thuoc == d].ti_le_khang_cum.median()), 4)
                         if len(du[du.thuoc == d]) else np.nan))
print(pd.DataFrame(nen_rows).to_string(index=False))
