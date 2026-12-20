"""Dot AH, phan ba: do loi giai thich (b) ghep nham mau cho tu te.

  python code/gr1_catalog/part_ah3.py > results/gr1_catalog_20261208/part_ah3_console.txt

AH8, AH9, AH10 chot truoc o phan bo sung cua PREREGISTRATION_AH.md.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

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
t_gen = C.genome_table(s)
kt = t_gen.index[t_gen.nFN.values > 0]
nfam = Xfam.sum(axis=1)
O = pd.read_csv(OUT / "ah_cells.csv")

# ---------------------------------------------------------------- AH8
print("=" * 30, "AH8 mang 0 ho gene AMR, mau nen la cac bo gen CO khang")
khang = t_gen.nR.values > 0
a = int(((nfam.values == 0) & khang).sum()); b = int(khang.sum())
print(f"bo gen co khang it nhat mot lop: {b}; trong so ay mang 0 ho gene: {a} ({a / b:.1%})")
print(f"bo gen khong khang gi: {int((~khang).sum())}; mang 0 ho gene: "
      f"{int(((nfam.values == 0) & ~khang).sum())} "
      f"({((nfam.values == 0) & ~khang).sum() / max((~khang).sum(), 1):.1%})")
kt_m = s.index.isin(kt)
a_kt = int(((nfam.values == 0) & kt_m).sum())
khac = khang & ~kt_m
ft = fisher_exact([[a_kt, len(kt) - a_kt],
                   [int(((nfam.values == 0) & khac).sum()),
                    int(khac.sum()) - int(((nfam.values == 0) & khac).sum())]], alternative="greater")
print(f"20 bo gen hut gene: {a_kt} mang 0 ho ({a_kt / len(kt):.1%}); "
      f"{int(khac.sum())} bo gen co khang khac: "
      f"{int(((nfam.values == 0) & khac).sum())} mang 0 ho "
      f"({((nfam.values == 0) & khac).sum() / int(khac.sum()):.1%}); Fisher mot phia p = {ft[1]:.3g}")
print(f"AH8 du doan: trong bo gen co khang, mang 0 ho gene duoi 15% -> {a / b:.1%} -> "
      f"{'dat' if a / b < 0.15 else 'TRUOT'}")

# ---------------------------------------------------------------- AH9
print("\n" + "=" * 30, "AH9 dong cua o khong gene so voi dong cua o co gene")
rows = []
for d in K.PRIMARY:
    yv = Y[d]
    ok = yv.notna()
    for _, r in O[O.thuoc == d].iterrows():
        cl = int(s.k300.loc[r.genome])
        anh = (s.k300 == cl).values & (s.index != r.genome) & ok.values
        v = yv[anh]
        if len(v) < 5:
            continue
        rows.append(dict(thuoc=d, loai=r.loai, ti_le=float(v.mean()), n_cum=len(v)))
D = pd.DataFrame(rows)
D.to_csv(OUT / "ah_cum_khang.csv", index=False)
kg = D[D.loai == "khong_gene"].ti_le.to_numpy()
cg = D[D.loai == "co_gene"].ti_le.to_numpy()
p = float(mannwhitneyu(kg, cg, alternative="less").pvalue)
print(D.groupby("loai").ti_le.agg(n="size", trung_vi="median", q25=lambda v: v.quantile(.25),
                                  q75=lambda v: v.quantile(.75)).round(4).to_string())
print(f"\nMann Whitney mot phia (khong gene < co gene): p = {p:.3g}")
print(f"AH9 du doan: p duoi 0,001 -> {p:.3g} -> {'dat' if p < 0.001 else 'TRUOT'}")
print("\ntheo thuoc, trung vi ti le khang cua dong:")
print(D.pivot_table(index="thuoc", columns="loai", values="ti_le", aggfunc="median").round(4).to_string())

# ---------------------------------------------------------------- AH10
print("\n" + "=" * 30, "AH10 dau vet doi mau tren khay, theo so hieu mau")
sid = s["Specimen ID"].astype(str)
nam = sid.str.slice(0, 4)
num = pd.to_numeric(sid.str.extract(r"-(\d+)$")[0], errors="coerce")
print(f"so hieu mau doc duoc: {int(num.notna().sum())} tren {len(s)}; "
      f"vi du {list(sid[:3])}")
fp = s.index[t_gen.nFP.values > 0]
print(f"{len(fp)} bo gen THUA gene (co determinant cho lop khong khang), "
      f"{len(kt)} bo gen HUT gene")


def gan_nhat(nhom_a, nhom_b):
    """Trung vi khoang cach so hieu mau tu moi phan tu nhom A toi phan tu gan nhat nhom B, cung nam."""
    out = []
    for g in nhom_a:
        y, n = nam.loc[g], num.loc[g]
        if pd.isna(n):
            continue
        cand = num[(nam == y).values & (s.index != g) & s.index.isin(nhom_b)]
        cand = cand.dropna()
        if len(cand):
            out.append(float(np.abs(cand.to_numpy() - n).min()))
    return np.array(out)


d_kt = gan_nhat(kt, fp)
rng = np.random.default_rng(20261208)
pool = s.index[~s.index.isin(kt)]
null = []
for _ in range(2000):
    boc = rng.choice(pool, size=len(kt), replace=False)
    v = gan_nhat(boc, fp)
    if len(v):
        null.append(float(np.median(v)))
null = np.array(null)
obs = float(np.median(d_kt))
p10 = float((null <= obs).mean())
print(f"khoang cach so hieu mau tu bo gen hut gene toi bo gen thua gene gan nhat, cung nam: "
      f"n {len(d_kt)}, trung vi {obs:.1f}, nho nhat {d_kt.min():.0f}")
print(f"nen boc ngau nhien 2.000 lan: trung vi cua trung vi {np.median(null):.1f}, "
      f"phan vi 5 va 95 la {np.percentile(null, 5):.1f} va {np.percentile(null, 95):.1f}")
print(f"p mot phia (quan sat khong xa hon nen) = {p10:.4f}")
print(f"AH10 du doan: khong gan hon muc tinh co, p tren 0,05 -> p = {p10:.4f} -> "
      f"{'dat' if p10 > 0.05 else 'TRUOT'}")
ke = int((d_kt <= 2).sum())
print(f"  (de so: {ke} tren {len(d_kt)} bo gen hut gene co mot bo gen thua gene trong vong 2 so hieu)")
