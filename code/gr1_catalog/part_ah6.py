"""Dot AH, phan sau: mat plasmid hay ghep nham mau. Hai loi giai thich ay khac nhau o cho nao do duoc?

  python code/gr1_catalog/part_ah6.py > results/gr1_catalog_20261208/part_ah6_console.txt

Khong co du doan chot truoc. Neu mot plasmid mang ca cum gene bi mat giua luc do kieu hinh va luc
giai trinh tu, thi bo gen phai thieu ca KHUNG plasmid, khong chi thieu gene khang. Dem so cot
accessory ma bo gen mang la cach re nhat de xem co dau vet ay khong.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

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
Xfam = Xfam.reindex(s.index)
t_gen = C.genome_table(s)
kt = t_gen.index[t_gen.nFN.values > 0]
la_kt = s.index.isin(kt)
band = C.band(Xacc); M = Xacc[:, band]
n_acc = M.sum(axis=1)
khang = t_gen.nR.values > 0
co_ho = Xfam.sum(axis=1).to_numpy() > 0

print(f"so cot accessory mot bo gen mang, tren {M.shape[1]} cot trong dai:")
nhom = {
    "20 bo gen hut gene": la_kt,
    "bo gen khang CO ho gene": khang & co_ho & ~la_kt,
    "bo gen khong khang gi": ~khang,
}
for ten, m_ in nhom.items():
    v = n_acc[m_]
    print(f"  {ten:28s} n {int(m_.sum()):5d} | trung vi {np.median(v):7.1f} | "
          f"trung binh {v.mean():7.1f} | q25 {np.percentile(v, 25):7.1f} | "
          f"q75 {np.percentile(v, 75):7.1f}")
a = n_acc[la_kt]; b = n_acc[khang & co_ho & ~la_kt]; c = n_acc[~khang]
print(f"\nhut gene so voi khang co ho gene: Mann Whitney hai phia p = "
      f"{mannwhitneyu(a, b).pvalue:.3g}")
print(f"hut gene so voi khong khang gi:   Mann Whitney hai phia p = "
      f"{mannwhitneyu(a, c).pvalue:.3g}")
print(f"chenh trung vi: khang co ho gene mang hon bo gen khong khang "
      f"{np.median(b) - np.median(c):+.1f} cot; bo gen hut gene hon bo gen khong khang "
      f"{np.median(a) - np.median(c):+.1f} cot")

print("\n" + "=" * 30, "so voi ho hang cung dong")
rows = []
for g in kt:
    cl = int(s.k300.loc[g])
    anh = (s.k300 == cl).values & (s.index != g)
    if anh.sum() < 5:
        continue
    kh = anh & khang & co_ho
    rows.append(dict(genome=g, cum=cl, n_anh=int(anh.sum()), minh=float(n_acc[s.index == g][0]),
                     anh_tv=float(np.median(n_acc[anh])),
                     anh_khang_tv=float(np.median(n_acc[kh])) if kh.sum() else np.nan,
                     n_anh_khang=int(kh.sum())))
R = pd.DataFrame(rows)
R["chenh_anh"] = (R.minh - R.anh_tv).round(1)
R.to_csv(OUT / "ah6_accessory.csv", index=False)
print(R.to_string(index=False))
print(f"\n{len(R)} bo gen co tu 5 ho hang; chenh so cot so voi trung vi ho hang: "
      f"trung vi {R.chenh_anh.median():+.1f}, "
      f"{int((R.chenh_anh < 0).sum())} bo gen thap hon ho hang, "
      f"{int((R.chenh_anh > 0).sum())} cao hon")
du = R[R.n_anh_khang >= 3]
if len(du):
    print(f"{len(du)} bo gen co tu 3 ho hang KHANG MANG GENE; so voi trung vi cua nhom ay, "
          f"chenh trung vi {float((du.minh - du.anh_khang_tv).median()):+.1f} cot")
print("\nhai loi giai thich con lai khong tach duoc bang du lieu nay: mot plasmid mat sach se "
      "trong giong het mot bo gen chua bao gio co plasmid. Cau nay phai hoi phong giu chung.")
