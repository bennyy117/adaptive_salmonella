"""Mo ta hau nghiem thu hai cho dem 52 (KHONG phai phep thu): chieu nguoc cua GM4 co phai do du an khong (so trong tung du an).

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gm_hau_nghiem2.py > results/theo_nam_20270109/part_gm_hau_nghiem2_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 220)
E = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str)
P = E[E.ss.notna()].drop_duplicates("genome_id").copy()
P["trai_b"] = P.trai == "True"
P["trong"] = P.isolation_source.isna() | (P.isolation_source.astype(str).str.strip() == "")
print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")
print(f"chung: nguon trong {P.trong.mean():.3f} cua ban ghi | trai khi trong {P[P.trong].trai_b.mean():.4f} | trai khi co nguon {P[~P.trong].trai_b.mean():.4f}")
print("\nnguon trong theo du an (du an co it nhat 200 ban ghi):")
B = P[P.bioproject_accession.notna()].groupby("bioproject_accession").agg(
    so=("genome_id", "size"), phan_trong=("trong", "mean"), trai=("trai_b", "mean"))
print(B[B.so >= 200].sort_values("so", ascending=False).head(10).to_string())
print("\nso trong tung du an (chi du an co ca hai ben, moi ben it nhat 50 ban ghi):")
dong = []
for t, d in P[P.bioproject_accession.notna()].groupby("bioproject_accession"):
    a, b = d[d.trong], d[~d.trong]
    if len(a) >= 50 and len(b) >= 50:
        dong.append(dict(du_an=t, trong_n=len(a), trong_trai=a.trai_b.mean(), co_n=len(b), co_trai=b.trai_b.mean()))
D = pd.DataFrame(dong)
if len(D):
    D["chenh"] = D.trong_trai - D.co_trai
    print(D.sort_values("trong_n", ascending=False).to_string(index=False))
    print(f"\nso du an ma nguon trong co ti le trai cao hon: {int((D.chenh > 0).sum())} tren {len(D)}")
else:
    print("khong du an nao co ca hai ben du lon: chieu nguoc cua GM4 hoan toan la so sanh giua cac du an.")
