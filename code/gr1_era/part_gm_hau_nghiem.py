"""Mo ta hau nghiem cho dem 52 (KHONG phai phep thu): co va ti le trai cua tung du an, va kiem tra GM3 co phai hieu ung co du an khong.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gm_hau_nghiem.py > results/theo_nam_20270109/part_gm_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/theo_nam_20270109"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 220)
SU_CO = ("PRJNA292661", "PRJNA284276", "PRJNA817369")
E = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str)
P = E[E.ss.notna()].drop_duplicates("genome_id").copy(); P["trai_b"] = P.trai == "True"
Q = P[P.bioproject_accession.notna() & ~P.bioproject_accession.isin(SU_CO)]
B = Q.groupby("bioproject_accession").agg(so=("genome_id", "size"), trai=("trai_b", "sum"))
B["ti_le"] = B.trai / B.so
print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")
print("tat ca du an ngoai ba du an da biet, xep theo so ban ghi trai:")
print(B.sort_values("trai", ascending=False).head(12).to_string())
print(f"\nti le trai chung ngoai ba du an: {Q.trai_b.mean():.4f}")
lon = B.sort_values("trai", ascending=False).head(5)
print("\nnam du an cua GM3: co ban ghi va ti le trai so voi ti le chung")
for t, r in lon.iterrows():
    print(f"  {t}: {int(r.trai)}/{int(r.so)} = {r.ti_le:.4f} | gap {r.ti_le / Q.trai_b.mean():.2f} lan ti le chung")
ma, ten = pd.factorize(Q.bioproject_accession.values)
tr = Q.trai_b.values
rng = np.random.default_rng(521)
qs = float(np.sort(np.bincount(ma, weights=tr.astype(float), minlength=len(ten)))[-5:].sum())
x = tr.copy(); mo_phong = []
for _ in range(20000):
    rng.shuffle(x)
    mo_phong.append(float(np.sort(np.bincount(ma, weights=x.astype(float), minlength=len(ten)))[-5:].sum()))
mo_phong = np.array(mo_phong)
print(f"\nthong ke quan sat {qs:.0f} | hoan vi: trung binh {mo_phong.mean():.1f}, do lech {mo_phong.std():.1f}, lon nhat {mo_phong.max():.0f}")
print("nghia la: neu bo gen trai rai deu theo co du an thi nam du an nhieu nhat chi gom khoang "
      f"{mo_phong.mean():.0f} ban ghi trai, khong phai {qs:.0f}.")
print("\nmot du an mot dong: ti le trai cua du an lon nhat theo so ban ghi")
print(B.sort_values("so", ascending=False).head(8).to_string())
