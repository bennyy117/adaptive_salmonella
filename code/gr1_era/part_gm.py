"""Dem thu nam muoi hai: cham GM1 toi GM4 theo PREREGISTRATION_GM.md. Chi doc results/quet_csdl_20270103/gg_ban_ghi.csv, khong tai gi them.

  /c/Python313/python.exe -P code/gr1_era/part_gm.py > results/theo_nam_20270109/part_gm_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/theo_nam_20270109"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 220)
SU_CO = ("PRJNA292661", "PRJNA284276", "PRJNA817369")
E = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str)
P = E[E.ss.notna()].drop_duplicates("genome_id").copy()
P["trai_b"] = P.trai == "True"
print(f"phan giai duoc {len(P)} | trai {int(P.trai_b.sum())} ({P.trai_b.mean():.4f})")
kq = {}

# GM1, GM2: theo nam
P["nam"] = pd.to_numeric(P.collection_year, errors="coerce")
N = P[(P.nam >= 2010) & (P.nam <= 2022)].copy()
bang = N.groupby(N.nam.astype(int)).agg(so=("genome_id", "size"), trai=("trai_b", "sum"))
bang["ti_le"] = bang.trai / bang.so
print("\ntheo nam thu:"); print(bang.to_string())
du1 = len(N) >= 2000 and int(N.trai_b.sum()) >= 60
if du1:
    m = sm.Logit(N.trai_b.astype(int).values, sm.add_constant(N.nam.values)).fit(disp=0)
    he_so, p1 = float(m.params[1]), float(m.pvalues[1])
    print(f"GM1: he so theo nam {he_so:+.4f} | p hai phia {p1:.4f} | n {len(N)}, trai {int(N.trai_b.sum())}")
    kq["GM1"] = "DAT" if (he_so < 0 and p1 < 0.05) else "TRUOT"
else:
    print(f"GM1: khong du (n {len(N)}, trai {int(N.trai_b.sum())})"); kq["GM1"] = "KHONG PHAI PHEP THU"
hai = sorted(bang.index)[-2:]
G = N[N.nam.astype(int).isin(hai)]
if len(G) >= 200:
    tl = G.trai_b.mean()
    print(f"GM2: hai nam gan nhat {hai}: {int(G.trai_b.sum())}/{len(G)} = {tl:.4f}")
    kq["GM2"] = "DAT" if tl >= 0.01 else "TRUOT"
else:
    print(f"GM2: khong du (n {len(G)})"); kq["GM2"] = "KHONG PHAI PHEP THU"

# GM3: don cuc theo du an sau khi bo ba du an da biet
Q = P[P.bioproject_accession.notna() & ~P.bioproject_accession.isin(SU_CO)].copy()
du = Q.bioproject_accession.values
tr = Q.trai_b.values
print(f"\nngoai ba du an: ban ghi {len(Q)} | du an {Q.bioproject_accession.nunique()} | trai {int(tr.sum())}")


ma, ten_du_an = pd.factorize(du)


def nam_cao_nhat(nhan):
    s = np.bincount(ma, weights=nhan.astype(float), minlength=len(ten_du_an))
    return float(np.sort(s)[-5:].sum()), pd.Series(s, index=ten_du_an).sort_values(ascending=False)


if int(tr.sum()) >= 100:
    quan_sat, s = nam_cao_nhat(tr)
    rng = np.random.default_rng(52)
    x = tr.copy(); dem = 0
    for _ in range(20000):
        rng.shuffle(x)
        if nam_cao_nhat(x)[0] >= quan_sat:
            dem += 1
    p3 = (dem + 1) / 20001
    print(f"GM3: nam du an nhieu nhat giu {int(quan_sat)}/{int(tr.sum())} ban ghi trai | p hoan vi {p3:.5f}")
    print("nam du an ay:"); print(s.head(5).to_string())
    kq["GM3"] = "DAT" if p3 < 0.01 else "TRUOT"
else:
    print(f"GM3: khong du (trai ngoai ba du an {int(tr.sum())})"); kq["GM3"] = "KHONG PHAI PHEP THU"

# GM4: nguon phan lap trong
P["trong"] = P.isolation_source.isna() | (P.isolation_source.astype(str).str.strip() == "")
a = int((P.trong & P.trai_b).sum()); b = int((P.trong & ~P.trai_b).sum())
c = int((~P.trong & P.trai_b).sum()); d = int((~P.trong & ~P.trai_b).sum())
if min(a + b, c + d) >= 500:
    o4, p4 = fisher_exact([[a, b], [c, d]], alternative="greater")
    print(f"\nGM4: nguon trong {a}/{a + b} = {a / (a + b):.4f} | co nguon {c}/{c + d} = {c / (c + d):.4f} | OR {o4:.2f} | p mot phia {p4:.3e}")
    kq["GM4"] = "DAT" if (o4 >= 1.5 and p4 < 0.01) else "TRUOT"
else:
    print(f"\nGM4: khong du ({a + b} va {c + d})"); kq["GM4"] = "KHONG PHAI PHEP THU"
print("\nTONG KET:", kq)
bang.to_csv(OUT / "gm_theo_nam.csv")
pd.Series(kq).to_csv(OUT / "gm_ket_qua.csv", header=["ket_qua"])
