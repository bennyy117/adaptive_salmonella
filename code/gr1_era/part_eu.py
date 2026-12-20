"""Dot EU: 71 o bao nham cua cohort ngoai la cua ai (dem thu ba muoi mot).

  /c/Python313/python.exe code/gr1_era/part_eu.py > results/gr1_era_20261218/part_eu_console.txt

Moi dinh nghia chep tu results/gr1_era_20261218/PREREGISTRATION_EU.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261218"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, _, _, _ = N.nap()
ids_co_nam = [k for k in Xe.index if not pd.isna(nam.get(str(k), np.nan))]
nams = N.nam_co_o(ALS, nam, Xe, Ye)   # nam CO o, dung nhu ban chot truoc
rows = []
for d in K.PRIMARY:
    if d not in Ye.columns:
        continue
    y = Ye[d].dropna()
    ids = [k for k in y.index if not pd.isna(nam.get(str(k), np.nan))
           and int(nam[str(k)]) > nams[0] and ALS.get(str(k), "")]
    if not ids:
        continue
    lu = K.rule_pred(Xe.loc[ids], cat_noi, d)
    cols = [f for f in cat_noi[d] if f in Xe.columns]
    for i, k in enumerate(ids):
        yv = float(y[k]) > 0
        mang = [f for f in cols if float(Xe.at[k, f]) > 0]
        rows.append(dict(bo_gen=str(k), nam=int(nam[str(k)]), thuoc=d, serovar=SV.get(str(k), ""),
                         nhan_khang=yv, luat_khang=bool(lu[i]), so_ho_mang=len(mang),
                         ho_mang="/".join(mang)))
D = pd.DataFrame(rows)
D.to_csv(OUT / "eu_moi_o.csv", index=False)
BN = D[(~D.nhan_khang) & D.luat_khang]
print(f"tong o duoc cham: {len(D)} | o bao nham: {len(BN)} | o bo sot: {int((D.nhan_khang & ~D.luat_khang).sum())}")

cap = {}
for _, r in BN.iterrows():
    for f in r.ho_mang.split("/"):
        if f:
            cap[(r.thuoc, f)] = cap.get((r.thuoc, f), 0) + 1
C = pd.DataFrame([dict(thuoc=a, ho_gene=b, so_o=n, ti_le=n / len(BN)) for (a, b), n in cap.items()])
C = C.sort_values("so_o", ascending=False)
C.round(5).to_csv(OUT / "eu_theo_ho_gene.csv", index=False)
print("\nso o bao nham theo cap (thuoc, ho gene):")
print(C.round(4).to_string(index=False))
top1 = float(C.ti_le.iloc[0]); top3 = float(C.ti_le.head(3).sum())

S = D.groupby("serovar").apply(lambda q: pd.Series(
    dict(o=len(q), bao_nham=int(((~q.nhan_khang) & q.luat_khang).sum()),
         ti_le=((~q.nhan_khang) & q.luat_khang).mean())), include_groups=False).reset_index()
S = S.sort_values("bao_nham", ascending=False)
S.round(5).to_csv(OUT / "eu_theo_serovar.csv", index=False)
print("\nti le o bao nham theo serovar:")
print(S.round(4).to_string(index=False))
du = S[S.bao_nham >= 5]
ty = (du.ti_le.max() / du.ti_le.min()) if len(du) >= 2 and du.ti_le.min() > 0 else float("inf")
mot_ho = float((BN.so_ho_mang == 1).mean())
print(f"\nserovar du 5 o bao nham: {list(du.serovar)} | ti so cao nhat tren thap nhat: {ty:.2f}")
print(f"ti le o bao nham ma bo gen mang dung mot ho gene cua thuoc ay: {mot_ho:.4f}")

print("=" * 30, "cham du doan")
P = [("EU1", top1 >= 0.25, f"cap nhieu nhat chiem {top1:.4f}, can tu 0,25", 70),
     ("EU2", top3 > 0.50, f"ba cap nhieu nhat chiem {top3:.4f}, can tren 0,50", 62),
     ("EU3", ty >= 3, f"ti so giua serovar cao nhat va thap nhat {ty:.2f}, can tu 3", 58),
     ("EU4", mot_ho > 0.50, f"{mot_ho:.4f} so o mang dung mot ho gene, can tren 0,50", 55)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
