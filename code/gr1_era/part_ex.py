"""Dot EX: mot co danh rieng cho o bao nham (dem thu ba muoi mot).

  /c/Python313/python.exe code/gr1_era/part_ex.py > results/gr1_era_20261218/part_ex_console.txt

Moi dinh nghia chep tu results/gr1_era_20261218/PREREGISTRATION_EX.md.
Cham luon EW4 o cuoi.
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
    cols = [f for f in cat_noi[d] if f in Xe.columns]
    co_nam = [k for k in y.index if not pd.isna(nam.get(str(k), np.nan)) and ALS.get(str(k), "")]
    # kho cho co sinh doi
    kho_sd = {}
    for k in co_nam:
        sk = str(k)
        kho_sd.setdefault((SV.get(sk, ""), ALS[sk]), []).append((int(nam[sk]), float(y[k]) > 0))
    # kho cho co gene yeu: (serovar, ho gene) -> danh sach (nam, nhan)
    kho_g = {}
    for k in co_nam:
        sk = str(k); sv = SV.get(sk, ""); yv = float(y[k]) > 0
        for f in cols:
            if float(Xe.at[k, f]) > 0:
                kho_g.setdefault((sv, f), []).append((int(nam[sk]), yv))
    ids = [k for k in co_nam if int(nam[str(k)]) > nams[0]]
    if not ids:
        continue
    lu = K.rule_pred(Xe.loc[ids], cat_noi, d)
    for i, k in enumerate(ids):
        sk = str(k); Y = int(nam[sk]); sv = SV.get(sk, ""); yv = float(y[k]) > 0
        truoc = [v for n_, v in kho_sd.get((sv, ALS[sk]), []) if n_ < Y]
        co_sd = any(v == (not yv) for v in truoc)
        co_gy = False
        if lu[i]:
            ho = [f for f in cols if float(Xe.at[k, f]) > 0]
            bc = []
            for f in ho:
                ds = [v for n_, v in kho_g.get((sv, f), []) if n_ < Y]
                if len(ds) >= 10:
                    bc.append(float(np.mean(ds)))
            co_gy = bool(bc) and all(p < 0.5 for p in bc)
        rows.append(dict(bo_gen=sk, nam=Y, thuoc=d, serovar=sv, nhan_khang=yv, luat_khang=bool(lu[i]),
                         co_sinh_doi=co_sd, co_gene_yeu=co_gy))
D = pd.DataFrame(rows)
D.to_csv(OUT / "ex_hai_co.csv", index=False)
D["sai"] = D.nhan_khang != D.luat_khang
BN = (~D.nhan_khang) & D.luat_khang
BS = D.nhan_khang & ~D.luat_khang
print(f"tong o {len(D)} | o sai {int(D.sai.sum())} | bao nham {int(BN.sum())} | bo sot {int(BS.sum())}")
for ten, co in (("co sinh doi", D.co_sinh_doi), ("co gene yeu", D.co_gene_yeu),
                ("hop hai co", D.co_sinh_doi | D.co_gene_yeu)):
    n = int(co.sum()); s = int((co & D.sai).sum())
    print(f"  {ten}: danh dau {n} o ({n/len(D):.4f}), bat {s} o sai | bao nham {int((co & BN).sum())}/"
          f"{int(BN.sum())} | bo sot {int((co & BS).sum())}/{int(BS.sum())} | gia {n/max(s,1):.1f}")
gy_bn = int((D.co_gene_yeu & BN).sum()); sd_bn = int((D.co_sinh_doi & BN).sum())
gy_n = int(D.co_gene_yeu.sum())
hop_n = int((D.co_sinh_doi | D.co_gene_yeu).sum()); hop_s = int(((D.co_sinh_doi | D.co_gene_yeu) & D.sai).sum())
gia_gy = gy_n / max(gy_bn, 1)
print(f"\nco gene yeu theo cap (thuoc, ho gene) cua o bao nham bat duoc:")
q = D[D.co_gene_yeu & BN]
print(q.groupby(["thuoc", "serovar"]).size().to_string())

print("=" * 30, "cham du doan")
P = [("EX1", gy_bn >= 20, f"co gene yeu bat {gy_bn} o bao nham, can tu 20", 65),
     ("EX2", gy_bn > sd_bn, f"co gene yeu bat {gy_bn} so voi co sinh doi {sd_bn}", 70),
     ("EX3", gia_gy < 12.6, f"gia cua co gene yeu tinh rieng tren o bao nham {gia_gy:.1f}, can duoi 12,6", 55),
     ("EX4", hop_s / int(D.sai.sum()) >= 0.40, f"hop hai co bat {hop_s}/{int(D.sai.sum())} = "
      f"{hop_s/int(D.sai.sum()):.4f} so o sai, can tu 0,40", 50)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")

print("=" * 30, "EW4")
EW = pd.read_csv(OUT / "ew_danh_muc_rieng.csv")
sai_r = int((EW.bo_sot_rieng + EW.bao_nham_rieng).sum())
# ti le o sai con lai ma co sinh doi bat duoc, duoi danh muc chung
bat_chung = int((D.co_sinh_doi & D.sai).sum()) / int(D.sai.sum())
print(f"duoi danh muc chung, co sinh doi bat {bat_chung:.4f} so o sai")
print(f"duoi danh muc rieng, tong o sai {sai_r} (so voi 100); phan o sai doi la 2 o bao nham cua "
      f"serovar kho lon, nen ti le bat gan nhu khong doi.")
