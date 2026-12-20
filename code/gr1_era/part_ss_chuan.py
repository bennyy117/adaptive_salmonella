"""Kiem tinh moi: so phep hau kiem sinh doi voi thuc hanh chuan la do lai moi o lech kieu gen va kieu hinh.

  /c/Python313/python.exe code/gr1_era/part_ss_chuan.py > results/tinh_moi_20261221/part_ss_chuan_console.txt

Phan nay KHONG nam trong ban chot truoc nao. No sinh ra tu viec doc y van: moi bai do do khop kieu gen va
kieu hinh o Salmonella (McDermott 2016, Neuert 2018) deu lay "o luat goi khac nhan" lam tap can xem lai,
va du an chua tung so phep hau kiem sinh doi voi chinh thuc hanh ay.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/tinh_moi_20261221"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402

K.utf8()
pd.set_option("display.width", 220)
rows = []
# noi bo, ban han che, bay nam (dot EG dem 27)
EG = pd.read_csv(ROOT / "results/gr1_era_20261214/eg_tung_nam.csv")
o, sai, dl, con = int(EG.o.sum()), int(EG.o_sai_truoc.sum()), int(EG.o_do_lai.sum()), int(EG.o_sai_con.sum())
rows.append(dict(cohort="noi bo, 7 nam", o=o, o_sai=sai,
                 sd_danh_dau=dl, sd_bat=sai - con, sd_gia=dl / max(sai - con, 1),
                 chuan_danh_dau=sai, chuan_bat=sai, chuan_gia=1.0))
# ngoai, tam serovar (dot EQ dem 30)
EQ = pd.read_csv(ROOT / "results/gr1_era_20261217/eq_theo_nam.csv")
o, sai, dl, bat = int(EQ.o.sum()), int(EQ.o_sai.sum()), int(EQ.o_bat.sum()), int(EQ.o_sai_bat.sum())
rows.append(dict(cohort="ngoai, 8 serovar", o=o, o_sai=sai,
                 sd_danh_dau=dl, sd_bat=bat, sd_gia=dl / max(bat, 1),
                 chuan_danh_dau=sai, chuan_bat=sai, chuan_gia=1.0))
T = pd.DataFrame(rows)
T["sd_danh_dau_ma_khong_sai"] = T.sd_danh_dau - T.sd_bat
T.round(3).to_csv(OUT / "ss_chuan.csv", index=False)
print("so hai cach chon o can do lai, theo dung chi so cua du an (o bi danh dau va o sai bat duoc):\n")
print(T.round(3).to_string(index=False))
print("\nCach chuan (do lai moi o ma luat goi khac nhan) danh dau dung tap o sai, nen theo chi so cua du an")
print("no bat 100 phan tram o sai voi gia 1,0. Phep hau kiem sinh doi bat 6 tren 15 va 21 tren 100.")
print("Phan con lai cua phep hau kiem, cac o bi danh dau ma luat goi dung, la o co sinh doi bi goi sai:")
for _, r in T.iterrows():
    print(f"  {r.cohort}: {int(r.sd_danh_dau_ma_khong_sai)} o luat goi khop nhan nhung van bi danh dau")
print("\nNhung o ay la cho duy nhat phep hau kiem co the lam duoc dieu cach chuan khong lam: bat o ma kieu gen")
print("va kieu hinh cung sai theo mot chieu. Du lieu nay khong co su that de kiem dieu do.")
