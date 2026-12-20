"""Phan lam sau cua dot EK: chi xet thuoc co TU HAI gia tri khang tro len tren luoi.

  /c/Python313/python.exe code/gr1_era/part_ek_co_phan_giai.py > results/gr1_era_20261215/part_ek_co_phan_giai_console.txt

Phan nay KHONG nam trong ban chot truoc. EK2 dat 0,7368 nhung con so ay gan nhu rong: o nam trong
bay thuoc, co nam thuoc chi co DUNG MOT gia tri MIC mang nhan khang, nen "nam o vach" la tat yeu.
Phan nay tinh lai chi tren thuoc ma cau hoi con nghia.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261215"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
pd.set_option("display.width", 250)
s, _, _ = C.load()
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)

rows = []
for d in K.PRIMARY:
    y = Yi[d].dropna(); mic = s[f"{d}_mic"]
    ids = [k for k in y.index if not np.isnan(mic.get(k, np.nan))]
    yv = np.array([float(y[k]) > 0 for k in ids]); lu = K.rule_pred(Xi.loc[ids], CAT, d)
    gt_khang = sorted({float(mic[k]) for k, f in zip(ids, yv) if f})
    vach = gt_khang[0]
    sot = yv & ~lu; dung = yv & lu
    v_sot = [float(mic[k]) for k, f in zip(ids, sot) if f]
    v_dung = [float(mic[k]) for k, f in zip(ids, dung) if f]
    rows.append(dict(thuoc=d, so_gia_tri_mang_nhan_khang=len(gt_khang),
                     gia_tri_khang="/".join(f"{v:g}" for v in gt_khang),
                     cau_hoi_con_nghia=len(gt_khang) > 1, bo_sot=int(sot.sum()),
                     bo_sot_o_vach=sum(1 for v in v_sot if v == vach),
                     bo_sot_o_dinh=sum(1 for v in v_sot if v == gt_khang[-1]),
                     goi_dung=int(dung.sum()),
                     goi_dung_o_dinh=sum(1 for v in v_dung if v == gt_khang[-1])))
T = pd.DataFrame(rows)
T.to_csv(OUT / "ek_co_phan_giai.csv", index=False)
print(T.to_string(index=False))
q = T[T.cau_hoi_con_nghia]
print(f"\nthuoc ma luoi MIC co tu hai gia tri mang nhan khang: {list(q.thuoc)}")
print(f"  o bo sot cua chung: {int(q.bo_sot.sum())}, trong do o vach {int(q.bo_sot_o_vach.sum())}, "
      f"o dinh thang {int(q.bo_sot_o_dinh.sum())}")
print(f"  o goi dung cua chung: {int(q.goi_dung.sum())}, trong do o dinh thang {int(q.goi_dung_o_dinh.sum())} "
      f"({q.goi_dung_o_dinh.sum()/max(q.goi_dung.sum(),1):.4f})")
print(f"\nnam thuoc con lai chi co mot gia tri MIC mang nhan khang, nen cau 'nam o vach' la tat yeu, "
      f"khong phai phep thu.")
