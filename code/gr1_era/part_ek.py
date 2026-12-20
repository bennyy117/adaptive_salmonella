"""Dot EK: o luat goi sai nam o dau tren thang MIC (dem thu hai muoi tam).

  /c/Python313/python.exe code/gr1_era/part_ek.py > results/gr1_era_20261215/part_ek_console.txt

Moi dinh nghia chep tu results/gr1_era_20261215/PREREGISTRATION_EK.md.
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

rows = []; o_sot = []; o_dung = []; o_nham = []; o_sach = []
for d in K.PRIMARY:
    y = Yi[d].dropna(); mic = s[f"{d}_mic"]
    ids = [k for k in y.index if not np.isnan(mic.get(k, np.nan))]
    luoi = sorted(set(float(mic[k]) for k in ids)); hang = {v: i for i, v in enumerate(luoi)}
    yv = np.array([float(y[k]) > 0 for k in ids]); lu = K.rule_pred(Xi.loc[ids], CAT, d)
    h = np.array([hang[float(mic[k])] for k in ids])
    vach = min(float(mic[k]) for k in ids if float(y[k]) > 0)
    cao_s = max([float(mic[k]) for k in ids if not (float(y[k]) > 0)], default=np.nan)
    sot = yv & ~lu; dung = yv & lu; nham = (~yv) & lu; sach = ~yv
    o_sot += list(h[sot]); o_dung += list(h[dung])
    o_nham += [float(mic[k]) == cao_s for k, f in zip(ids, nham) if f]
    o_sach += [float(mic[k]) == cao_s for k, f in zip(ids, sach) if f]
    rows.append(dict(thuoc=d, luoi="/".join(f"{v:g}" for v in luoi), vach=vach, mic_khong_khang_cao_nhat=cao_s,
                     bo_sot=int(sot.sum()), tv_hang_bo_sot=float(np.median(h[sot])) if sot.any() else np.nan,
                     goi_dung=int(dung.sum()), tv_hang_goi_dung=float(np.median(h[dung])) if dung.any() else np.nan,
                     bo_sot_o_vach=int(sum(1 for k, f in zip(ids, sot) if f and float(mic[k]) == vach)),
                     bao_nham=int(nham.sum())))
T = pd.DataFrame(rows)
T.to_csv(OUT / "ek_thang_mic.csv", index=False)
print(T.round(3).to_string(index=False))
tv_sot, tv_dung = float(np.median(o_sot)), float(np.median(o_dung))
tai_vach = int(T.bo_sot_o_vach.sum()); tong_sot = int(T.bo_sot.sum())
du = T[T.bo_sot >= 5]
thap = int((du.tv_hang_bo_sot < du.tv_hang_goi_dung).sum())
p_nham = float(np.mean(o_nham)) if o_nham else float("nan")
p_sach = float(np.mean(o_sach)) if o_sach else float("nan")
print(f"\ngop bay thuoc: {tong_sot} o bo sot (trung vi hang {tv_sot:.1f}), "
      f"{int(T.goi_dung.sum())} o goi dung (trung vi hang {tv_dung:.1f})")
print(f"  o bo sot nam dung o vach khang: {tai_vach} tren {tong_sot} = {tai_vach/tong_sot:.4f}")
print(f"  thuoc du 5 o bo sot de cham rieng: {list(du.thuoc)}; so thuoc co trung vi bo sot thap hon: {thap}")
print(f"  o bao nham nam o gia tri khong khang cao nhat: {p_nham:.4f} ({len(o_nham)} o) | "
      f"moi o khong khang: {p_sach:.4f} ({len(o_sach)} o)")

print("=" * 30, "cham du doan")
P = [("EK1", tv_sot < tv_dung, f"trung vi hang bo sot {tv_sot:.1f} so voi goi dung {tv_dung:.1f}", 78),
     ("EK2", tai_vach / tong_sot > 0.5, f"{tai_vach}/{tong_sot} = {tai_vach/tong_sot:.4f} o bo sot nam o vach", 62),
     ("EK3", thap >= 3, f"{thap} tren {len(du)} thuoc du 5 o co trung vi bo sot thap hon", 65),
     ("EK4", p_nham > p_sach, f"bao nham {p_nham:.4f} so voi moi o khong khang {p_sach:.4f}", 55)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
