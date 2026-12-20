"""Phan lam sau cua dot EJ: so hai co o DUNG cung mot ngan sach.

  /c/Python313/python.exe code/gr1_era/part_ej_cung_ngan_sach.py > results/gr1_era_20261215/part_ej_cung_ngan_sach_console.txt

Phan nay KHONG nam trong ban chot truoc. Ban chot viet "o ngan sach khong lon hon", va co MIC
hoa ra bat rong gap bay muoi lan nen phep so tho khong tra loi duoc cau hoi that. Phan nay rut
co MIC xuong dung ngan sach cua co sinh doi bang cach boc ngau nhien, khong dung thu tu tu dat ra.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261215"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
T = pd.read_csv(OUT / "ej_hai_co.csv")
n_mic, s_mic = int(T.co_mic_bat.sum()), int(T.co_mic_bat_sai.sum())
n_sd, s_sd = int(T.co_sd_bat.sum()), int(T.co_sd_bat_sai.sum())
print(f"co MIC sat vach: {n_mic} o danh dau, {s_mic} o sai | co sinh doi: {n_sd} o danh dau, {s_sd} o sai")

rng = np.random.default_rng(42)
tui = np.zeros(n_mic, int); tui[:s_mic] = 1
boc = np.array([tui[rng.choice(n_mic, n_sd, replace=False)].sum() for _ in range(5000)])
print(f"\nboc ngau nhien {n_sd} o tu {n_mic} o co MIC danh dau, 5000 lan:")
print(f"  trung binh bat duoc {boc.mean():.3f} o sai | trung vi {np.median(boc):.0f} | "
      f"phan vi 95 {np.quantile(boc, 0.95):.0f} | lan bat duoc tu {s_sd} o sai tro len: {int((boc >= s_sd).sum())}")
print(f"  co sinh doi bat {s_sd} o sai o cung ngan sach {n_sd}")
can = n_mic * s_sd / s_mic
print(f"\nmuon bat duoc {s_sd} o sai, co MIC can chung {can:.0f} lan do lai, tuc gap {can/n_sd:.0f} lan co sinh doi")
for _, r in T.iterrows():
    print(f"  {r.thuoc}: co MIC danh dau {r.co_mic_bat}/{r.o} = {r.co_mic_bat/r.o:.3f} so o "
          f"(luoi sat vach {r.sat_vach})")

gia_rut = n_sd / boc.mean()
print(f"\ngia cua co MIC khi rut xuong dung ngan sach cua co sinh doi: {gia_rut:.1f} lan do lai moi o sai")
