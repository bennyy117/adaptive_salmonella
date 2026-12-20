"""HAU NGHIEM: xac suat de 13 bo gen trong bo SRR3664702 toi 714 khop serovar ghi cua luot ke tiep 13 tren 13 (vong) neu bo gen duoc gan ngau nhien
cho cac luot trong cung bo (hoan vi), va neu kieu bo gen duoc lay theo tan so serovar cua cua so rong hon.

  /c/Python313/python.exe -P code/gr1_era/part_xoay_hoan_vi.py > results/lech_mot_20261229/part_xoay_hoan_vi_console.txt
"""
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
ghi = ["Infantis", "IIIa", "Heidelberg", "Typhimurium", "Enteritidis", "Heidelberg", "IIIa", "IIIa", "Enteritidis", "Saintpaul", "Enteritidis",
       "Kentucky", "Heidelberg"]
gen = ["IIIa", "Heidelberg", "Typhimurium", "Enteritidis", "Heidelberg", "IIIa", "IIIa", "Enteritidis", "Saintpaul", "Enteritidis", "Kentucky",
       "Heidelberg", "Infantis"]
n = len(ghi)
obs_ke = sum(gen[i] == ghi[(i + 1) % n] for i in range(n)); obs_chinh = sum(gen[i] == ghi[i] for i in range(n))
print(f"quan sat: khop ban ghi ke tiep (vong) {obs_ke}/13, khop chinh no {obs_chinh}/13")
rng = np.random.default_rng(2026)
g = np.array(gen); h = np.array(ghi); h1 = np.roll(h, -1)
R = 200_000
dem = np.zeros(R, dtype=int)
for r in range(R):
    p = rng.permutation(g)
    dem[r] = int((p == h1).sum())
print(f"hoan vi bo gen trong bo ({R} lan): khop ke tiep trung binh {dem.mean():.2f}, lon nhat {dem.max()}, so lan dat tu {obs_ke}: {int((dem >= obs_ke).sum())}")
# xac suat chinh xac theo tan so: moi bo gen khop ban ghi ke tiep voi xac suat bang tan so serovar ghi trong cua so 590.12870 toi 590.12930
W = pd.read_csv(ROOT / "results/lech_mot_20261229/fw_cua_so.csv", dtype=str)
W = W[W.bo_gen != "590.12643"]
def ch(x):
    x = str(x)
    return "IIIa" if "IIIa" in x else ("Typhimurium" if "Typhimurium" in x else x)
f = Counter(ch(x) for x in W.ghi)
tong = sum(f.values())
p_each = [f[ghi[(i + 1) % n]] / tong for i in range(n)]
print("tan so serovar ghi trong cua so:", {k: round(v / tong, 3) for k, v in f.most_common()})
print(f"tich xac suat (mo hinh doc lap theo tan so cua so): {np.prod(p_each):.3e}")
