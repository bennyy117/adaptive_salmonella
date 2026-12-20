"""Dot EJ: co MIC sat vach co thay duoc co sinh doi khong (dem thu hai muoi tam).

  /c/Python313/python.exe code/gr1_era/part_ej.py > results/gr1_era_20261215/part_ej_console.txt

Moi dinh nghia chep tu results/gr1_era_20261215/PREREGISTRATION_EJ.md.
"""
import re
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
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
s, _, _ = C.load()
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)

rows = []
for d in K.PRIMARY:
    y = Yi[d].dropna()
    mic = s[f"{d}_mic"]
    ids = [k for k in y.index if not np.isnan(mic.get(k, np.nan))]
    if not ids:
        continue
    luoi = sorted(set(float(mic[k]) for k in ids))
    vach = min(float(mic[k]) for k in ids if float(y[k]) > 0)
    iv = luoi.index(vach)
    sat = {vach} | ({luoi[iv - 1]} if iv > 0 else set())
    yv = np.array([float(y[k]) > 0 for k in ids])
    lu = K.rule_pred(Xi.loc[ids], CAT, d)
    sai = yv != lu
    mang = np.array([bool(ALS.get(str(k), "")) for k in ids])
    co_mic = np.array([float(mic[k]) in sat for k in ids])
    nhom = {}
    for i, k in enumerate(ids):
        nhom.setdefault(ALS.get(str(k), ""), []).append(i)
    co_sd = np.zeros(len(ids), bool)
    for al, iis in nhom.items():
        if not al:
            continue
        v = yv[iis]
        if v.any() and (~v).any():
            co_sd[iis] = True
    rows.append(dict(thuoc=d, o=len(ids), o_mang_allele=int(mang.sum()), o_sai=int(sai.sum()),
                     sat_vach="/".join(f"{v:g}" for v in sorted(sat)),
                     co_mic_bat=int(co_mic.sum()), co_mic_bat_sai=int((co_mic & sai).sum()),
                     co_sd_bat=int((co_sd & mang).sum()), co_sd_bat_sai=int((co_sd & mang & sai).sum()),
                     chi_mic=int((co_mic & sai & ~(co_sd & mang)).sum()),
                     chi_sd=int(((co_sd & mang) & sai & ~co_mic).sum()),
                     hop_bat=int((co_mic | (co_sd & mang)).sum()),
                     hop_bat_sai=int(((co_mic | (co_sd & mang)) & sai).sum())))
T = pd.DataFrame(rows)
T.to_csv(OUT / "ej_hai_co.csv", index=False)
print(T.to_string(index=False))
o = int(T.o.sum()); sai = int(T.o_sai.sum())
mic_b, mic_s = int(T.co_mic_bat.sum()), int(T.co_mic_bat_sai.sum())
sd_b, sd_s = int(T.co_sd_bat.sum()), int(T.co_sd_bat_sai.sum())
hop_b, hop_s = int(T.hop_bat.sum()), int(T.hop_bat_sai.sum())
print(f"\ngop bay thuoc: {o} o, {sai} o sai")
print(f"  co MIC sat vach : bat {mic_b} o ({mic_b/o:.4f}), trong do {mic_s} o sai, gia {mic_b/max(mic_s,1):.1f}")
print(f"  co sinh doi     : bat {sd_b} o ({sd_b/o:.4f}), trong do {sd_s} o sai, gia {sd_b/max(sd_s,1):.1f}")
print(f"  hop hai co      : bat {hop_b} o ({hop_b/o:.4f}), trong do {hop_s} o sai, gia {hop_b/max(hop_s,1):.1f}")
print(f"  o sai chi co MIC bat duoc: {int(T.chi_mic.sum())} | chi co sinh doi bat duoc: {int(T.chi_sd.sum())}")

print("=" * 30, "cham du doan")
P = [("EJ1", (mic_s < sd_s) and (mic_b <= sd_b),
      f"co MIC bat {mic_s} o sai voi ngan sach {mic_b}; co sinh doi bat {sd_s} voi ngan sach {sd_b}", 72),
     ("EJ2", mic_b / o > 0.10, f"co MIC danh dau {mic_b/o:.4f} so o, can tren 0,10", 70),
     ("EJ3", int(T.chi_mic.sum()) >= 1, f"{int(T.chi_mic.sum())} o sai chi co MIC bat duoc", 60),
     ("EJ4", hop_s - sd_s >= 3, f"hop bat hon rieng co sinh doi {hop_s - sd_s} o sai, can tu 3", 30)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
