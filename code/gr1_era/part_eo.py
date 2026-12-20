"""Dot EO: dai trung gian co phai cho phep do khong dung yen khong (dem thu hai muoi chin).

  /c/Python313/python.exe code/gr1_era/part_eo.py > results/gr1_era_20261216/part_eo_console.txt

Moi dinh nghia chep tu results/gr1_era_20261216/PREREGISTRATION_EO.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261216"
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
Xi, _, _, _ = K.load_internal()
NHOM = {}
for k in Xi.index:
    NHOM.setdefault(ALS.get(str(k), ""), []).append(k)

rows = []
for d in K.PRIMARY:
    cl = s[f"{d}_c"].loc[Xi.index]
    cap = lech = cap_i = lech_i = 0
    for al, ks in NHOM.items():
        ks2 = [k for k in ks if cl.get(k) in ("S", "I", "R")]
        if len(ks2) < 2:
            continue
        v = [cl[k] for k in ks2]
        c = pd.Series(v).value_counts().to_dict()
        n = len(ks2)
        cap += n * (n - 1) // 2
        lech += (n * (n - 1) // 2) - sum(m * (m - 1) // 2 for m in c.values())
        ni = c.get("I", 0)
        cap_i += ni * (n - ni) + ni * (ni - 1) // 2
        lech_i += ni * (n - ni)        # cap co mot ben I va mot ben khac lop deu la cap lech
    rows.append(dict(thuoc=d, o_trung_gian=int((cl == "I").sum()), cap=cap, cap_lech=lech,
                     cap_co_trung_gian=cap_i, cap_lech_co_trung_gian=lech_i,
                     ti_le_lech=lech / max(cap, 1),
                     ti_le_co_tg_trong_cap_lech=lech_i / max(lech, 1),
                     ti_le_co_tg_trong_moi_cap=cap_i / max(cap, 1)))
T = pd.DataFrame(rows)
T.round(6).to_csv(OUT / "eo_dai_trung_gian.csv", index=False)
print(T.round(5).to_string(index=False))
co = T[T.o_trung_gian > 0]
L = int(co.cap_lech.sum()); Ci = int(co.cap_co_trung_gian.sum()); Li = int(co.cap_lech_co_trung_gian.sum())
Ct = int(co.cap.sum())
print(f"\ngop bon thuoc co o trung gian: {Ct} cap, {L} cap lech ba lop")
print(f"  cap co trung gian trong nhom cap lech: {Li}/{L} = {Li/L:.4f}")
print(f"  cap co trung gian trong toan bo cap  : {Ci}/{Ct} = {Ci/Ct:.4f}")
aug = T[T.thuoc == "AUG"].iloc[0]
print(f"  rieng AUG: {int(aug.cap_lech)} cap lech, trong do {int(aug.cap_lech_co_trung_gian)} co trung gian "
      f"({aug.ti_le_co_tg_trong_cap_lech:.4f})")
# ti le lech cua cap co trung gian so voi cap ca hai ben deu co nhan
lech_sr = L - Li; cap_sr = Ct - Ci
print(f"  ti le lech cua cap CO trung gian: {Li/max(Ci,1):.4f} | cua cap ca hai ben S hoac R: {lech_sr/max(cap_sr,1):.4f}")
giam = 1 - (lech_sr / max(cap_sr, 1)) / (L / max(Ct, 1))
print(f"  bo han o trung gian thi ti le lech chung giam {giam:.4f} tuong doi")

print("=" * 30, "cham du doan")
P = [("EO1", Li / L > Ci / Ct, f"cap co trung gian: {Li/L:.4f} trong cap lech so voi {Ci/Ct:.4f} trong moi cap", 75),
     ("EO2", aug.ti_le_co_tg_trong_cap_lech > 0.30,
      f"AUG {aug.ti_le_co_tg_trong_cap_lech:.4f} cap lech co trung gian, can tren 0,30", 65),
     ("EO3", (Li / max(Ci, 1)) > (lech_sr / max(cap_sr, 1)),
      f"ti le lech {Li/max(Ci,1):.4f} so voi {lech_sr/max(cap_sr,1):.4f}", 60),
     ("EO4", giam < 0.10, f"bo o trung gian lam ti le lech giam {giam:.4f} tuong doi, can duoi 0,10", 50)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
