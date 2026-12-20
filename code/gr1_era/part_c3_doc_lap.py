"""Hau nghiem, theo goi y cua phep soat lan hai (dem 36): cap sinh doi lech nhan dung chung bo gen, nen dem them o muc bo gen.

  /c/Python313/python.exe -P code/gr1_era/part_c3_doc_lap.py > results/doc_tho_20261224/part_c3_doc_lap_console.txt

Cung du lieu, cung dinh nghia sinh doi (cung tap allele, noi bo mot serovar) va cung nhan nhu mo_hinh_nhieu.py; chi o co nhan (khong trung gian).
Voi moi bo gen o phia it hon cua mot nhom sinh doi lech nhan, lay khoang cach MIC (lan nhan doi) toi sinh doi GAN NHAT mang nhan kia.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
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
nhom = {}
for k in Xi.index:
    nhom.setdefault(ALS.get(str(k), ""), []).append(k)
rows = []
for d in K.PRIMARY:
    y = Yi[d].dropna(); mic = s[f"{d}_mic"]; cl = s[f"{d}_c"]
    so_cap = 0; R_set, S_set = set(), set(); kc_min = []
    for al, ks in nhom.items():
        ks2 = [k for k in ks if k in y.index and not np.isnan(mic.get(k, np.nan)) and cl.get(k) in ("S", "R")]
        R = [k for k in ks2 if cl[k] == "R"]; S_ = [k for k in ks2 if cl[k] == "S"]
        if not R or not S_:
            continue
        so_cap += len(R) * len(S_); R_set |= set(R); S_set |= set(S_)
        it, nhieu = (R, S_) if len(R) <= len(S_) else (S_, R)
        lm = np.log2(np.array([float(mic[k]) for k in nhieu]))
        for k in it:
            kc_min.append(float(np.min(np.abs(np.log2(float(mic[k])) - lm))))
    kc = np.array(kc_min)
    rows.append(dict(thuoc=d, cap=so_cap, bo_gen_khang=len(R_set), bo_gen_nhay=len(S_set), bo_gen_phia_it=len(kc),
                     ti_le_gan_nhat_tu_2=round(float((kc >= 2).mean()), 4) if len(kc) else np.nan))
T = pd.DataFrame(rows)
print(T.to_string(index=False))
print(f"\ngop: {int(T.cap.sum())} cap; {int(T.bo_gen_phia_it.sum())} bo gen o phia it hon cua nhom; ti le cach sinh doi gan nhat mang nhan kia "
      f"tu 2 lan nhan doi: {float((T.ti_le_gan_nhat_tu_2 * T.bo_gen_phia_it).sum() / T.bo_gen_phia_it.sum()):.4f}")

# Mo hinh nhieu o muc bo gen (tinh giai tich, them sau): moi sinh doi cung MIC that, moi lan do lech mot bac voi xac suat p moi phia.
# Bo gen phia it hon chi cach MOI sinh doi mang nhan kia tu 2 lan nhan doi khi moi sinh doi mang nhan kia deu lech ve phia xa,
# xac suat (p / (1 - p)) mu (so sinh doi phia nhieu hon). Ky vong so bo gen nhu vay = tong tren cac bo gen phia it hon.
print("\nmo hinh nhieu o muc bo gen (ky vong so bo gen phia it hon cach moi sinh doi nhan kia tu 2 lan nhan doi):")
for p in (0.025, 0.05, 0.10, 0.15):
    kv = 0.0
    for d in K.PRIMARY:
        y = Yi[d].dropna(); mic = s[f"{d}_mic"]; cl = s[f"{d}_c"]
        for al, ks in nhom.items():
            ks2 = [k for k in ks if k in y.index and not np.isnan(mic.get(k, np.nan)) and cl.get(k) in ("S", "R")]
            nR = sum(1 for k in ks2 if cl[k] == "R"); nS = len(ks2) - nR
            if nR and nS:
                it, nh = min(nR, nS), max(nR, nS)
                kv += it * (p / (1 - p)) ** nh
    print(f"  p = {p:.3f}: ky vong {kv:.3f} bo gen trong 42, quan sat 34")
