"""Dot FD: hieu nang co di theo duong thay khong (dem thu ba muoi ba).

  /c/Python313/python.exe code/gr1_era/part_fd.py > results/gr1_era_20261220/part_fd_console.txt

Moi dinh nghia chep tu results/gr1_era_20261220/PREREGISTRATION_FD.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261220"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402
import hepdm as H    # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
tap = H.o_ngoai(ALS, nam, Xe, Ye)
rng0 = np.random.default_rng(2026)
bo = Xe.index.to_numpy().copy(); rng0.shuffle(bo)
A = list(bo[:len(bo) // 2]); B = set(bo[len(bo) // 2:])
tapB = {}
for d, (ids, yv) in tap.items():
    keep = [i for i, k in enumerate(ids) if k in B]
    if keep:
        tapB[d] = ([ids[i] for i in keep], yv[keep])
o_B = sum(len(v[0]) for v in tapB.values())
s0, n0 = H.dem_sai(Xe, tapB, K.CN.FAM_DRUG)
print(f"kho soat A: {len(A)} bo gen | tap cham B: {len(B)} bo gen, {o_B} o")
print(f"danh muc chuan tren B: {s0 + n0} o sai ({s0} bo sot, {n0} bao nham)")

CO = [100, 200, 400, 600, 800, 1000, 1259]
LAN = 20
rng = np.random.default_rng(34)
rows = []; chi_tiet = []
for n in CO:
    sai = []; bo_hera = 0; khac = 0
    for _ in range(LAN):
        mau = rng.choice(A, size=n, replace=False)
        cat = K.revise(K.audit(Xe.loc[mau], Ye.loc[mau], K.CN.FAM_DRUG), K.CN.FAM_DRUG)
        s1, n1 = H.dem_sai(Xe, tapB, cat)
        sai.append(s1 + n1)
        hera = "blaHERA" not in cat["AXO"]
        bo_hera += int(hera)
        # cap khac voi danh muc chuan, ngoai (AXO, blaHERA)
        kh = set()
        for d in K.PRIMARY:
            a = set(f for f in K.CN.FAM_DRUG[d] if f in Xe.columns)
            b = set(f for f in cat[d] if f in Xe.columns)
            kh |= {(d, f) for f in (a ^ b)}
        kh -= {("AXO", "blaHERA")}
        khac += int(bool(kh))
        chi_tiet.append(dict(co_mau=n, o_sai=s1 + n1, bo_blaHERA=hera, co_cap_khac=bool(kh),
                             cap_khac="/".join(f"{d}:{f}" for d, f in sorted(kh))))
    sai = np.array(sai)
    rows.append(dict(co_mau=n, trung_vi=float(np.median(sai)), p10=float(np.quantile(sai, 0.1)),
                     p90=float(np.quantile(sai, 0.9)), tot_nhat=int(sai.min()), xau_nhat=int(sai.max()),
                     so_lan_cai_thien=int((sai < s0 + n0).sum()), so_lan_xau_di=int((sai > s0 + n0).sum()),
                     so_lan_bo_blaHERA=bo_hera, so_lan_co_cap_khac=khac))
T = pd.DataFrame(rows)
T.to_csv(OUT / "fd_duong_hieu_nang.csv", index=False)
pd.DataFrame(chi_tiet).to_csv(OUT / "fd_tung_lan.csv", index=False)
print("\n" + T.to_string(index=False))
nho = T[T.co_mau <= 400]
lon = T[T.co_mau == 1259].iloc[0]
CT = pd.DataFrame(chi_tiet)
khop = bool(((CT.o_sai < s0 + n0) == CT.bo_blaHERA).all())
print(f"\nmoi lan cai thien deu trung voi lan bo blaHERA: {khop}")
print(f"so lan co cap khac ngoai (AXO, blaHERA): {int(CT.co_cap_khac.sum())} tren {len(CT)}")
if int(CT.co_cap_khac.sum()):
    print(CT[CT.co_cap_khac].cap_khac.value_counts().to_string())

print("=" * 30, "cham du doan")
P = [("FD1", bool((nho.trung_vi == s0 + n0).all()), f"trung vi o cac co den 400: {list(nho.trung_vi)}", 72),
     ("FD2", lon.so_lan_cai_thien < LAN / 2, f"co lon nhat: {int(lon.so_lan_cai_thien)}/{LAN} lan cai thien", 60),
     ("FD3", khop, "moi lan cai thien deu la lan bo (AXO, blaHERA) va chi the", 65),
     ("FD4", int(T.so_lan_xau_di.sum()) == 0, f"so lan xau di: {int(T.so_lan_xau_di.sum())}", 50)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
