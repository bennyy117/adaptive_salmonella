"""Dot HAL, buoc 3: chay bon nhanh tren serovar moi va doi chung, nhan khang dung CLSI.

Chot truoc o results/mic_ghep_ngoai_20270222/PREREGISTRATION_HAL.md. KHONG doi tep nay sau khi chay.

  R   duong ong khuyen nghi BoDuDoanMIC, khop lai voi nhan hah_kha_thi.nhan_khang(..., "kiem_duyet")
  S   chia doi chuan nhu HAG (hat MD5 "thuoc|HAG"), khong dung nhan khi khop
  quy tac va phep ghep duoc tinh tu cot mang_allele (bien the B) va can tren cua R, trong hal_cham.py

Lo bo gen (nhom x thuoc) giu dung thu tu dong nhu HAG, vi trong so ti so mat do tinh tren ca lo.

  OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 /c/Python313/python.exe code/gr1_mic/hal_chay.py \
      > results/mic_ghep_ngoai_20270222/hal_chay.log 2>&1
"""
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import bo_du_doan_mic as BD                              # noqa: E402
import chay_hc as H                                      # noqa: E402
import hag_chay as HC                                    # noqa: E402
import hah_kha_thi as HH                                 # noqa: E402
import hal_dem as HD                                     # noqa: E402

OUT = ROOT / "results/mic_ghep_ngoai_20270222"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"


def khop_R_dung(Xtr, g, ab):
    kind = HC.kieu(g.sign.values)
    khang = HH.nhan_khang(g.t.values, kind, H.CLSI[ab][1], "kiem_duyet").astype(int)
    m = BD.BoDuDoanMIC(alpha=HC.ALPHA, can_bang=True, cheo_dong=True, trong_so=True)
    return m.fit(Xtr, g.t.values, g.sign.values, g.serovar.values, khang=khang), int(khang.sum())


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    lab, _ = HC.huan_luyen(None)
    F = pd.read_csv(HAG / "hag_dac_trung_P1a.csv", dtype={"genome_id": str}).set_index("genome_id")
    M = HD.gan_nhan(HD.du_lieu_test())
    cap, co = [], []
    for ab in HD.BAY:
        t0 = time.time()
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xtr = F.loc[g.genome_id].values.astype(float)
        mR, nk = khop_R_dung(Xtr, g, ab)
        mS = HC.ChiaChuan().fit(Xtr, g.t.values, g.sign.values, ab)
        co.append(dict(thuoc=ab, n_huan_luyen=len(g), khang_huan_luyen=nk, da_can_bang=mR.da_can_bang,
                       da_cheo_dong=mR.da_cheo_dong, so_muc=len(mR.muc_)))
        for (tap, s), d in M[M.antibiotic == ab].groupby(["tap", "nhom"], sort=False):
            Xte = F.loc[d.genome_id].values.astype(float)
            UR, US = mR.can_tren(Xte), mS.can_tren(Xte)
            kind = d.kind.values
            cx = kind == 0
            pR, pS, wR, wS = (np.full(len(d), np.nan) for _ in range(4))
            if cx.sum():
                K = len(mR.muc_)
                jt = np.clip(np.searchsorted(mR.muc_, d.t.values, side="left"), 0, K - 1)
                tR, tS = mR.tap_du_doan(Xte[cx]), mS.tap_du_doan(Xte[cx])
                ii = np.arange(int(cx.sum()))
                pR[cx], pS[cx] = tR[ii, jt[cx]], tS[ii, jt[cx]]
                wR[cx], wS[cx] = tR.sum(axis=1), tS.sum(axis=1)
            cap.append(pd.DataFrame(dict(
                tap=tap, nhom=s, thuoc=ab, genome_id=d.genome_id.values, t=d.t.values,
                sign=d.sign.values, kind=kind, khang=d.khang.values, khang_cu=d.khang_cu.values,
                mang_allele=d.mang_allele.values, log2_S=d.log2_S.values,
                muc_tren_R=mR.muc_[UR], muc_tren_S=mS.muc_[US], phu_R=pR, phu_S=pS, rong_R=wR,
                rong_S=wS, muc_cao_nhat=mR.muc_[-1], so_muc=len(mR.muc_))))
        print(f"  {ab[:28]:28s} khang huan luyen {nk} can_bang={mR.da_can_bang} "
              f"cheo_dong={mR.da_cheo_dong} luoi={list(mR.muc_)} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.concat(cap, ignore_index=True)
    T["chac_R"] = (T.muc_tren_R <= T.log2_S).astype(int)
    T["chac_S"] = (T.muc_tren_S <= T.log2_S).astype(int)
    T["chac_quy_tac"] = (T.mang_allele == 0).astype(int)
    T["chac_ghep"] = (T.chac_R & T.chac_quy_tac).astype(int)
    T.to_csv(OUT / "hal_theo_bo_gen.csv", index=False)
    pd.DataFrame(co).to_csv(OUT / "hal_co_khop.csv", index=False)
    print(f"da ghi hal_theo_bo_gen.csv ({len(T)} dong) va hal_co_khop.csv", flush=True)


if __name__ == "__main__":
    main()
