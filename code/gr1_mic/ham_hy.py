"""Dot HAM: ban sao cua chay_hy.py, CHI DOI NHAN KHANG sang nhan dung theo CLSI cho quan sat kiem duyet.

Nhan cu `t >= log2(R)` goi "> R/2" la khong khang (227 sulfisoxazole, 10 cefoxitin). Nhan moi lay
`nhan_khang(t, kind, rmin, "kiem_duyet")` tu hah_kha_thi.py. Moi dong khac giu nguyen; trong so lop
van tinh lai tu nhan trong tung tap con nhu ban goc. Chot truoc o
results/mic_nhan_dung_20270222/PREREGISTRATION_HAM.md.

  OMP_NUM_THREADS=3 /c/Python313/python.exe code/gr1_mic/ham_hy.py --out results/mic_nhan_dung_20270222

Ghi chu cua ban goc giu nguyen ben duoi.
Dot HY: hai kieu hong co that su tach roi khong. Thiet ke giai thua hai nhan hai.

Chot truoc o results/mic_giai_thua_20270211/PREREGISTRATION_HY.md. KHONG doi sau khi chay.

Yeu to DONG : hieu chuan chia doi chuan  <->  gop cheo dong CONG trong so (nhanh D cua HT)
Yeu to LOP  : ham hop ly khong trong so  <->  ham hop ly co trong so can bang (nhanh B cua HS)

Bon nhanh: 00, 01, 10, 11. Hai ket cuc: do phu hai phia, va ti le bo sot duoi can tren mot phia.

  /c/Python313/python.exe code/gr1_mic/chay_hy.py --out results/mic_giai_thua_20270211
"""
from pathlib import Path
import argparse
import hashlib
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import chay_hi as I                                     # noqa: E402
import hah_kha_thi as HK                                # noqa: E402
import chay_ho as O                                     # noqa: E402
import conformal_trong_so as W                          # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402
import mo_hinh_thu_tu_w as TW                           # noqa: E402

ALPHA = 0.10


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    THUOC = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    o = []
    for ab in THUOC:
        smax, rmin = H.CLSI.get(ab, (None, None))
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1,
                        np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        K = len(lv)
        cx = kind == 0
        y = HK.nhan_khang(t, kind, rmin, "kiem_duyet") if rmin else np.zeros(len(t), int)
        sero = g.serovar.values
        t0 = time.time()
        for cham in sorted(set(sero)):
            # Hai ket cuc dung HAI dan so test khac nhau, dung nhu cac dot truoc:
            #   do phu hai phia  -> chi quan sat DO CHINH XAC (nhu HI, HK, HR, HT)
            #   ti le bo sot     -> TOAN BO tap test (nhu HQ, HS, HU), vi quan sat bi kiem duyet
            #                       chinh la noi ca khang nam, va bo chung di xoa 79,5% ca khang.
            # Lan chay dau em dung dan so do chinh xac cho CA HAI, va quy tac doc nhat quan trong da
            # bat duoc: bo sot cua nhanh 01 lech 0,0133 so voi dot HS, va n_khang tut tu 132 xuong 49
            # o cefoxitin. Tep cu giu lai voi ten hy_theo_o_LOI_TAP_TEST.csv.
            te = (sero == cham) & cx
            te_all = sero == cham
            if te.sum() < 20:
                continue
            ite = np.flatnonzero(te)
            ite_all = np.flatnonzero(te_all)
            T = sorted(set(sero) - {cham})
            itr = np.flatnonzero(sero != cham)
            if len(itr) < 120 or len(np.unique(j[itr])) < 2:
                continue
            rng = np.random.default_rng(
                int(hashlib.md5(f"{ab}|{cham}".encode()).hexdigest()[:8], 16))
            kho = np.flatnonzero((sero != cham) & cx)
            nk = max(40, int(0.25 * len(kho)))
            if nk >= len(kho) - 80:
                continue
            ihc_s = rng.choice(kho, size=nk, replace=False)
            ipt_s = np.setdiff1d(itr, ihc_s)
            if len(ipt_s) < 80 or len(np.unique(j[ipt_s])) < 2:
                continue
            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()), n_te_all=int(te_all.sum()),
                     n_khang=int(y[ite_all].sum()), so_muc=K)
            hong = False

            def khop(ii, cb):
                if cb:
                    return TW.fit_w(Xg[ii], j[ii], kind[ii], K, lam=1.0,
                                    w=TW.trong_so_can_bang(y[ii]))
                return TT.fit(Xg[ii], j[ii], kind[ii], K, lam=1.0)

            for lop, cb in [(0, False), (1, True)]:
                if cb and rmin is None:
                    hong = True
                    break
                # --- diem lech cheo dong, ca hai kieu diem ---
                d2, d1, idx, nd = [], [], [], 0
                for tt in T:
                    ihc = np.flatnonzero((sero == tt) & cx)
                    ipt = np.flatnonzero((sero != cham) & (sero != tt))
                    if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                        continue
                    th, be = khop(ipt, cb)
                    _, _, P = TT.predict_grid(th, be, Xg[ihc], lv)
                    d2.append(1.0 - I.khoi_quan_sat(P, j[ihc], kind[ihc]))
                    d1.append(O.khoi_duoi(P, j[ihc]))
                    idx.append(ihc)
                    nd += 1
                if nd < 5 or sum(len(x) for x in d2) < 100:
                    hong = True
                    break
                s2, s1 = np.concatenate(d2), np.concatenate(d1)
                i_cheo = np.concatenate(idx)
                th, be = khop(itr, cb)
                _, _, Pte = TT.predict_grid(th, be, Xg[ite], lv)
                _, _, PteL = TT.predict_grid(th, be, Xg[ite_all], lv)
                wc, wt = W.ti_so_mat_do(Xg[i_cheo], Xg[ite], seed=4)
                _, wtL = W.ti_so_mat_do(Xg[i_cheo], Xg[ite_all], seed=4)
                # --- nhanh 1x: gop cheo dong CONG trong so ---
                tap = np.zeros((len(ite), K), bool)
                for ii in range(len(ite)):
                    tap[ii] = Pte[ii] >= 1.0 - W.nguong_co_trong_so(s2, wc, wt[ii], ALPHA)
                U = np.zeros(len(ite_all), int)
                for ii in range(len(ite_all)):
                    q1 = W.nguong_co_trong_so(s1, wc, wtL[ii], ALPHA)
                    U[ii] = O.can_tren(PteL[ii:ii + 1], q1)[0]
                ghi(r, f"1{lop}", tap, U, lv, j, kind, ite, ite_all, y, smax, K)
                # --- nhanh 0x: chia doi chuan, cung ham muc tieu ---
                th2, be2 = khop(ipt_s, cb)
                _, _, Phc = TT.predict_grid(th2, be2, Xg[ihc_s], lv)
                q2 = O.nguong(1.0 - I.khoi_quan_sat(Phc, j[ihc_s], kind[ihc_s]))
                q1b = O.nguong(O.khoi_duoi(Phc, j[ihc_s]))
                _, _, PteA = TT.predict_grid(th2, be2, Xg[ite], lv)
                _, _, PteAL = TT.predict_grid(th2, be2, Xg[ite_all], lv)
                ghi(r, f"0{lop}", PteA >= 1.0 - q2, O.can_tren(PteAL, q1b),
                    lv, j, kind, ite, ite_all, y, smax, K)
            if not hong:
                o.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(o).to_csv(out / "hy_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hy_theo_o.csv'}  ({len(o)} o)")


def ghi(r, nhan, tap, U, lv, j, kind, ite, ite_all, y, smax, K):
    """Do phu tinh tren `ite` (do chinh xac); phep quyet dinh tinh tren `ite_all` (toan bo)."""
    n = np.arange(len(ite))
    r[f"phu_{nhan}"] = float(tap[n, j[ite]].mean())
    r[f"rong_{nhan}"] = float(tap.sum(axis=1).mean())
    r[f"vd_{nhan}"] = float((tap.sum(axis=1) >= K).mean())
    if smax is not None:
        cn = lv[U] <= np.log2(smax)
        r[f"chac_{nhan}"] = float(cn.mean())
        r[f"bo_sot_{nhan}"] = (float((cn & (y[ite_all] == 1)).sum() / y[ite_all].sum())
                               if y[ite_all].sum() >= 5 else np.nan)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_nhan_dung_20270222")
    main(ap.parse_args())
