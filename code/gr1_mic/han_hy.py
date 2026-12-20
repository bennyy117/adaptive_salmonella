"""Dot HAN, phan 2: chay lai dot HY (giai thua hai nhan hai) voi MOT nhan khang chon truoc.

Chot truoc o results/mic_nhan_dung_mo_hinh_20270222/PREREGISTRATION_HAN.md. KHONG doi sau khi chay.

Chep nguyen than chay_hy.py; chi khac (1) nhan khang lay tu `hah_kha_thi.nhan_khang` theo --nhan,
(2) luu moi ma tran xac suat, diem lech va trong so de verify_han.py tinh lai doc lap, (3) chi chay
bay thuoc co nguong (dot HY vot moi thuoc khong nguong o nhanh can bang lop). Voi --nhan quy_uoc tep
nay phai cho LAI DUNG results/mic_giai_thua_20270211/hy_theo_o.csv. Voi --nhan kiem_duyet, trong so
can bang lop (nhanh 01, 11) VA phep cham deu doi theo nhan dung.

  /c/Python313/python.exe code/gr1_mic/han_hy.py --nhan kiem_duyet --thuoc "..." --phan 1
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
import chay_ho as O                                     # noqa: E402
import conformal_trong_so as W                          # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402
import mo_hinh_thu_tu_w as TW                           # noqa: E402
from hah_kha_thi import nhan_khang                      # noqa: E402

OUT = ROOT / "results/mic_nhan_dung_mo_hinh_20270222"
ALPHA = 0.10


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    o, luu = [], {}
    for ab in [a for a in args.thuoc.split(";") if a]:
        smax, rmin = H.CLSI[ab]
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1,
                        np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        K = len(lv)
        cx = kind == 0
        y = nhan_khang(t, kind, rmin, args.nhan)
        sero = g.serovar.values
        t0 = time.time()
        for cham in sorted(set(sero)):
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
            k0 = f"{ab}|{cham}"
            hong = False

            def khop(ii, cb):
                if cb:
                    return TW.fit_w(Xg[ii], j[ii], kind[ii], K, lam=1.0,
                                    w=TW.trong_so_can_bang(y[ii]))
                return TT.fit(Xg[ii], j[ii], kind[ii], K, lam=1.0)

            for lop, cb in [(0, False), (1, True)]:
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
                tap = np.zeros((len(ite), K), bool)
                for ii in range(len(ite)):
                    tap[ii] = Pte[ii] >= 1.0 - W.nguong_co_trong_so(s2, wc, wt[ii], ALPHA)
                U = np.zeros(len(ite_all), int)
                for ii in range(len(ite_all)):
                    q1 = W.nguong_co_trong_so(s1, wc, wtL[ii], ALPHA)
                    U[ii] = O.can_tren(PteL[ii:ii + 1], q1)[0]
                ghi(r, f"1{lop}", tap, U, lv, j, kind, ite, ite_all, y, smax, K)
                th2, be2 = khop(ipt_s, cb)
                _, _, Phc = TT.predict_grid(th2, be2, Xg[ihc_s], lv)
                q2 = O.nguong(1.0 - I.khoi_quan_sat(Phc, j[ihc_s], kind[ihc_s]))
                q1b = O.nguong(O.khoi_duoi(Phc, j[ihc_s]))
                _, _, PteA = TT.predict_grid(th2, be2, Xg[ite], lv)
                _, _, PteAL = TT.predict_grid(th2, be2, Xg[ite_all], lv)
                U0 = O.can_tren(PteAL, q1b)
                ghi(r, f"0{lop}", PteA >= 1.0 - q2, U0, lv, j, kind, ite, ite_all, y, smax, K)
                for ten, v in dict(s2=s2, s1=s1, wc=wc, wt=wt, wtL=wtL, Pte=Pte, PteL=PteL,
                                   PteA=PteA, PteAL=PteAL, q2=np.array([q2]),
                                   q1b=np.array([q1b])).items():
                    luu[f"{k0}|{lop}|{ten}"] = v
            if not hong:
                o.append(r)
            print(f"  {ab[:24]:24s} {cham:12s} xong ({time.time() - t0:.0f}s)", flush=True)
            pd.DataFrame(o).to_csv(OUT / f"hy_{args.nhan}_phan{args.phan}.csv", index=False)
        np.savez_compressed(OUT / f"hy_{args.nhan}_du_doan_phan{args.phan}.npz", **luu)
    pd.DataFrame(o).to_csv(OUT / f"hy_{args.nhan}_phan{args.phan}.csv", index=False)
    np.savez_compressed(OUT / f"hy_{args.nhan}_du_doan_phan{args.phan}.npz", **luu)
    print(f"xong {len(o)} o", flush=True)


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
    ap.add_argument("--nhan", required=True, choices=["quy_uoc", "kiem_duyet"])
    ap.add_argument("--thuoc", required=True)
    ap.add_argument("--phan", required=True)
    main(ap.parse_args())
