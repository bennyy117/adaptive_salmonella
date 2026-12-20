"""Dot HAN, phan 1: chay lai PHAN PHU THUOC NHAN cua hai dot mo hinh (HAB tang cuong, HAA bo ti le
odds), tren bay thuoc co nguong CLSI, voi CA HAI nhan khang: quy uoc cu va nhan dung theo CLSI.

Chot truoc o results/mic_nhan_dung_mo_hinh_20270222/PREREGISTRATION_HAN.md. KHONG doi sau khi chay.

Ca ba mo hinh (lin, tang cuong, bo ti le odds) KHONG dung nhan khang khi khop, nen chi phep cham doi.
Tep nay lap lai dung cach chon o va can tren mot phia (gop diem lech cheo dong) cua chay_hab.py va
chay_haa.py, luu ma tran xac suat va diem lech tung bo gen de verify_han.py tinh lai doc lap.
Phan hai phia (so muc) khong phu thuoc nhan nen khong chay lai.

  /c/Python313/python.exe code/gr1_mic/han_chay.py --thuoc "chloramphenicol;gentamicin" --phan 1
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
import mo_hinh_khong_ti_le as NT                        # noqa: E402
import mo_hinh_tang_cuong as TC                         # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402
from hah_kha_thi import nhan_khang                      # noqa: E402

OUT = ROOT / "results/mic_nhan_dung_mo_hinh_20270222"
NHANH = ["lin", "tc", "npo"]


def khop(nh, X, j, kind, K, lv):
    """Tra ham Z -> ma tran xac suat, va so vong (tang cuong) hoac so lan lui (bo ti le odds)."""
    if nh == "lin":
        th, be = TT.fit(X, j, kind, K, lam=1.0)
        return (lambda Z: TT.predict_grid(th, be, Z, lv)[2]), 0
    if nh == "tc":
        th, f, nv = TC.fit_tang_cuong(X, j, kind, K, lam=1.0)
        return (lambda Z: TC.du_doan(th, f, Z, lv)[2]), nv
    mo = NT.fit_khong_ti_le(X, j, kind, K)
    return (lambda Z: NT.du_doan(mo, Z, lv)[2]), NT.so_lui(mo)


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
        kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        K = len(lv)
        cx = kind == 0
        y_cu = nhan_khang(t, kind, rmin, "quy_uoc")
        y_dung = nhan_khang(t, kind, rmin, "kiem_duyet")
        sero = g.serovar.values
        t0 = time.time()
        for cham in sorted(set(sero)):
            # ---------------- chon o, y het chay_hab va chay_haa ----------------
            te = (sero == cham) & cx
            te_all = sero == cham
            if te.sum() < 20:
                continue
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
            cl = []
            for tt in T:
                ihc = np.flatnonzero((sero == tt) & cx)
                ipt = np.flatnonzero((sero != cham) & (sero != tt))
                if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                    continue
                cl.append((tt, ihc, ipt))
            if len(cl) < 5 or sum(len(c[1]) for c in cl) < 100:
                continue
            yc, yd = y_cu[ite_all], y_dung[ite_all]
            r = dict(thuoc=ab, cham=cham, n_te_all=len(ite_all), n_khang=int(yc.sum()),
                     n_khang_dung=int(yd.sum()), so_muc=K)
            k0 = f"{ab}|{cham}"
            for nh in NHANH:
                f, so = khop(nh, Xg[itr], j[itr], kind[itr], K, lv)
                PteL = f(Xg[ite_all])
                d1 = []
                for tt, ihc, ipt in cl:
                    f2, _ = khop(nh, Xg[ipt], j[ipt], kind[ipt], K, lv)
                    d1.append(O.khoi_duoi(f2(Xg[ihc]), j[ihc]))
                D1 = np.concatenate(d1)
                U = O.can_tren(PteL, O.nguong(D1))
                cn = lv[U] <= np.log2(smax)
                r[f"so_{nh}"] = so
                r[f"vd1_{nh}"] = float((U >= K - 1).mean())
                r[f"chac_{nh}"] = float(cn.mean())
                r[f"bo_sot_{nh}"] = (float((cn & (yc == 1)).sum() / yc.sum()) if yc.sum() >= 5
                                     else np.nan)
                r[f"bo_sot_dung_{nh}"] = (float((cn & (yd == 1)).sum() / yd.sum()) if yd.sum() >= 5
                                          else np.nan)
                luu[f"{k0}|{nh}|P"], luu[f"{k0}|{nh}|D1"] = PteL, D1
            o.append(r)
            print(f"  {ab[:24]:24s} {cham:12s} xong ({time.time() - t0:.0f}s)", flush=True)
            pd.DataFrame(o).to_csv(OUT / f"han_theo_o_phan{args.phan}.csv", index=False)
            np.savez_compressed(OUT / f"han_du_doan_phan{args.phan}.npz", **luu)
    pd.DataFrame(o).to_csv(OUT / f"han_theo_o_phan{args.phan}.csv", index=False)
    np.savez_compressed(OUT / f"han_du_doan_phan{args.phan}.npz", **luu)
    print(f"xong {len(o)} o", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--thuoc", required=True)
    ap.add_argument("--phan", required=True)
    main(ap.parse_args())
