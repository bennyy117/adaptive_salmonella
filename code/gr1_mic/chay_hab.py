"""Dot HAB: tang cuong gradient ngay tren ham hop ly co kiem duyet.

Chot truoc o results/mic_tang_cuong_20270216/PREREGISTRATION_HAB.md. KHONG doi sau khi chay.

  A  nen       : logit tich luy co kiem duyet
  B  tang cuong: cung ham hop ly, cung theta, eta la X@beta cong tong cay

Phep do chinh la LOG HOP LY tren tap giu lai, khong phai do dong thuan.

  /c/Python313/python.exe code/gr1_mic/chay_hab.py --out results/mic_tang_cuong_20270216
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
import mo_hinh_tang_cuong as TC                         # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402


def _ll(theta, eta, j, kind):
    p, _ = TC._p_va_grad(theta, eta, j, kind)
    return float(np.log(p).mean())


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
        y = (t >= np.log2(rmin)).astype(int) if rmin else np.zeros(len(t), int)
        sero = g.serovar.values
        t0 = time.time()
        for cham in sorted(set(sero)):
            te = (sero == cham) & cx
            te_all = sero == cham
            if te.sum() < 20:
                continue
            ite, ite_all = np.flatnonzero(te), np.flatnonzero(te_all)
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

            def khop(ii, nhan):
                """Tra (theta, ham eta, so vong) cho nhanh da chon."""
                if nhan == "A":
                    th, be = TT.fit(Xg[ii], j[ii], kind[ii], K, lam=1.0)
                    return th, (lambda Z: np.asarray(Z, dtype=float) @ be), 0
                return TC.fit_tang_cuong(Xg[ii], j[ii], kind[ii], K, lam=1.0)

            for nhan in ["A", "B"]:
                th, f, nv = khop(itr, nhan)
                r[f"so_vong_{nhan}"] = nv
                r[f"ll_{nhan}"] = _ll(th, f(Xg[ite_all]), j[ite_all], kind[ite_all])
                r[f"ll_tr_{nhan}"] = _ll(th, f(Xg[itr]), j[itr], kind[itr])
                _, mod, _ = TC.du_doan(th, f, Xg[ite], lv)
                r[f"EA_{nhan}"] = float((np.abs(mod - t[te]) <= 1).mean())
                r[f"dung_{nhan}"] = float((mod == t[te]).mean())
                _, _, PteL = TC.du_doan(th, f, Xg[ite_all], lv)
                ds, nd = [], 0
                for tt in T:
                    ihc = np.flatnonzero((sero == tt) & cx)
                    ipt = np.flatnonzero((sero != cham) & (sero != tt))
                    if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                        continue
                    th2, f2, _ = khop(ipt, nhan)
                    _, _, P = TC.du_doan(th2, f2, Xg[ihc], lv)
                    ds.append(O.khoi_duoi(P, j[ihc]))
                    nd += 1
                if nd < 5 or sum(len(x) for x in ds) < 100:
                    hong = True
                    break
                U = O.can_tren(PteL, O.nguong(np.concatenate(ds)))
                r[f"vd1_{nhan}"] = float((U >= K - 1).mean())
                if smax is not None:
                    cn = lv[U] <= np.log2(smax)
                    r[f"chac_{nhan}"] = float(cn.mean())
                    r[f"bo_sot_{nhan}"] = (float((cn & (y[ite_all] == 1)).sum() / y[ite_all].sum())
                                           if y[ite_all].sum() >= 5 else np.nan)
                th3, f3, _ = khop(ipt_s, nhan)
                _, _, Phc = TC.du_doan(th3, f3, Xg[ihc_s], lv)
                q = O.nguong(1.0 - I.khoi_quan_sat(Phc, j[ihc_s], kind[ihc_s]))
                _, _, PteA = TC.du_doan(th3, f3, Xg[ite], lv)
                tap = PteA >= 1.0 - q
                r[f"phu_{nhan}"] = float(tap[np.arange(len(ite)), j[ite]].mean())
                r[f"rong_{nhan}"] = float(tap.sum(axis=1).mean())
                r[f"vd2_{nhan}"] = float((tap.sum(axis=1) >= K).mean())
            if not hong:
                o.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(o).to_csv(out / "hab_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hab_theo_o.csv'}  ({len(o)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_tang_cuong_20270216")
    main(ap.parse_args())
