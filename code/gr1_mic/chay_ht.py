"""Dot HT: conformal CO TRONG SO duoi dich chuyen hiep bien (Tibshirani va cong su, 2019).

Chot truoc o results/mic_trong_so_20270209/PREREGISTRATION_HT.md. KHONG doi tep nay sau khi chay.

Bon nhanh, tap hai phia:
  A  conformal chia doi chuan            (phai dung bang phu_hep cua dot HR)
  B  conformal CO TRONG SO
  C  gop diem lech cheo dong, cach HK    (phai dung bang phu_rong cua dot HR)
  D  gop cheo dong CONG trong so

  /c/Python313/python.exe code/gr1_mic/chay_ht.py --out results/mic_trong_so_20270209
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
import conformal_trong_so as W                          # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402

ALPHA = 0.10


def nguong_du_an(s):
    """Cong thuc dang dung trong du an tu dot HI."""
    n = len(s)
    return float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n), method="higher"))


def nguong_sach(s):
    """Cong thuc CHUAN cua conformal: bac thu ceil((n+1)(1-alpha)), dem tu 1."""
    n = len(s)
    k = int(np.ceil((n + 1) * (1 - ALPHA)))
    return np.inf if k > n else float(np.sort(s)[k - 1])


def tap_tu_nguong(P, q):
    return P >= (1.0 - q)


def do(P, tap, j, kind, K):
    """Tra (do phu, so muc trung binh, ti le tap bang toan bo luoi)."""
    n = np.arange(len(j))
    return (float(tap[n, j].mean()), float(tap.sum(axis=1).mean()),
            float((tap.sum(axis=1) >= K).mean()))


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
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1,
                        np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        K = len(lv)
        cx = kind == 0
        sero = g.serovar.values
        t0 = time.time()
        for cham in sorted(set(sero)):
            te = (sero == cham) & cx
            if te.sum() < 20:
                continue
            T = sorted(set(sero) - {cham})
            itr = np.flatnonzero(sero != cham)
            if len(itr) < 120 or len(np.unique(j[itr])) < 2:
                continue
            ite = np.flatnonzero(te)
            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()), so_muc=K)

            # --- C va D: gop diem lech cheo dong, y het dot HK ---
            ds, idx, nd = [], [], 0
            for tt in T:
                ihc = np.flatnonzero((sero == tt) & cx)
                ipt = np.flatnonzero((sero != cham) & (sero != tt))
                if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                    continue
                th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0)
                _, _, P = TT.predict_grid(th, be, Xg[ihc], lv)
                ds.append(1.0 - I.khoi_quan_sat(P, j[ihc], kind[ihc]))
                idx.append(ihc)
                nd += 1
            if nd < 5 or sum(len(x) for x in ds) < 100:
                continue
            s_cheo = np.concatenate(ds)
            i_cheo = np.concatenate(idx)
            thB, beB = TT.fit(Xg[itr], j[itr], kind[itr], K, lam=1.0)
            _, _, Pte = TT.predict_grid(thB, beB, Xg[ite], lv)
            r["n_hc_cheo"] = len(s_cheo)
            (r["phu_C"], r["rong_C"], r["vd_C"]) = do(
                Pte, tap_tu_nguong(Pte, nguong_du_an(s_cheo)), j[ite], kind[ite], K)
            wc, wt = W.ti_so_mat_do(Xg[i_cheo], Xg[ite], seed=1)
            r["ess_D"] = W.co_hieu_dung(wc) / len(wc)
            tapD = np.zeros((len(ite), K), bool)
            for ii in range(len(ite)):
                tapD[ii] = Pte[ii] >= (1.0 - W.nguong_co_trong_so(s_cheo, wc, wt[ii], ALPHA))
            (r["phu_D"], r["rong_D"], r["vd_D"]) = do(Pte, tapD, j[ite], kind[ite], K)

            # --- A va B: chia 75/25 chuan, CUNG HAT GIONG voi dot HR ---
            rng = np.random.default_rng(
                int(hashlib.md5(f"{ab}|{cham}".encode()).hexdigest()[:8], 16))
            kho = np.flatnonzero((sero != cham) & cx)
            k = max(40, int(0.25 * len(kho)))
            if k >= len(kho) - 80:
                continue
            ihc = rng.choice(kho, size=k, replace=False)
            ipt = np.setdiff1d(itr, ihc)
            if len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                continue
            th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0)
            _, _, Phc = TT.predict_grid(th, be, Xg[ihc], lv)
            s_hep = 1.0 - I.khoi_quan_sat(Phc, j[ihc], kind[ihc])
            _, _, PteA = TT.predict_grid(th, be, Xg[ite], lv)
            r["n_hc_hep"] = k
            (r["phu_A"], r["rong_A"], r["vd_A"]) = do(
                PteA, tap_tu_nguong(PteA, nguong_du_an(s_hep)), j[ite], kind[ite], K)
            # cung nhanh A nhung voi cong thuc nguong CHUAN, de dong chuyen bac thong ke thu tu
            (r["phu_A_sach"], r["rong_A_sach"], _) = do(
                PteA, tap_tu_nguong(PteA, nguong_sach(s_hep)), j[ite], kind[ite], K)
            wc2, wt2 = W.ti_so_mat_do(Xg[ihc], Xg[ite], seed=2)
            r["ess_B"] = W.co_hieu_dung(wc2) / len(wc2)
            tapB = np.zeros((len(ite), K), bool)
            for ii in range(len(ite)):
                tapB[ii] = PteA[ii] >= (1.0 - W.nguong_co_trong_so(s_hep, wc2, wt2[ii], ALPHA))
            (r["phu_B"], r["rong_B"], r["vd_B"]) = do(PteA, tapB, j[ite], kind[ite], K)
            o.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(o).to_csv(out / "ht_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'ht_theo_o.csv'}  ({len(o)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_trong_so_20270209")
    main(ap.parse_args())
