"""Dot HV: can bao nhieu dong trong tap huan luyen thi bao dam moi giu.

Chot truoc o results/mic_bao_nhieu_dong_20270210/PREREGISTRATION_HV.md. KHONG doi sau khi chay.

Voi moi thuoc va moi serovar giu lai, boc k serovar huan luyen (k = 2,3,4,5,7), hai lan moi k, roi
chay ba nhanh: A chia doi chuan, C gop cheo dong, D gop cheo dong cong trong so.

  /c/Python313/python.exe code/gr1_mic/chay_hv.py --out results/mic_bao_nhieu_dong_20270210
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
KS = [2, 3, 4, 5, 7]
LAN = 2


def nguong(s):
    n = len(s)
    return float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n), method="higher"))


def do(tap, j, K):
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
            ite = np.flatnonzero(te)
            T0 = sorted(set(sero) - {cham})
            for k in KS:
                if k > len(T0):
                    continue
                for lan in range(LAN):
                    if k == len(T0) and lan > 0:
                        continue                         # boc het thi hai lan nhu nhau
                    rng = np.random.default_rng(int(hashlib.md5(
                        f"{ab}|{cham}|{k}|{lan}".encode()).hexdigest()[:8], 16))
                    Tk = sorted(rng.choice(T0, size=k, replace=False).tolist())
                    itr = np.flatnonzero(np.isin(sero, Tk))
                    if len(itr) < 120 or len(np.unique(j[itr])) < 2:
                        continue
                    # --- C va D: gop diem lech cheo dong trong k dong ---
                    ds, idx, nd = [], [], 0
                    for tt in Tk:
                        ihc = np.flatnonzero((sero == tt) & cx)
                        ipt = np.flatnonzero(np.isin(sero, [x for x in Tk if x != tt]))
                        if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                            continue
                        th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0)
                        _, _, P = TT.predict_grid(th, be, Xg[ihc], lv)
                        ds.append(1.0 - I.khoi_quan_sat(P, j[ihc], kind[ihc]))
                        idx.append(ihc)
                        nd += 1
                    if nd < 2 or sum(len(x) for x in ds) < 60:
                        continue
                    s_cheo = np.concatenate(ds)
                    i_cheo = np.concatenate(idx)
                    th, be = TT.fit(Xg[itr], j[itr], kind[itr], K, lam=1.0)
                    _, _, Pte = TT.predict_grid(th, be, Xg[ite], lv)
                    r = dict(thuoc=ab, cham=cham, k=k, lan=lan, n_te=int(te.sum()),
                             n_tr=len(itr), n_dong=nd, n_hc=len(s_cheo), so_muc=K)
                    (r["phu_C"], r["rong_C"], r["vd_C"]) = do(
                        Pte >= 1.0 - nguong(s_cheo), j[ite], K)
                    wc, wt = W.ti_so_mat_do(Xg[i_cheo], Xg[ite], seed=3)
                    r["ess_D"] = W.co_hieu_dung(wc) / len(wc)
                    tapD = np.zeros((len(ite), K), bool)
                    for ii in range(len(ite)):
                        tapD[ii] = Pte[ii] >= 1.0 - W.nguong_co_trong_so(s_cheo, wc, wt[ii], ALPHA)
                    (r["phu_D"], r["rong_D"], r["vd_D"]) = do(tapD, j[ite], K)
                    # --- A: chia doi chuan trong k dong ---
                    kho = np.flatnonzero(np.isin(sero, Tk) & cx)
                    nk = max(40, int(0.25 * len(kho)))
                    if nk < len(kho) - 80:
                        ihc = rng.choice(kho, size=nk, replace=False)
                        ipt = np.setdiff1d(itr, ihc)
                        if len(ipt) >= 80 and len(np.unique(j[ipt])) >= 2:
                            th2, be2 = TT.fit(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0)
                            _, _, Phc = TT.predict_grid(th2, be2, Xg[ihc], lv)
                            q = nguong(1.0 - I.khoi_quan_sat(Phc, j[ihc], kind[ihc]))
                            _, _, PteA = TT.predict_grid(th2, be2, Xg[ite], lv)
                            (r["phu_A"], r["rong_A"], r["vd_A"]) = do(
                                PteA >= 1.0 - q, j[ite], K)
                    o.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(o).to_csv(out / "hv_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hv_theo_o.csv'}  ({len(o)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_bao_nhieu_dong_20270210")
    main(ap.parse_args())
