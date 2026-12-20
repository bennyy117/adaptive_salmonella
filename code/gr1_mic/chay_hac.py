"""Dot HAC: thu lai hai gia thuyet hau nghiem va lap lai ket qua am chinh, tren fold MOI.

Chot truoc o results/mic_bo_hai_dong_20270217/PREREGISTRATION_HAC.md. KHONG doi sau khi chay.

Fold moi: bo HAI serovar mot luc thay vi mot. Tap test la to hop moi, mo hinh khop tren sau dong.

  /c/Python313/python.exe code/gr1_mic/chay_hac.py --out results/mic_bo_hai_dong_20270217
"""
from pathlib import Path
import argparse
import hashlib
import itertools
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import chay_hi as I                                     # noqa: E402
import chay_hr as R                                     # noqa: E402
import conformal_trong_so as W                          # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402

ALPHA = 0.10
HIEM = 0.05


def nguong(s):
    n = len(s)
    return float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n), method="higher"))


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
        S = sorted(set(sero))
        t0 = time.time()
        for a, b in itertools.combinations(S, 2):
            te = np.isin(sero, [a, b]) & cx
            if te.sum() < 20:
                continue
            ite = np.flatnonzero(te)
            T = [s for s in S if s not in (a, b)]
            itr = np.flatnonzero(~np.isin(sero, [a, b]))
            if len(itr) < 120 or len(np.unique(j[itr])) < 2:
                continue
            r = dict(thuoc=ab, cham=f"{a}+{b}", n_te=int(te.sum()), n_tr=len(itr), so_muc=K)

            # --- do tan MIC trong tap huan luyen, hai kieu ---
            tb, trong = [], []
            for s in T:
                m = (sero == s) & cx
                if m.sum() >= 10:
                    tb.append(float(t[m].mean()))
                    trong.append(float(t[m].std(ddof=1)) if m.sum() > 1 else np.nan)
            r["tan_giua"] = float(np.std(tb, ddof=1)) if len(tb) > 1 else np.nan
            r["tan_trong"] = float(np.nanmean(trong)) if trong else np.nan

            # --- ti le muc hiem, dai luong CAN nhan ---
            ft = pd.Series(t[itr][cx[itr]]).value_counts(normalize=True)
            r["hiem_nhan"] = float(np.mean([ft.get(v, 0.0) < HIEM for v in t[te]]))

            # --- nam dai luong CHUA gan nhan, y het dot HR ---
            r["auc_mien"] = R.auc_mien(Xg[itr], Xg[ite])
            r["kc_gene"] = R.kc_gene(Xg[itr], Xg[ite])
            r["gene_la"] = R.gene_la(Xg[itr], Xg[ite])

            # --- gop diem lech cheo dong tren SAU dong ---
            ds, idx, nd = [], [], 0
            for s in T:
                ihc = np.flatnonzero((sero == s) & cx)
                ipt = np.flatnonzero(~np.isin(sero, [a, b, s]))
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
            Ete, _, Pte = TT.predict_grid(thB, beB, Xg[ite], lv)
            Etr, _, _ = TT.predict_grid(thB, beB, Xg[itr], lv)
            r["nghi_ngo"] = float((1.0 - Pte.max(axis=1)).mean())
            r["lech_tam"] = float(abs(Ete.mean() - Etr.mean()))
            n_ = np.arange(len(ite))
            tapC = Pte >= (1.0 - nguong(s_cheo))
            r["phu_C"] = float(tapC[n_, j[ite]].mean())
            r["rong_C"] = float(tapC.sum(axis=1).mean())
            r["vd_C"] = float((tapC.sum(axis=1) >= K).mean())
            wc, wt = W.ti_so_mat_do(Xg[i_cheo], Xg[ite], seed=5)
            tapD = np.zeros((len(ite), K), bool)
            for ii in range(len(ite)):
                tapD[ii] = Pte[ii] >= 1.0 - W.nguong_co_trong_so(s_cheo, wc, wt[ii], ALPHA)
            r["phu_D"] = float(tapD[n_, j[ite]].mean())
            r["rong_D"] = float(tapD.sum(axis=1).mean())
            r["vd_D"] = float((tapD.sum(axis=1) >= K).mean())

            # --- nhanh A: chia doi chuan ---
            rng = np.random.default_rng(
                int(hashlib.md5(f"{ab}|{a}|{b}".encode()).hexdigest()[:8], 16))
            kho = np.flatnonzero((~np.isin(sero, [a, b])) & cx)
            k = max(40, int(0.25 * len(kho)))
            if k >= len(kho) - 80:
                continue
            ihc = rng.choice(kho, size=k, replace=False)
            ipt = np.setdiff1d(itr, ihc)
            if len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                continue
            th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0)
            _, _, Phc = TT.predict_grid(th, be, Xg[ihc], lv)
            q = nguong(1.0 - I.khoi_quan_sat(Phc, j[ihc], kind[ihc]))
            _, _, PteA = TT.predict_grid(th, be, Xg[ite], lv)
            tapA = PteA >= (1.0 - q)
            r["phu_A"] = float(tapA[n_, j[ite]].mean())
            r["rong_A"] = float(tapA.sum(axis=1).mean())
            r["vd_A"] = float((tapA.sum(axis=1) >= K).mean())
            r["hut_phu"] = 0.90 - r["phu_A"]
            o.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(o).to_csv(out / "hac_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hac_theo_o.csv'}  ({len(o)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_bo_hai_dong_20270217")
    main(ap.parse_args())
