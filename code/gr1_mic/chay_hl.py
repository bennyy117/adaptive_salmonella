"""Dot HL: mot nguong chung che duoc so trung binh, nhung bo roi ca mot nhom.

Dot HK dua do phu CHUNG len 8 tren 10 thuoc. Nhung do phu chung de che: dot HI co nalidixic acid
do phu chung 0,774 trong khi rieng Kentucky chi 0,465. Thu can la do phu CO DIEU KIEN.

Ba nhanh, nen chung la conformal cheo theo dong cua dot HK:
  A  mot nguong cho moi bo gen (dung nhanh thang cua HK)
  B  Mondrian: chia diem lech theo MUC mo hinh doan nang nhat, moi nhom mot nguong
  C  chuan hoa: diem lech chia cho uoc luong do kho cua chinh bo gen do

  /c/Python313/python.exe code/gr1_mic/chay_hl.py --out results/mic_thich_ung_20270131
"""
from pathlib import Path
import argparse
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import chay_hi as I                                     # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402

ALPHA = 0.10
EPS = 0.1


def nguong(s):
    n = len(s)
    if n == 0:
        return np.inf
    return float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n), method="higher"))


def kho(P):
    """Uoc luong do kho cua tung bo gen: 1 tru xac suat lon nhat, cong EPS."""
    return 1.0 - P.max(axis=1) + EPS


def chi_so(P, lv):
    """Nhom = muc mo hinh doan nang nhat."""
    return P.argmax(axis=1)


def tan_do_phu(phu, nhom, toi_thieu=10):
    """Do tan cua do phu giua cac nhom, va do phu cua nhom te nhat."""
    r = []
    for k in np.unique(nhom):
        m = nhom == k
        if m.sum() >= toi_thieu:
            r.append(float(phu[m].mean()))
    if len(r) < 2:
        return np.nan, np.nan, len(r)
    return float(max(r) - min(r)), float(min(r)), len(r)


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
            # --- diem lech cheo theo dong, giu ca nhom va do kho ---
            s_all, grp_all, kho_all, ndong = [], [], [], 0
            for tt in T:
                ihc = np.flatnonzero((sero == tt) & cx)
                ipt = np.flatnonzero((sero != cham) & (sero != tt))
                if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                    continue
                th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], len(lv), lam=1.0)
                _, _, P = TT.predict_grid(th, be, Xg[ihc], lv)
                s_all.append(1.0 - I.khoi_quan_sat(P, j[ihc], kind[ihc]))
                grp_all.append(chi_so(P, lv))
                kho_all.append(kho(P))
                ndong += 1
            if ndong < 5:
                continue
            s = np.concatenate(s_all)
            grp = np.concatenate(grp_all)
            kh = np.concatenate(kho_all)
            if len(s) < 100:
                continue
            thB, beB = TT.fit(Xg[itr], j[itr], kind[itr], len(lv), lam=1.0)
            _, _, Pte = TT.predict_grid(thB, beB, Xg[te], lv)
            gte = chi_so(Pte, lv)
            kte = kho(Pte)
            jt = j[te]
            n_te = int(te.sum())
            ii = np.arange(n_te)
            # --- A: mot nguong ---
            qA = nguong(s)
            tA = Pte >= (1.0 - qA)
            # --- B: Mondrian theo nhom ---
            qchung = qA
            qg = {k: (nguong(s[grp == k]) if (grp == k).sum() >= 20 else qchung)
                  for k in np.unique(grp)}
            qB_i = np.array([qg.get(k, qchung) for k in gte])
            tB = Pte >= (1.0 - qB_i[:, None])
            # --- C: chuan hoa theo do kho ---
            qC = nguong(s / kh)
            tC = Pte >= (1.0 - qC * kte[:, None])
            for nhan, tap in [("mot_nguong", tA), ("mondrian", tB), ("chuan_hoa", tC)]:
                phu = tap[ii, jt]
                rong = tap.sum(axis=1).astype(float)
                tan, te_nhat, nnhom = tan_do_phu(phu, gte)
                tq = float(np.corrcoef(rong, kte)[0, 1]) if rong.std() > 0 else np.nan
                o.append(dict(thuoc=ab, cham=cham, nhanh=nhan, n_te=n_te, n_hc=len(s),
                              phu=float(phu.mean()), rong=float(rong.mean()),
                              tan=tan, te_nhat=te_nhat, so_nhom=nnhom, tq_rong_kho=tq))
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.DataFrame(o)
    T.to_csv(out / "hl_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hl_theo_o.csv'}  ({len(T)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_thich_ung_20270131")
    main(ap.parse_args())
