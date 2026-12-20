"""Dot HQ: ghep hai cach bu nhau.

Dot HP do duoc hai chuyen cung luc: duong ong thu tu cong conformal PHI tin hieu co san khi khang
thuoc hiem (chloramphenicol: floR tuong quan 0,968, bo phan loai thang bat 100%, duong ong bo sot
56,3%), nhung bo phan loai thang lai KEM hon khi khang thuoc pho bien (gentamicin 0,750 so voi 0,984).

Ba nhanh:
  A  nen, dung dot HO
  B  dua diem bo phan loai vao mo hinh thu tu nhu MOT COT DAC TRUNG nua (tinh NGOAI fold)
  C  giu nguyen can tren, nhung CHOT CHAN o tang quyet dinh bang bo phan loai

  /c/Python313/python.exe code/gr1_mic/chay_hq.py --out results/mic_ghep_20270205
"""
from pathlib import Path
import argparse
import sys
import time

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import chay_hi as I                                     # noqa: E402
import chay_ho as O                                     # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402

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
        cx = kind == 0
        y = (t >= np.log2(rmin)).astype(int) if rmin else np.zeros(len(t), int)
        sero = g.serovar.values
        t0 = time.time()
        for cham in sorted(set(sero)):
            te = sero == cham
            if te.sum() < 20:
                continue
            T = sorted(set(sero) - {cham})
            itr = np.flatnonzero(sero != cham)
            if len(itr) < 120 or len(np.unique(j[itr])) < 2:
                continue
            ite = np.flatnonzero(te)
            # ---- diem bo phan loai, tinh NGOAI fold ----
            diem_bpl = np.full(len(g), np.nan)
            co_bpl = rmin is not None and len(np.unique(y[itr])) > 1 and y[itr].sum() >= 5
            if co_bpl:
                for tt in T:
                    i_in = np.flatnonzero((sero != cham) & (sero != tt))
                    i_ra = np.flatnonzero(sero == tt)
                    if len(i_in) < 80 or len(np.unique(y[i_in])) < 2:
                        continue
                    m = LogisticRegression(max_iter=2000, class_weight="balanced")
                    m.fit(Xg[i_in], y[i_in])
                    diem_bpl[i_ra] = m.predict_proba(Xg[i_ra])[:, 1]
                m = LogisticRegression(max_iter=2000, class_weight="balanced")
                m.fit(Xg[itr], y[itr])
                diem_bpl[ite] = m.predict_proba(Xg[ite])[:, 1]
                if np.isnan(diem_bpl[itr]).any():
                    diem_bpl[itr] = np.where(np.isnan(diem_bpl[itr]),
                                             np.nanmedian(diem_bpl[itr]), diem_bpl[itr])
                am = diem_bpl[itr][y[itr] == 0]
                nguong_bpl = float(np.quantile(am, 0.95)) if len(am) >= 5 else np.inf
            else:
                nguong_bpl = np.inf

            def chay(Xd):
                """Tra (can tren U, luoi) cho mot ma tran dac trung."""
                diem, nd = [], 0
                for tt in T:
                    ihc = np.flatnonzero((sero == tt) & cx)
                    ipt = np.flatnonzero((sero != cham) & (sero != tt))
                    if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                        continue
                    th, be = TT.fit(Xd[ipt], j[ipt], kind[ipt], len(lv), lam=1.0)
                    _, _, P = TT.predict_grid(th, be, Xd[ihc], lv)
                    diem.append(O.khoi_duoi(P, j[ihc]))
                    nd += 1
                if nd < 5 or sum(len(x) for x in diem) < 100:
                    return None
                q = O.nguong(np.concatenate(diem))
                th, be = TT.fit(Xd[itr], j[itr], kind[itr], len(lv), lam=1.0)
                _, _, Pte = TT.predict_grid(th, be, Xd[ite], lv)
                return O.can_tren(Pte, q)

            UA = chay(Xg)
            if UA is None:
                continue
            UB = chay(np.c_[Xg, diem_bpl]) if co_bpl else None
            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()), n_khang=int(y[ite].sum()))
            for nhan, U, chan in [("A", UA, False), ("B", UB, False), ("C", UA, True)]:
                if U is None:
                    continue
                phu = np.where(kind[ite] == 2, U > j[ite], U >= j[ite])
                r[f"phu_{nhan}"] = float(phu.mean())
                r[f"phu_khang_{nhan}"] = (float(phu[y[ite] == 1].mean())
                                          if y[ite].sum() >= 5 else np.nan)
                r[f"vo_dung_{nhan}"] = float((U >= len(lv) - 1).mean())
                if smax is not None:
                    cn = lv[U] <= np.log2(smax)
                    if chan and co_bpl:
                        cn = cn & (diem_bpl[ite] <= nguong_bpl)
                    r[f"ti_chac_{nhan}"] = float(cn.mean())
                    r[f"bo_sot_{nhan}"] = (float((cn & (y[ite] == 1)).sum() / y[ite].sum())
                                           if y[ite].sum() >= 5 else np.nan)
            o.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(o).to_csv(out / "hq_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hq_theo_o.csv'}  ({len(o)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_ghep_20270205")
    main(ap.parse_args())
