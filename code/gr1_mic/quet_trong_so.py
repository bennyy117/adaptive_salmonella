"""Quet he so trong so lop: trong so can bang la MOT MUC SAN hay mot num van duoc?

Bai dang tu nhan mot gioi han: sieu tham so duoc co dinh chu khong do. Phep do nay thu hep
gioi han ay cho rieng sieu tham so quan trong nhat, la do manh cua trong so lop.

  w = can_bang ** ts, chuan lai cho tong bang n. ts = 0 la khong trong so, ts = 1 la can bang.

  /c/Python313/python.exe code/gr1_mic/quet_trong_so.py
"""
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import chay_ho as O                                      # noqa: E402
import mo_hinh_thu_tu as TT                              # noqa: E402
import mo_hinh_thu_tu_w as TW                            # noqa: E402

ALPHA = 0.10
TS = [0.0, 0.5, 1.0, 1.5, 2.0]
OUT = ROOT / "results/mic_quet_trong_so_20270217"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    # CHI bay thuoc cua bai co diem gay CLSI. H.CLSI con chua ampicillin, ceftriaxone va
    # tetracycline, ba thuoc NGOAI bo muoi thuoc cua bai, nen phai giao lai.
    THUOC = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    o = []
    for ab, (sm, rm) in H.CLSI.items():
        if ab not in THUOC:
            continue
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        if len(g) < 200:
            continue
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1,
                        np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        K = len(lv)
        cx = kind == 0
        sero = g.serovar.values
        y = (t >= np.log2(rm)).astype(int)
        smax = int(np.searchsorted(lv, np.log2(sm)))
        t0 = time.time()
        for cham in sorted(set(sero)):
            te = (sero == cham) & cx
            te_all = sero == cham
            ite, ite_all = np.flatnonzero(te), np.flatnonzero(te_all)
            if te.sum() < 20 or y[ite_all].sum() < 5:
                continue
            kho = np.flatnonzero((sero != cham) & cx)
            rng = np.random.default_rng(11)
            k = max(40, int(0.25 * len(kho)))
            if k >= len(kho) - 80:
                continue
            ihc = rng.choice(kho, size=k, replace=False)
            ipt = np.setdiff1d(np.flatnonzero(sero != cham), ihc)
            if len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                continue
            if len(np.unique(y[ipt])) < 2:
                continue
            for ts in TS:
                if ts == 0:
                    th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0)
                else:
                    wb = TW.trong_so_can_bang(y[ipt]) ** ts
                    wb = wb * len(wb) / wb.sum()
                    th, be = TW.fit_w(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0, w=wb)
                _, _, Phc = TT.predict_grid(th, be, Xg[ihc], lv)
                q2 = O.nguong(1.0 - I.khoi_quan_sat(Phc, j[ihc], kind[ihc]))
                q1 = O.nguong(O.khoi_duoi(Phc, j[ihc]))
                _, _, Pte = TT.predict_grid(th, be, Xg[ite], lv)
                _, _, PteL = TT.predict_grid(th, be, Xg[ite_all], lv)
                tap = Pte >= 1.0 - q2
                cn = O.can_tren(PteL, q1) <= smax
                o.append(dict(
                    thuoc=ab, cham=cham, ts=ts, n_te=int(te.sum()),
                    n_khang=int(y[ite_all].sum()), so_muc=K,
                    rong=float(tap.sum(axis=1).mean()),
                    phu=float(tap[np.arange(len(ite)), j[ite]].mean()),
                    vd=float((tap.sum(axis=1) >= K).mean()),
                    chac=float(cn.mean()),
                    bo_sot=float((cn & (y[ite_all] == 1)).sum() / y[ite_all].sum())))
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    D = pd.DataFrame(o)
    D.to_csv(OUT / "quet_theo_o.csv", index=False)
    print(f"\nda ghi {OUT / 'quet_theo_o.csv'}  ({D.cham.nunique()} dong, {len(D)} dong bang)")


if __name__ == "__main__":
    main()
