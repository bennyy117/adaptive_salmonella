"""Dot HU: Mondrian theo NHAN THAT tren can tren mot phia.

Chot truoc o results/mic_theo_nhan_20270208/PREREGISTRATION_HU.md. KHONG doi tep nay sau khi chay.

Ba nhanh, cung mot lop diem lech cheo dong, chi khac cach chia nhom khi lay nguong:
  A  bien, mot nguong chung                       (phai dung bang nhanh A cua dot HQ va HS)
  B  Mondrian theo TUNG MUC pha loang (nhan that)
  C  Mondrian NHI PHAN theo nhan nhay hay khang

  /c/Python313/python.exe code/gr1_mic/chay_hu.py --out results/mic_theo_nhan_20270208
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
import chay_ho as O                                     # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402

# Voi cong thuc nguong cua du an, phan vi yeu cau la ceil((n+1)*0,9)/n, va no chi xuong duoi 1 khi
# nhom co TU 19 DIEM. Duoi do nguong bang diem lech lon nhat, tuc muc ay luon vao tap va nhom thanh
# vo dung. Nen nhom duoi 19 diem lui ve nguong bien, va so lan lui duoc dem va in ra.
TOI_THIEU_NHOM = 19
SUY_BIEN = 10                                           # duoi nay thi dem la nhom suy bien (du doan HU2)


def can_tren_theo_nhom(P, qvec):
    """Can tren mot phia khi MOI MUC co nguong rieng.

    Voi mot nguong chung thi dieu kien F(L-1) <= q dung cho mot doan dau, nen lay tong roi tru mot la
    du. Voi nguong rieng tung muc thi dieu kien khong con lien tuc, nen phai lay muc LON NHAT thoa
    dieu kien cua chinh no. Lay lon nhat la huong bao thu, dung voi nghia "can tren".
    """
    C = np.cumsum(P, axis=1)
    F = np.hstack([np.zeros((len(P), 1)), C[:, :-1]])
    dat = F <= (np.asarray(qvec)[None, :] + 1e-12)
    K = P.shape[1]
    nguoc = dat[:, ::-1]
    co = nguoc.any(axis=1)
    U = np.where(co, K - 1 - nguoc.argmax(axis=1), 0)
    return U.astype(int)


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

            # --- diem lech cheo dong, giu luon chi so goc de con chia nhom duoc ---
            ds, idx, nd = [], [], 0
            for tt in T:
                ihc = np.flatnonzero((sero == tt) & cx)
                ipt = np.flatnonzero((sero != cham) & (sero != tt))
                if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                    continue
                th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], len(lv), lam=1.0)
                _, _, P = TT.predict_grid(th, be, Xg[ihc], lv)
                ds.append(O.khoi_duoi(P, j[ihc]))
                idx.append(ihc)
                nd += 1
            if nd < 5 or sum(len(x) for x in ds) < 100:
                continue
            diem = np.concatenate(ds)
            ihc_all = np.concatenate(idx)
            th, be = TT.fit(Xg[itr], j[itr], kind[itr], len(lv), lam=1.0)
            _, _, Pte = TT.predict_grid(th, be, Xg[ite], lv)
            K = len(lv)
            qA = O.nguong(diem)

            # --- B: mot nguong moi MUC that ---
            qB, nho_B, suy_B = np.full(K, qA), 0, 0
            for L in range(K):
                m = j[ihc_all] == L
                if m.sum() >= TOI_THIEU_NHOM:
                    qB[L] = O.nguong(diem[m])
                else:
                    nho_B += 1
                if 0 < m.sum() < SUY_BIEN:
                    suy_B += 1

            # --- C: hai nguong, nhay va khang ---
            qC, suy_C = np.full(K, qA), 0
            if rmin is not None:
                la_khang_muc = lv >= np.log2(rmin)
                yc = y[ihc_all]
                for lop, chon in [(0, ~la_khang_muc), (1, la_khang_muc)]:
                    m = yc == lop
                    if m.sum() >= TOI_THIEU_NHOM:
                        qC[chon] = O.nguong(diem[m])
                    if 0 < m.sum() < SUY_BIEN:
                        suy_C += 1

            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()), n_khang=int(y[ite].sum()),
                     n_hc=len(diem), so_muc=K, nhom_nho_B=nho_B, suy_bien_B=suy_B,
                     suy_bien_C=suy_C, q_bien=qA)
            for nhan, qv in [("A", np.full(K, qA)), ("B", qB), ("C", qC)]:
                U = can_tren_theo_nhom(Pte, qv)
                phu = np.where(kind[ite] == 2, U > j[ite], U >= j[ite])
                r[f"phu_{nhan}"] = float(phu.mean())
                r[f"vo_dung_{nhan}"] = float((U >= K - 1).mean())
                if smax is not None:
                    cn = lv[U] <= np.log2(smax)
                    r[f"ti_chac_{nhan}"] = float(cn.mean())
                    r[f"bo_sot_{nhan}"] = (float((cn & (y[ite] == 1)).sum() / y[ite].sum())
                                           if y[ite].sum() >= 5 else np.nan)
            o.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(o).to_csv(out / "hu_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hu_theo_o.csv'}  ({len(o)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_theo_nhan_20270208")
    main(ap.parse_args())
