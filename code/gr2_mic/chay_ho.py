from pathlib import Path
import argparse
import hashlib
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr2_mic"))
import chay_hc as H
import chay_hi as I
import mo_hinh_thu_tu as TT

ALPHA = 0.10


# thực hiện xử lý cho hàm nguong
def nguong(s):
    n = len(s)
    return float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n), method="higher"))


# thực hiện xử lý cho hàm f truoc
def _F_truoc(P):
    C = np.cumsum(P, axis=1)
    return np.hstack([np.zeros((len(P), 1)), C[:, :-1]])


# tính khối xác suất đuôi trên cho điểm không tương hợp một phía
def khoi_duoi(P, j):
    return _F_truoc(P)[np.arange(len(j)), j]


# tìm mức mic cận trên an toàn từ phân phối xác suất và ngưỡng conformal
def can_tren(P, q):
    dat = _F_truoc(P) <= q + 1e-12
    return dat.sum(axis=1) - 1


# chạy quy trình chính của kịch bản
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
        khang = (t >= np.log2(rmin)) if rmin else np.zeros(len(t), bool)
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
            diem, ndong = [], 0
            for tt in T:
                ihc = np.flatnonzero((sero == tt) & cx)
                ipt = np.flatnonzero((sero != cham) & (sero != tt))
                if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                    continue
                th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], len(lv), lam=1.0)
                _, _, P = TT.predict_grid(th, be, Xg[ihc], lv)
                diem.append(khoi_duoi(P, j[ihc]))
                ndong += 1
            if ndong < 5 or sum(len(x) for x in diem) < 100:
                continue
            s_cheo = np.concatenate(diem)
            thB, beB = TT.fit(Xg[itr], j[itr], kind[itr], len(lv), lam=1.0)
            _, _, Pte = TT.predict_grid(thB, beB, Xg[te], lv)
            ite = np.flatnonzero(te)
            jt, kt, kht = j[ite], kind[ite], khang[ite]
            rng = np.random.default_rng(
                int(hashlib.md5(f"{ab}|{cham}".encode()).hexdigest()[:8], 16))
            kho = np.flatnonzero((sero != cham) & cx)
            k = max(40, int(0.25 * len(kho)))
            qA, PteA = None, None
            if k < len(kho) - 80:
                ihc = rng.choice(kho, size=k, replace=False)
                ipt = np.setdiff1d(itr, ihc)
                if len(ipt) >= 80 and len(np.unique(j[ipt])) >= 2:
                    th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], len(lv), lam=1.0)
                    _, _, Ph = TT.predict_grid(th, be, Xg[ihc], lv)
                    qA = nguong(khoi_duoi(Ph, j[ihc]))
                    _, _, PteA = TT.predict_grid(th, be, Xg[ite], lv)
            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()), n_khang=int(kht.sum()),
                     n_tren=int((kt == 2).sum()), K=len(lv))
            for nhan, P_, q_ in [("cheo", Pte, nguong(s_cheo)), ("chuan", PteA, qA)]:
                if P_ is None:
                    continue
                U = can_tren(P_, q_)
                phu = np.where(kt == 2, U > jt, U >= jt)
                vo_dung = U >= len(lv) - 1
                r[f"phu_{nhan}"] = float(phu.mean())
                r[f"vo_dung_{nhan}"] = float(vo_dung.mean())
                r[f"phu_khang_{nhan}"] = float(phu[kht].mean()) if kht.sum() >= 5 else np.nan
                r[f"U_tb_{nhan}"] = float(np.mean(lv[U]))
                if smax is not None:
                    cn = lv[U] <= np.log2(smax)
                    r[f"ti_chac_nhay_{nhan}"] = float(cn.mean())
                    r[f"sai_chac_nhay_{nhan}"] = (float((t[ite][cn] > np.log2(smax)).mean())
                                                  if cn.sum() >= 20 else np.nan)
                    r[f"n_chac_nhay_{nhan}"] = int(cn.sum())
                    r[f"vme_{nhan}"] = (float((cn & kht).sum() / kht.sum())
                                        if kht.sum() >= 5 else np.nan)
                    r[f"n_vme_{nhan}"] = int((cn & kht).sum())
            o.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.DataFrame(o)
    T.to_csv(out / "ho_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'ho_theo_o.csv'}  ({len(T)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_can_tren_20270203")
    main(ap.parse_args())
