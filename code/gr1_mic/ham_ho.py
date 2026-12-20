"""Dot HAM: ban sao cua chay_ho.py, CHI DOI NHAN KHANG sang nhan dung theo CLSI cho quan sat kiem duyet.

Nhan cu `t >= log2(R)` goi "> R/2" la khong khang (227 sulfisoxazole, 10 cefoxitin). Nhan moi lay
`nhan_khang(t, kind, rmin, "kiem_duyet")` tu hah_kha_thi.py. Moi dong khac giu nguyen; trong so lop
van tinh lai tu nhan trong tung tap con nhu ban goc. Chot truoc o
results/mic_nhan_dung_20270222/PREREGISTRATION_HAM.md.

  OMP_NUM_THREADS=3 /c/Python313/python.exe code/gr1_mic/ham_ho.py --out results/mic_nhan_dung_20270222

Ghi chu cua ban goc giu nguyen ben duoi.
Dot HO: mot CAN TREN co bao dam cho MIC, thay vi mot vung hai phia.

Dot HN cho thay thuoc do theo khoang gan nhu RONG: voi quan sat chan tren, tap thoa tieu chi mot cach
tam thuong o 96,8% so ca, vi tap hay chua muc cao nhat cua luoi. Loi ay nam o HINH DANG cua tap.

Doi hinh dang thi mat luon cho hong: thay vi mot vung, tra ve mot CAN TREN U. Can tren khong the thoa
tam thuong, vi neu no bang muc cao nhat thi no VO DUNG, va chuyen vo dung ay dem duoc.

  /c/Python313/python.exe code/gr1_mic/chay_ho.py --out results/mic_can_tren_20270203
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
import hah_kha_thi as HK                                # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402

ALPHA = 0.10


def nguong(s):
    n = len(s)
    return float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n), method="higher"))


def _F_truoc(P):
    """Fm[:, L] = F(L-1), tuc khoi xac suat o muc DUOI L. Fm[:, 0] = 0."""
    C = np.cumsum(P, axis=1)
    return np.hstack([np.zeros((len(P), 1)), C[:, :-1]])


def khoi_duoi(P, j):
    """Diem lech cho CAN TREN: khoi xac suat o muc duoi j, tuc F(j-1).

    LUU Y, day la cho em da lam sai lan dau: em lay khoi xac suat o muc TREN j roi lay phan vi
    tren. Lam the thi bao dam quay nguoc chieu, cho P(muc that >= U) chu khong phai P(muc that
    <= U), va do phu do duoc chi 0,61 thay vi 0,90. Suy lai tren giay:
      U = max{L : F(L-1) <= q}, nen  (muc that j <= U)  <=>  F(j-1) <= q,
      ma conformal bao dam P(diem lech <= q) >= 1 - alpha. Vay diem lech phai la F(j-1).
    """
    return _F_truoc(P)[np.arange(len(j)), j]


def can_tren(P, q):
    """Muc U lon nhat sao cho F(U-1) khong qua q."""
    dat = _F_truoc(P) <= q + 1e-12                      # dung mot doan dau, vi F(L-1) khong giam
    return dat.sum(axis=1) - 1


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
        khang = (HK.nhan_khang(t, kind, rmin, "kiem_duyet") == 1) if rmin else np.zeros(len(t), bool)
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
            # conformal chuan, de so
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
                    cn = lv[U] <= np.log2(smax)          # can tren duoi nguong nhay
                    r[f"ti_chac_nhay_{nhan}"] = float(cn.mean())
                    r[f"sai_chac_nhay_{nhan}"] = (float((t[ite][cn] > np.log2(smax)).mean())
                                                  if cn.sum() >= 20 else np.nan)
                    r[f"n_chac_nhay_{nhan}"] = int(cn.sum())
                    # con so LAM SANG: bao nhieu ca THAT SU KHANG bi goi la chac nhay.
                    # "sai_chac_nhay" o tren gom ca trung gian, nen khong thay the duoc.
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
    ap.add_argument("--out", default="results/mic_nhan_dung_20270222")
    main(ap.parse_args())
