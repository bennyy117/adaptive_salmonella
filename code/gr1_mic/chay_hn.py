"""Dot HN: dua ca khang tro lai phep thu, va hoi xem thuoc do yeu hon co RONG khong.

Dot HM lam no quy tac rong, va cho no chi ra mot gioi han cua ca vong cung: moi phep cham do phu cua
HI, HJ, HK, HL chi tinh tren quan sat DO CHINH XAC, ma bo gen KHANG thi MIC hay bi kiem duyet tren.
2.026 ca khang, chi 416 ca do chinh xac, tuc 79,5% bien mat.

Tep nay cham tren MOI quan sat. Phu cho quan sat bi kiem duyet:
  do chinh xac o muc j   -> tap phai CHUA muc j
  chan duoi (<= v) o j   -> tap phai chua it nhat mot muc TU j TRO XUONG
  chan tren (> v) o j    -> tap phai chua it nhat mot muc TREN j

  /c/Python313/python.exe code/gr1_mic/chay_hn.py --out results/mic_kiem_duyet_lai_20270202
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
import mo_hinh_thu_tu as TT                             # noqa: E402

ALPHA = 0.10


def nguong(s):
    n = len(s)
    return float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n), method="higher"))


def phu_khoang(tap, j, kind):
    """Tap co giao voi KHOANG quan sat duoc khong."""
    n, K = tap.shape
    idx = np.arange(K)[None, :]
    jj = j[:, None]
    trong = np.where(kind[:, None] == 1, idx <= jj,
                     np.where(kind[:, None] == 2, idx > jj, idx == jj))
    return (tap & trong).any(axis=1)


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
            te = sero == cham                            # MOI quan sat, khong loc do chinh xac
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
                diem.append(1.0 - I.khoi_quan_sat(P, j[ihc], kind[ihc]))
                ndong += 1
            if ndong < 5 or sum(len(x) for x in diem) < 100:
                continue
            s_cheo = np.concatenate(diem)
            thB, beB = TT.fit(Xg[itr], j[itr], kind[itr], len(lv), lam=1.0)
            _, _, Pte = TT.predict_grid(thB, beB, Xg[te], lv)
            ite = np.flatnonzero(te)
            jt, kt, cxt, kht = j[ite], kind[ite], cx[ite], khang[ite]
            # --- chuan, de so ---
            rng = np.random.default_rng(
                int(hashlib.md5(f"{ab}|{cham}".encode()).hexdigest()[:8], 16))
            kho = np.flatnonzero((sero != cham) & cx)
            k = max(40, int(0.25 * len(kho)))
            qA = None
            if k < len(kho) - 80:
                ihc = rng.choice(kho, size=k, replace=False)
                ipt = np.setdiff1d(itr, ihc)
                if len(ipt) >= 80 and len(np.unique(j[ipt])) >= 2:
                    th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], len(lv), lam=1.0)
                    _, _, Ph = TT.predict_grid(th, be, Xg[ihc], lv)
                    qA = nguong(1.0 - I.khoi_quan_sat(Ph, j[ihc], kind[ihc]))
                    _, _, PteA = TT.predict_grid(th, be, Xg[ite], lv)
            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()), n_cx=int(cxt.sum()),
                     n_khang=int(kht.sum()), n_tren=int((kt == 2).sum()))
            for nhan, P_, q_ in [("cheo", Pte, nguong(s_cheo)),
                                 ("chuan", PteA if qA is not None else None, qA)]:
                if P_ is None:
                    continue
                tap = P_ >= (1.0 - q_)
                pk = phu_khoang(tap, jt, kt)
                r[f"phu_khoang_{nhan}"] = float(pk.mean())
                r[f"phu_chat_{nhan}"] = float(pk[cxt].mean()) if cxt.any() else np.nan
                r[f"phu_khang_{nhan}"] = float(pk[kht].mean()) if kht.sum() >= 5 else np.nan
                r[f"phu_nhay_{nhan}"] = float(pk[~kht].mean()) if (~kht).sum() >= 5 else np.nan
                # HN5: o quan sat CHAN TREN, tap co chua muc cao nhat khong (tam thuong)
                m = kt == 2
                r[f"tam_thuong_{nhan}"] = (float(tap[m, -1].mean()) if m.sum() >= 5 else np.nan)
                r[f"rong_{nhan}"] = float(tap.sum(axis=1).mean())
            o.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.DataFrame(o)
    T.to_csv(out / "hn_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hn_theo_o.csv'}  ({len(T)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_kiem_duyet_lai_20270202")
    main(ap.parse_args())
