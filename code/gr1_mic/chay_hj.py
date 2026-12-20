"""Dot HJ: hieu chuan tren mot DONG bi giu lai, thay vi tren mot lat cat ngau nhien.

Dot HI cho thay conformal chuan dat do phu dung danh nghia khi chia ngau nhien, nhung tut o 9 tren 10
thuoc khi chia theo dong. Ly do co the thay duoc ma khong can biet nguyen nhan: lat cat hieu chuan cua
conformal chuan chua dung nhung dong DA CO trong tap huan luyen, nen diem lech cua no chi mang bien thien
TRONG dong. Gap mot dong moi thi nguong ay lac quan.

Doi mot cho: khop tren sau serovar, HIEU CHUAN tren serovar thu bay, CHAM tren serovar thu tam.

  /c/Python313/python.exe code/gr1_mic/chay_hj.py --out results/mic_hieu_chuan_dong_20270129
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
        tops = list(g.serovar.value_counts().index)
        t0 = time.time()
        for cham in tops:                               # serovar duoc CHAM
            te = (sero == cham) & cx
            if te.sum() < 20:
                continue
            for hcs in tops:                            # serovar dung de HIEU CHUAN
                if hcs == cham:
                    continue
                hc = np.flatnonzero((sero == hcs) & cx)
                if len(hc) < 40:
                    continue
                pt = np.flatnonzero((sero != cham) & (sero != hcs))
                if len(pt) < 80 or len(np.unique(j[pt])) < 2:
                    continue
                # DOI CHUNG cung co: tap hieu chuan cung KICH THUOC, nhung rut NGAU NHIEN
                # tu moi serovar khong duoc cham, nen tap huan luyen cung cung co.
                # Hai nhanh khi ay chi khac nhau o chuyen tap hieu chuan la MOT dong hay TRON.
                # gieo so BEN VUNG: hash cua Python ngau nhien hoa moi tien trinh,
                # nen dung md5 de chay lai cho dung ket qua cu.
                seed = int(hashlib.md5(f"{ab}|{cham}|{hcs}".encode()).hexdigest()[:8], 16)
                rng = np.random.default_rng(seed)
                kho = np.flatnonzero((sero != cham) & cx)
                if len(kho) <= len(hc):
                    continue
                hc_r = rng.choice(kho, size=len(hc), replace=False)
                pt_r = np.setdiff1d(np.flatnonzero(sero != cham), hc_r)
                for nhan, ihc, ipt in [("dong", hc, pt), ("tron", hc_r, pt_r)]:
                    if len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                        continue
                    th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], len(lv), lam=1.0)
                    _, _, Phc = TT.predict_grid(th, be, Xg[ihc], lv)
                    s = 1.0 - I.khoi_quan_sat(Phc, j[ihc], kind[ihc])
                    n = len(s)
                    q = float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n),
                                          method="higher"))
                    _, _, Pte = TT.predict_grid(th, be, Xg[te], lv)
                    tap = Pte >= (1.0 - q)
                    o.append(dict(thuoc=ab, cham=cham, hieu_chuan=hcs, nhanh=nhan,
                                  n_te=int(te.sum()), n_hc=n, n_pt=int(len(ipt)), q=q,
                                  phu=float(tap[np.arange(te.sum()), j[te]].mean()),
                                  rong=float(tap.sum(axis=1).mean())))
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.DataFrame(o)
    T.to_csv(out / "hj_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hj_theo_o.csv'}  ({len(T)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_hieu_chuan_dong_20270129")
    main(ap.parse_args())
