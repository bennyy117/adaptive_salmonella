"""Dot HK: gop diem lech tu NHIEU dong giu lai, thay vi tin vao mot dong.

Dot HJ cho thay hieu chuan tren MOT serovar giu lai te hon cach tron, vi nguong tan hon 1,73 lan.
Mot dong khong cho ta bien thien giua cac dong, no cho ta dac thu cua dung dong ay.

Dot nay giu y tuong, bo cho hong: voi moi serovar t trong tap huan luyen, khop tren "T tru t" roi cham
diem lech tren t; GOP ca bay bo diem lech roi moi lay phan vi. Mo hinh dem du doan khop tren toan bo T.
Day la cau truc conformal cheo chuan, cho moi chi la chia theo DONG thay vi chia ngau nhien.

  /c/Python313/python.exe code/gr1_mic/chay_hk.py --out results/mic_cheo_dong_20270130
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
            # --- B: cheo theo dong ---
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
            if ndong < 5:
                continue
            s_b = np.concatenate(diem)
            if len(s_b) < 100:
                continue
            thB, beB = TT.fit(Xg[itr], j[itr], kind[itr], len(lv), lam=1.0)
            _, _, PteB = TT.predict_grid(thB, beB, Xg[te], lv)
            qB = nguong(s_b)
            tapB = PteB >= (1.0 - qB)
            o.append(dict(thuoc=ab, cham=cham, nhanh="cheo", n_te=int(te.sum()),
                          n_hc=len(s_b), n_dong=ndong, q=qB,
                          phu=float(tapB[np.arange(te.sum()), j[te]].mean()),
                          rong=float(tapB.sum(axis=1).mean())))
            # --- A: ngau nhien, cung kich thuoc tap hieu chuan ---
            rng = np.random.default_rng(
                int(hashlib.md5(f"{ab}|{cham}".encode()).hexdigest()[:8], 16))
            kho = np.flatnonzero((sero != cham) & cx)
            # BAN DAU em dat k = min(len(s_b), len(kho)-80), tuc hieu chuan tren GAN HET
            # du lieu va chi con ~300 bo gen de huan luyen, trong khi nhanh B huan luyen tren
            # ca 1.200. Quy tac doc chot truoc da bat duoc. Nay dung ti le CHUAN 75/25, dung
            # cach conformal chia doi van duoc dung trong thuc te.
            k = max(40, int(0.25 * len(kho)))
            if k >= len(kho) - 80:
                continue
            ihc = rng.choice(kho, size=k, replace=False)
            ipt = np.setdiff1d(itr, ihc)
            if len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                continue
            th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], len(lv), lam=1.0)
            _, _, P = TT.predict_grid(th, be, Xg[ihc], lv)
            qA = nguong(1.0 - I.khoi_quan_sat(P, j[ihc], kind[ihc]))
            _, _, PteA = TT.predict_grid(th, be, Xg[te], lv)
            tapA = PteA >= (1.0 - qA)
            o.append(dict(thuoc=ab, cham=cham, nhanh="ngau_nhien", n_te=int(te.sum()),
                          n_hc=k, n_dong=0, q=qA,
                          phu=float(tapA[np.arange(te.sum()), j[te]].mean()),
                          rong=float(tapA.sum(axis=1).mean())))
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.DataFrame(o)
    T.to_csv(out / "hk_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hk_theo_o.csv'}  ({len(T)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_cheo_dong_20270130")
    main(ap.parse_args())
