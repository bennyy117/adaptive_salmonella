"""Dot HI: tap du doan co bao dam (conformal) tren luoi pha loang, va chuyen dong vi khuan pha bao dam.

Dot HF cho thay do tin cua CHINH mo hinh hong (4 tren 9 thuoc). Dot HD cho thay do phu khoang gian lan
duoc (hang so am 30 dat 0,903). Nen cho con thieu la mot cach ra tap du doan CO BAO DAM.

Nhung bao dam ay doi tinh HOAN DOI DUOC, ma chia fold theo serovar thi vi pham dung dieu kien do.
Tep nay chay hai nhanh chi khac nhau o CACH CHIA, de co lap dung tac dong cua dong vi khuan.

  /c/Python313/python.exe code/gr1_mic/chay_hi.py --out results/mic_phu_hop_20270128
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
import mo_hinh_thu_tu as TT                             # noqa: E402

ALPHA = 0.10
SO_FOLD = 8


def khoi_quan_sat(P, j, kind):
    """Khoi xac suat mo hinh dat len KHOANG quan sat duoc (chiu duoc kiem duyet)."""
    C = np.cumsum(P, axis=1)
    n = np.arange(len(j))
    return np.where(kind == 1, C[n, j], np.where(kind == 2, 1.0 - C[n, j], P[n, j]))


def luoi(t, kind):
    lv = np.sort(np.unique(t))
    if (kind == 2).any() and t[kind == 2].max() >= lv[-1]:
        lv = np.append(lv, lv[-1] + 1.0)
    return lv


def mot_thuoc(t, sign, X, fold, chua_thay, rng):
    kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
    lv = luoi(t, kind)
    j = np.searchsorted(lv, t)
    cx = kind == 0                                      # quan sat do chinh xac
    o = []
    for f in range(SO_FOLD):
        te = (fold == f) & cx
        tr = fold != f
        if te.sum() < 20 or tr.sum() < 80:
            continue
        idx = np.flatnonzero(tr)
        rng.shuffle(idx)
        k = int(0.75 * len(idx))
        pt, hc = idx[:k], idx[k:]
        hc = hc[cx[hc]]                                 # hieu chuan CHI tren quan sat chinh xac
        if len(hc) < 40 or len(np.unique(j[pt])) < 2:
            continue
        th, be = TT.fit(X[pt], j[pt], kind[pt], len(lv), lam=1.0)
        _, _, Phc = TT.predict_grid(th, be, X[hc], lv)
        s = 1.0 - khoi_quan_sat(Phc, j[hc], kind[hc])
        n = len(s)
        q = float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n), method="higher"))
        _, _, Pte = TT.predict_grid(th, be, X[te], lv)
        tap = Pte >= (1.0 - q)                          # tap phu hop
        jt = j[te]
        phu = tap[np.arange(te.sum()), jt]
        rong = tap.sum(axis=1)
        # nen: tap xac suat cao nhat 0,90 cua CHINH M2, khong hieu chuan
        od = np.argsort(-Pte, axis=1)
        cs = np.take_along_axis(Pte, od, axis=1).cumsum(axis=1)
        kk = (cs < 0.90).sum(axis=1) + 1
        nen = np.zeros_like(tap)
        for i in range(te.sum()):
            nen[i, od[i, :kk[i]]] = True
        ct = chua_thay[te]
        o.append(dict(fold=f, n_te=int(te.sum()), n_hc=int(n), q=q,
                      phu=float(phu.mean()), rong=float(rong.mean()),
                      phu_nen=float(nen[np.arange(te.sum()), jt].mean()),
                      rong_nen=float(nen.sum(axis=1).mean()),
                      ti_chua_thay=float(ct.mean()),
                      rong_chua_thay=float(rong[ct].mean()) if ct.sum() >= 10 else np.nan,
                      rong_da_thay=float(rong[~ct].mean()) if (~ct).sum() >= 10 else np.nan))
    return pd.DataFrame(o)


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    tat = []
    for ab, g in lab.groupby("antibiotic"):
        g = g.drop_duplicates("genome_id")
        e = g[g.sign == "="]
        bs = e.groupby(e.serovar).size()
        if len(e) < 100 or e.t.nunique() < 3 or (bs >= 20).sum() < 5:
            continue
        g = g[g.serovar.notna()].reset_index(drop=True)
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kh = [tuple(r) for r in (Xg > 0).astype(int)]
        t0 = time.time()
        for nhan in ["ngau_nhien", "serovar"]:
            rng = np.random.default_rng(20270128)
            if nhan == "serovar":
                top = g.serovar.value_counts().index[:SO_FOLD]
                fold = np.array([list(top).index(s) if s in set(top) else -1 for s in g.serovar])
            else:
                fold = rng.integers(0, SO_FOLD, len(g))
            # ho so gene chua tung thay trong tap huan luyen cua fold ay
            ct = np.zeros(len(g), dtype=bool)
            for f in range(SO_FOLD):
                seen = {kh[i] for i in np.flatnonzero(fold != f)}
                for i in np.flatnonzero(fold == f):
                    ct[i] = kh[i] not in seen
            r = mot_thuoc(t, sign, Xg, fold, ct, np.random.default_rng(7))
            if len(r):
                r["thuoc"], r["nhanh"] = ab, nhan
                tat.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.concat(tat, ignore_index=True)
    T.to_csv(out / "hi_theo_fold.csv", index=False)
    print(f"\nda ghi {out / 'hi_theo_fold.csv'}  ({len(T)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_phu_hop_20270128")
    main(ap.parse_args())
