"""Dot HM: tap du doan noi gi ve quyet dinh nhay hay khang.

Ba dot vua roi lam viec trong long may moc thong ke. Nguoi dung cuoi khong doc log hop ly, ho doc
NHAY hay KHANG. Tap du doan co mot cach doc tu nhien sang quyet dinh ay:

  tap nam TRON duoi nguong nhay  -> chac nhay
  tap nam TRON tren nguong khang -> chac khang
  tap VAT QUA nguong             -> khong chac, nen tra ve phong xet nghiem

Day khong phai mo hinh moi; day la cach DOC tap co san cua dot HK.

  /c/Python313/python.exe code/gr1_mic/chay_hm.py --out results/mic_quyet_dinh_20270201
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


def nhan_that(t, smax, rmin):
    """0 nhay, 1 trung gian, 2 khang. t tren thang log2, nguong tinh bang mg/L."""
    return np.where(t <= np.log2(smax), 0, np.where(t >= np.log2(rmin), 2, 1))


def quyet_dinh(tap, lv, smax, rmin):
    """Tra 0 chac nhay, 2 chac khang, 1 khong chac."""
    s_ok = lv <= np.log2(smax)
    r_ok = lv >= np.log2(rmin)
    chac_n = (tap & ~s_ok[None, :]).sum(axis=1) == 0
    chac_r = (tap & ~r_ok[None, :]).sum(axis=1) == 0
    return np.where(chac_n, 0, np.where(chac_r, 2, 1))


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    THUOC = [a for a in pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                                    index_col=0).index if a in H.CLSI]
    o = []
    for ab in THUOC:
        smax, rmin = H.CLSI[ab]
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
            # --- diem lech cheo theo dong (nhanh thang cua HK) ---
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
            _, bacB, Pte = TT.predict_grid(thB, beB, Xg[te], lv)
            that = nhan_that(t[te], smax, rmin)
            # --- nen diem: lay bac nang nhat cua chinh mo hinh ---
            nen = nhan_that(bacB, smax, rmin)
            # --- conformal cheo theo dong ---
            qc = nguong(s_cheo)
            qd_cheo = quyet_dinh(Pte >= (1.0 - qc), lv, smax, rmin)
            # --- conformal CHUAN, de so o tang quyet dinh (HM5) ---
            rng = np.random.default_rng(
                int(hashlib.md5(f"{ab}|{cham}".encode()).hexdigest()[:8], 16))
            kho = np.flatnonzero((sero != cham) & cx)
            k = max(40, int(0.25 * len(kho)))
            qd_chuan = None
            if k < len(kho) - 80:
                ihc = rng.choice(kho, size=k, replace=False)
                ipt = np.setdiff1d(itr, ihc)
                if len(ipt) >= 80 and len(np.unique(j[ipt])) >= 2:
                    th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], len(lv), lam=1.0)
                    _, _, Ph = TT.predict_grid(th, be, Xg[ihc], lv)
                    qa = nguong(1.0 - I.khoi_quan_sat(Ph, j[ihc], kind[ihc]))
                    _, _, PA = TT.predict_grid(th, be, Xg[te], lv)
                    qd_chuan = quyet_dinh(PA >= (1.0 - qa), lv, smax, rmin)
            # --- gan nguong: MIC that trong mot bac quanh mot nguong ---
            sat = (np.abs(t[te] - np.log2(smax)) <= 1) | (np.abs(t[te] - np.log2(rmin)) <= 1)
            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()),
                     n_khang=int((that == 2).sum()), n_nhay=int((that == 0).sum()),
                     n_trung_gian=int((that == 1).sum()),
                     sai_nen=(float((nen[that != 1] != that[that != 1]).mean())
                              if (that != 1).any() else np.nan),
                     vme_nen=(float(((nen == 0) & (that == 2)).sum() / max((that == 2).sum(), 1))
                              if (that == 2).any() else np.nan))
            for nhan, qd in [("cheo", qd_cheo), ("chuan", qd_chuan)]:
                if qd is None:
                    continue
                ch = qd != 1
                # loai vung TRUNG GIAN khoi ti le sai: cach doc tap khong bao gio tra ve
                # trung gian, nen de chung trong mau so thi chung LUON bi tinh la sai.
                sr = that != 1
                chs = ch & sr
                r[f"ti_chac_{nhan}"] = float(ch.mean())
                r[f"sai_chac_{nhan}"] = float((qd[chs] != that[chs]).mean()) if chs.any() else np.nan
                kr = (that == 2) & ch
                r[f"vme_chac_{nhan}"] = (float(((qd == 0) & (that == 2) & ch).sum()
                                               / max((that == 2).sum(), 1))
                                         if (that == 2).any() else np.nan)
                r[f"sat_chac_{nhan}"] = float(sat[ch].mean()) if ch.any() else np.nan
                r[f"sat_khong_chac_{nhan}"] = float(sat[~ch].mean()) if (~ch).sum() >= 10 else np.nan
                r[f"n_khong_chac_{nhan}"] = int((~ch).sum())
                del kr
            o.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.DataFrame(o)
    T.to_csv(out / "hm_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hm_theo_o.csv'}  ({len(T)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_quyet_dinh_20270201")
    main(ap.parse_args())
