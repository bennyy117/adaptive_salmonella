"""Dot HZ: cho hong co phai vi mo hinh nen yeu khong.

Chot truoc o results/mic_dac_trung_giau_20270213/PREREGISTRATION_HZ.md. KHONG doi sau khi chay.

Hai nhanh:
  A  nen : 30 ho gene, lam 1,0
  B  giau: 30 ho gene cong 28 cot tuong tac tung doi giua TAM ho tuong quan manh nhat voi muc MIC,
           chon HOAN TOAN trong tap huan luyen cua tung o; 58 dac trung, lam 4,0 (dat truoc, khong do tim)

  /c/Python313/python.exe code/gr1_mic/chay_hz.py --out results/mic_dac_trung_giau_20270213
"""
from pathlib import Path
import argparse
import hashlib
import itertools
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

TOP = 8
LAM_A, LAM_B = 1.0, 4.0


def chon_top(Xtr, jtr, ho):
    """Tam ho gene tuong quan manh nhat voi muc MIC, tinh CHI trong tap huan luyen."""
    r = []
    for c in range(Xtr.shape[1]):
        v = Xtr[:, c]
        r.append(0.0 if v.std() < 1e-9 else abs(float(np.corrcoef(v, jtr)[0, 1])))
    r = np.nan_to_num(np.array(r))
    return list(np.argsort(-r)[:TOP])


def giau(Xall, cot):
    """Ghep 30 cot goc voi 28 cot tuong tac tung doi giua cac cot da chon."""
    them = [Xall[:, a] * Xall[:, b] for a, b in itertools.combinations(cot, 2)]
    return np.hstack([Xall, np.array(them).T]) if them else Xall


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    ho = list(X.columns)
    THUOC = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    o = []
    for ab in THUOC:
        smax, rmin = H.CLSI.get(ab, (None, None))
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        X0 = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1,
                        np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        K = len(lv)
        cx = kind == 0
        y = (t >= np.log2(rmin)).astype(int) if rmin else np.zeros(len(t), int)
        sero = g.serovar.values
        t0 = time.time()
        for cham in sorted(set(sero)):
            # Hai dan so test, dung nhu cac dot truoc: do dong thuan va do phu hai phia tinh tren
            # quan sat DO CHINH XAC; ti le bo sot tinh tren TOAN BO tap test, vi quan sat bi kiem
            # duyet chinh la noi ca khang nam.
            te = (sero == cham) & cx
            te_all = sero == cham
            if te.sum() < 20:
                continue
            ite = np.flatnonzero(te)
            ite_all = np.flatnonzero(te_all)
            T = sorted(set(sero) - {cham})
            itr = np.flatnonzero(sero != cham)
            if len(itr) < 120 or len(np.unique(j[itr])) < 2:
                continue
            cot = chon_top(X0[itr], j[itr].astype(float), ho)
            Xb = giau(X0, cot)
            rng = np.random.default_rng(
                int(hashlib.md5(f"{ab}|{cham}".encode()).hexdigest()[:8], 16))
            kho = np.flatnonzero((sero != cham) & cx)
            nk = max(40, int(0.25 * len(kho)))
            if nk >= len(kho) - 80:
                continue
            ihc_s = rng.choice(kho, size=nk, replace=False)
            ipt_s = np.setdiff1d(itr, ihc_s)
            if len(ipt_s) < 80 or len(np.unique(j[ipt_s])) < 2:
                continue
            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()), n_te_all=int(te_all.sum()),
                     n_khang=int(y[ite_all].sum()),
                     so_muc=K, cot_chon="|".join(ho[c] for c in cot))
            hong = False
            for nhan, Xg, lam in [("A", X0, LAM_A), ("B", Xb, LAM_B)]:
                th, be = TT.fit(Xg[itr], j[itr], kind[itr], K, lam=lam)
                _, mod, Pte = TT.predict_grid(th, be, Xg[ite], lv)
                r[f"EA_{nhan}"] = float((np.abs(mod - t[te]) <= 1).mean())
                r[f"dung_{nhan}"] = float((mod == t[te]).mean())
                _, modtr, _ = TT.predict_grid(th, be, Xg[itr][cx[itr]], lv)
                r[f"EA_tr_{nhan}"] = float((np.abs(modtr - t[itr][cx[itr]]) <= 1).mean())
                # --- can tren mot phia, hieu chuan cheo dong ---
                ds, nd = [], 0
                for tt in T:
                    ihc = np.flatnonzero((sero == tt) & cx)
                    ipt = np.flatnonzero((sero != cham) & (sero != tt))
                    if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                        continue
                    th2, be2 = TT.fit(Xg[ipt], j[ipt], kind[ipt], K, lam=lam)
                    _, _, P = TT.predict_grid(th2, be2, Xg[ihc], lv)
                    ds.append(O.khoi_duoi(P, j[ihc]))
                    nd += 1
                if nd < 5 or sum(len(x) for x in ds) < 100:
                    hong = True
                    break
                _, _, PteL = TT.predict_grid(th, be, Xg[ite_all], lv)
                U = O.can_tren(PteL, O.nguong(np.concatenate(ds)))
                r[f"vd1_{nhan}"] = float((U >= K - 1).mean())
                if smax is not None:
                    cn = lv[U] <= np.log2(smax)
                    r[f"chac_{nhan}"] = float(cn.mean())
                    r[f"bo_sot_{nhan}"] = (float((cn & (y[ite_all] == 1)).sum() / y[ite_all].sum())
                                           if y[ite_all].sum() >= 5 else np.nan)
                # --- tap hai phia, chia doi chuan ---
                th3, be3 = TT.fit(Xg[ipt_s], j[ipt_s], kind[ipt_s], K, lam=lam)
                _, _, Phc = TT.predict_grid(th3, be3, Xg[ihc_s], lv)
                q = O.nguong(1.0 - I.khoi_quan_sat(Phc, j[ihc_s], kind[ihc_s]))
                _, _, PteA = TT.predict_grid(th3, be3, Xg[ite], lv)
                tap = PteA >= 1.0 - q
                r[f"phu_{nhan}"] = float(tap[np.arange(len(ite)), j[ite]].mean())
                r[f"rong_{nhan}"] = float(tap.sum(axis=1).mean())
                r[f"vd2_{nhan}"] = float((tap.sum(axis=1) >= K).mean())
            if not hong:
                o.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(o).to_csv(out / "hz_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hz_theo_o.csv'}  ({len(o)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_dac_trung_giau_20270213")
    main(ap.parse_args())
