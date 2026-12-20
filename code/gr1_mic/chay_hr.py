"""Dot HR: bao truoc do phu vo, truoc khi co nhan.

Chot truoc o results/mic_bao_truoc_20270206/PREREGISTRATION_HR.md. KHONG doi tep nay sau khi chay.

Tren mot dong moi ta khong do duoc do phu vi khong co nhan MIC. Dot nay hoi: nam dai luong tinh
HOAN TOAN tu bo gen test va tu dau ra mo hinh, khong dung nhan test, co bao truoc duoc o nao sap
vo khong, va co dung de CHON cho noi rong khong.

  /c/Python313/python.exe code/gr1_mic/chay_hr.py --out results/mic_bao_truoc_20270206
"""
from pathlib import Path
import argparse
import hashlib
import sys
import time

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import chay_hi as I                                     # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402

ALPHA = 0.10


def nguong(s):
    n = len(s)
    return float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n), method="higher"))


def auc_mien(Xtr, Xte):
    """AUC ngoai gap cua bo phan loai phan biet huan luyen voi test, chi tu ho gene.

    Day la phep do dich chuyen hiep bien chuan. 0,5 la khong phan biet duoc, 1,0 la tach han.
    """
    Z = np.vstack([Xtr, Xte])
    y = np.r_[np.zeros(len(Xtr)), np.ones(len(Xte))]
    k = int(min(5, (y == 1).sum(), (y == 0).sum()))
    if k < 3:
        return np.nan
    cv = StratifiedKFold(n_splits=k, shuffle=True, random_state=0)
    p = cross_val_predict(
        LogisticRegression(max_iter=2000, C=1.0, class_weight="balanced"),
        Z, y, cv=cv, method="predict_proba")[:, 1]
    return float(roc_auc_score(y, p))


def kc_gene(Xtr, Xte):
    """Trung binh tren test cua khoang cach Hamming NHO NHAT toi bat ky bo gen huan luyen nao."""
    d = np.abs(Xte[:, None, :] - Xtr[None, :, :]).sum(axis=2) if len(Xte) * len(Xtr) < 4e6 else None
    if d is None:                                        # tranh toan bo ma tran khi qua lon
        m = np.empty(len(Xte))
        for i in range(len(Xte)):
            m[i] = np.abs(Xtr - Xte[i]).sum(axis=1).min()
        return float(m.mean())
    return float(d.min(axis=1).mean())


def gene_la(Xtr, Xte):
    """Ti le bo gen test mang it nhat mot ho gene VANG MAT hoan toan trong tap huan luyen."""
    vang = Xtr.max(axis=0) == 0
    if not vang.any():
        return 0.0
    return float((Xte[:, vang].max(axis=1) > 0).mean())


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
            ite = np.flatnonzero(te)
            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()), n_tr=len(itr))

            # --- mo hinh day du tren itr: dung cho CA nhanh rong LAN cac dai luong chan doan ---
            thB, beB = TT.fit(Xg[itr], j[itr], kind[itr], len(lv), lam=1.0)
            Ete, _, PteB = TT.predict_grid(thB, beB, Xg[ite], lv)
            Etr, _, PtrB = TT.predict_grid(thB, beB, Xg[itr], lv)

            # --- nam dai luong bao truoc, KHONG cai nao cham vao nhan test ---
            r["auc_mien"] = auc_mien(Xg[itr], Xg[ite])
            # doi chung RONG: chia NGAU NHIEN chinh tap huan luyen lam doi thi auc phai ve 0,5.
            # Lan dau em chia itr[:h] va itr[h:] theo THU TU va duoc 0,796; do la chia nham theo
            # serovar, khong phai doi chung. Chia ngau nhien that cho 0,506.
            rg0 = np.random.default_rng(int(hashlib.md5(f"dc|{ab}|{cham}".encode())
                                            .hexdigest()[:8], 16))
            dc = []
            for _ in range(3):
                pm = rg0.permutation(itr)
                dc.append(auc_mien(Xg[pm[:len(pm) // 2]], Xg[pm[len(pm) // 2:]]))
            r["auc_doi_chung"] = float(np.nanmean(dc))
            r["nghi_ngo"] = float((1.0 - PteB.max(axis=1)).mean())
            r["kc_gene"] = kc_gene(Xg[itr], Xg[ite])
            r["gene_la"] = gene_la(Xg[itr], Xg[ite])
            r["lech_tam"] = float(abs(Ete.mean() - Etr.mean()))

            # --- nhanh RONG: gop diem lech cheo dong, y het dot HK ---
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
            qB = nguong(s_b)
            tapB = PteB >= (1.0 - qB)
            r.update(n_hc_rong=len(s_b), n_dong=ndong, q_rong=qB,
                     phu_rong=float(tapB[np.arange(te.sum()), j[te]].mean()),
                     rong_rong=float(tapB.sum(axis=1).mean()))

            # --- nhanh HEP: conformal chia 75/25 chuan, y het dot HK ---
            rng = np.random.default_rng(
                int(hashlib.md5(f"{ab}|{cham}".encode()).hexdigest()[:8], 16))
            kho = np.flatnonzero((sero != cham) & cx)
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
            _, _, PteA = TT.predict_grid(th, be, Xg[ite], lv)
            tapA = PteA >= (1.0 - qA)
            r.update(n_hc_hep=k, q_hep=qA,
                     phu_hep=float(tapA[np.arange(te.sum()), j[te]].mean()),
                     rong_hep=float(tapA.sum(axis=1).mean()))
            r["hut_phu"] = 0.90 - r["phu_hep"]
            o.append(r)
            print(f"    {ab[:20]:20s} {cham:12s} hep {r['phu_hep']:.3f} "
                  f"rong {r['phu_rong']:.3f}  auc {r['auc_mien']:.3f} "
                  f"nghi {r['nghi_ngo']:.3f}", flush=True)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    F = pd.DataFrame(o)
    F.to_csv(out / "hr_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hr_theo_o.csv'}  ({len(F)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_bao_truoc_20270206")
    main(ap.parse_args())
