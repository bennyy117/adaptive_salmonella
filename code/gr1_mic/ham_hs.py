"""Dot HAM: ban sao cua chay_hs.py, CHI DOI NHAN KHANG sang nhan dung theo CLSI cho quan sat kiem duyet.

Nhan cu `t >= log2(R)` goi "> R/2" la khong khang (227 sulfisoxazole, 10 cefoxitin). Nhan moi lay
`nhan_khang(t, kind, rmin, "kiem_duyet")` tu hah_kha_thi.py. Moi dong khac giu nguyen; trong so lop
van tinh lai tu nhan trong tung tap con nhu ban goc. Chot truoc o
results/mic_nhan_dung_20270222/PREREGISTRATION_HAM.md.

  OMP_NUM_THREADS=3 /c/Python313/python.exe code/gr1_mic/ham_hs.py --out results/mic_nhan_dung_20270222

Ghi chu cua ban goc giu nguyen ben duoi.
Dot HS: doi HAM MUC TIEU cua mo hinh thu tu, kiem thang ket luan cua dot HQ.

Chot truoc o results/mic_doi_muc_tieu_20270207/PREREGISTRATION_HS.md. KHONG doi tep nay sau khi chay.

Nam nhanh:
  A  nen, y het HQ nhanh A
  B  hop ly co TRONG SO CAN BANG
  C  hop ly cong PHAT LECH, kappa co dinh 1,0
  D  A cong chot chan o tang quyet dinh (= HQ nhanh C), MOC so sanh
  E  B cong chot chan

  /c/Python313/python.exe code/gr1_mic/chay_hs.py --out results/mic_doi_muc_tieu_20270207
"""
from pathlib import Path
import argparse
import sys
import time

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import chay_hi as I                                     # noqa: E402
import hah_kha_thi as HK                                # noqa: E402
import chay_ho as O                                     # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402
import mo_hinh_thu_tu_w as TW                           # noqa: E402

KAPPA = 1.0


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
        y = HK.nhan_khang(t, kind, rmin, "kiem_duyet") if rmin else np.zeros(len(t), int)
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

            # ---- chot chan: diem bo phan loai, tinh NGOAI fold, y het dot HQ ----
            diem = np.full(len(g), np.nan)
            co_bpl = rmin is not None and len(np.unique(y[itr])) > 1 and y[itr].sum() >= 5
            if co_bpl:
                for tt in T:
                    i_in = np.flatnonzero((sero != cham) & (sero != tt))
                    i_ra = np.flatnonzero(sero == tt)
                    if len(i_in) < 80 or len(np.unique(y[i_in])) < 2:
                        continue
                    m = LogisticRegression(max_iter=2000, class_weight="balanced")
                    m.fit(Xg[i_in], y[i_in])
                    diem[i_ra] = m.predict_proba(Xg[i_ra])[:, 1]
                m = LogisticRegression(max_iter=2000, class_weight="balanced")
                m.fit(Xg[itr], y[itr])
                diem[ite] = m.predict_proba(Xg[ite])[:, 1]
                if np.isnan(diem[itr]).any():
                    diem[itr] = np.where(np.isnan(diem[itr]), np.nanmedian(diem[itr]), diem[itr])
                am = diem[itr][y[itr] == 0]
                ng_bpl = float(np.quantile(am, 0.95)) if len(am) >= 5 else np.inf
            else:
                ng_bpl = np.inf

            def chay(can_bang=False, kappa=0.0):
                """Tra can tren U cho tap test, voi mot ham muc tieu cho truoc.

                Trong so can bang phai tinh TREN CHINH TAP CON dang khop. Ban dau em tinh mot lan
                tren toan bo y roi cat lay phan huan luyen; nhu the ti so trong so muon can bang lop
                cua TAP TEST, va tong trong so khong con bang co tap nen muc phat L2 cung lech so voi
                nhanh nen. Tinh tren tap con thi ca hai bien mat, vi cong thuc can bang luon cho tong
                trong so dung bang co tap.
                """
                ds, nd = [], 0
                for tt in T:
                    ihc = np.flatnonzero((sero == tt) & cx)
                    ipt = np.flatnonzero((sero != cham) & (sero != tt))
                    if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                        continue
                    if not can_bang and not kappa:
                        th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], len(lv), lam=1.0)
                    else:
                        th, be = TW.fit_w(Xg[ipt], j[ipt], kind[ipt], len(lv), lam=1.0,
                                          w=TW.trong_so_can_bang(y[ipt]) if can_bang else None,
                                          kappa=kappa)
                    _, _, P = TT.predict_grid(th, be, Xg[ihc], lv)
                    ds.append(O.khoi_duoi(P, j[ihc]))
                    nd += 1
                if nd < 5 or sum(len(x) for x in ds) < 100:
                    return None
                q = O.nguong(np.concatenate(ds))
                if not can_bang and not kappa:
                    th, be = TT.fit(Xg[itr], j[itr], kind[itr], len(lv), lam=1.0)
                else:
                    th, be = TW.fit_w(Xg[itr], j[itr], kind[itr], len(lv), lam=1.0,
                                      w=TW.trong_so_can_bang(y[itr]) if can_bang else None,
                                      kappa=kappa)
                _, _, Pte = TT.predict_grid(th, be, Xg[ite], lv)
                return O.can_tren(Pte, q)

            UA = chay()
            if UA is None:
                continue
            UB = chay(can_bang=True) if rmin is not None else None
            UC = chay(kappa=KAPPA)
            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()), n_khang=int(y[ite].sum()))
            for nhan, U, chan in [("A", UA, False), ("B", UB, False), ("C", UC, False),
                                  ("D", UA, True), ("E", UB, True)]:
                if U is None:
                    continue
                phu = np.where(kind[ite] == 2, U > j[ite], U >= j[ite])
                r[f"phu_{nhan}"] = float(phu.mean())
                r[f"vo_dung_{nhan}"] = float((U >= len(lv) - 1).mean())
                if smax is not None:
                    cn = lv[U] <= np.log2(smax)
                    if chan and co_bpl:
                        cn = cn & (diem[ite] <= ng_bpl)
                    r[f"ti_chac_{nhan}"] = float(cn.mean())
                    r[f"bo_sot_{nhan}"] = (float((cn & (y[ite] == 1)).sum() / y[ite].sum())
                                           if y[ite].sum() >= 5 else np.nan)
            o.append(r)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(o).to_csv(out / "hs_theo_o.csv", index=False)
    print(f"\nda ghi {out / 'hs_theo_o.csv'}  ({len(o)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_nhan_dung_20270222")
    main(ap.parse_args())
