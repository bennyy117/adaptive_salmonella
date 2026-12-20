"""Dot HAI, buoc 2: chay chinh, bo mot serovar, muoi thuoc nghien cuu, 74 o.

Chot truoc o results/mic_gcn_thu_tu_20270221/PREREGISTRATION_HAI.md. KHONG doi tep nay sau khi chay.

Nam nhanh, cung dau ra logit tich luy co kiem duyet:
  lin  mo hinh tuyen tinh cua bai (mo_hinh_thu_tu.fit, lam 1), tuc nhanh A cua dot HAB
  mlp  mot lop an tanh tren 30 ho gene
  gcn  nhung ho gene qua hai lop tich chap do thi, do thi dong xuat hien tinh tren tap huan luyen
  xao  y het gcn, do thi xao giu bac
  don  y het gcn, do thi rong (chi vong tu than), tuc khong lan truyen gi

Cach chon o, hat giong va hai cach hieu chuan cua dot HAB giu NGUYEN, nen nhanh lin phai lap lai
dung cot _A cua results/mic_tang_cuong_20270216/hab_theo_o.csv. Them mot cach hieu chuan nua, cach
bai khuyen nghi (gop diem lech cheo dong cong conformal co trong so, nhu bo_du_doan_mic.py):

  P1 (giong HAB) hai phia: conformal chia doi chuan 75/25 trong tap huan luyen; mot phia: gop diem
     lech cheo dong, nguong khong trong so.
  P2 (khuyen nghi) ca hai phia lan mot phia: gop diem lech cheo dong, nguong co trong so ti so mat do
     giua bo gen hieu chuan va bo gen test (conformal_trong_so), alpha 0,10.

  /c/Python313/python.exe code/gr1_mic/hai_chay.py --thuoc "chloramphenicol;gentamicin" --phan 2
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import chay_hi as I                                     # noqa: E402
import chay_ho as O                                     # noqa: E402
import conformal_trong_so as W                          # noqa: E402
import mo_hinh_tang_cuong as TC                         # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402
import hai_mo_hinh as HM                                # noqa: E402
from hai_chinh import ma_tran_ke, MAX_ITER              # noqa: E402

OUT = ROOT / "results/mic_gcn_thu_tu_20270221"
NHANH = ["lin", "mlp", "gcn", "xao", "don"]
ALPHA = 0.10


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    torch.set_num_threads(1)
    out = Path(args.out) if args.out else OUT
    out.mkdir(parents=True, exist_ok=True)
    LAM = json.loads(Path(args.lam or (OUT / "hai_lam_chot.json")).read_text(encoding="utf-8"))["lam"]
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    THUOC = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    chon = [a for a in args.thuoc.split(";") if a]
    assert args.thu or all(a in THUOC for a in chon), chon
    o, luu = [], {}
    for ab in chon:
        smax, rmin = H.CLSI.get(ab, (None, None))
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        K = len(lv)
        cx = kind == 0
        y = (t >= np.log2(rmin)).astype(int) if rmin else np.zeros(len(t), int)
        sero = g.serovar.values
        t0 = time.time()
        for cham in sorted(set(sero)):
            # ---------------- chon o, y het chay_hab ----------------
            te = (sero == cham) & cx
            te_all = sero == cham
            if te.sum() < 20:
                continue
            ite, ite_all = np.flatnonzero(te), np.flatnonzero(te_all)
            T = sorted(set(sero) - {cham})
            itr = np.flatnonzero(sero != cham)
            if len(itr) < 120 or len(np.unique(j[itr])) < 2:
                continue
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
            cl = []
            for tt in T:
                ihc = np.flatnonzero((sero == tt) & cx)
                ipt = np.flatnonzero((sero != cham) & (sero != tt))
                if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                    continue
                cl.append((tt, ihc, ipt))
            if len(cl) < 5 or sum(len(c[1]) for c in cl) < 100:
                continue
            ihc_cl = np.concatenate([c[1] for c in cl])
            # ti so mat do: chi tu ho gene, chung cho moi nhanh
            wc, wt = W.ti_so_mat_do(Xg[ihc_cl], Xg[ite_all])
            ex = cx[ite_all]                                   # vi tri do chinh xac trong ite_all
            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()), n_te_all=int(te_all.sum()),
                     n_khang=int(y[ite_all].sum()), so_muc=K, n_dong=len(cl), n_hc=len(ihc_cl),
                     co_hieu_dung=W.co_hieu_dung(wc))
            key0 = f"{ab}|{cham}"
            luu[f"{key0}|wc"], luu[f"{key0}|wt"] = wc, wt
            luu[f"{key0}|ihc_s"] = ihc_s

            for nh in NHANH:
                tg = time.time()
                info_main = {}

                def khop(ii, ten_lan):
                    """Tra (theta, ham eta, thong tin) cho nhanh nh tren chi so ii."""
                    if nh == "lin":
                        th, be = TT.fit(Xg[ii], j[ii], kind[ii], K, lam=1.0)
                        return th, (lambda Z, be=be: np.asarray(Z, dtype=float) @ be), {}
                    A_mu, tt_ = ma_tran_ke(nh, Xg[ii], HM.hat_giong(ab, cham, ten_lan, "do_thi"))
                    th, f, info = HM.fit_hoc("mlp" if nh == "mlp" else "gcn", Xg[ii], j[ii],
                                             kind[ii], K, lam=LAM[nh],
                                             seed=HM.hat_giong(ab, cham, ten_lan),
                                             A_mu=A_mu, max_iter=MAX_ITER)
                    info.update(tt_)
                    return th, f, info

                # --- mo hinh chinh tren toan tap huan luyen ---
                th, f, info_main = khop(itr, "chinh")
                e_all, e_tr = f(Xg[ite_all]), f(Xg[itr])
                luu[f"{key0}|{nh}|chinh|theta"] = th
                luu[f"{key0}|{nh}|chinh|eta_te"] = e_all
                luu[f"{key0}|{nh}|chinh|eta_tr"] = e_tr
                r[f"ll_{nh}"] = HM.ll_tu_eta(th, e_all, j[ite_all], kind[ite_all])
                r[f"ll_tr_{nh}"] = HM.ll_tu_eta(th, e_tr, j[itr], kind[itr])
                _, mod, _ = TC.du_doan(th, f, Xg[ite], lv)
                r[f"EA_{nh}"] = float((np.abs(mod - t[te]) <= 1).mean())
                r[f"dung_{nh}"] = float((mod == t[te]).mean())
                _, _, PteL = TC.du_doan(th, f, Xg[ite_all], lv)
                for k in ("so_buoc", "grad_max", "so_canh", "trung"):
                    if k in info_main:
                        r[f"{k}_{nh}"] = info_main[k]
                if nh == "gcn":                                # nhieu do hat giong khoi tao, mo ta
                    th_b, f_b, _ = HM.fit_hoc("gcn", Xg[itr], j[itr], kind[itr], K, lam=LAM["gcn"],
                                              seed=HM.hat_giong(ab, cham, "chinh2"),
                                              A_mu=ma_tran_ke("gcn", Xg[itr], 0)[0],
                                              max_iter=MAX_ITER)
                    e_b = f_b(Xg[ite_all])
                    luu[f"{key0}|gcn|chinh2|theta"] = th_b
                    luu[f"{key0}|gcn|chinh2|eta_te"] = e_b
                    r["ll_gcn_hat2"] = HM.ll_tu_eta(th_b, e_b, j[ite_all], kind[ite_all])

                # --- diem lech cheo dong ---
                d1, d2 = [], []
                for tt, ihc, ipt in cl:
                    th2, f2, _ = khop(ipt, f"cheo|{tt}")
                    e2 = f2(Xg[ihc])
                    luu[f"{key0}|{nh}|cheo|{tt}|theta"] = th2
                    luu[f"{key0}|{nh}|cheo|{tt}|eta"] = e2
                    _, _, P = TC.du_doan(th2, f2, Xg[ihc], lv)
                    d1.append(O.khoi_duoi(P, j[ihc]))
                    d2.append(1.0 - I.khoi_quan_sat(P, j[ihc], kind[ihc]))
                D1, D2 = np.concatenate(d1), np.concatenate(d2)

                # --- P1, giong het HAB ---
                U = O.can_tren(PteL, O.nguong(D1))
                r[f"vd1_{nh}"] = float((U >= K - 1).mean())
                if smax is not None:
                    cn = lv[U] <= np.log2(smax)
                    r[f"chac_{nh}"] = float(cn.mean())
                    r[f"bo_sot_{nh}"] = (float((cn & (y[ite_all] == 1)).sum() / y[ite_all].sum())
                                         if y[ite_all].sum() >= 5 else np.nan)
                th3, f3, _ = khop(ipt_s, "chia_doi")
                eh, et = f3(Xg[ihc_s]), f3(Xg[ite])
                luu[f"{key0}|{nh}|chia_doi|theta"] = th3
                luu[f"{key0}|{nh}|chia_doi|eta_hc"] = eh
                luu[f"{key0}|{nh}|chia_doi|eta_te"] = et
                _, _, Phc = TC.du_doan(th3, f3, Xg[ihc_s], lv)
                q = O.nguong(1.0 - I.khoi_quan_sat(Phc, j[ihc_s], kind[ihc_s]))
                _, _, PteA = TC.du_doan(th3, f3, Xg[ite], lv)
                tap = PteA >= 1.0 - q
                r[f"phu_{nh}"] = float(tap[np.arange(len(ite)), j[ite]].mean())
                r[f"rong_{nh}"] = float(tap.sum(axis=1).mean())
                r[f"vd2_{nh}"] = float((tap.sum(axis=1) >= K).mean())

                # --- P2, cach bai khuyen nghi: cheo dong cong trong so ---
                q2 = np.array([W.nguong_co_trong_so(D2, wc, wt[i], ALPHA) for i in range(len(ite_all))])
                tap2 = PteL >= (1.0 - q2)[:, None]
                jx = j[ite_all][ex]
                r[f"phuw_{nh}"] = float(tap2[ex][np.arange(ex.sum()), jx].mean())
                r[f"rongw_{nh}"] = float(tap2[ex].sum(axis=1).mean())
                r[f"vd2w_{nh}"] = float((tap2[ex].sum(axis=1) >= K).mean())
                q1 = np.array([W.nguong_co_trong_so(D1, wc, wt[i], ALPHA) for i in range(len(ite_all))])
                Uw = np.array([O.can_tren(PteL[i:i + 1], q1[i])[0] for i in range(len(ite_all))],
                              dtype=int)
                r[f"vd1w_{nh}"] = float((Uw >= K - 1).mean())
                if smax is not None:
                    cnw = lv[Uw] <= np.log2(smax)
                    r[f"chacw_{nh}"] = float(cnw.mean())
                    r[f"bo_sotw_{nh}"] = (float((cnw & (y[ite_all] == 1)).sum() / y[ite_all].sum())
                                          if y[ite_all].sum() >= 5 else np.nan)
                r[f"giay_{nh}"] = round(time.time() - tg, 1)
            o.append(r)
            print(f"  {ab[:24]:24s} {cham:12s} ll lin {r['ll_lin']:+.4f} mlp {r['ll_mlp']:+.4f} "
                  f"gcn {r['ll_gcn']:+.4f} xao {r['ll_xao']:+.4f} don {r['ll_don']:+.4f}  "
                  f"({time.time() - t0:.0f}s)", flush=True)
            pd.DataFrame(o).to_csv(out / f"hai_theo_o_phan{args.phan}.csv", index=False)
            np.savez_compressed(out / f"hai_du_doan_phan{args.phan}.npz", **luu)
            if args.toi_da_o and len(o) >= args.toi_da_o:
                break
    pd.DataFrame(o).to_csv(out / f"hai_theo_o_phan{args.phan}.csv", index=False)
    np.savez_compressed(out / f"hai_du_doan_phan{args.phan}.npz", **luu)
    print(f"xong {len(o)} o", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--thuoc", required=True)
    ap.add_argument("--phan", required=True)
    ap.add_argument("--out", default="")
    ap.add_argument("--lam", default="")
    ap.add_argument("--thu", action="store_true", help="thu may tren thuoc ngoai nghien cuu")
    ap.add_argument("--toi_da_o", type=int, default=0)
    main(ap.parse_args())
