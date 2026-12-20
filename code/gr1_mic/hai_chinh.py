"""Dot HAI, buoc 1: chon do phat lam cho tung mo hinh hoc, TRUOC khi cham doan he nghien cuu.

Chon tren BON THUOC NGOAI nghien cuu (ampicillin, tetracycline, ceftriaxone,
trimethoprim/sulfamethoxazole): cung bo gen, cung 30 ho gene, nhung nhan MIC khong thuoc muoi thuoc
cua bai. Chia bo mot serovar, giong het phep cham chinh. Tieu chi: log hop ly co kiem duyet tren
serovar giu lai, gop tren moi o (tong log hop ly chia tong so quan sat). Hoa trong 1e-4 thi lay lam
LON hon (phat manh hon).

  /c/Python313/python.exe code/gr1_mic/hai_chinh.py --nhanh mlp,don --phan 1
"""
from pathlib import Path
import argparse
import sys
import time

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import chay_hi as I                                     # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402
import hai_mo_hinh as HM                                # noqa: E402

OUT = ROOT / "results/mic_gcn_thu_tu_20270221"
THUOC_CHINH = ["ampicillin", "tetracycline", "ceftriaxone", "trimethoprim/sulfamethoxazole"]
LUOI_LAM = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
MAX_ITER = 1500


def ma_tran_ke(kieu, Xtr, seed):
    """Tra A_mu cho nhanh: gcn do thi that, xao do thi xao giu bac, don chi vong tu than."""
    if kieu == "mlp":
        return None, {}
    A = HM.do_thi(Xtr)
    if kieu == "gcn":
        return HM.chuan_hoa(A), dict(so_canh=int(A.sum() // 2))
    if kieu == "xao":
        B, xong = HM.xao_giu_bac(A, seed)
        return HM.chuan_hoa(B), dict(so_canh=int(B.sum() // 2), trung=int((A & B).sum() // 2))
    if kieu == "don":
        return HM.chuan_hoa(np.zeros_like(A)), dict(so_canh=0)
    raise ValueError(kieu)


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    torch.set_num_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    nhanh = args.nhanh.split(",")
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    o = []
    for ab in THUOC_CHINH:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        K = len(lv)
        sero = g.serovar.values
        t0 = time.time()
        for cham in sorted(set(sero)):
            ite = np.flatnonzero(sero == cham)
            itr = np.flatnonzero(sero != cham)
            if len(ite) < 20 or len(itr) < 120 or len(np.unique(j[itr])) < 2:
                continue
            if "lin" in nhanh:
                th, be = TT.fit(Xg[itr], j[itr], kind[itr], K, lam=1.0)
                o.append(dict(thuoc=ab, cham=cham, nhanh="lin", lam=1.0, n_te=len(ite),
                              ll=TT.loglik(th, be, Xg[ite], j[ite], kind[ite]), so_buoc=-1,
                              grad=np.nan))
            for kieu in [k for k in nhanh if k != "lin"]:
                A_mu, tt = ma_tran_ke(kieu, Xg[itr], HM.hat_giong(ab, cham, "chinh", "do_thi"))
                for lam in LUOI_LAM:
                    th, f, info = HM.fit_hoc("mlp" if kieu == "mlp" else "gcn", Xg[itr], j[itr],
                                             kind[itr], K, lam=lam, seed=HM.hat_giong(ab, cham, "chinh"),
                                             A_mu=A_mu, max_iter=MAX_ITER)
                    o.append(dict(thuoc=ab, cham=cham, nhanh=kieu, lam=lam, n_te=len(ite),
                                  ll=HM.ll_tu_eta(th, f(Xg[ite]), j[ite], kind[ite]),
                                  so_buoc=info["so_buoc"], grad=info["grad_max"], **tt))
            print(f"  {ab[:24]:24s} {cham:12s} xong ({time.time() - t0:.0f}s)", flush=True)
        pd.DataFrame(o).to_csv(OUT / f"hai_chinh_phan{args.phan}.csv", index=False)
    pd.DataFrame(o).to_csv(OUT / f"hai_chinh_phan{args.phan}.csv", index=False)
    print("xong", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nhanh", required=True)
    ap.add_argument("--phan", required=True)
    main(ap.parse_args())
