"""Dot HAI, buoc 0: kiem ham hop ly torch, kiem bo toi uu, do thoi gian, dem do thi. KHONG cham nhan
cua mot thuoc nghien cuu nao ngoai mot phep khop do thoi gian (khong ghi lai ket qua du doan).

  OMP_NUM_THREADS=3 /c/Python313/python.exe code/gr1_mic/hai_kiem.py
"""
from pathlib import Path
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


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    torch.set_num_threads(3)
    OUT.mkdir(parents=True, exist_ok=True)
    log = []

    def p(s):
        print(s, flush=True)
        log.append(s)

    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)

    # ---- 1. ham hop ly torch khop mo_hinh_thu_tu.loglik ----
    p("=== 1. ham hop ly torch so voi mo_hinh_thu_tu.loglik ===")
    rng = np.random.default_rng(0)
    lech_max = 0.0
    for lan in range(20):
        n, q, K = 300, 30, int(rng.integers(3, 10))
        Xr = (rng.random((n, q)) < 0.15).astype(float)
        theta = np.sort(rng.normal(0, 2, K - 1))
        beta = rng.normal(0, 1.5, q)
        j = rng.integers(0, K, n)
        kind = rng.integers(0, 3, n)
        a, b = TT.loglik(theta, beta, Xr, j, kind), HM.loglik_torch(theta, beta, Xr, j, kind)
        lech_max = max(lech_max, abs(a - b))
    p(f"   20 bo tham so ngau nhien (K 3 toi 9, ca ba kieu kiem duyet): lech lon nhat {lech_max:.2e}")
    # tren du lieu that cua thuoc NGOAI nghien cuu, tham so tu chinh TT.fit
    for ab in ["ampicillin", "tetracycline"]:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        th, be = TT.fit(Xg, j, kind, len(lv), lam=1.0)
        a, b = TT.loglik(th, be, Xg, j, kind), HM.loglik_torch(th, be, Xg, j, kind)
        lech_max = max(lech_max, abs(a - b))
        p(f"   {ab}: numpy {a:.10f}  torch {b:.10f}  lech {abs(a - b):.2e}")
        # ---- 2. bo toi uu torch tren mo hinh tuyen tinh phai dat muc tieu cua scipy ----
        nll_sp = -TT.loglik(th, be, Xg, j, kind) * len(j) + 1.0 * np.sum(be ** 2)
        tht, f, info = HM.fit_hoc("lin", Xg, j, kind, len(lv), lam=1.0, seed=0)
        be_t = f(np.eye(Xg.shape[1]))
        p(f"   {ab}: muc tieu phat scipy {nll_sp:.6f}  torch L-BFGS {info['muc_tieu']:.6f}  "
          f"(lech {info['muc_tieu'] - nll_sp:+.2e}; |beta lech| lon nhat "
          f"{np.abs(be_t - be).max():.2e}; {info['so_buoc']} buoc)")
    p(f"   KET LUAN: lech lon nhat {lech_max:.2e} -> {'KHOP (< 1e-6)' if lech_max < 1e-6 else 'LECH'}")

    # ---- 3. do thi, khong dung nhan ----
    p("\n=== 3. do thi dong xuat hien tren 1.677 bo gen co MIC (khong dung nhan) ===")
    keys = lab.genome_id.unique()
    Xa = X.loc[keys].values
    ten = list(X.columns)
    for ng in [0.2, 0.3, 0.4, 0.5]:
        A = HM.do_thi(Xa, nguong=ng)
        deg = A.sum(1)
        p(f"   nguong NPMI {ng}: {int(A.sum() // 2)} canh, {int((deg > 0).sum())} dinh co canh, "
          f"bac trung binh tren dinh co canh {deg[deg > 0].mean() if (deg > 0).any() else 0:.2f}")
    A = HM.do_thi(Xa)
    canh = [(ten[a], ten[b]) for a, b in np.argwhere(np.triu(A, 1))]
    p(f"   nguong chon {HM.NGUONG_NPMI}: cac canh {canh}")
    B, xong = HM.xao_giu_bac(A, seed=1)
    trung = int((A & B).sum() // 2)
    p(f"   xao giu bac: {xong} lan doi, bac giu nguyen {bool((A.sum(1) == B.sum(1)).all())}, "
      f"so canh trung voi goc {trung} / {int(A.sum() // 2)}")

    # ---- 4. thoi gian mot lan khop day du, mot thuoc mot fold ----
    p("\n=== 4. thoi gian mot lan khop, chloramphenicol, giu Kentucky (chi do gio, khong ghi du doan) ===")
    ab = "chloramphenicol"
    g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
    Xg = X.loc[g.genome_id].values
    t, sign = g.t.values, g.sign.values
    kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
    lv = I.luoi(t, kind)
    j = np.searchsorted(lv, t)
    itr = np.flatnonzero(g.serovar.values != "Kentucky")
    A_mu = HM.chuan_hoa(HM.do_thi(Xg[itr]))
    for kieu in ["lin_scipy", "mlp", "gcn"]:
        for lam in [1.0, 10.0]:
            t0 = time.time()
            if kieu == "lin_scipy":
                TT.fit(Xg[itr], j[itr], kind[itr], len(lv), lam=lam)
                info = dict(so_buoc=-1, grad_max=float("nan"))
            else:
                _, _, info = HM.fit_hoc(kieu, Xg[itr], j[itr], kind[itr], len(lv), lam=lam,
                                        seed=0, A_mu=A_mu)
            p(f"   {kieu:9s} lam {lam:5.1f}: {time.time() - t0:6.2f} s, {info['so_buoc']} buoc, "
              f"grad lon nhat {info['grad_max']:.1e}")
    (OUT / "kiem_hop_ly.txt").write_text("\n".join(log) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
