"""Dot HAP: mang mot lop an thay phan tuyen tinh trong duong ong khuyen nghi.

Chot truoc o results/mic_mlp_xac_nhan_20270222/PREREGISTRATION_HAP.md. KHONG doi tep ay sau khi chay.

Hai nhanh, chi khac phan du bao eta(x):
  lin  dung BoDuDoanMIC: hop ly can bang lop (mo_hinh_thu_tu_w.fit_w), gop diem lech cheo dong,
       hieu chuan lai bang ti so mat do, alpha 0,10
  mlp  eta = w2 . tanh(W1'x + b1) cua hai_mo_hinh, 16 don vi, lam 3, CUNG trong so can bang lop nhan
       vao log hop ly tung quan sat; L-BFGS toi da 1.500 buoc nhu HAI

  /c/Python313/python.exe code/gr1_mic/hap_mlp.py --khung cong        (cong G0)
  /c/Python313/python.exe code/gr1_mic/hap_mlp.py --khung ngoai       (khung chinh, muoi serovar moi)
  /c/Python313/python.exe code/gr1_mic/hap_mlp.py --khung loso --thuoc "chloramphenicol"
"""
from pathlib import Path
import argparse
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np                                       # noqa: E402
import pandas as pd                                      # noqa: E402
import torch                                             # noqa: E402

torch.set_num_threads(1)
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import bo_du_doan_mic as BD                              # noqa: E402
import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import chay_ho as O                                      # noqa: E402
import conformal_trong_so as W                           # noqa: E402
import hai_mo_hinh as HM                                 # noqa: E402
import mo_hinh_thu_tu as TT                              # noqa: E402
import mo_hinh_thu_tu_w as TW                            # noqa: E402
from hah_kha_thi import nhan_khang                       # noqa: E402

OUT = ROOT / "results/mic_mlp_xac_nhan_20270222"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
LAM_MLP = 3.0
MAX_ITER = 1500
ALPHA = 0.10
MOI = ["Typhimurium", "Hadar", "Reading", "Schwarzengrund", "Derby", "I 4,[5],12:i:-", "Agona",
       "Senftenberg", "IIIa 18:z4,z23:-", "Muenchen"]
DOI_CHUNG = ["Kentucky", "Heidelberg", "Enteritidis"]
TAM = ["Anatum", "Enteritidis", "Heidelberg", "Infantis", "Kentucky", "Montevideo", "Newport",
       "Saintpaul"]


def kieu(sign):
    sign = np.asarray(sign, dtype=object)
    return np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))


def nhan(t, sign, ab):
    """Nhan khang DUNG (ton trong kiem duyet); None khi thuoc khong co nguong CLSI."""
    if ab not in H.CLSI:
        return None
    return nhan_khang(np.asarray(t, dtype=float), kieu(sign), H.CLSI[ab][1], "kiem_duyet").astype(int)


def fit_mlp_w(X, j, kind, K, lam, w, seed, max_iter=MAX_ITER):
    """Nhu hai_mo_hinh.fit_hoc('mlp', ...) nhung log hop ly tung quan sat nhan trong so w."""
    X = np.asarray(X, dtype=float)
    Xt = torch.as_tensor(X)
    jt = torch.as_tensor(np.asarray(j), dtype=torch.long)
    kt = torch.as_tensor(np.asarray(kind), dtype=torch.long)
    wt = torch.as_tensor(np.asarray(w, dtype=float))
    m = HM.MoHinhHoc("mlp", X.shape[1], K, HM._nguong_dau(np.asarray(j), K), seed)
    opt = torch.optim.LBFGS(m.parameters(), lr=1.0, max_iter=max_iter, max_eval=int(max_iter * 1.5),
                            history_size=20, tolerance_grad=1e-7, tolerance_change=1e-11,
                            line_search_fn="strong_wolfe")

    def muc_tieu():
        opt.zero_grad()
        f = -(wt * HM.log_p_torch(m.theta(), m.eta(Xt), jt, kt)).sum() + lam * m.phat()
        f.backward()
        return f

    opt.step(muc_tieu)
    with torch.no_grad():
        f = float(-(wt * HM.log_p_torch(m.theta(), m.eta(Xt), jt, kt)).sum() + lam * m.phat())
    st = opt.state[opt._params[0]]
    theta = m.theta().detach().numpy().copy()
    m.eval()

    def eta_ham(Z):
        with torch.no_grad():
            return m.eta(torch.as_tensor(np.asarray(Z, dtype=float))).numpy().copy()
    return theta, eta_ham, dict(muc_tieu=f, so_buoc=int(st.get("n_iter", -1)))


class DuongOng:
    """BoDuDoanMIC voi phan du bao thay duoc. Cung lam tung buoc nhu ban goc."""

    def __init__(self, nhanh, ab, alpha=ALPHA, toi_thieu_dong=10):
        self.nhanh = nhanh
        self.ab = ab
        self.alpha = float(alpha)
        self.toi_thieu_dong = int(toi_thieu_dong)
        self.so_buoc_ = []

    def _khop(self, X, j, kind, khang, ii, ten):
        w = TW.trong_so_can_bang(np.asarray(khang)[ii]) if khang is not None else None
        if self.nhanh == "lin":
            if w is not None:
                th, be = TW.fit_w(X[ii], j[ii], kind[ii], self.K_, lam=1.0, w=w)
            else:
                th, be = TT.fit(X[ii], j[ii], kind[ii], self.K_, lam=1.0)
            return th, (lambda Z, be=be: np.asarray(Z, dtype=float) @ be)
        th, f, info = fit_mlp_w(X[ii], j[ii], kind[ii], self.K_, LAM_MLP,
                                w if w is not None else np.ones(len(ii)),
                                HM.hat_giong(self.ab, "HAP", ten))
        self.so_buoc_.append(info["so_buoc"])
        return th, f

    @staticmethod
    def _P(theta, f, X):
        eta = f(np.asarray(X, dtype=float))
        C = TT._cum(theta, eta)
        Cf = np.hstack([C, np.ones((len(eta), 1))])
        P = np.diff(np.hstack([np.zeros((len(eta), 1)), Cf]), axis=1)
        P = np.clip(P, 1e-12, None)
        return P / P.sum(axis=1, keepdims=True)

    def fit(self, X, t, sign, dong, khang=None, ten_lo=""):
        X = np.asarray(X, dtype=float)
        t = np.asarray(t, dtype=float)
        kind = kieu(sign)
        dong = np.asarray(dong, dtype=object)
        self.muc_ = I.luoi(t, kind)
        self.K_ = len(self.muc_)
        j = np.searchsorted(self.muc_, t)
        cx = kind == 0
        diem2, diem1, idx = [], [], []
        for d in sorted(set(dong)):
            ihc = np.flatnonzero((dong == d) & cx)
            ipt = np.flatnonzero(dong != d)
            if len(ihc) < self.toi_thieu_dong or len(ipt) < 80:
                continue
            if len(np.unique(j[ipt])) < 2:
                continue
            th, f = self._khop(X, j, kind, khang, ipt, f"{ten_lo}|cheo|{d}")
            P = self._P(th, f, X[ihc])
            diem2.append(1.0 - I.khoi_quan_sat(P, j[ihc], kind[ihc]))
            diem1.append(O.khoi_duoi(P, j[ihc]))
            idx.append(ihc)
        if not diem2:
            raise RuntimeError("khong gop cheo dong duoc")
        self.diem2_ = np.concatenate(diem2)
        self.diem1_ = np.concatenate(diem1)
        self.X_hc_ = X[np.concatenate(idx)]
        self.theta_, self.f_ = self._khop(X, j, kind, khang, np.arange(len(t)), f"{ten_lo}|chinh")
        return self

    def _nguong(self, X, diem):
        wc, wt = W.ti_so_mat_do(self.X_hc_, np.asarray(X, dtype=float))
        return np.array([W.nguong_co_trong_so(diem, wc, wt[i], self.alpha) for i in range(len(X))])

    def tap_du_doan(self, X):
        P = self._P(self.theta_, self.f_, X)
        q = self._nguong(X, self.diem2_)
        return P >= (1.0 - q[:, None])

    def can_tren(self, X):
        P = self._P(self.theta_, self.f_, X)
        q = self._nguong(X, self.diem1_)
        return np.array([O.can_tren(P[i:i + 1], q[i])[0] for i in range(len(P))], dtype=int)


def huan_luyen():
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    lab = lab[lab.serovar.isin(TAM)]
    return lab, X


def lo_ngoai():
    giu = pd.read_csv(HAG / "hag_thuoc_giu.csv")
    F = pd.read_csv(HAG / f"hag_dac_trung_{giu.cach.iloc[0]}.csv",
                    dtype={"genome_id": str}).set_index("genome_id")
    M = pd.read_csv(HAG / "hag_mic_sach.csv", dtype={"genome_id": str, "sign": str})
    for c in ["trong_cohort_raw", "trung_biosample", "serovar_tam"]:
        M[c] = M[c].astype(str) == "True"
    M = M[~M.trong_cohort_raw & ~M.trung_biosample]
    lo = {("moi", s): M[(~M.serovar_tam) & (M.nhom == s)] for s in MOI}
    lo.update({("doi_chung", s): M[M.serovar_tam & (M.nhom == s)] for s in DOI_CHUNG})
    return list(giu[giu.giu].thuoc), F, lo


def ghi_bo_gen(rows, tap, s, ab, d, mo):
    sg = d.sign.fillna("=").values
    kind = kieu(sg)
    cx = kind == 0
    y = nhan(d.t.values, sg, ab)
    r = dict(tap=tap, nhom=s, thuoc=ab, genome_id=d.genome_id.values, t=d.t.values, sign=sg,
             kind=kind, khang=(y if y is not None else np.full(len(d), -1)))
    for nh, m in mo.items():
        Xte = m["X"]
        U = m["m"].can_tren(Xte)
        r[f"muc_tren_{nh}"] = m["m"].muc_[U]
        r[f"chac_{nh}"] = (m["m"].muc_[U] <= np.log2(H.CLSI[ab][0])) if ab in H.CLSI \
            else np.zeros(len(d), dtype=bool)
        p = np.full(len(d), np.nan)
        wd = np.full(len(d), np.nan)
        if cx.sum():
            K = len(m["m"].muc_)
            jt = np.clip(np.searchsorted(m["m"].muc_, d.t.values, side="left"), 0, K - 1)
            tp = m["m"].tap_du_doan(Xte[cx])
            p[cx] = tp[np.arange(int(cx.sum())), jt[cx]]
            wd[cx] = tp.sum(axis=1)
        r[f"phu_{nh}"] = p
        r[f"rong_{nh}"] = wd
    rows.append(pd.DataFrame(r))


def khung_ngoai(args):
    lab, _ = huan_luyen()
    THUOC, F, lo = lo_ngoai()
    if args.thuoc:
        THUOC = args.thuoc.split(",")
    rows = []
    for ab in THUOC:
        t0 = time.time()
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xtr = F.loc[g.genome_id].values.astype(float)
        y = nhan(g.t.values, g.sign.values, ab)
        mo = {}
        for nh in ["lin", "mlp"]:
            mo[nh] = DuongOng(nh, ab).fit(Xtr, g.t.values, g.sign.values, g.serovar.values,
                                          khang=y, ten_lo="ngoai")
        for (tap, s), d in lo.items():
            d = d[d.antibiotic == ab]
            if len(d) == 0:
                continue
            Xte = F.loc[d.genome_id].values.astype(float)
            ghi_bo_gen(rows, tap, s, ab, d, {nh: dict(m=m, X=Xte) for nh, m in mo.items()})
        print(f"  {ab[:28]:28s} luoi={list(mo['lin'].muc_)} buoc mlp trung binh "
              f"{np.mean(mo['mlp'].so_buoc_):.0f}, cham tran {int(np.sum(np.array(mo['mlp'].so_buoc_) >= MAX_ITER))}"
              f" tren {len(mo['mlp'].so_buoc_)} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.concat(rows, ignore_index=True)
    ten = "hap_ngoai_theo_bo_gen.csv" if not args.thuoc else f"hap_ngoai_{args.ten}.csv"
    T.to_csv(OUT / ten, index=False)
    print(f"da ghi {ten} ({len(T)} dong)", flush=True)


def khung_loso(args):
    lab, X = huan_luyen()
    rows = []
    for ab in args.thuoc.split(","):
        t0 = time.time()
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values.astype(float)
        sero = g.serovar.values
        for cham in sorted(set(sero)):
            te = sero == cham
            gtr = g[~te].reset_index(drop=True)
            y = nhan(gtr.t.values, gtr.sign.values, ab)
            d = g[te].reset_index(drop=True)
            mo = {nh: dict(m=DuongOng(nh, ab).fit(Xg[~te], gtr.t.values, gtr.sign.values,
                                                  gtr.serovar.values, khang=y, ten_lo=f"loso|{cham}"),
                           X=Xg[te]) for nh in ["lin", "mlp"]}
            ghi_bo_gen(rows, "loso", cham, ab, d, mo)
            print(f"    {ab[:20]:20s} {cham:12s} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.concat(rows, ignore_index=True)
    ten = f"hap_loso_{args.ten}.csv"
    T.to_csv(OUT / ten, index=False)
    print(f"da ghi {ten} ({len(T)} dong)", flush=True)


def cong(args):
    """G0: nhanh lin trung BoDuDoanMIC; fit_mlp_w voi w toan 1 trung fit_hoc."""
    lab, _ = huan_luyen()
    THUOC, F, lo = lo_ngoai()
    ab = "chloramphenicol"
    g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
    Xtr = F.loc[g.genome_id].values.astype(float)
    y = nhan(g.t.values, g.sign.values, ab)
    goc = BD.BoDuDoanMIC(alpha=ALPHA, can_bang=True, cheo_dong=True, trong_so=True).fit(
        Xtr, g.t.values, g.sign.values, g.serovar.values, khang=y)
    moi = DuongOng("lin", ab).fit(Xtr, g.t.values, g.sign.values, g.serovar.values, khang=y)
    d = lo[("moi", "Typhimurium")]
    d = d[d.antibiotic == ab]
    Xte = F.loc[d.genome_id].values.astype(float)
    u1, u2 = goc.can_tren(Xte), moi.can_tren(Xte)
    t1, t2 = goc.tap_du_doan(Xte), moi.tap_du_doan(Xte)
    print(f"G0a can tren trung: {int((u1 == u2).sum())} tren {len(u1)}; tap trung: "
          f"{bool((t1 == t2).all())}")
    kind = kieu(g.sign.values)
    muc = I.luoi(g.t.values, kind)
    j = np.searchsorted(muc, g.t.values)
    t0 = time.time()
    _, _, i1 = HM.fit_hoc("mlp", Xtr, j, kind, len(muc), LAM_MLP, seed=7, max_iter=MAX_ITER)
    t1_ = time.time() - t0
    _, _, i2 = fit_mlp_w(Xtr, j, kind, len(muc), LAM_MLP, np.ones(len(j)), seed=7)
    print(f"G0b muc tieu fit_hoc {i1['muc_tieu']:.10f}, fit_mlp_w {i2['muc_tieu']:.10f}, "
          f"lech {abs(i1['muc_tieu'] - i2['muc_tieu']):.2e}; mot lan khop {t1_:.1f}s, "
          f"{i1['so_buoc']} buoc")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("--khung", choices=["cong", "ngoai", "loso"], required=True)
    ap.add_argument("--thuoc", default=None)
    ap.add_argument("--ten", default="phan")
    args = ap.parse_args()
    {"cong": cong, "ngoai": khung_ngoai, "loso": khung_loso}[args.khung](args)


if __name__ == "__main__":
    main()
