from pathlib import Path
import argparse
import hashlib
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import bo_du_doan_mic as BD
import chay_hc as H
import chay_hi as I
import chay_ho as O
import hag_dem as D
import mo_hinh_thu_tu as TT

OUT = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
MOI = ["Typhimurium", "Hadar", "Reading", "Schwarzengrund", "Derby", "I 4,[5],12:i:-", "Agona",
       "Senftenberg", "IIIa 18:z4,z23:-", "Muenchen"]
DOI_CHUNG = ["Kentucky", "Heidelberg", "Enteritidis"]
ALPHA = 0.10


# huấn luyện và khớp tham số mô hình cho phần huan luyen
def huan_luyen(F):
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    lab = lab[lab.serovar.isin(D.TAM)]
    return lab, X


# thực hiện xử lý cho hàm kieu
def kieu(sign):
    return np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))


# chi so (hieu chuan, khop) cua chia doi chuan, hat giong md5 nhu ban thao
def chia_chuan(t, kind, ab, nhan="HAG"):
    rng = np.random.default_rng(int(hashlib.md5(f"{ab}|{nhan}".encode()).hexdigest()[:8], 16))
    kho = np.flatnonzero(kind == 0)
    nk = max(40, int(0.25 * len(kho)))
    ihc = rng.choice(kho, size=nk, replace=False)
    ipt = np.setdiff1d(np.arange(len(t)), ihc)
    return ihc, ipt


class ChiaChuan:

    # huấn luyện mô hình trên tập dữ liệu đầu vào
    def fit(self, Xtr, t, sign, ab, nhan="HAG"):
        kind = kieu(sign)
        self.muc_ = I.luoi(t, kind)
        K = len(self.muc_)
        j = np.searchsorted(self.muc_, t)
        ihc, ipt = chia_chuan(t, kind, ab, nhan)
        self.theta_, self.beta_ = TT.fit(Xtr[ipt], j[ipt], kind[ipt], K, lam=1.0)
        _, _, P = TT.predict_grid(self.theta_, self.beta_, Xtr[ihc], self.muc_)
        self.q2_ = O.nguong(1.0 - I.khoi_quan_sat(P, j[ihc], kind[ihc]))
        self.q1_ = O.nguong(O.khoi_duoi(P, j[ihc]))
        return self

    # thực hiện xử lý cho hàm tap du doan
    def tap_du_doan(self, X):
        _, _, P = TT.predict_grid(self.theta_, self.beta_, X, self.muc_)
        return P >= 1.0 - self.q2_

    # tìm mức mic cận trên an toàn từ phân phối xác suất và ngưỡng conformal
    def can_tren(self, X):
        _, _, P = TT.predict_grid(self.theta_, self.beta_, X, self.muc_)
        return O.can_tren(P, self.q1_)


# đánh giá hiệu năng và tính độ đo cho phần cham o
def cham_o(m, Xte, t, sign, ab):
    kind = kieu(sign)
    mu = m.muc_
    K = len(mu)
    cx = kind == 0
    r = dict(n_te=int(cx.sum()), n_te_all=int(len(t)))
    jt = np.clip(np.searchsorted(mu, t, side="left"), 0, K - 1)
    r["ngoai_luoi"] = int(np.sum(cx & ~np.isin(t, mu)))
    if cx.sum() > 0:
        tap = m.tap_du_doan(Xte[cx])
        ii = np.arange(int(cx.sum()))
        r["phu"] = float(tap[ii, jt[cx]].mean())
        r["rong"] = float(tap.sum(axis=1).mean())
        r["tron_luoi"] = float((tap.sum(axis=1) == K).mean())
    U = m.can_tren(Xte)
    r["vd"] = float(np.mean(U == K - 1))
    if ab in H.CLSI:
        smax, rmin = H.CLSI[ab]
        y = t >= np.log2(rmin)
        chac = mu[U] <= np.log2(smax)
        r["n_khang"] = int(y.sum())
        r["chac"] = float(chac.mean())
        r["so_chac"] = int(chac.sum())
        r["bo_sot_so"] = int((chac & y).sum())
        r["bo_sot"] = float((chac & y).sum() / y.sum()) if y.sum() else np.nan
    return r


# huấn luyện và khớp tham số mô hình cho phần khop r
def khop_R(Xtr, g, ab):
    khang = None
    if ab in H.CLSI:
        khang = (g.t.values >= np.log2(H.CLSI[ab][1])).astype(int)
    m = BD.BoDuDoanMIC(alpha=ALPHA, can_bang=True, cheo_dong=True, trong_so=True)
    return m.fit(Xtr, g.t.values, g.sign.values, g.serovar.values, khang=khang)


# thực hiện xử lý cho hàm chinh
def chinh(args):
    lab, _ = huan_luyen(None)
    giu = pd.read_csv(OUT / "hag_thuoc_giu.csv")
    cach = giu.cach.iloc[0]
    THUOC = list(giu[giu.giu].thuoc)
    F = pd.read_csv(OUT / f"hag_dac_trung_{cach}.csv", dtype={"genome_id": str}).set_index("genome_id")
    M = pd.read_csv(OUT / "hag_mic_sach.csv", dtype={"genome_id": str, "sign": str})
    M["trong_cohort_raw"] = M.trong_cohort_raw.astype(str) == "True"
    M["trung_biosample"] = M.trung_biosample.astype(str) == "True"
    M["serovar_tam"] = M.serovar_tam.astype(str) == "True"
    M = M[~M.trong_cohort_raw & ~M.trung_biosample]
    lo = {("moi", s): M[(~M.serovar_tam) & (M.nhom == s)] for s in MOI}
    lo.update({("doi_chung", s): M[M.serovar_tam & (M.nhom == s)] for s in DOI_CHUNG})
    rows, cap = [], []
    for ab in THUOC:
        t0 = time.time()
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xtr = F.loc[g.genome_id].values.astype(float)
        mR = khop_R(Xtr, g, ab)
        mS = ChiaChuan().fit(Xtr, g.t.values, g.sign.values, ab)
        for (tap, s), d in lo.items():
            d = d[d.antibiotic == ab]
            if len(d) == 0:
                continue
            Xte = F.loc[d.genome_id].values.astype(float)
            for nh, m in [("R", mR), ("S", mS)]:
                r = cham_o(m, Xte, d.t.values, d.sign.fillna("=").values, ab)
                rows.append(dict(tap=tap, nhom=s, thuoc=ab, nhanh=nh, so_muc=len(m.muc_), **r))
            UR, US = mR.can_tren(Xte), mS.can_tren(Xte)
            kind = kieu(d.sign.fillna("=").values)
            cx = kind == 0
            pR = np.full(len(d), np.nan)
            pS = np.full(len(d), np.nan)
            wR = np.full(len(d), np.nan)
            wS = np.full(len(d), np.nan)
            if cx.sum():
                K = len(mR.muc_)
                jt = np.clip(np.searchsorted(mR.muc_, d.t.values, side="left"), 0, K - 1)
                tR, tS = mR.tap_du_doan(Xte[cx]), mS.tap_du_doan(Xte[cx])
                ii = np.arange(int(cx.sum()))
                pR[cx], pS[cx] = tR[ii, jt[cx]], tS[ii, jt[cx]]
                wR[cx], wS[cx] = tR.sum(axis=1), tS.sum(axis=1)
            cap.append(pd.DataFrame(dict(
                tap=tap, nhom=s, thuoc=ab, genome_id=d.genome_id.values, t=d.t.values,
                sign=d.sign.fillna("=").values, kind=kind, muc_tren_R=mR.muc_[UR],
                muc_tren_S=mS.muc_[US], phu_R=pR, phu_S=pS, rong_R=wR, rong_S=wS,
                muc_cao_nhat=mR.muc_[-1], muc_thap_nhat=mR.muc_[0], so_muc=len(mR.muc_))))
        print(f"  {ab[:28]:28s} R can_bang={mR.da_can_bang} cheo_dong={mR.da_cheo_dong} "
              f"luoi={list(mR.muc_)} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "hag_theo_o.csv", index=False)
    pd.concat(cap, ignore_index=True).to_csv(OUT / "hag_theo_bo_gen.csv", index=False)
    print(f"da ghi hag_theo_o.csv ({len(T)} dong) va hag_theo_bo_gen.csv", flush=True)


# thực hiện xử lý cho hàm loso
def loso(args, dac_trung):
    lab, X = huan_luyen(None)
    giu = pd.read_csv(OUT / "hag_thuoc_giu.csv")
    THUOC = list(giu[giu.giu].thuoc) if args.thuoc is None else [args.thuoc]
    if dac_trung == "X":
        F = X
    else:
        F = pd.read_csv(OUT / f"hag_dac_trung_{giu.cach.iloc[0]}.csv",
                        dtype={"genome_id": str}).set_index("genome_id")
    rows = []
    for ab in THUOC:
        t0 = time.time()
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = F.loc[g.genome_id].values.astype(float)
        sero = g.serovar.values
        cham_list = sorted(set(sero)) if args.cham is None else [args.cham]
        for cham in cham_list:
            te = sero == cham
            kind = kieu(g.sign.values)
            if (te & (kind == 0)).sum() < 20 or (~te).sum() < 120:
                continue
            gtr = g[~te].reset_index(drop=True)
            m = khop_R(Xg[~te], gtr, ab)
            r = cham_o(m, Xg[te], g.t.values[te], g.sign.values[te], ab)
            rows.append(dict(dac_trung=dac_trung, thuoc=ab, cham=cham, nhanh="R",
                             so_muc=len(m.muc_), **r))
            print(f"    {ab[:20]:20s} {cham:12s} phu={r.get('phu', np.nan):.4f} "
                  f"rong={r.get('rong', np.nan):.3f} chac={r.get('chac', np.nan):.4f}", flush=True)
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    return pd.DataFrame(rows)


# chạy quy trình chính của kịch bản
def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("--nhanh", default="chinh", choices=["chinh", "kiem_x", "loso_sp"])
    ap.add_argument("--thuoc", default=None)
    ap.add_argument("--cham", default=None)
    args = ap.parse_args()
    if args.nhanh == "chinh":
        chinh(args)
    elif args.nhanh == "kiem_x":
        R = loso(args, "X")
        R.to_csv(OUT / "hag_kiem_x.csv", index=False)
        print(R.to_string())
    else:
        R = loso(args, "sp")
        R.to_csv(OUT / "hag_loso_sp.csv", index=False)
        print(R.to_string())


if __name__ == "__main__":
    main()
