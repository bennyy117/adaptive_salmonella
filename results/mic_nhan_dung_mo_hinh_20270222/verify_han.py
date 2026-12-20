"""Dot HAN: tinh lai DOC LAP moi con so bao cao, in TAT CA KHOP khi moi so khop.

Khong goi chay_ho, chay_hi, conformal_trong_so, hah_kha_thi, han_cham hay mo hinh nao de tinh lai: nhan
khang, phan vi conformal thuong va co trong so, can tren, diem lech, ti so mat do, cac phep gop cua tung
dot (HAB, HAA, HY), thong ke Hinh 5A va phep cham deu viet lai o day, tu du lieu tho (chay_hc.load chi
de doc tep) va tu cac ma tran xac suat, diem lech, trong so da luu tung bo gen.

  /c/Python313/python.exe results/mic_nhan_dung_mo_hinh_20270222/verify_han.py
"""
from pathlib import Path
import json
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402  (chi de doc du lieu tho)

ALPHA = 0.10
LOI, SO_KIEM = [], [0]
NHANH_HY = ["00", "01", "10", "11"]


def kiem(ten, duoc, can, tol=1e-9):
    SO_KIEM[0] += 1

    def bang(a, b):
        if isinstance(a, (list, tuple)):
            return isinstance(b, (list, tuple)) and len(a) == len(b) and all(bang(x, y) for x, y in zip(a, b))
        if isinstance(a, dict):
            return isinstance(b, dict) and set(a) == set(b) and all(bang(a[k], b[k]) for k in a)
        if a is None or b is None:
            na = a is None or (isinstance(a, float) and np.isnan(a))
            nb = b is None or (isinstance(b, float) and np.isnan(b))
            return na and nb
        if isinstance(a, (bool, np.bool_, str)) or isinstance(b, (bool, np.bool_, str)):
            return a == b
        a, b = float(a), float(b)
        if np.isnan(a) or np.isnan(b):
            return np.isnan(a) and np.isnan(b)
        return abs(a - b) <= tol * max(1.0, abs(b))
    if not bang(duoc, can):
        LOI.append(f"{ten}: tinh lai {duoc!r}, bao cao {can!r}")


# ------------------------------------------------------------------ cong thuc viet lai

def nhan(t, kind, rmin, dung):
    r = np.log2(rmin)
    if not dung:
        return (t >= r).astype(int)
    out = np.zeros(len(t), int)
    out[(kind == 0) & (t >= r)] = 1
    out[(kind == 2) & (t + 1.0 >= r)] = 1
    return out


def luoi(t, kind):
    lv = np.sort(np.unique(t))
    if (kind == 2).any() and t[kind == 2].max() >= lv[-1]:
        lv = np.append(lv, lv[-1] + 1.0)
    return lv


def q_conf(s):
    n = len(s)
    return float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n), method="higher"))


def q_trong_so(s, w, w_te):
    o = np.argsort(s, kind="mergesort")
    ss, ww = np.asarray(s)[o], np.asarray(w)[o]
    tong = ww.sum() + w_te
    if tong <= 0:
        return np.inf
    k = int(np.searchsorted(np.cumsum(ww) / tong, 1.0 - ALPHA, side="left"))
    return np.inf if k >= len(ss) else float(ss[k])


def duoi(P):
    C = np.cumsum(P, axis=1)
    return np.concatenate([np.zeros((len(P), 1)), C[:, :-1]], axis=1)


def can_tren(P, q):
    return (duoi(P) <= q + 1e-12).sum(axis=1) - 1


def khoi(P, j, kind):
    C = np.cumsum(P, axis=1)[np.arange(len(j)), j]
    return np.select([kind == 1, kind == 2], [C, 1.0 - C], P[np.arange(len(j)), j])


def ti_so(Xa, Xb, seed):
    Z = np.vstack([Xa, Xb])
    y = np.r_[np.zeros(len(Xa)), np.ones(len(Xb))]
    k = int(min(5, (y == 1).sum(), (y == 0).sum()))
    if k < 3:
        return np.ones(len(Xa)), np.ones(len(Xb))
    d = np.empty(len(y))
    for a, b in StratifiedKFold(n_splits=k, shuffle=True, random_state=seed).split(Z, y):
        d[b] = LogisticRegression(max_iter=2000, C=1.0).fit(Z[a], y[a]).predict_proba(Z[b])[:, 1]
    d = np.clip(d, 1e-6, 1 - 1e-6)
    r = d / (1 - d) * (len(Xa) / len(Xb))
    return r[:len(Xa)], r[len(Xa):]


def gp(F, c, w):
    g = F[F[c].notna() & F[w].notna()]
    return float((g[c] * g[w]).sum() / g[w].sum()) if len(g) else float("nan")


def doc_npz(mau):
    Z = {}
    for p in sorted(D.glob(mau)):
        with np.load(p) as z:
            Z.update({k: z[k] for k in z.files})
    return Z


# ------------------------------------------------------------------ du lieu tho, theo thuoc

def du_lieu():
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    out = {}
    # chay_hc.CLSI co ba thuoc NGOAI bai (ampicillin, ceftriaxone, tetracycline): luon giao voi muoi thuoc
    THUOC = set(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv", index_col=0).index)
    for ab, (smax, rmin) in H.CLSI.items():
        if ab not in THUOC:
            continue
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        if not len(g):
            continue
        t = g.t.values
        kind = np.where(np.isin(g.sign.values, ["<=", "<"]), 1,
                        np.where(np.isin(g.sign.values, [">", ">="]), 2, 0))
        lv = luoi(t, kind)
        out[ab] = dict(t=t, kind=kind, lv=lv, j=np.searchsorted(lv, t), smax=smax, rmin=rmin,
                       sero=g.serovar.values, X=X.loc[g.genome_id].values,
                       y_cu=nhan(t, kind, rmin, False), y_dung=nhan(t, kind, rmin, True))
    return out


def phan_mot(DL):
    """Tung o cua han_theo_o.csv, tu P va D1 da luu."""
    F = pd.read_csv(D / "han_theo_o.csv")
    Z = doc_npz("han_du_doan_phan*.npz")
    for i, r in F.iterrows():
        d = DL[r.thuoc]
        ite = np.flatnonzero(d["sero"] == r.cham)
        yc, yd = d["y_cu"][ite], d["y_dung"][ite]
        K = len(d["lv"])
        kiem(f"{r.thuoc}|{r.cham} so bo gen va ca khang",
             [len(ite), int(yc.sum()), int(yd.sum()), K],
             [int(r.n_te_all), int(r.n_khang), int(r.n_khang_dung), int(r.so_muc)])
        for nh in ["lin", "tc", "npo"]:
            P, D1 = Z[f"{r.thuoc}|{r.cham}|{nh}|P"], Z[f"{r.thuoc}|{r.cham}|{nh}|D1"]
            U = can_tren(P, q_conf(D1))
            cn = d["lv"][U] <= np.log2(d["smax"])
            kiem(f"{r.thuoc}|{r.cham} {nh} vd1", float((U >= K - 1).mean()), r[f"vd1_{nh}"])
            kiem(f"{r.thuoc}|{r.cham} {nh} chac", float(cn.mean()), r[f"chac_{nh}"])
            kiem(f"{r.thuoc}|{r.cham} {nh} bo sot cu",
                 float((cn & (yc == 1)).sum() / yc.sum()) if yc.sum() >= 5 else np.nan, r[f"bo_sot_{nh}"])
            kiem(f"{r.thuoc}|{r.cham} {nh} bo sot dung",
                 float((cn & (yd == 1)).sum() / yd.sum()) if yd.sum() >= 5 else np.nan,
                 r[f"bo_sot_dung_{nh}"])
    print(f"phan 1: {len(F)} o x 3 nhanh tinh lai tu ma tran xac suat va diem lech da luu")
    return F


def phan_hy(DL, ten):
    """Tung o cua hy_<ten>.csv, tu cac mang da luu; ten la quy_uoc hoac kiem_duyet."""
    F = pd.read_csv(D / f"hy_{ten}.csv")
    Z = doc_npz(f"hy_{ten}_du_doan_phan*.npz")
    so_ts = 0
    for i, r in F.iterrows():
        d = DL[r.thuoc]
        sero, cx, j, kind, lv = d["sero"], d["kind"] == 0, d["j"], d["kind"], d["lv"]
        K = len(lv)
        y = d["y_dung"] if ten == "kiem_duyet" else d["y_cu"]
        ite = np.flatnonzero((sero == r.cham) & cx)
        ite_all = np.flatnonzero(sero == r.cham)
        yL = y[ite_all]
        kiem(f"HY {ten} {r.thuoc}|{r.cham} so ca khang", int(yL.sum()), int(r.n_khang))
        # cac o luyen cheo dong, theo dung dieu kien, de dung lai X cua diem hieu chuan
        idx = []
        for tt in sorted(set(sero) - {r.cham}):
            ihc = np.flatnonzero((sero == tt) & cx)
            ipt = np.flatnonzero((sero != r.cham) & (sero != tt))
            if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                continue
            idx.append(ihc)
        i_cheo = np.concatenate(idx)
        for lop in (0, 1):
            k = f"{r.thuoc}|{r.cham}|{lop}"
            s2, s1, wc, wt, wtL = (Z[f"{k}|{x}"] for x in ("s2", "s1", "wc", "wt", "wtL"))
            if lop == 0 and so_ts < 6:                      # kiem ti so mat do o vai o (cham)
                a, b = ti_so(d["X"][i_cheo], d["X"][ite], 4)
                _, bL = ti_so(d["X"][i_cheo], d["X"][ite_all], 4)
                kiem(f"HY {ten} {k} ti so mat do",
                     [float(np.abs(a - wc).max()), float(np.abs(b - wt).max()), float(np.abs(bL - wtL).max())],
                     [0.0, 0.0, 0.0], 1e-7)
                so_ts += 1
            Pte, PteL, PteA, PteAL = (Z[f"{k}|{x}"] for x in ("Pte", "PteL", "PteA", "PteAL"))
            q2, q1b = float(Z[f"{k}|q2"][0]), float(Z[f"{k}|q1b"][0])
            tap1 = np.array([Pte[ii] >= 1.0 - q_trong_so(s2, wc, wt[ii]) for ii in range(len(ite))])
            U1 = np.array([can_tren(PteL[ii:ii + 1], q_trong_so(s1, wc, wtL[ii]))[0]
                           for ii in range(len(ite_all))])
            tap0 = PteA >= 1.0 - q2
            U0 = can_tren(PteAL, q1b)
            for nh, tap, U in ((f"1{lop}", tap1, U1), (f"0{lop}", tap0, U0)):
                cn = lv[U] <= np.log2(d["smax"])
                kiem(f"HY {ten} {r.thuoc}|{r.cham} {nh}",
                     [float(tap[np.arange(len(ite)), j[ite]].mean()), float(tap.sum(axis=1).mean()),
                      float((tap.sum(axis=1) >= K).mean()), float(cn.mean()),
                      float((cn & (yL == 1)).sum() / yL.sum()) if yL.sum() >= 5 else np.nan],
                     [r[f"phu_{nh}"], r[f"rong_{nh}"], r[f"vd_{nh}"], r[f"chac_{nh}"], r[f"bo_sot_{nh}"]])
    print(f"phan HY {ten}: {len(F)} o x 4 nhanh tinh lai tu mang da luu")
    return F


def bang_hy(F):
    bo = np.zeros(len(F), bool)
    for n in NHANH_HY:
        bo |= F[f"vd_{n}"].to_numpy(float) > 0.50
        bo |= F[f"chac_{n}"].to_numpy(float) < 0.50
    G = F[~bo]
    T = {}
    for ab, h in G.groupby("thuoc"):
        row = {}
        for n in NHANH_HY:
            for c, w in (("phu", "n_te"), ("rong", "n_te"), ("bo_sot", "n_khang"), ("chac", "n_te_all")):
                hh = h[h[f"{c}_{n}"].notna()]
                row[f"{c}_{n}"] = float((hh[f"{c}_{n}"] * hh[w]).sum() / hh[w].sum()) if len(hh) else np.nan
        row["n_khang"] = int(h.n_khang.sum())
        T[ab] = row
    T = pd.DataFrame(T).T
    P = T[T[[f"phu_{n}" for n in NHANH_HY]].notna().all(axis=1)]
    B = T[T[[f"bo_sot_{n}" for n in NHANH_HY]].notna().all(axis=1) & (T.n_khang >= 20)]
    k = dict(so_o_bo=int(bo.sum()), so_thuoc_phu=len(P), so_thuoc_bo_sot=len(B))
    for n in NHANH_HY:
        k[f"rong_{n}"] = float(P[f"rong_{n}"].mean())
        k[f"phu_{n}"] = float(P[f"phu_{n}"].mean())
        k[f"bo_sot_{n}"] = float(B[f"bo_sot_{n}"].mean())
        k[f"chac_{n}"] = float(B[f"chac_{n}"].mean())
    for ten, n in (("lop", "01"), ("dong", "10")):
        dd = float((B[f"bo_sot_{n}"] - B.bo_sot_00).mean())
        dc = float((B[f"chac_{n}"] - B.chac_00).mean())
        k[f"d_bo_sot_{ten}"], k[f"d_chac_{ten}"] = dd, dc
        k[f"gia_{ten}"] = float(abs(dc / dd)) if dd <= -0.01 else float("nan")
        k[f"ti_so_rong_{ten}"] = k[f"rong_{n}"] / k["rong_00"]
    return k


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    DL = du_lieu()
    S = {}
    # 0. nhan khang: tong so tren bay thuoc
    kiem("so ca khang toan doan he: quy uoc va nhan dung",
         [int(sum(d["y_cu"].sum() for d in DL.values())), int(sum(d["y_dung"].sum() for d in DL.values()))],
         [631, 868], 0)
    # nhan dung dot HAI dung cong thuc y_cu | (> v va 2v >= R); phai trung nhan dung o day
    kiem("nhan dung cua HAI trung nhan dung o day",
         [int(sum((d["y_dung"] != (d["y_cu"] | ((d["kind"] == 2) & (d["t"] + 1 >= np.log2(d["rmin"])))
                                    .astype(int))).sum() for d in DL.values()))], [0])

    # 1. HAB, HAA
    F = phan_mot(DL)
    A = pd.read_csv(ROOT / "results/mic_tang_cuong_20270216/hab_theo_o.csv")
    Aa = pd.read_csv(ROOT / "results/mic_bo_ti_le_odds_20270215/haa_theo_o.csv")
    for goc, cap, ten in ((A, (("lin", "A"), ("tc", "B")), "G1_hab"), (Aa, (("lin", "A"), ("npo", "B")), "G1_haa")):
        M = F.merge(goc, on=["thuoc", "cham"], how="left")
        ok = len(M) == int(goc.chac_A.notna().sum())
        for moi, cu in cap:
            for c in ("vd1", "chac", "bo_sot"):
                x, z = M[f"{c}_{moi}"].to_numpy(float), M[f"{c}_{cu}"].to_numpy(float)
                ok &= bool((np.isnan(x) == np.isnan(z)).all())
                if np.isfinite(x - z).any():
                    ok &= bool(np.nanmax(np.abs(x - z)) < 1e-9)
        S[ten] = bool(ok)
    K3 = {}
    for nh in ["lin", "tc", "npo"]:
        K3[nh] = dict(bo_sot=gp(F, f"bo_sot_{nh}", "n_khang"),
                      bo_sot_dung=gp(F, f"bo_sot_dung_{nh}", "n_khang_dung"),
                      chac=gp(F, f"chac_{nh}", "n_te_all"),
                      o_bo_sot=int(F[f"bo_sot_{nh}"].notna().sum()),
                      o_bo_sot_dung=int(F[f"bo_sot_dung_{nh}"].notna().sum()))
    vA = np.zeros(len(A), bool)
    for c in A.columns:
        if c.startswith(("vd1_", "vd2_")):
            vA |= A[c].to_numpy(float) > 0.50
    GA = A[~vA]

    def tt(c, w):
        return pd.Series({a: float((h[c] * h[w]).sum() / h[w].sum()) for a, h in GA[GA[c].notna()].groupby("thuoc")})
    tis = {"tc": float(tt("rong_B", "n_te").mean() / tt("rong_A", "n_te").mean()),
           "npo": float(gp(Aa, "rong_B", "n_te") / gp(Aa, "rong_A", "n_te"))}
    for nh in ["tc", "npo"]:
        dch = K3[nh]["chac"] - K3["lin"]["chac"]
        K3[nh]["d_chac"] = dch
        for p, b in (("", "bo_sot"), ("_dung", "bo_sot_dung")):
            dbs = K3[nh][b] - K3["lin"][b]
            K3[nh][f"d_bo_sot{p}"] = dbs
            K3[nh][f"gia{p}"] = float(dch / dbs) if dbs <= -0.01 else float("nan")
            K3[nh][f"gia_hab{p}"] = float(abs(dch / dbs)) if abs(dbs) > 1e-12 else float("nan")
        K3[nh]["ti_so_rong"] = tis[nh]
    for nh, k in K3.items():
        for kk, vv in k.items():
            S[f"{nh}.{kk}"] = vv
    for ab, d in F.groupby("thuoc"):
        for nh in ["lin", "tc", "npo"]:
            S[f"thuoc.{ab}.{nh}.bo_sot"] = gp(d, f"bo_sot_{nh}", "n_khang")
            S[f"thuoc.{ab}.{nh}.bo_sot_dung"] = gp(d, f"bo_sot_dung_{nh}", "n_khang_dung")

    # 2. HY
    Hq, Hd = phan_hy(DL, "quy_uoc"), phan_hy(DL, "kiem_duyet")
    H0 = pd.read_csv(ROOT / "results/mic_giai_thua_20270211/hy_theo_o.csv")
    M = Hq.merge(H0, on=["thuoc", "cham"], how="outer", suffixes=("", "_goc"), indicator=True)
    ok = bool((M._merge == "both").all())
    for c in [c for c in H0.columns if c not in ("thuoc", "cham")]:
        x, z = M[c].to_numpy(float), M[f"{c}_goc"].to_numpy(float)
        ok &= bool((np.isnan(x) == np.isnan(z)).all())
        if np.isfinite(x - z).any():
            ok &= bool(np.nanmax(np.abs(x - z)) < 1e-9)
    S["G2"] = ok
    kc, kd = bang_hy(Hq), bang_hy(Hd)
    for ten, k in (("cu", kc), ("dung", kd)):
        for kk, vv in k.items():
            S[f"hy_{ten}.{kk}"] = vv

    # 3. Hinh 5A
    w0 = [tis["tc"], kc["ti_so_rong_lop"], kc["ti_so_rong_dong"], tis["npo"]]
    c0 = [K3["tc"]["gia_hab"], kc["gia_lop"], kc["gia_dong"], K3["npo"]["gia_hab"]]
    w4 = [tis["tc"], kd["ti_so_rong_lop"], kd["ti_so_rong_dong"], tis["npo"]]
    c4 = [K3["tc"]["gia_hab_dung"] if K3["tc"]["d_bo_sot_dung"] <= -0.01 else float("nan"),
          kd["gia_lop"], kd["gia_dong"],
          K3["npo"]["gia_hab_dung"] if K3["npo"]["d_bo_sot_dung"] <= -0.01 else float("nan")]
    kiem("Hinh 5A cu tinh lai bang so ban thao (lam tron 3 chu so)",
         [round(x, 3) for x in w0] + [round(x, 3) for x in c0],
         [1.011, 1.067, 1.247, 1.922, 0.053, 0.027, 0.237, 0.677], 1e-12)
    ten4 = ["tang cuong", "trong so can bang lop", "gop cheo dong cong trong so", "bo ti le odds"]
    for i in range(4):
        S[f"hinh5.cu.ti_so.{i}"], S[f"hinh5.cu.gia.{i}"] = w0[i], c0[i]
        S[f"hinh5.dung.ti_so.{i}"], S[f"hinh5.dung.gia.{i}"] = w4[i], c4[i]
    hinh = None
    if all(np.isfinite(c4)):
        r, rho = pearsonr(w4, c4), spearmanr(w4, c4)
        b, a = np.polyfit(w4, c4, 1)
        hinh = dict(r=float(r.statistic), p=float(r.pvalue), rho=float(rho.statistic), doc=float(b),
                    chan=float(a), thu_tu_rong=[ten4[i] for i in np.argsort(w4, kind="mergesort")],
                    thu_tu_gia=[ten4[i] for i in np.argsort(c4, kind="mergesort")])
        for kk in ("r", "p", "rho", "doc", "chan"):
            S[f"hinh5.{kk}"] = hinh[kk]
        S["hinh5.r_cu"] = float(pearsonr(w0, c0).statistic)
        S["hinh5.rho_cu"] = float(spearmanr(w0, c0).statistic)
        S["hinh5.du_bao_ti_so_1"] = float(b + a)
        S["hinh5.ti_le_gia_tc_cb_dung"] = float(c4[0] / c4[1])
        S["hinh5.ti_le_gia_tc_cb_cu"] = float(c0[0] / c0[1])

    # 4. HAI, tu tep cua dot HAI
    HAI = ROOT / "results/mic_gcn_thu_tu_20270221"
    Fi, Nd = pd.read_csv(HAI / "hai_theo_o.csv"), pd.read_csv(HAI / "hai_nhan_dung_theo_o.csv")
    Mi = Fi[["thuoc", "cham"]].merge(Nd, on=["thuoc", "cham"])
    T = {}
    for nh in ["lin", "mlp", "gcn", "xao", "don"]:
        k = {}
        for p in ("", "w"):
            k[f"bo_sot{p}"] = gp(Fi, f"bo_sot{p}_{nh}", "n_khang")
            k[f"bo_sot{p}_dung"] = gp(Mi, f"bo_sot{p}_dung_{nh}", "n_khang_dung")
            k[f"chac{p}"] = gp(Fi, f"chac{p}_{nh}", "n_te_all")
        T[nh] = k
    for nh in ["mlp", "gcn", "xao", "don"]:
        for p in ("", "w"):
            for nn in ("", "_dung"):
                dbs = T[nh][f"bo_sot{p}{nn}"] - T["lin"][f"bo_sot{p}{nn}"]
                dch = T[nh][f"chac{p}"] - T["lin"][f"chac{p}"]
                T[nh][f"gia{p}{nn}"] = float(dch / dbs) if dbs <= -0.01 else float("nan")
    for nh, k in T.items():
        for kk, vv in k.items():
            S[f"hai.{nh}.{kk}"] = vv
    S["hai.mlp_giu_loi"] = bool(T["mlp"]["bo_sot_dung"] < T["lin"]["bo_sot_dung"]
                                and T["mlp"]["bo_sotw_dung"] < T["lin"]["bo_sotw_dung"])

    # 5. cham
    L0 = K3["lin"]["bo_sot_dung"]
    kq = {}

    def c(ma, co, dat):
        kq[ma] = "khong_phai_phep_thu" if not co else ("dat" if dat else "truot")
    c("HAN1", S["G1_hab"], K3["tc"]["bo_sot_dung"] < L0)
    c("HAN2", S["G1_hab"] and K3["tc"]["d_bo_sot_dung"] <= -0.01, K3["tc"]["gia_hab_dung"] > 0.053)
    c("HAN3", S["G1_haa"], K3["npo"]["bo_sot_dung"] < L0)
    c("HAN4", S["G1_haa"] and K3["npo"]["d_bo_sot_dung"] <= -0.01, K3["npo"]["gia_hab_dung"] > 0.677)
    du4 = bool(S["G2"] and S["G1_hab"] and S["G1_haa"] and hinh is not None)
    c("HAN5", S["G2"] and S["G1_hab"] and S["G1_haa"], list(np.argsort(w4, kind="mergesort")) == [0, 1, 2, 3])
    c("HAN6", du4, du4 and hinh["thu_tu_gia"] == [ten4[1], ten4[0], ten4[2], ten4[3]])
    c("HAN7", du4, du4 and hinh["r"] >= 0.90)
    c("HAN8", du4, du4 and hinh["thu_tu_gia"][0] == ten4[1])
    co9 = bool(S["G2"] and np.isfinite(kd["gia_lop"]))
    S["HAN9_theo_chu"] = bool(co9 and kd["gia_lop"] > 0.027)
    S["HAN9_theo_quy_tac_lam_tron"] = bool(co9 and round(kd["gia_lop"], 3) > round(kc["gia_lop"], 3))
    c("HAN9", co9, S["HAN9_theo_quy_tac_lam_tron"])
    co10 = bool(S["G2"] and np.isfinite(kd["gia_dong"]))
    c("HAN10", co10, co10 and abs(kd["gia_dong"] - 0.237) <= 0.10)
    S["ket_qua"] = kq

    # 6. so voi han_so_bao_cao.json
    B = json.loads((D / "han_so_bao_cao.json").read_text(encoding="utf-8"))
    for k, v in B.items():
        if k.startswith("_"):
            continue
        if k not in S:
            LOI.append(f"so bao cao {k} khong duoc tinh lai")
            continue
        kiem(f"so bao cao {k}", S[k], v)
    print(f"phan 6: so {len(B)} con so bao cao voi ban tinh lai")

    # 7. so cai
    L = pd.read_csv(D / "ledger_rows.csv", dtype=str)
    kiem("cot so cai", list(L.columns),
         ["round", "pred_id", "night", "confidence", "outcome", "prereg_file", "outcome_source", "note"])
    kiem("vong va dem", [sorted(set(L["round"])), sorted(set(L.night))], [["HAN"], ["91"]])
    kiem("ket cuc so cai khop cham lai", dict(zip(L.pred_id, L.outcome)), kq)
    pre = (D / "PREREGISTRATION_HAN.md").read_text(encoding="utf-8")
    tin = {m.group(1): m.group(2) for m in re.finditer(r"\*\*(HAN\d+)\*\* \(tin (\d+)\)", pre)}
    kiem("do tin so cai khop chot truoc", dict(zip(L.pred_id, L.confidence)), tin)
    L["c"] = pd.to_numeric(L.confidence)
    S["_du_bao_sai"] = float((1 - L.c / 100).sum())
    S["_du_bao_sai_thu"] = float((1 - L.c[L.outcome != "khong_phai_phep_thu"] / 100).sum())

    # 8. tom tat: so co mat, va dong bang dung lai tu so tinh lai
    tom_tat(S, hinh)

    print(f"\n{SO_KIEM[0]} phep kiem, {len(LOI)} loi")
    for x in LOI[:40]:
        print("  LOI", x)
    print("TAT CA KHOP" if not LOI else "CO CHO LECH")


def tom_tat(S, hinh):
    p = D / "SUMMARY_VI.md"
    if not p.exists():
        LOI.append("chua co SUMMARY_VI.md")
        return
    tom = p.read_text(encoding="utf-8")
    tap = set()

    def them(v):
        if isinstance(v, (bool, np.bool_, str)) or v is None:
            return
        if isinstance(v, dict):
            for x in v.values():
                them(x)
            return
        v = float(v)
        if np.isfinite(v):
            for d in (1, 2, 3, 4, 5):
                tap.add(f"{abs(v):.{d}f}".replace(".", ","))
    for v in S.values():
        them(v)
    HANG = set((D / "hang_so_tom_tat.txt").read_text(encoding="utf-8").split())
    so = re.findall(r"(?<![\w,.])-?\d+,\d+(?![\w,])", tom)
    thieu = sorted({s for s in so if s.lstrip("-") not in tap and s not in HANG})
    kiem("so trong SUMMARY_VI.md deu tinh lai duoc", thieu, [])
    print(f"phan 8: {len(so)} con so thap phan trong SUMMARY_VI.md, {len(thieu)} khong tim thay")
    # dong bang va cau dung lai
    yc = dung_lai(S, hinh)
    phang = re.sub(r"\s+", " ", tom)
    vang = [x for x in yc if re.sub(r"\s+", " ", x) not in phang]
    kiem("dong bang va cau trong SUMMARY_VI.md dung ngu canh", vang, [])
    print(f"phan 8b: {len(yc)} dong bang va cau dung lai tu so tinh lai, {len(vang)} khong khop")


def vn(x, d=4):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "không xác định"
    s = f"{abs(x):.{d}f}".replace(".", ",")
    return ("−" + s) if x < 0 else s


def dung_lai(S, hinh):
    """Cac dong bang va cau trong SUMMARY_VI.md, dung lai nguyen van tu so tinh lai."""
    g = S.get
    yc = [
        f"| bỏ sót, nền tuyến tính | {vn(g('lin.bo_sot'))} | {vn(g('lin.bo_sot_dung'))} |",
        f"| bỏ sót, tăng cường | {vn(g('tc.bo_sot'))} | {vn(g('tc.bo_sot_dung'))} |",
        f"| bỏ sót, bỏ tỉ lệ odds | {vn(g('npo.bo_sot'))} | {vn(g('npo.bo_sot_dung'))} |",
        f"| dám quyết: nền, tăng cường, bỏ tỉ lệ odds | {vn(g('lin.chac'))}, {vn(g('tc.chac'))}, {vn(g('npo.chac'))} | không đổi |",
        f"| giá tăng cường | {vn(g('tc.gia_hab'), 3)} | **{vn(g('tc.gia_hab_dung'), 3)}** |",
        f"| giá bỏ tỉ lệ odds | {vn(g('npo.gia_hab'), 3)} | **{vn(g('npo.gia_hab_dung'), 3)}** |",
    ]
    ten = ["tăng cường gradient", "trọng số cân bằng lớp", "gộp chéo dòng cộng trọng số", "bỏ tỉ lệ odds"]
    for i, n in enumerate(ten):
        yc.append(f"| {n} | {vn(g(f'hinh5.cu.ti_so.{i}'), 3)} | {vn(g(f'hinh5.dung.ti_so.{i}'), 3)} | "
                  f"{vn(g(f'hinh5.cu.gia.{i}'), 3)} | **{vn(g(f'hinh5.dung.gia.{i}'), 3)}** |")
    for k, t in (("bo_sot", "bỏ sót P1, quy ước"), ("bo_sot_dung", "bỏ sót P1, nhãn đúng"), ("chac", "dám quyết P1"),
                 ("bo_sotw", "bỏ sót P2, quy ước"), ("bo_sotw_dung", "bỏ sót P2, nhãn đúng"), ("chacw", "dám quyết P2")):
        yc.append(f"| {t} | " + " | ".join(vn(g(f"hai.{n}.{k}")) for n in ["lin", "mlp", "gcn", "xao", "don"]) + " |")
    vi = {"dat": "đạt", "truot": "trượt", "khong_phai_phep_thu": "không phải phép thử"}
    L = pd.read_csv(D / "ledger_rows.csv", dtype=str)
    for _, r in L.iterrows():
        yc.append(f"| {r.pred_id} | {r.confidence} |")
    for _, r in L.iterrows():
        yc.append(f"| **{vi[r.outcome]}** |")
    w = [g(f"hinh5.dung.ti_so.{i}") for i in range(4)]
    c = [g(f"hinh5.dung.gia.{i}") for i in range(4)]
    kd = L.outcome.value_counts()
    so = {0: "Không", 1: "một", 9: "Chín", 10: "Mười", 8: "Tám"}
    yc += [
        f"Pearson từ {vn(g('hinh5.r_cu'), 3)} xuống **{vn(g('hinh5.r'), 3)}**, Spearman vẫn {vn(g('hinh5.rho'), 3)}",
        f"tăng từ {vn(g('tc.gia_hab'), 3)} lên **{vn(g('tc.gia_hab_dung'), 3)}**",
        f"gần bằng giá của gộp chéo dòng cộng trọng số ({vn(c[2], 3)})",
        f"({vn(g('thuoc.sulfisoxazole.tc.bo_sot_dung'))} so với {vn(g('thuoc.sulfisoxazole.lin.bo_sot_dung'))})",
        f"co từ {vn(-g('tc.d_bo_sot'))} xuống {vn(-g('tc.d_bo_sot_dung'))}",
        f"cefoxitin (nền {vn(g('thuoc.cefoxitin.lin.bo_sot'))} thành {vn(g('thuoc.cefoxitin.lin.bo_sot_dung'))})",
        f"nền tuyến tính {vn(g('thuoc.sulfisoxazole.lin.bo_sot_dung'))}, bỏ tỉ lệ odds {vn(g('thuoc.sulfisoxazole.npo.bo_sot_dung'))}, **tăng cường {vn(g('thuoc.sulfisoxazole.tc.bo_sot_dung'))}**",
        f"chloramphenicol ({vn(g('thuoc.chloramphenicol.lin.bo_sot'))} xuống {vn(g('thuoc.chloramphenicol.tc.bo_sot'))})",
        f"Bỏ sót trung bình theo thuốc của nền: {vn(g('hy_cu.bo_sot_00'))} thành {vn(g('hy_dung.bo_sot_00'))}",
        f"giá **{vn(g('hy_dung.gia_lop'), 3)} giữ nguyên** ({vn(g('hy_cu.gia_lop'), 5)} thành {vn(g('hy_dung.gia_lop'), 5)}), tỉ số bề rộng {vn(g('hy_cu.ti_so_rong_lop'), 3)} thành {vn(g('hy_dung.ti_so_rong_lop'), 3)}",
        f"co từ {vn(-g('hy_cu.d_bo_sot_lop'))} xuống {vn(-g('hy_dung.d_bo_sot_lop'))}",
        f"giá {vn(g('hy_cu.gia_dong'), 3)} thành **{vn(g('hy_dung.gia_dong'), 3)}**, tỉ số bề rộng {vn(g('hy_dung.ti_so_rong_dong'), 3)} không đổi",
        f"Pearson r **{vn(g('hinh5.r'), 3)}** (p {vn(g('hinh5.p'), 3)}), Spearman rho **{vn(g('hinh5.rho'), 3)}**",
        f"giá bằng {vn(g('hinh5.doc'), 3)} nhân tỉ số bề rộng trừ {vn(-g('hinh5.chan'), 3)}",
        f"được dự báo tốn {vn(g('hinh5.du_bao_ti_so_1'), 3)} thay vì",
        f"({vn(w[0], 3)} và {vn(w[1], 3)}) giờ chênh nhau về giá **{vn(g('hinh5.ti_le_gia_tc_cb_dung'), 1)} lần** ({vn(c[0], 3)} so với {vn(c[1], 3)}), trong khi trước là {vn(g('hinh5.ti_le_gia_tc_cb_cu'), 0)} lần",
        f"P1 {vn(g('hai.lin.bo_sot_dung'))} xuống {vn(g('hai.mlp.bo_sot_dung'))}, P2 {vn(g('hai.lin.bo_sotw_dung'))} xuống {vn(g('hai.mlp.bo_sotw_dung'))}",
        f"({vn(g('hai.mlp.gia_dung'), 3)} theo nhãn đúng, {vn(g('hai.mlp.gia'), 3)} theo quy ước)",
        f"(P1 {vn(g('hai.don.bo_sot_dung'))} so với {vn(g('hai.lin.bo_sot_dung'))})",
        f"{so[int(kd.get('dat', 0))]} đạt, {so[int(kd.get('truot', 0))]} trượt. Dự báo tổng số sai là {vn(g('_du_bao_sai'), 2)}, thực tế {int(kd.get('truot', 0))}",
        f"thay bốn điểm bằng ({vn(w[0], 3)}; {vn(c[0], 3)}), ({vn(w[1], 3)}; {vn(c[1], 3)}), ({vn(w[2], 3)}; {vn(c[2], 3)}), ({vn(w[3], 3)}; {vn(c[3], 3)})",
        f"Pearson {vn(g('hinh5.r'), 3)}, rho {vn(g('hinh5.rho'), 3)}, đường {vn(g('hinh5.doc'), 3)} và {vn(-g('hinh5.chan'), 3)}",
        f"hạ bỏ sót từ {vn(g('lin.bo_sot_dung'))} xuống {vn(g('tc.bo_sot_dung'))}",
        f"{vn(g('lin.bo_sot'), 3)} xuống {vn(g('npo.bo_sot'), 3)} thành {vn(g('lin.bo_sot_dung'))} xuống {vn(g('npo.bo_sot_dung'))}; giá {vn(g('npo.gia_hab'), 3)} thành {vn(g('npo.gia_hab_dung'), 3)}",
    ]
    return yc


if __name__ == "__main__":
    main()
