"""Dot HAI: tinh lai DOC LAP moi con so bao cao, in TAT CA KHOP khi moi so khop.

Doc lap nghia la: KHONG goi mo_hinh_thu_tu, chay_hi, chay_ho, conformal_trong_so, mo_hinh_tang_cuong,
hai_mo_hinh hay cham_hai de tinh lai. Chi dung du lieu tho (qua chay_hc.load, la buoc doc tep) va
cac du doan da luu tung bo gen (theta va eta cua moi lan khop, trong hai_du_doan_phan*.npz). Moi
cong thuc (hop ly co kiem duyet, ma tran xac suat, diem lech, phan vi conformal, phan vi co trong so,
can tren, ti so mat do, gop theo thuoc, cham du doan) duoc viet lai o day.

  /c/Python313/python.exe results/mic_gcn_thu_tu_20270221/verify_hai.py
"""
from pathlib import Path
import hashlib
import json
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402  (chi de doc du lieu tho)

NHANH = ["lin", "mlp", "gcn", "xao", "don"]
HOC = ["mlp", "gcn", "xao", "don"]
ALPHA = 0.10
LOI, SO_KIEM = [], [0]
S_nhan_dung = {}


def kiem(ten, duoc, can, tol=1e-9):
    SO_KIEM[0] += 1

    def bang(a, b):
        if isinstance(a, (list, tuple)):
            return len(a) == len(b) and all(bang(x, y) for x, y in zip(a, b))
        if isinstance(a, dict):
            return set(a) == set(b) and all(bang(a[k], b[k]) for k in a)
        if a is None or b is None:
            fa = a is None or (isinstance(a, float) and np.isnan(a))
            fb = b is None or (isinstance(b, float) and np.isnan(b))
            return fa and fb
        if isinstance(a, (bool, np.bool_)) or isinstance(b, (bool, np.bool_)):
            return bool(a) == bool(b)
        if isinstance(a, str) or isinstance(b, str):
            return a == b
        a, b = float(a), float(b)
        if np.isnan(a) and np.isnan(b):
            return True
        if np.isinf(a) or np.isinf(b):
            return a == b
        return abs(a - b) <= tol * max(1.0, abs(b))
    if not bang(duoc, can):
        LOI.append(f"{ten}: tinh lai {duoc!r}, bao cao {can!r}")


# ------------------------------------------------------------------ cong thuc viet lai

def xac_suat(theta, eta):
    z = np.clip(theta[None, :] - eta[:, None], -30, 30)
    C = 1.0 / (1.0 + np.exp(-z))
    C = np.concatenate([C, np.ones((len(eta), 1))], axis=1)
    P = np.diff(np.concatenate([np.zeros((len(eta), 1)), C], axis=1), axis=1)
    P = np.maximum(P, 1e-12)
    return P / P.sum(axis=1, keepdims=True)


def log_hop_ly(theta, eta, j, kind):
    z = np.clip(theta[None, :] - eta[:, None], -30, 30)
    C = 1.0 / (1.0 + np.exp(-z))
    n = len(eta)
    tren = np.concatenate([C, np.ones((n, 1))], axis=1)[np.arange(n), j]
    duoi = np.concatenate([np.zeros((n, 1)), C], axis=1)[np.arange(n), j]
    p = np.select([kind == 0, kind == 1], [tren - duoi, tren], 1.0 - tren)
    return float(np.mean(np.log(np.maximum(p, 1e-12))))


def khoi_khoang(P, j, kind):
    C = np.cumsum(P, axis=1)[np.arange(len(j)), j]
    return np.select([kind == 1, kind == 2], [C, 1.0 - C], P[np.arange(len(j)), j])


def duoi_muc(P):
    C = np.cumsum(P, axis=1)
    return np.concatenate([np.zeros((len(P), 1)), C[:, :-1]], axis=1)


def phan_vi_conformal(s):
    n = len(s)
    return float(np.quantile(s, min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n), method="higher"))


def phan_vi_trong_so(s, w, w_te):
    o = np.argsort(s, kind="mergesort")
    ss, ww = np.asarray(s)[o], np.asarray(w)[o]
    tong = ww.sum() + w_te
    if tong <= 0:
        return np.inf
    k = int(np.searchsorted(np.cumsum(ww) / tong, 1.0 - ALPHA, side="left"))
    return np.inf if k >= len(ss) else float(ss[k])


def can_tren_muc(P, q):
    return (duoi_muc(P) <= q + 1e-12).sum(axis=1) - 1


def ti_so(Xa, Xb):
    Z = np.vstack([Xa, Xb])
    y = np.r_[np.zeros(len(Xa)), np.ones(len(Xb))]
    k = int(min(5, (y == 1).sum(), (y == 0).sum()))
    if k < 3:
        return np.ones(len(Xa)), np.ones(len(Xb))
    d = np.empty(len(y))
    for a, b in StratifiedKFold(n_splits=k, shuffle=True, random_state=0).split(Z, y):
        d[b] = LogisticRegression(max_iter=2000, C=1.0).fit(Z[a], y[a]).predict_proba(Z[b])[:, 1]
    d = np.clip(d, 1e-6, 1 - 1e-6)
    r = d / (1 - d) * (len(Xa) / len(Xb))
    return r[:len(Xa)], r[len(Xa):]


# ------------------------------------------------------------------ phan 1: tung o, tu du doan da luu

def tinh_lai_o(thuoc=None, thu_muc=None):
    thu_muc = thu_muc or D
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    THUOC = thuoc or list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                                      index_col=0).index)
    Z = {}
    for p in sorted(Path(thu_muc).glob("hai_du_doan_phan*.npz")):
        with np.load(p) as z:
            Z.update({k: z[k] for k in z.files})
    rows = []
    for ab in THUOC:
        smax, rmin = H.CLSI.get(ab, (None, None))
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values
        t = g.t.values
        kind = np.where(np.isin(g.sign.values, ["<=", "<"]), 1,
                        np.where(np.isin(g.sign.values, [">", ">="]), 2, 0))
        lv = np.sort(np.unique(t))
        if (kind == 2).any() and t[kind == 2].max() >= lv[-1]:
            lv = np.append(lv, lv[-1] + 1.0)
        j = np.searchsorted(lv, t)
        K = len(lv)
        cx = kind == 0
        y = (t >= np.log2(rmin)).astype(int) if rmin else np.zeros(len(t), int)
        yd_all = ((t >= np.log2(rmin)) | ((kind == 2) & (t + 1.0 >= np.log2(rmin)))) if rmin else None
        sero = g.serovar.values
        for cham in sorted(set(sero)):
            te, te_all = (sero == cham) & cx, sero == cham
            if te.sum() < 20:
                continue
            ite, ite_all = np.flatnonzero(te), np.flatnonzero(te_all)
            itr = np.flatnonzero(~te_all)
            if len(itr) < 120 or len(np.unique(j[itr])) < 2:
                continue
            rng = np.random.default_rng(int(hashlib.md5(f"{ab}|{cham}".encode()).hexdigest()[:8], 16))
            kho = np.flatnonzero(~te_all & cx)
            nk = max(40, int(0.25 * len(kho)))
            if nk >= len(kho) - 80:
                continue
            ihc_s = rng.choice(kho, size=nk, replace=False)
            ipt_s = np.setdiff1d(itr, ihc_s)
            if len(ipt_s) < 80 or len(np.unique(j[ipt_s])) < 2:
                continue
            cl = []
            for tt in sorted(set(sero) - {cham}):
                ihc = np.flatnonzero((sero == tt) & cx)
                ipt = np.flatnonzero((sero != cham) & (sero != tt))
                if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                    continue
                cl.append((tt, ihc))
            if len(cl) < 5 or sum(len(c[1]) for c in cl) < 100:
                continue
            k0 = f"{ab}|{cham}"
            if f"{k0}|wc" not in Z:
                continue
            ihc_cl = np.concatenate([c[1] for c in cl])
            wc, wt = ti_so(Xg[ihc_cl], Xg[ite_all])
            kiem(f"{k0} ti so mat do (hieu chuan)", float(np.abs(wc - Z[f"{k0}|wc"]).max()), 0.0, 1e-7)
            kiem(f"{k0} ti so mat do (test)", float(np.abs(wt - Z[f"{k0}|wt"]).max()), 0.0, 1e-7)
            kiem(f"{k0} chia doi chuan", list(Z[f"{k0}|ihc_s"]), list(ihc_s))
            ex = cx[ite_all]
            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()), n_te_all=int(te_all.sum()),
                     n_khang=int(y[ite_all].sum()), so_muc=K, n_dong=len(cl), n_hc=len(ihc_cl),
                     co_hieu_dung=float(wc.sum() ** 2 / (wc ** 2).sum()))
            for nh in NHANH:
                th, e_te, e_tr = (Z[f"{k0}|{nh}|chinh|{x}"] for x in ("theta", "eta_te", "eta_tr"))
                r[f"ll_{nh}"] = log_hop_ly(th, e_te, j[ite_all], kind[ite_all])
                r[f"ll_tr_{nh}"] = log_hop_ly(th, e_tr, j[itr], kind[itr])
                PL = xac_suat(th, e_te)
                mod = lv[PL[ex].argmax(axis=1)]
                r[f"EA_{nh}"] = float((np.abs(mod - t[ite]) <= 1).mean())
                r[f"dung_{nh}"] = float((mod == t[ite]).mean())
                d1, d2 = [], []
                for tt, ihc in cl:
                    P = xac_suat(Z[f"{k0}|{nh}|cheo|{tt}|theta"], Z[f"{k0}|{nh}|cheo|{tt}|eta"])
                    d1.append(duoi_muc(P)[np.arange(len(ihc)), j[ihc]])
                    d2.append(1.0 - khoi_khoang(P, j[ihc], kind[ihc]))
                D1, D2 = np.concatenate(d1), np.concatenate(d2)
                U = can_tren_muc(PL, phan_vi_conformal(D1))
                r[f"vd1_{nh}"] = float((U >= K - 1).mean())
                if smax is not None:
                    cn = lv[U] <= np.log2(smax)
                    r[f"chac_{nh}"] = float(cn.mean())
                    r[f"bo_sot_{nh}"] = (float((cn & (y[ite_all] == 1)).sum() / y[ite_all].sum())
                                         if y[ite_all].sum() >= 5 else np.nan)
                th3 = Z[f"{k0}|{nh}|chia_doi|theta"]
                Phc = xac_suat(th3, Z[f"{k0}|{nh}|chia_doi|eta_hc"])
                q = phan_vi_conformal(1.0 - khoi_khoang(Phc, j[ihc_s], kind[ihc_s]))
                tap = xac_suat(th3, Z[f"{k0}|{nh}|chia_doi|eta_te"]) >= 1.0 - q
                r[f"phu_{nh}"] = float(tap[np.arange(len(ite)), j[ite]].mean())
                r[f"rong_{nh}"] = float(tap.sum(axis=1).mean())
                r[f"vd2_{nh}"] = float((tap.sum(axis=1) >= K).mean())
                q2 = np.array([phan_vi_trong_so(D2, wc, w) for w in wt])
                tap2 = (PL >= (1.0 - q2)[:, None])[ex]
                r[f"phuw_{nh}"] = float(tap2[np.arange(ex.sum()), j[ite]].mean())
                r[f"rongw_{nh}"] = float(tap2.sum(axis=1).mean())
                r[f"vd2w_{nh}"] = float((tap2.sum(axis=1) >= K).mean())
                q1 = np.array([phan_vi_trong_so(D1, wc, w) for w in wt])
                Uw = np.array([can_tren_muc(PL[i:i + 1], q1[i])[0] for i in range(len(PL))])
                r[f"vd1w_{nh}"] = float((Uw >= K - 1).mean())
                if smax is not None:
                    cnw = lv[Uw] <= np.log2(smax)
                    r[f"chacw_{nh}"] = float(cnw.mean())
                    r[f"bo_sotw_{nh}"] = (float((cnw & (y[ite_all] == 1)).sum() / y[ite_all].sum())
                                          if y[ite_all].sum() >= 5 else np.nan)
                    yd = yd_all[ite_all]
                    r[f"_n_khang_dung"] = int(yd.sum())
                    for pp, cc in (("", cn), ("w", cnw)):
                        r[f"_bo_sot{pp}_dung_{nh}"] = (float((cc & yd).sum() / yd.sum())
                                                       if yd.sum() >= 5 else np.nan)
            r["ll_gcn_hat2"] = log_hop_ly(Z[f"{k0}|gcn|chinh2|theta"], Z[f"{k0}|gcn|chinh2|eta_te"],
                                          j[ite_all], kind[ite_all])
            rows.append(r)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ phan 2: gop va cham, tu bang o

def gop_va_cham(F, A):
    S = {}
    S["so_o"] = len(F)
    M = F.merge(A, on=["thuoc", "cham"])
    ok = len(M) == len(A) == len(F)
    lech = 0.0
    for c in ["ll", "ll_tr", "EA", "dung", "vd1", "chac", "bo_sot", "phu", "rong", "vd2"]:
        x, z = M[f"{c}_lin"].to_numpy(float), M[f"{c}_A"].to_numpy(float)
        ok &= bool((np.isnan(x) == np.isnan(z)).all())
        if np.isfinite(x - z).any():
            lech = max(lech, float(np.nanmax(np.abs(x - z))))
            if c == "ll":
                S["G0_lech_ll"] = float(np.nanmax(np.abs(x - z)))
    S["G0"] = bool(ok and lech < 1e-6)

    def tt(c, w, m=None):
        g = F if m is None else F[m]
        g = g[g[c].notna() & g[w].notna()]
        s = {}
        for a, h in g.groupby("thuoc"):
            s[a] = float((h[c] * h[w]).sum() / h[w].sum())
        return pd.Series(s, dtype=float)

    def gp(c, w):
        g = F[F[c].notna() & F[w].notna()]
        return float((g[c] * g[w]).sum() / g[w].sum()) if len(g) else float("nan")

    def bo(a, b, w=False):
        c = ["vd1w_", "vd2w_"] if w else ["vd1_", "vd2_"]
        m = np.ones(len(F), bool)
        for x in c:
            for n in (a, b):
                m &= ~(F[f"{x}{n}"].to_numpy(float) > 0.5)
        return pd.Series(m, index=F.index)

    # tham chieu HAB, viet lai
    vA = np.zeros(len(A), bool)
    for c in A.columns:
        if c.startswith(("vd1_", "vd2_")):
            vA |= A[c].to_numpy(float) > 0.5
    GA = A[~vA]

    def gpa(c, w):
        g = A[A[c].notna()]
        return float((g[c] * g[w]).sum() / g[w].sum())

    def tta(c, w):
        g = GA[GA[c].notna()]
        return pd.Series({a: float((h[c] * h[w]).sum() / h[w].sum()) for a, h in g.groupby("thuoc")})
    S["hab.bo_sot_A"], S["hab.bo_sot_B"] = gpa("bo_sot_A", "n_khang"), gpa("bo_sot_B", "n_khang")
    S["hab.chac_A"], S["hab.chac_B"] = gpa("chac_A", "n_te_all"), gpa("chac_B", "n_te_all")
    S["hab.ti_so_rong"] = float(tta("rong_B", "n_te").mean() / tta("rong_A", "n_te").mean())
    lA, lB = tta("ll_A", "n_te_all"), tta("ll_B", "n_te_all")
    S["hab.dem_ll"] = int(sum(lB[a] > lA[a] for a in lA.index))
    S["hab.ll_tb_A"], S["hab.ll_tb_B"] = float(lA.mean()), float(lB.mean())
    S["hab.gia"] = abs((S["hab.chac_B"] - S["hab.chac_A"]) / (S["hab.bo_sot_B"] - S["hab.bo_sot_A"]))

    KQ = {}
    for n in HOC:
        m1, m2 = bo("lin", n), bo("lin", n, True)
        L, Mn = tt("ll_lin", "n_te_all", m1), tt(f"ll_{n}", "n_te_all", m1)
        i = sorted(set(L.index) & set(Mn.index))
        Tl, Tn = tt("ll_lin", "n_te_all"), tt(f"ll_{n}", "n_te_all")
        El, En = tt("EA_lin", "n_te"), tt(f"EA_{n}", "n_te")
        k = dict(so_o_loc=int(m1.sum()), so_thuoc=len(i), dem_ll=int(sum(Mn[a] > L[a] for a in i)),
                 ll_tb_lin=float(np.mean([L[a] for a in i])), ll_tb=float(np.mean([Mn[a] for a in i])),
                 dem_ll_khong_loc=int(sum(Tn[a] > Tl[a] for a in Tl.index)),
                 ll_gop_lin=gp("ll_lin", "n_te_all"), ll_gop=gp(f"ll_{n}", "n_te_all"),
                 ea_gop_lin=gp("EA_lin", "n_te"), ea_gop=gp(f"EA_{n}", "n_te"),
                 dem_ea=int(sum(En[a] > El[a] for a in El.index)),
                 ti_so_rong=float(tt(f"rong_{n}", "n_te", m1).mean() / tt("rong_lin", "n_te", m1).mean()),
                 ti_so_rongw=float(tt(f"rongw_{n}", "n_te", m2).mean() / tt("rongw_lin", "n_te", m2).mean()),
                 bo_sot_lin=gp("bo_sot_lin", "n_khang"), bo_sot=gp(f"bo_sot_{n}", "n_khang"),
                 chac_lin=gp("chac_lin", "n_te_all"), chac=gp(f"chac_{n}", "n_te_all"),
                 bo_sotw_lin=gp("bo_sotw_lin", "n_khang"), bo_sotw=gp(f"bo_sotw_{n}", "n_khang"),
                 chacw_lin=gp("chacw_lin", "n_te_all"), chacw=gp(f"chacw_{n}", "n_te_all"),
                 phu_gop_lin=gp("phu_lin", "n_te"), phu_gop=gp(f"phu_{n}", "n_te"),
                 phuw_gop_lin=gp("phuw_lin", "n_te"), phuw_gop=gp(f"phuw_{n}", "n_te"),
                 khoang_khop=float((F[f"ll_tr_{n}"] - F[f"ll_{n}"]).mean()),
                 khoang_khop_lin=float((F["ll_tr_lin"] - F["ll_lin"]).mean()),
                 o_loi=int((F[f"ll_{n}"] > F["ll_lin"]).sum()),
                 loi_tb_o=float((F[f"ll_{n}"] - F["ll_lin"]).mean()))
        for p in ("", "w"):
            dbs, dch = k[f"bo_sot{p}"] - k[f"bo_sot{p}_lin"], k[f"chac{p}"] - k[f"chac{p}_lin"]
            k[f"d_bo_sot{p}"], k[f"d_chac{p}"] = dbs, dch
            k[f"gia{p}"] = float(dch / dbs) if dbs <= -0.01 else float("nan")
            k[f"gia{p}_hab"] = float(abs(dch / dbs)) if abs(dbs) > 1e-12 else float("nan")
        KQ[n] = k
        for kk, vv in k.items():
            S[f"{n}.{kk}"] = vv
    DT = {}
    for a, b in [("gcn", "xao"), ("gcn", "don"), ("gcn", "mlp")]:
        m = bo(a, b)
        la, lb = tt(f"ll_{a}", "n_te_all", m), tt(f"ll_{b}", "n_te_all", m)
        i = sorted(set(la.index) & set(lb.index))
        DT[f"{a}_{b}"] = dict(so_thuoc=len(i), dem=int(sum(la[x] > lb[x] for x in i)),
                              chenh_tb=float(np.mean([la[x] - lb[x] for x in i])),
                              chenh_o_trung_vi=float(np.median(np.abs(F[f"ll_{a}"] - F[f"ll_{b}"]))))
        for kk, vv in DT[f"{a}_{b}"].items():
            S[f"{a}_{b}.{kk}"] = vv
    S["nhieu_hat_giong_trung_vi"] = float(np.median(np.abs(F.ll_gcn - F.ll_gcn_hat2)))
    S["ti_le_canh_trung_xao"] = float((F.trung_xao / F.so_canh_xao.replace(0, np.nan)).mean())
    MB = F.merge(A[["thuoc", "cham", "ll_A", "ll_B"]], on=["thuoc", "cham"])
    TB = {}
    for n in HOC:
        rho = spearmanr(MB[f"ll_{n}"] - MB.ll_lin, MB.ll_B - MB.ll_A)
        w = MB.n_te_all
        llB = (MB.ll_B * w).groupby(MB.thuoc).sum() / w.groupby(MB.thuoc).sum()
        llN = (MB[f"ll_{n}"] * w).groupby(MB.thuoc).sum() / w.groupby(MB.thuoc).sum()
        TB[n] = dict(rho_loi=float(rho.statistic), p=float(rho.pvalue),
                     dem_hon_tang_cuong=int((llN > llB).sum()), so_thuoc=len(llB))
        for kk, vv in TB[n].items():
            S[f"{n}.so_B.{kk}"] = vv
    b5, a5 = np.polyfit([1.011, 1.067, 1.247, 1.922], [0.053, 0.027, 0.237, 0.677], 1)
    S["hinh5_doc"], S["hinh5_chan"] = float(b5), float(a5)
    for n in HOC:
        S[f"{n}.hinh5_du_bao"] = float(b5 * KQ[n]["ti_so_rong"] + a5)
    # cham
    g, mm = KQ["gcn"], KQ["mlp"]
    kq = {}
    if not S["G0"]:
        kq = {f"HAI{i}": "khong_phai_phep_thu" for i in range(1, 11)}
    else:
        def c(ma, co, dat):
            kq[ma] = "khong_phai_phep_thu" if not co else ("dat" if dat else "truot")
        c("HAI1", g["so_thuoc"] >= 8, g["dem_ll"] < 6)
        c("HAI2", mm["so_thuoc"] >= 8, mm["dem_ll"] < 6)
        x, d = DT["gcn_xao"], DT["gcn_don"]
        c("HAI3", x["so_thuoc"] >= 8, x["dem"] <= 6)
        c("HAI4", d["so_thuoc"] >= 8, d["so_thuoc"] - d["dem"] >= 6)
        c("HAI5", True, abs(g["ea_gop"] - g["ea_gop_lin"]) <= 0.01)
        c("HAI6", np.isfinite(g["ti_so_rong"]), 0.95 <= g["ti_so_rong"] <= 1.10)
        m2 = bo("lin", "gcn", True)
        PW, PL = tt("phuw_gcn", "n_te", m2), tt("phuw_lin", "n_te", m2)
        i = sorted(set(PW.index) & set(PL.index))
        sat = int(sum(abs(PW[a] - PL[a]) <= 0.03 for a in i))
        S["HAI7_sat"], S["HAI7_so_thuoc"] = sat, len(i)
        c("HAI7", len(i) >= 8, sat >= 8)
        co8 = bool(np.isfinite(g["gia"]))
        c("HAI8", co8, co8 and abs(g["gia"] - (b5 * g["ti_so_rong"] + a5)) <= 0.15)
        c("HAI9", np.isfinite(g["d_bo_sot"]), g["d_bo_sot"] < 0)
        c("HAI10", True, TB["gcn"]["rho_loi"] > 0.20)
    for n in HOC:
        S[f"{n}.giup"] = bool(KQ[n]["dem_ll"] >= 6 and KQ[n]["ll_tb"] > KQ[n]["ll_tb_lin"]
                              and KQ[n]["ea_gop"] >= KQ[n]["ea_gop_lin"] - 0.01)
    S["do_thi_quan_trong"] = bool(DT["gcn_xao"]["dem"] >= 7 and DT["gcn_don"]["dem"] >= 7)
    S["ket_qua"] = kq
    return S


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    F = pd.read_csv(D / "hai_theo_o.csv")
    A = pd.read_csv(ROOT / "results/mic_tang_cuong_20270216/hab_theo_o.csv")

    # 0. ham hop ly torch van khop ban numpy (tinh lai tren tham so ngau nhien)
    import hai_mo_hinh as HM                            # chi de kiem chinh ham torch
    rng = np.random.default_rng(7)
    lm = 0.0
    for _ in range(10):
        K = int(rng.integers(3, 10))
        Xr = (rng.random((200, 30)) < 0.2).astype(float)
        th, be = np.sort(rng.normal(0, 2, K - 1)), rng.normal(0, 1, 30)
        j, kd = rng.integers(0, K, 200), rng.integers(0, 3, 200)
        lm = max(lm, abs(log_hop_ly(th, Xr @ be, j, kd) - HM.loglik_torch(th, be, Xr, j, kd)))
    kiem("ham hop ly torch khop ban viet lai", lm, 0.0, 1e-6)

    # 1. tung o
    R = tinh_lai_o()
    kiem("so o va thu tu o", [list(R.thuoc), list(R.cham)], [list(F.thuoc), list(F.cham)])
    # nhan dung: so voi tep mo ta, roi gop
    global S_nhan_dung
    S_nhan_dung = {}
    ND = pd.read_csv(D / "hai_nhan_dung_theo_o.csv")
    Rn = R[R["_n_khang_dung"].notna()].reset_index(drop=True)
    kiem("nhan dung: cac o", [list(Rn.thuoc), list(Rn.cham)], [list(ND.thuoc), list(ND.cham)])
    kiem("nhan dung: so ca khang", [int(x) for x in Rn["_n_khang_dung"]], [int(x) for x in ND.n_khang_dung])
    for nh in NHANH:
        for pp in ("", "w"):
            c = f"_bo_sot{pp}_dung_{nh}"
            for i in range(len(Rn)):
                kiem(f"nhan dung {Rn.thuoc[i]}|{Rn.cham[i]} {c}", Rn[c][i], ND[c[1:]][i], 1e-9)
            gg = Rn[Rn[c].notna()]
            S_nhan_dung[f"{pp}{nh}"] = float((gg[c] * gg["_n_khang_dung"]).sum() / gg["_n_khang_dung"].sum())
    S_nhan_dung["n_khang_dung"] = int(Rn["_n_khang_dung"].sum())
    R = R[[c for c in R.columns if not c.startswith("_")]]
    so_cot = 0
    for c in R.columns:
        if c in ("thuoc", "cham"):
            continue
        if c not in F.columns:
            LOI.append(f"cot {c} khong co trong hai_theo_o.csv")
            continue
        for i in range(len(R)):
            kiem(f"o {R.thuoc[i]}|{R.cham[i]} cot {c}", R[c][i], F[c][i], 1e-9)
        so_cot += 1
    print(f"phan 1: tinh lai {len(R)} o x {so_cot} cot tu du doan da luu")

    # 2. gop va cham
    S = gop_va_cham(F, A)
    B = json.loads((D / "hai_so_bao_cao.json").read_text(encoding="utf-8"))
    for k, v in B.items():
        if k not in S:
            LOI.append(f"so bao cao {k} khong duoc tinh lai")
            continue
        kiem(f"so bao cao {k}", S[k], v, 1e-9)
    print(f"phan 2: so {len(B)} con so bao cao voi ban tinh lai")

    # 3. chon lam tu bang chinh
    C = pd.concat([pd.read_csv(p) for p in sorted(D.glob("hai_chinh_phan*.csv"))], ignore_index=True)
    C["lln"] = C.ll * C.n_te
    G = C.groupby(["nhanh", "lam"]).apply(lambda d: d.lln.sum() / d.n_te.sum(), include_groups=False)
    chon = {}
    for nh in ["mlp", "gcn", "xao", "don"]:
        g = G.loc[nh]
        chon[nh] = float(g[g >= g.max() - 1e-4].index.max())
    J = json.loads((D / "hai_lam_chot.json").read_text(encoding="utf-8"))
    kiem("lam chot tu bang chinh", chon, J["lam"])

    # 4. so cai
    L = pd.read_csv(D / "ledger_rows.csv", dtype=str)
    kiem("cot so cai", list(L.columns),
         ["round", "pred_id", "night", "confidence", "outcome", "prereg_file", "outcome_source", "note"])
    kiem("vong va dem", [sorted(set(L["round"])), sorted(set(L.night))], [["HAI"], ["91"]])
    kiem("ket cuc so cai khop cham lai", dict(zip(L.pred_id, L.outcome)), S["ket_qua"])
    kiem("ket cuc hop le", all(x in ("dat", "truot", "khong_phai_phep_thu") for x in L.outcome), True)
    pre = (D / "PREREGISTRATION_HAI.md").read_text(encoding="utf-8")
    tin = {m.group(1): m.group(2) for m in re.finditer(r"\*\*(HAI\d+)\*\* \(tin (\d+)\)", pre)}
    kiem("do tin so cai khop chot truoc", dict(zip(L.pred_id, L.confidence)), tin)

    # 4b. hai bang mo ta khong the viet lai doc lap (phai khop lai mang): CHAY LAI tat dinh roi so
    import tempfile
    import hai_hieu_ung
    import hai_hoi_tu
    MO_TA = {}
    with tempfile.TemporaryDirectory() as tmp:
        for ten, mod in (("hai_hieu_ung.csv", hai_hieu_ung), ("hai_hoi_tu.csv", hai_hoi_tu)):
            import contextlib
            import os
            with open(os.devnull, "w", encoding="utf-8") as im, contextlib.redirect_stdout(im):
                mod.main(tmp)
            sys.stdout.reconfigure(encoding="utf-8")
            a, b = pd.read_csv(Path(tmp) / ten), pd.read_csv(D / ten)
            so = [c for c in b.columns if b[c].dtype.kind in "fi"]
            kiem(f"chay lai {ten}: cung hinh dang", list(a.shape), list(b.shape))
            for c in so:
                kiem(f"chay lai {ten} cot {c}", float(np.nanmax(np.abs(a[c] - b[c]))) if len(a) else 0.0,
                     0.0, 1e-8)
            MO_TA[ten] = b
    print("phan 4b: chay lai hai bang mo ta (hieu ung theo ho, tran so buoc) va so khop")
    L["c"] = pd.to_numeric(L.confidence)
    du_bao_sai = float((1 - L.c / 100).sum())
    thu = L.outcome != "khong_phai_phep_thu"
    du_bao_sai_thu = float((1 - L.c[thu] / 100).sum())

    # 5. moi con so trong SUMMARY_VI.md phai co trong tap so tinh lai hoac trong danh sach hang
    tom = (D / "SUMMARY_VI.md").read_text(encoding="utf-8")
    tap = set()

    def them(v):
        if isinstance(v, (bool, np.bool_, str)) or v is None:
            return
        if isinstance(v, dict):
            for x in v.values():
                them(x)
            return
        if isinstance(v, (int, np.integer)):
            tap.add(str(int(v)))
            return
        v = float(v)
        if not np.isfinite(v):
            return
        for d in (1, 2, 3, 4):
            for x in (v, abs(v)):
                tap.add(f"{x:.{d}f}".replace(".", ","))
    for v in list(S.values()) + list(J["lam"].values()) + [J["ll_gop_tuyen_tinh"]]:
        them(v)
    # bang theo thuoc: tinh lai tu bang o (da kiem tung o o phan 1), so voi tep, roi dua vao tap so
    TV = {}
    T = pd.read_csv(D / "hai_theo_thuoc.csv", index_col=0)
    for c in T.columns:
        cot, n = c.rsplit("_", 1)
        w = {"ll": "n_te_all", "ll_tr": "n_te_all", "chac": "n_te_all", "chacw": "n_te_all",
             "bo_sot": "n_khang", "bo_sotw": "n_khang"}.get(cot, "n_te")
        g = F[F[c].notna()]
        tl = {a: float((h[c] * h[w]).sum() / h[w].sum()) for a, h in g.groupby("thuoc")}
        TV[c] = tl
        for a in T.index:
            kiem(f"bang theo thuoc {a} {c}", tl.get(a, float("nan")), T.loc[a, c], 1e-9)
        for x in tl.values():
            them(x)
    for v in G.values:
        them(v)
    for v in C.groupby(["nhanh", "lam", "thuoc"]).apply(
            lambda d: d.lln.sum() / d.n_te.sum(), include_groups=False).values:
        them(v)
    for v in S_nhan_dung.values():                        # bo sot voi nhan dung, tinh lai o phan 1
        them(v)
    them(du_bao_sai)
    them(du_bao_sai_thu)
    for ten, b in MO_TA.items():
        for c in b.columns:
            if b[c].dtype.kind in "fi":
                for v in b[c]:
                    them(v)
    ht = MO_TA["hai_hoi_tu.csv"]
    for v in ht.groupby("toi_da").ll.mean().values:
        them(v)
    for (a, nh), g in MO_TA["hai_hieu_ung.csv"].groupby(["thuoc", "nhanh"]):
        them(float(g.tb_lang_gieng.iloc[0] - g.tb_khong_lang_gieng.iloc[0]))
    HANG = set((D / "hang_so_tom_tat.txt").read_text(encoding="utf-8").split())
    so = re.findall(r"(?<![\w,.])-?\d+,\d+(?![\w,])", tom)
    # doan tieng Anh trich dan (dong bat dau bang ">") dung dau cham thap phan
    for dong in tom.splitlines():
        if dong.lstrip().startswith(">"):
            so += [x.replace(".", ",") for x in re.findall(r"(?<![\w,.])-?\d+\.\d+(?!\w|\.\d)", dong)]
    thieu = sorted({s for s in so if s.lstrip("-") not in tap and s not in HANG})
    kiem("so trong SUMMARY_VI.md deu tinh lai duoc", thieu, [])
    print(f"phan 5: {len(so)} con so thap phan trong SUMMARY_VI.md, {len(thieu)} khong tim thay")

    # 5b. kiem THEO NGU CANH: dung lai tung dong bang va tung cau chua so tu ban tinh lai, doi co mat
    def vn(x, d=4, dau=True):
        s_ = f"{abs(x):.{d}f}".replace(".", ",")
        return ("\u2212" + s_) if (dau and x < 0) else s_

    def en(x, d):
        return f"{x:.{d}f}"
    chu = {4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight"}
    phang = re.sub(r"\s+", " ", tom.replace("> ", " "))
    HU = MO_TA["hai_hieu_ung.csv"]

    def hu(ab, nh, c="hieu_ung_co_che"):
        return float(HU[(HU.thuoc == ab) & (HU.nhanh == nh)][c].iloc[0])
    ten = {"amoxicillin/clavulanic acid": "amoxicillin/clavulanic"}
    yc = []
    for ab in T.index:
        yc.append("| " + ten.get(ab, ab) + " | " + " | ".join(vn(TV[f"ll_{n}"][ab]) for n in NHANH) + " |")
    yc.append("| **số thuốc hơn lin** | | " + " | ".join(
        (f"**{S[f'{n}.dem_ll_khong_loc']}**" if n in ("gcn", "don") else str(S[f"{n}.dem_ll_khong_loc"]))
        for n in HOC) + " |")
    yc.append("| **trung bình theo thuốc** | " + vn(S["gcn.ll_tb_lin"]) + " | " + " | ".join(
        (f"**{vn(S[f'{n}.ll_tb'])}**" if n in ("gcn", "don") else vn(S[f"{n}.ll_tb"])) for n in HOC) + " |")
    yc.append("| gộp mọi quan sát | " + vn(S["gcn.ll_gop_lin"]) + " | "
              + " | ".join(vn(S[f"{n}.ll_gop"]) for n in HOC) + " |")
    yc.append("| độ đồng thuận gộp | " + vn(S["gcn.ea_gop_lin"]) + " | "
              + " | ".join(vn(S[f"{n}.ea_gop"]) for n in HOC) + " |")
    yc.append("| bỏ sót P1 | " + vn(S["gcn.bo_sot_lin"]) + " | **" + vn(S["mlp.bo_sot"]) + "** | "
              + vn(S["gcn.bo_sot"]) + " | " + vn(S["xao.bo_sot"]) + " | **" + vn(S["don.bo_sot"]) + "** | "
              + vn(S["hab.bo_sot_B"]) + " |")
    yc.append("| dám quyết P1 | " + vn(S["gcn.chac_lin"]) + " | " + " | ".join(vn(S[f"{n}.chac"]) for n in HOC)
              + " | " + vn(S["hab.chac_B"]) + " |")
    yc.append("| tỉ số bề rộng P1 | 1 | " + " | ".join(vn(S[f"{n}.ti_so_rong"], 3) for n in HOC)
              + " | " + vn(S["hab.ti_so_rong"], 3) + " |")
    yc.append("| bỏ sót P2 | " + vn(S["gcn.bo_sotw_lin"]) + " | " + " | ".join(vn(S[f"{n}.bo_sotw"]) for n in HOC) + " | |")
    yc.append("| dám quyết P2 | " + vn(S["gcn.chacw_lin"]) + " | " + " | ".join(vn(S[f"{n}.chacw"]) for n in HOC) + " | |")
    yc.append("| độ phủ P2 gộp | " + vn(S["gcn.phuw_gop_lin"]) + " | " + " | ".join(vn(S[f"{n}.phuw_gop"]) for n in HOC) + " | |")
    dam = {"sulfisoxazole", "chloramphenicol", "nalidixic acid", "ciprofloxacin"}
    hx = HU[HU.nhanh == "lin"].sort_values(["so_lang_gieng"], ascending=False, kind="mergesort")
    for _, rr in hx.iterrows():
        ab = rr.thuoc
        o_ = [vn(hu(ab, n), 2) for n in ["lin", "mlp", "don", "gcn", "xao"]]
        if ab in dam:
            o_[3] = f"**{o_[3]}**"
        yc.append(f"| {ten.get(ab, ab)} | `{rr.co_che}` | {int(rr.so_lang_gieng)} | " + " | ".join(o_) + " |")
    yc.append("| P1, nhãn đúng | " + vn(S_nhan_dung["lin"]) + " | **" + vn(S_nhan_dung["mlp"]) + "** | "
              + " | ".join(vn(S_nhan_dung[n]) for n in ["gcn", "xao", "don"]) + " |")
    yc.append("| P2, nhãn đúng | " + vn(S_nhan_dung["wlin"]) + " | **" + vn(S_nhan_dung["wmlp"]) + "** | "
              + " | ".join(vn(S_nhan_dung["w" + n]) for n in ["gcn", "xao", "don"]) + " |")
    vi = {"dat": "đạt", "truot": "trượt", "khong_phai_phep_thu": "không phải phép thử"}
    for _, rr in L.iterrows():
        yc.append(f"| {rr.pred_id} | {rr.confidence} |")
        yc.append(f"| **{vi[rr.outcome]}** |")
    g = lambda k: S[k]                                                        # noqa: E731
    xd = S["gcn_don.so_thuoc"] - S["gcn_don.dem"]
    T_ = TV
    cau = [
        f"tụt từ {vn(g('gcn.ll_tb_lin'))} xuống **{vn(g('gcn.ll_tb'))}**",
        f"gộp từ {vn(g('gcn.ea_gop_lin'))} xuống {vn(g('gcn.ea_gop'))}",
        f"**tăng** từ {vn(g('gcn.bo_sot_lin'))} lên {vn(g('gcn.bo_sot'))}",
        f"hơn GCN trên {xd} trên 10 thuốc",
        f"giữ bậc ({g('gcn_xao.dem')} trên 10)",
        f"là {vn(hu('chloramphenicol', 'don'), 2)} khi không có đồ thị và **{vn(hu('chloramphenicol', 'gcn'), 2)}** khi có",
        f"{g('don.dem_ll')} trên 10 thuốc, trung bình {vn(g('don.ll_tb'))} so với {vn(g('don.ll_tb_lin'))}, độ đồng thuận không đổi ({vn(g('don.ea_gop'))})",
        f"(P1: {vn(g('gcn.bo_sot_lin'))} lên {vn(g('gcn.bo_sot'))}; P2, cách bài khuyến nghị: {vn(g('gcn.bo_sotw_lin'))} lên {vn(g('gcn.bo_sotw'))})",
        f"({xd} trên 10 thuốc, trung bình kém {vn(-g('gcn_don.chenh_tb'))} mỗi thuốc)",
        f"(GCN hơn đồ thị xáo trên {g('gcn_xao.dem')} trên 10, trung bình kém {vn(-g('gcn_xao.chenh_tb'))})",
        f"MLP nâng log hợp lý trên {g('mlp.dem_ll')} trên 10 thuốc",
        f"thấp hơn tuyến tính ({vn(g('mlp.ll_tb'))})",
        f"({vn(g('mlp.bo_sot_lin'))} xuống {vn(g('mlp.bo_sot'))})",
        f"({vn(g('mlp.chac_lin'))} lên {vn(g('mlp.chac'))})",
        f"không quá 0,03 trên {g('HAI7_sat')} trên {g('HAI7_so_thuoc')} thuốc; gộp lại {vn(g('gcn.phuw_gop'))} so với {vn(g('gcn.phuw_gop_lin'))}",
        f"({vn(float(G.loc[('gcn', 1.0)]))} so với {vn(float(G.loc[('lin', 1.0)]))})",
        f"lin {vn(g('gcn.khoang_khop_lin'))}, mlp {vn(g('mlp.khoang_khop'))}, don {vn(g('don.khoang_khop'))}, xao {vn(g('xao.khoang_khop'))}, **gcn {vn(g('gcn.khoang_khop'))}**",
        f"giữ tỉ lệ bỏ sót {vn(T_['bo_sot_gcn']['chloramphenicol'])}",
        f"({vn(hu('nalidixic acid', 'gcn'), 2)} so với {vn(hu('nalidixic acid', 'lin'), 2)}; {vn(hu('ciprofloxacin', 'gcn'), 2)} so với {vn(hu('ciprofloxacin', 'lin'), 2)})",
        f"nhận trung bình {vn(hu('nalidixic acid', 'gcn', 'tb_lang_gieng'), 2)} dưới GCN so với {vn(hu('nalidixic acid', 'don', 'tb_lang_gieng'), 2)}",
        f"(`sul` {vn(hu('sulfisoxazole', 'xao'), 2)}, `floR` {vn(hu('chloramphenicol', 'xao'), 2)})",
        f"trung bình {vn(g('ti_le_canh_trung_xao'), 3)} số cạnh gốc",
        f"là {vn(g('nhieu_hat_giong_trung_vi'))}, nhỏ hơn trung vị |GCN trừ đồ thị xáo| là {vn(g('gcn_xao.chenh_o_trung_vi'))}",
        f"{vn(T_['bo_sot_lin']['chloramphenicol'])} xuống {vn(T_['bo_sot_mlp']['chloramphenicol'])} (mlp) và {vn(T_['bo_sot_don']['chloramphenicol'])} (don), trong khi GCN giữ {vn(T_['bo_sot_gcn']['chloramphenicol'])}",
        f"nalidixic acid ({vn(T_['bo_sot_lin']['nalidixic acid'], 0)} xuống {vn(T_['bo_sot_don']['nalidixic acid'])})",
        f"nên sẽ in {vn(g('gcn.gia_hab'), 3)} cho GCN",
        f"(tỉ số {vn(g('mlp.ti_so_rong'), 3)} và {vn(g('don.ti_so_rong'), 3)})",
        f"({vn(g('mlp.gia'), 3)} và {vn(g('don.gia'), 3)})",
        f"({vn(g('mlp.hinh5_du_bao'), 3)} và {vn(g('don.hinh5_du_bao'), 3)})",
        f"GCN hơn tăng cường ở {g('gcn.so_B.dem_hon_tang_cuong')} trên 10 thuốc, mlp ở {g('mlp.so_B.dem_hon_tang_cuong')}, don ở {g('don.so_B.dem_hon_tang_cuong')}",
        f"(rho {vn(g('gcn.so_B.rho_loi'), 3)}, p {vn(g('gcn.so_B.p'), 3)})",
        f"(rho {vn(g('don.so_B.rho_loi'), 3)}, p {vn(g('don.so_B.p'), 4)})",
        f"của mlp cũng có ({vn(g('mlp.so_B.rho_loi'), 3)})",
        f"Dự báo tổng số sai là {vn(du_bao_sai, 2)} trên 10",
        f"số sai kỳ vọng là {vn(du_bao_sai_thu, 2)} và thực tế sai {int((L.outcome == 'truot').sum())}",
        f"là {S_nhan_dung['n_khang_dung']} thay vì {int(F[F.chac_lin.notna()].n_khang.sum())}",
        "trung bình " + vn(float(ht[ht.toi_da == 1500].ll.mean())) + " ở 1.500 bước, "
        + vn(float(ht[ht.toi_da == 3000].ll.mean())) + " ở 3.000, " + vn(float(ht[ht.toi_da == 6000].ll.mean())) + " ở 6.000",
        f"held-out log-likelihood on {chu[g('gcn.dem_ll')]} of ten drugs, as boosting did",
        f"from {en(g('gcn.ea_gop_lin'), 4)} to {en(g('gcn.ea_gop'), 4)}",
        f"from {en(g('gcn.bo_sot_lin'), 3)} to {en(g('gcn.bo_sot'), 3)}",
        f"its shuffle, on {chu[g('gcn_xao.dem')]} of ten drugs, and worse than no graph at all, on {chu[xd]}",
        f"from {en(hu('chloramphenicol', 'don'), 2)} without the graph to {en(hu('chloramphenicol', 'gcn'), 2)} with it",
        f"sulfisoxazole from {en(hu('sulfisoxazole', 'don'), 2)} to {en(hu('sulfisoxazole', 'gcn'), 2)}",
        f"on {chu[g('don.dem_ll')]} of ten drugs",
    ]
    kq_dem = L.outcome.value_counts()
    so_vi = {1: "một", 2: "hai", 3: "ba", 4: "bốn", 5: "Năm", 6: "sáu"}
    cau.append(f"{so_vi[int(kq_dem.get('dat', 0))]} đạt, {so_vi[int(kq_dem.get('truot', 0))]} trượt, "
               f"{so_vi[int(kq_dem.get('khong_phai_phep_thu', 0))]} không phải phép thử")
    vang = [x for x in yc + cau if re.sub(r"\s+", " ", x) not in phang]
    kiem("cau va dong bang trong SUMMARY_VI.md dung ngu canh", vang, [])
    print(f"phan 5b: {len(yc) + len(cau)} dong bang va cau dung lai tu so tinh lai, {len(vang)} khong khop")

    print(f"\n{SO_KIEM[0]} phep kiem, {len(LOI)} loi")
    for x in LOI[:40]:
        print("  LOI", x)
    print("TAT CA KHOP" if not LOI else "CO CHO LECH")


if __name__ == "__main__":
    main()
