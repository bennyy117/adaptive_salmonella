"""Dot HAS: chay lai HAD (bo 2 serovar), quet_trong_so (bo 1 serovar, Hinh 5B) va HU (Mondrian)
bang nhan khang dung theo CLSI (`nhan_khang(..., 'kiem_duyet')`).

Chot truoc o results/mic_nhan_dung_con_lai_20270223/PREREGISTRATION_HAS.md. KHONG doi sau khi chay.
"""
from pathlib import Path
import itertools
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import chay_ho as O                                      # noqa: E402
import chay_hu as HU_MOD                                 # noqa: E402
import mo_hinh_thu_tu as TT                              # noqa: E402
import mo_hinh_thu_tu_w as TW                            # noqa: E402
from hah_kha_thi import nhan_khang                       # noqa: E402

TS = [0.0, 0.5, 1.0, 1.5, 2.0]
OUT = ROOT / "results/mic_nhan_dung_con_lai_20270223"


def run_had(lab, X, THUOC):
    o = []
    for ab, (sm, rm) in H.CLSI.items():
        if ab not in THUOC:
            continue
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        if len(g) < 200:
            continue
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1,
                        np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        K = len(lv)
        cx = kind == 0
        sero = g.serovar.values
        y = nhan_khang(t, kind, rm, "kiem_duyet")
        smax = int(np.searchsorted(lv, np.log2(sm)))
        t0 = time.time()
        for a, b in itertools.combinations(sorted(set(sero)), 2):
            te_all = np.isin(sero, [a, b])
            te = te_all & cx
            ite, ite_all = np.flatnonzero(te), np.flatnonzero(te_all)
            if te.sum() < 20 or y[ite_all].sum() < 5:
                continue
            kho = np.flatnonzero((~te_all) & cx)
            rng = np.random.default_rng(13)
            k = max(40, int(0.25 * len(kho)))
            if k >= len(kho) - 80:
                continue
            ihc = rng.choice(kho, size=k, replace=False)
            ipt = np.setdiff1d(np.flatnonzero(~te_all), ihc)
            if len(ipt) < 80 or len(np.unique(j[ipt])) < 2 or len(np.unique(y[ipt])) < 2:
                continue
            for ts in TS:
                if ts == 0:
                    th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0)
                else:
                    wb = TW.trong_so_can_bang(y[ipt]) ** ts
                    wb = wb * len(wb) / wb.sum()
                    th, be = TW.fit_w(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0, w=wb)
                _, _, Phc = TT.predict_grid(th, be, Xg[ihc], lv)
                q2 = O.nguong(1.0 - I.khoi_quan_sat(Phc, j[ihc], kind[ihc]))
                q1 = O.nguong(O.khoi_duoi(Phc, j[ihc]))
                _, _, Pte = TT.predict_grid(th, be, Xg[ite], lv)
                _, _, PteL = TT.predict_grid(th, be, Xg[ite_all], lv)
                tap = Pte >= 1.0 - q2
                cn = O.can_tren(PteL, q1) <= smax
                o.append(dict(
                    thuoc=ab, cham=f"{a}+{b}", ts=ts, n_te=int(te.sum()),
                    n_khang=int(y[ite_all].sum()), so_muc=K,
                    rong=float(tap.sum(axis=1).mean()),
                    phu=float(tap[np.arange(len(ite)), j[ite]].mean()),
                    vd=float((tap.sum(axis=1) >= K).mean()),
                    chac=float(cn.mean()),
                    bo_sot=float((cn & (y[ite_all] == 1)).sum() / y[ite_all].sum())))
        print(f"  [HAD]  {ab[:28]:28s} ({time.time() - t0:.1f}s)", flush=True)
    D = pd.DataFrame(o)
    D.to_csv(OUT / "has_had_theo_o.csv", index=False)
    print(f"da ghi has_had_theo_o.csv ({len(D.groupby(['thuoc', 'cham']))} o, {len(D)} dong)")


def run_quet(lab, X, THUOC):
    o = []
    for ab, (sm, rm) in H.CLSI.items():
        if ab not in THUOC:
            continue
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        if len(g) < 200:
            continue
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1,
                        np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        K = len(lv)
        cx = kind == 0
        sero = g.serovar.values
        y = nhan_khang(t, kind, rm, "kiem_duyet")
        smax = int(np.searchsorted(lv, np.log2(sm)))
        t0 = time.time()
        for cham in sorted(set(sero)):
            te = (sero == cham) & cx
            te_all = sero == cham
            ite, ite_all = np.flatnonzero(te), np.flatnonzero(te_all)
            if te.sum() < 20 or y[ite_all].sum() < 5:
                continue
            kho = np.flatnonzero((sero != cham) & cx)
            rng = np.random.default_rng(11)
            k = max(40, int(0.25 * len(kho)))
            if k >= len(kho) - 80:
                continue
            ihc = rng.choice(kho, size=k, replace=False)
            ipt = np.setdiff1d(np.flatnonzero(sero != cham), ihc)
            if len(ipt) < 80 or len(np.unique(j[ipt])) < 2 or len(np.unique(y[ipt])) < 2:
                continue
            for ts in TS:
                if ts == 0:
                    th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0)
                else:
                    wb = TW.trong_so_can_bang(y[ipt]) ** ts
                    wb = wb * len(wb) / wb.sum()
                    th, be = TW.fit_w(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0, w=wb)
                _, _, Phc = TT.predict_grid(th, be, Xg[ihc], lv)
                q2 = O.nguong(1.0 - I.khoi_quan_sat(Phc, j[ihc], kind[ihc]))
                q1 = O.nguong(O.khoi_duoi(Phc, j[ihc]))
                _, _, Pte = TT.predict_grid(th, be, Xg[ite], lv)
                _, _, PteL = TT.predict_grid(th, be, Xg[ite_all], lv)
                tap = Pte >= 1.0 - q2
                cn = O.can_tren(PteL, q1) <= smax
                o.append(dict(
                    thuoc=ab, cham=cham, ts=ts, n_te=int(te.sum()),
                    n_khang=int(y[ite_all].sum()), so_muc=K,
                    rong=float(tap.sum(axis=1).mean()),
                    phu=float(tap[np.arange(len(ite)), j[ite]].mean()),
                    vd=float((tap.sum(axis=1) >= K).mean()),
                    chac=float(cn.mean()),
                    bo_sot=float((cn & (y[ite_all] == 1)).sum() / y[ite_all].sum())))
        print(f"  [QUET] {ab[:28]:28s} ({time.time() - t0:.1f}s)", flush=True)
    D = pd.DataFrame(o)
    D.to_csv(OUT / "has_quet_theo_o.csv", index=False)
    print(f"da ghi has_quet_theo_o.csv ({len(D.groupby(['thuoc', 'cham']))} o, {len(D)} dong)")


def run_hu(lab, X, THUOC):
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
        y = nhan_khang(t, kind, rmin, "kiem_duyet") if rmin else np.zeros(len(t), int)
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
            ds, idx, nd = [], [], 0
            for tt in T:
                ihc = np.flatnonzero((sero == tt) & cx)
                ipt = np.flatnonzero((sero != cham) & (sero != tt))
                if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                    continue
                th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], len(lv), lam=1.0)
                _, _, P = TT.predict_grid(th, be, Xg[ihc], lv)
                ds.append(O.khoi_duoi(P, j[ihc]))
                idx.append(ihc)
                nd += 1
            if nd < 5 or sum(len(x) for x in ds) < 100:
                continue
            diem = np.concatenate(ds)
            ihc_all = np.concatenate(idx)
            th, be = TT.fit(Xg[itr], j[itr], kind[itr], len(lv), lam=1.0)
            _, _, Pte = TT.predict_grid(th, be, Xg[ite], lv)
            K = len(lv)
            qA = O.nguong(diem)

            qB, nho_B, suy_B = np.full(K, qA), 0, 0
            for L in range(K):
                m = j[ihc_all] == L
                if m.sum() >= HU_MOD.TOI_THIEU_NHOM:
                    qB[L] = O.nguong(diem[m])
                else:
                    nho_B += 1
                if 0 < m.sum() < HU_MOD.SUY_BIEN:
                    suy_B += 1

            qC, suy_C, n_hc_khang, lui_C_khang = np.full(K, qA), 0, 0, 0
            if rmin is not None:
                la_khang_muc = lv >= np.log2(rmin)
                yc = y[ihc_all]
                n_hc_khang = int((yc == 1).sum())
                for lop, chon in [(0, ~la_khang_muc), (1, la_khang_muc)]:
                    m = yc == lop
                    if m.sum() >= HU_MOD.TOI_THIEU_NHOM:
                        qC[chon] = O.nguong(diem[m])
                    elif lop == 1:
                        lui_C_khang = 1
                    if 0 < m.sum() < HU_MOD.SUY_BIEN:
                        suy_C += 1

            r = dict(thuoc=ab, cham=cham, n_te=int(te.sum()), n_khang=int(y[ite].sum()),
                     n_hc=len(diem), n_hc_khang=n_hc_khang, lui_C_khang=lui_C_khang,
                     so_muc=K, nhom_nho_B=nho_B, suy_bien_B=suy_B,
                     suy_bien_C=suy_C, q_bien=qA)
            for nhan, qv in [("A", np.full(K, qA)), ("B", qB), ("C", qC)]:
                U = HU_MOD.can_tren_theo_nhom(Pte, qv)
                phu = np.where(kind[ite] == 2, U > j[ite], U >= j[ite])
                r[f"phu_{nhan}"] = float(phu.mean())
                r[f"vo_dung_{nhan}"] = float((U >= K - 1).mean())
                if smax is not None:
                    cn = lv[U] <= np.log2(smax)
                    r[f"ti_chac_{nhan}"] = float(cn.mean())
                    r[f"bo_sot_{nhan}"] = (float((cn & (y[ite] == 1)).sum() / y[ite].sum())
                                           if y[ite].sum() >= 5 else np.nan)
            o.append(r)
        print(f"  [HU]   {ab[:28]:28s} ({time.time() - t0:.1f}s)", flush=True)
    pd.DataFrame(o).to_csv(OUT / "has_hu_theo_o.csv", index=False)
    print(f"da ghi has_hu_theo_o.csv ({len(o)} o)")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    THUOC = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    t0 = time.time()
    print("=== 1. HAD (bo 2 serovar, nhan dung CLSI) ===", flush=True)
    run_had(lab, X, THUOC)
    print("\n=== 2. QUET LOSO (Hinh 5B, nhan dung CLSI) ===", flush=True)
    run_quet(lab, X, THUOC)
    print("\n=== 3. HU (Mondrian, nhan dung CLSI) ===", flush=True)
    run_hu(lab, X, THUOC)
    print(f"\nXONG TOAN BO HAS trong {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
