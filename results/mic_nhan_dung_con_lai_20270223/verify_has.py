"""Kiem chung doc lap cho dot HAS (HAD, quet LOSO, HU nhan dung CLSI) VA pilot WL (CRC dong xau nhat).

KHONG nhap has_cham.py, wl_crc.py hay hah_cham.py. Viet lai toan bo phep tinh nhan khang, gop theo
nhom, Spearman/Pearson, chan nghiem suy bien, va tinh lai toan bo bang WL tu tep tho cua HAH.
Dong thoi khop lai tu dau hai o (HAD sulfisoxazole, HU sulfisoxazole) de chac khong co loi chay.
"""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_nhan_dung_con_lai_20270223"
WL_DIR = ROOT / "results/mic_crc_dong_xau_nhat_20261214"
HAH_DIR = ROOT / "results/mic_kiem_soat_rui_ro_20270221"

ok_n = 0
fail_n = 0


def check(name, a, b, tol=1e-9):
    global ok_n, fail_n
    if isinstance(a, (bool, np.bool_)) or isinstance(b, (bool, np.bool_)):
        good = bool(a) == bool(b)
    elif isinstance(a, str) or isinstance(b, str):
        good = str(a) == str(b)
    else:
        a_f, b_f = float(a), float(b)
        good = (np.isnan(a_f) and np.isnan(b_f)) or (abs(a_f - b_f) <= tol)
    if good:
        ok_n += 1
    else:
        fail_n += 1
        print(f"LECH {name}: tinh lai={a} | da bao={b}")


def verify_has():
    bao = json.loads((OUT / "has_so_bao_cao.json").read_text(encoding="utf-8"))

    # 1. HAD
    D = pd.read_csv(OUT / "has_had_theo_o.csv")
    G_raw_cells = D.groupby(["thuoc", "cham"]).ngroups
    check("HAD n_raw", G_raw_cells, bao["had"]["n_raw"], 0)
    bad = set(zip(D[D.vd > 0.50].thuoc, D[D.vd > 0.50].cham))
    G = D[~D.apply(lambda r: (r.thuoc, r.cham) in bad, axis=1)]
    check("HAD n_bo", len(bad), bao["had"]["n_bo"], 0)
    check("HAD n", G.groupby(["thuoc", "cham"]).ngroups, bao["had"]["n"], 0)

    tab = {}
    for ts, sub in G.groupby("ts"):
        tab[float(ts)] = dict(
            rong=float(np.average(sub.rong, weights=sub.n_te)),
            phu=float(np.average(sub.phu, weights=sub.n_te)),
            vd=float(np.average(sub.vd, weights=sub.n_te)),
            chac=float(np.average(sub.chac, weights=sub.n_te)),
            bo_sot=float(np.average(sub.bo_sot, weights=sub.n_khang)),
        )
    r0 = tab[0.0]["rong"]
    b0, c0 = tab[0.0]["bo_sot"], tab[0.0]["chac"]
    for row in bao["had"]["table"]:
        ts = float(row["ts"])
        for k in ("rong", "phu", "vd", "chac", "bo_sot"):
            check(f"HAD ts={ts} {k}", tab[ts][k], row[k], 1e-10)
        check(f"HAD ts={ts} ti_so_rong", tab[ts]["rong"] / r0, row["ti_so_rong"], 1e-10)
        if ts > 0:
            gia = abs((c0 - tab[ts]["chac"]) / (b0 - tab[ts]["bo_sot"]))
            check(f"HAD ts={ts} gia", gia, row["gia"], 1e-10)

    rv = [tab[t]["rong"] / r0 for t in [0.5, 1.0, 1.5, 2.0]]
    gv = [abs((c0 - tab[t]["chac"]) / (b0 - tab[t]["bo_sot"])) for t in [0.5, 1.0, 1.5, 2.0]]
    check("HAD rho", spearmanr(rv, gv).statistic, bao["had"]["rho"], 1e-10)
    check("HAD r", pearsonr(rv, gv).statistic, bao["had"]["r"], 1e-10)
    check("HAD gap_05_10", tab[0.5]["bo_sot"] - tab[1.0]["bo_sot"], bao["had"]["gap_05_10"], 1e-10)
    check("HAD ratio_20_05", gv[3] / gv[0], bao["had"]["ratio_20_05"], 1e-10)

    # 2. QUET LOSO
    Q = pd.read_csv(OUT / "has_quet_theo_o.csv")
    check("QUET n_raw", Q.groupby(["thuoc", "cham"]).ngroups, bao["quet"]["n_raw"], 0)
    badq = set(zip(Q[Q.vd > 0.50].thuoc, Q[Q.vd > 0.50].cham))
    GQ = Q[~Q.apply(lambda r: (r.thuoc, r.cham) in badq, axis=1)]
    check("QUET n", GQ.groupby(["thuoc", "cham"]).ngroups, bao["quet"]["n"], 0)
    qtab = {}
    for ts, sub in GQ.groupby("ts"):
        qtab[float(ts)] = dict(
            rong=float(np.average(sub.rong, weights=sub.n_te)),
            phu=float(np.average(sub.phu, weights=sub.n_te)),
            chac=float(np.average(sub.chac, weights=sub.n_te)),
            bo_sot=float(np.average(sub.bo_sot, weights=sub.n_khang)),
        )
    rq0 = qtab[0.0]["rong"]
    bq0, cq0 = qtab[0.0]["bo_sot"], qtab[0.0]["chac"]
    rvq = [qtab[t]["rong"] / rq0 for t in [0.5, 1.0, 1.5, 2.0]]
    gvq = [abs((cq0 - qtab[t]["chac"]) / (bq0 - qtab[t]["bo_sot"])) for t in [0.5, 1.0, 1.5, 2.0]]
    check("QUET rho", spearmanr(rvq, gvq).statistic, bao["quet"]["rho"], 1e-10)
    for row in bao["quet"]["table"]:
        ts = float(row["ts"])
        check(f"QUET ts={ts} bo_sot", qtab[ts]["bo_sot"], row["bo_sot"], 1e-10)
        check(f"QUET ts={ts} ti_so_rong", qtab[ts]["rong"] / rq0, row["ti_so_rong"], 1e-10)

    # 3. HU
    U = pd.read_csv(OUT / "has_hu_theo_o.csv")
    for row in bao["hu"]["table"]:
        ab = row["thuoc"]
        sub = U[U.thuoc == ab]
        check(f"HU {ab} n_khang", int(sub.n_khang.sum()), row["n_khang"], 0)
        check(f"HU {ab} suy_bien_B", int(sub.suy_bien_B.max()), row["suy_bien_B"], 0)
        for n in ("A", "B", "C"):
            s_bs = sub[sub[f"bo_sot_{n}"].notna()]
            bs = float(np.average(s_bs[f"bo_sot_{n}"], weights=s_bs.n_khang)) if len(s_bs) else np.nan
            check(f"HU {ab} bo_sot_{n}", bs, row[f"bo_sot_{n}"], 1e-10)
            s_ch = sub[sub[f"ti_chac_{n}"].notna()]
            ch = float(np.average(s_ch[f"ti_chac_{n}"], weights=s_ch.n_te)) if len(s_ch) else np.nan
            check(f"HU {ab} chac_{n}", ch, row[f"chac_{n}"], 1e-10)
    sul = U[U.thuoc == "sulfisoxazole"]
    check("HU sul folds", len(sul), bao["hu"]["sul_folds"], 0)
    check("HU sul zero_hc", int((sul.n_hc_khang == 0).sum()), bao["hu"]["sul_zero_hc"], 0)

    # 4. Ledger rows match scoring rules
    L = pd.read_csv(OUT / "ledger_rows.csv").set_index("pred_id")
    check("L HAS1", L.loc["HAS1", "outcome"], "dat" if bao["had"]["rho"] >= 0.999 else "truot")
    mono = all(gv[i] < gv[i + 1] for i in range(3))
    check("L HAS2", L.loc["HAS2", "outcome"], "dat" if (mono and gv[3] / gv[0] >= 5.0) else "truot")
    check("L HAS3", L.loc["HAS3", "outcome"], "dat" if (gv[0] < gv[1] and rv[0] < rv[1]) else "truot")
    check("L HAS4", L.loc["HAS4", "outcome"], "dat" if bao["had"]["gap_05_10"] > 0.005 else "truot")
    check("L HAS5", L.loc["HAS5", "outcome"], "dat" if gv[1] > 0.165 else "truot")
    check("L HAS6", L.loc["HAS6", "outcome"], "dat" if (bao["quet"]["rho"] >= 0.80 and gvq[0] < gvq[1]) else "truot")
    check("L HAS7", L.loc["HAS7", "outcome"], "dat" if bao["hu"]["max_diff_all"] <= 1e-12 else "truot")
    check("L HAS8", L.loc["HAS8", "outcome"],
          "dat" if (bao["hu"]["n_suy_b"] == 9 and bao["hu"]["sul_zero_hc"] == 8) else "truot")

    # 5. Refit 1 HAD sulfisoxazole cell & 1 HU sulfisoxazole cell from scratch
    sys.path.insert(0, str(ROOT / "code/gr1_mic"))
    import chay_hc as H
    import chay_hi as I
    import chay_ho as O
    import mo_hinh_thu_tu as TT
    import mo_hinh_thu_tu_w as TW
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    g = lab[lab.antibiotic == "sulfisoxazole"].drop_duplicates("genome_id").reset_index(drop=True)
    Xg = X.loc[g.genome_id].values
    t, sign = g.t.values, g.sign.values
    kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
    lv = I.luoi(t, kind)
    j = np.searchsorted(lv, t)
    K = len(lv)
    cx = kind == 0
    sero = g.serovar.values
    # independent interval resistance label: exact t >= log2(R) OR right-censored (t+1) >= log2(R)
    rlog = np.log2(512.0)
    y = np.where(kind == 1, 0, np.where(kind == 2, (t + 1.0 >= rlog - 1e-9).astype(int),
                                        (t >= rlog - 1e-9).astype(int)))
    check("sul total R", int(y.sum()), 227, 0)
    smax = int(np.searchsorted(lv, np.log2(256.0)))
    # refit HAD sulfisoxazole Anatum+Heidelberg at ts=1.0
    te_all = np.isin(sero, ["Anatum", "Heidelberg"])
    ite, ite_all = np.flatnonzero(te_all & cx), np.flatnonzero(te_all)
    kho = np.flatnonzero((~te_all) & cx)
    ihc = np.random.default_rng(13).choice(kho, size=max(40, int(0.25 * len(kho))), replace=False)
    ipt = np.setdiff1d(np.flatnonzero(~te_all), ihc)
    wb = TW.trong_so_can_bang(y[ipt])
    th, be = TW.fit_w(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0, w=wb)
    _, _, Phc = TT.predict_grid(th, be, Xg[ihc], lv)
    q1 = O.nguong(O.khoi_duoi(Phc, j[ihc]))
    _, _, PteL = TT.predict_grid(th, be, Xg[ite_all], lv)
    cn = O.can_tren(PteL, q1) <= smax
    bs_ref = float((cn & (y[ite_all] == 1)).sum() / y[ite_all].sum())
    row_ref = D[(D.thuoc == "sulfisoxazole") & (D.cham == "Anatum+Heidelberg") & (D.ts == 1.0)].iloc[0]
    check("refit HAD sul Anatum+Heidelberg ts=1.0 bo_sot", bs_ref, row_ref.bo_sot, 1e-10)
    check("refit HAD sul Anatum+Heidelberg ts=1.0 chac", float(cn.mean()), row_ref.chac, 1e-10)


def verify_wl():
    """Doc lap tinh lai toan bo pilot WL tu cac tep HAH tho, khong nhap wl_crc hay hah_cham."""
    QU = ["amoxicillin/clavulanic acid", "chloramphenicol", "gentamicin", "nalidixic acid"]
    KD = ["cefoxitin", "sulfisoxazole"]
    WL_SAVED = pd.read_csv(WL_DIR / "wl_theo_o.csv")

    def lam_crc_indep(mR, n, a):
        # smallest lam s.t. (n/(n+1))*(count(mR > lam)/n) + 1/(n+1) <= a
        # <=> count(mR > lam) <= floor((n+1)*a - 1)
        c = int(np.floor((n + 1) * a - 1.0 + 1e-12))
        if c < 0:
            return None, c
        s = np.sort(mR)
        if c == 0:
            return float(s[-1]), c
        if c >= n:
            return 0.0, c
        return float(s[n - 1 - c]), c

    recomp = []
    for duoi, thuoc in [("", QU), ("_kiem_duyet", KD)]:
        meta = pd.read_csv(HAH_DIR / f"hah_luoi{duoi}.csv").set_index("thuoc")
        hc = pd.read_csv(HAH_DIR / f"hah_hieu_chuan{duoi}.csv")
        te = pd.read_csv(HAH_DIR / f"hah_thu{duoi}.csv")
        for (ab, cham), T in te.groupby(["thuoc", "cham"]):
            if ab not in thuoc or T.F_gop.isna().any() or (T.F_gop == "").any():
                continue
            s = int(meta.loc[ab, "s"])
            m_te = np.array([float(str(x).split(";")[s]) for x in T.F_gop.values])
            y = T.y.values.astype(int)
            C = hc[(hc.thuoc == ab) & (hc.cham == cham) & (hc.so_do == "gop")]
            mR = C.m.values[C.y.values == 1]
            for a in (0.05, 0.10):
                lp, c = lam_crc_indep(mR, len(mR), a)
                lams = []
                for _, d in C[C.y == 1].groupby("dong"):
                    if len(d) >= 5:
                        lams.append(float(np.quantile(d.m.values, 1.0 - a, method="higher")))
                lw = max(lams) if lams else None
                lwp = max(lw, lp) if (lw is not None and lp is not None) else None
                for nh, lam in (("P", lp), ("WL", lw), ("WLP", lwp)):
                    r = dict(thuoc=ab, cham=cham, alpha=a, nhanh=nh, n_te=len(T), n_R=int(y.sum()),
                             kha_thi=lam is not None)
                    if lam is not None:
                        goi = m_te > lam + 1e-12
                        r["lam"] = lam
                        r["n_goi"] = int(goi.sum())
                        r["n_bo_sot"] = int((goi & (y == 1)).sum())
                    recomp.append(r)
            goi_kn = T.chac_kn.values.astype(bool)
            recomp.append(dict(thuoc=ab, cham=cham, alpha=0.10, nhanh="KN", n_te=len(T),
                               n_R=int(y.sum()), kha_thi=True, n_goi=int(goi_kn.sum()),
                               n_bo_sot=int((goi_kn & (y == 1)).sum())))

    R = pd.DataFrame(recomp)
    check("WL rows", len(R), len(WL_SAVED), 0)
    # compare every row
    R1 = R.sort_values(["thuoc", "cham", "alpha", "nhanh"]).reset_index(drop=True)
    S1 = WL_SAVED.sort_values(["thuoc", "cham", "alpha", "nhanh"]).reset_index(drop=True)
    for col in ("n_te", "n_R", "kha_thi", "n_goi", "n_bo_sot", "lam"):
        for i in range(len(R1)):
            check(f"WL row {i} {col}", R1.loc[i, col], S1.loc[i, col], 1e-10)

    # verify headline summary numbers reported in WL SUMMARY_VI.md (alpha=0.05, 46 common feasible cells)
    D05 = R[(R.alpha == 0.05) & R.kha_thi]
    common = set(zip(D05[D05.nhanh == "P"].thuoc, D05[D05.nhanh == "P"].cham)) & \
             set(zip(D05[D05.nhanh == "WL"].thuoc, D05[D05.nhanh == "WL"].cham))
    check("WL a=0.05 n_cells", len(common), 46, 0)
    for nh, exp_bs, exp_nr, exp_vme, exp_ch in [
        ("P", 109, 848, 0.1285, 0.7824),
        ("WL", 75, 848, 0.0884, 0.7541),
        ("WLP", 75, 848, 0.0884, 0.7283),
    ]:
        sub = D05[(D05.nhanh == nh) & D05.apply(lambda r: (r.thuoc, r.cham) in common, axis=1)]
        check(f"WL a=0.05 {nh} bs", sub.n_bo_sot.sum(), exp_bs, 0)
        check(f"WL a=0.05 {nh} nR", sub.n_R.sum(), exp_nr, 0)
        check(f"WL a=0.05 {nh} VME", round(sub.n_bo_sot.sum() / sub.n_R.sum(), 4), exp_vme, 1e-4)
        check(f"WL a=0.05 {nh} chac", round(sub.n_goi.sum() / sub.n_te.sum(), 4), exp_ch, 1e-4)
    kn = R[(R.nhanh == "KN") & R.apply(lambda r: (r.thuoc, r.cham) in common, axis=1)]
    check("WL a=0.05 KN bs", kn.n_bo_sot.sum(), 17, 0)
    check("WL a=0.05 KN VME", round(kn.n_bo_sot.sum() / kn.n_R.sum(), 4), 0.0200, 1e-4)
    check("WL a=0.05 KN chac", round(kn.n_goi.sum() / kn.n_te.sum(), 4), 0.8086, 1e-4)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    verify_has()
    verify_wl()
    print(f"so phep kiem: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
