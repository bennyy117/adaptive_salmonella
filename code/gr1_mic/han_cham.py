"""Cham dot HAN theo dung chot truoc (PREREGISTRATION_HAN.md). Viet TRUOC khi co ket qua dung nhan.

  /c/Python313/python.exe code/gr1_mic/han_cham.py > results/mic_nhan_dung_mo_hinh_20270222/cham_han.txt
"""
from pathlib import Path
import json
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
OUT = ROOT / "results/mic_nhan_dung_mo_hinh_20270222"
HAB = ROOT / "results/mic_tang_cuong_20270216/hab_theo_o.csv"
HAA = ROOT / "results/mic_bo_ti_le_odds_20270215/haa_theo_o.csv"
HY = ROOT / "results/mic_giai_thua_20270211/hy_theo_o.csv"
HAI = ROOT / "results/mic_gcn_thu_tu_20270221"
NHANH_HY = ["00", "01", "10", "11"]
SO, BANG = {}, []


def ghi(k, v):
    SO[k] = None if (isinstance(v, float) and not np.isfinite(v)) else v
    return v


def so_sanh(dot, nhanh, dai_luong, cu, dung):
    BANG.append(dict(dot=dot, nhanh=nhanh, dai_luong=dai_luong, cu=cu, dung=dung))


def gop(F, c, w):
    g = F[F[c].notna() & F[w].notna()]
    return float((g[c] * g[w]).sum() / g[w].sum()) if len(g) else float("nan")


def gia(dch, dbs, nguong=0.01):
    """Gia moi don vi: so diem dam quyet mat di chia so diem bo sot giam di; chi khi bo sot GIAM it
    nhat `nguong`. Tra kem dang tri tuyet doi cua HAB."""
    ky = float(-dch / -dbs) if dbs <= -nguong else float("nan")
    return ky, (float(abs(dch / dbs)) if abs(dbs) > 1e-12 else float("nan"))


def doc_phan(mau):
    fs = sorted(OUT.glob(mau))
    return pd.concat([pd.read_csv(p) for p in fs], ignore_index=True) if fs else pd.DataFrame()


def bang_hy(F):
    """Gop dot HY dung nhu cham_hy.py va verify.py."""
    bo = (F[[f"vd_{n}" for n in NHANH_HY]] > 0.50).any(axis=1) | \
         (F[[f"chac_{n}" for n in NHANH_HY]] < 0.50).any(axis=1)
    G = F[~bo]

    def g(c, w):
        gg = G[G[c].notna() & G[w].notna()]
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()
    T = pd.DataFrame(index=pd.Index(sorted(G.thuoc.unique()), name="thuoc"))
    for n in NHANH_HY:
        T[f"phu_{n}"] = g(f"phu_{n}", "n_te")
        T[f"rong_{n}"] = g(f"rong_{n}", "n_te")
        T[f"bo_sot_{n}"] = g(f"bo_sot_{n}", "n_khang")
        T[f"chac_{n}"] = g(f"chac_{n}", "n_te_all")
    T["n_khang"] = G.groupby("thuoc").n_khang.sum()
    P = T[T[[f"phu_{n}" for n in NHANH_HY]].notna().all(axis=1)]
    B = T[T[[f"bo_sot_{n}" for n in NHANH_HY]].notna().all(axis=1) & (T.n_khang >= 20)]
    k = dict(so_o_bo=int(bo.sum()), so_thuoc_phu=len(P), so_thuoc_bo_sot=len(B),
             thuoc_bo_sot=list(B.index))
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
    return k, T


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    warnings.filterwarnings("ignore")
    pd.set_option("display.width", 220)
    F = doc_phan("han_theo_o_phan*.csv")
    F.to_csv(OUT / "han_theo_o.csv", index=False)
    A, Aa = pd.read_csv(HAB), pd.read_csv(HAA)
    print(f"=== {len(F)} o co nguong, {F.thuoc.nunique()} thuoc ===")

    # ---------------- G1: chay lai voi nhan cu phai lap lai HAB va HAA tung o ----------------
    def lap(goc, cap):
        M = F.merge(goc, on=["thuoc", "cham"], how="left")
        lech, nan = 0.0, 0
        for moi, cu in cap:
            x, z = M[moi].to_numpy(float), M[cu].to_numpy(float)
            nan += int((np.isnan(x) != np.isnan(z)).sum())
            if np.isfinite(x - z).any():
                lech = max(lech, float(np.nanmax(np.abs(x - z))))
        so_goc = int(goc.chac_A.notna().sum())
        return lech, nan, so_goc
    l1 = lap(A, [("vd1_lin", "vd1_A"), ("chac_lin", "chac_A"), ("bo_sot_lin", "bo_sot_A"),
                 ("vd1_tc", "vd1_B"), ("chac_tc", "chac_B"), ("bo_sot_tc", "bo_sot_B")])
    l2 = lap(Aa, [("vd1_lin", "vd1_A"), ("chac_lin", "chac_A"), ("bo_sot_lin", "bo_sot_A"),
                  ("vd1_npo", "vd1_B"), ("chac_npo", "chac_B"), ("bo_sot_npo", "bo_sot_B")])
    g1_hab = l1[0] < 1e-9 and l1[1] == 0 and l1[2] == len(F)
    g1_haa = l2[0] < 1e-9 and l2[1] == 0 and l2[2] == len(F)
    print(f"G1 HAB: lech lon nhat {l1[0]:.1e}, lech NaN {l1[1]}, o co nguong goc {l1[2]} -> "
          f"{'KHOP' if g1_hab else 'LECH'}")
    print(f"G1 HAA: lech lon nhat {l2[0]:.1e}, lech NaN {l2[1]}, o co nguong goc {l2[2]} -> "
          f"{'KHOP' if g1_haa else 'LECH'}")
    ghi("G1_hab", bool(g1_hab))
    ghi("G1_haa", bool(g1_haa))

    # ---------------- HAB va HAA, hai nhan ----------------
    KQ = {}
    for nh in ["lin", "tc", "npo"]:
        KQ[nh] = dict(bo_sot=gop(F, f"bo_sot_{nh}", "n_khang"),
                      bo_sot_dung=gop(F.assign(w=F.n_khang_dung), f"bo_sot_dung_{nh}", "w"),
                      chac=gop(F, f"chac_{nh}", "n_te_all"),
                      o_bo_sot=int(F[f"bo_sot_{nh}"].notna().sum()),
                      o_bo_sot_dung=int(F[f"bo_sot_dung_{nh}"].notna().sum()))
    # ti so be rong: khong phu thuoc nhan, tinh lai tu tep goc dung cach cua tung dot
    vdA = (A[[c for c in A.columns if c.startswith(("vd1_", "vd2_"))]] > 0.50).any(axis=1)
    GA = A[~vdA]

    def ga(c, w):
        gg = GA[GA[c].notna() & GA[w].notna()]
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()
    tis = {"tc": float(ga("rong_B", "n_te").mean() / ga("rong_A", "n_te").mean()),
           "npo": float(gop(Aa, "rong_B", "n_te") / gop(Aa, "rong_A", "n_te"))}
    print("\n=== HAB va HAA: bo sot, dam quyet, gia moi don vi (ban khong loc, 51 o co nguong) ===")
    for nh, ten in (("tc", "tang cuong (HAB)"), ("npo", "bo ti le odds (HAA)")):
        dch = KQ[nh]["chac"] - KQ["lin"]["chac"]
        for p, b in (("", "bo_sot"), ("_dung", "bo_sot_dung")):
            dbs = KQ[nh][b] - KQ["lin"][b]
            ky, ab_ = gia(dch, dbs)
            KQ[nh][f"d_bo_sot{p}"], KQ[nh][f"gia{p}"], KQ[nh][f"gia_hab{p}"] = dbs, ky, ab_
        KQ[nh]["d_chac"] = dch
        KQ[nh]["ti_so_rong"] = tis[nh]
        print(f"   {ten}: bo sot nen {KQ['lin']['bo_sot']:.4f} -> {KQ[nh]['bo_sot']:.4f} (quy uoc), "
              f"{KQ['lin']['bo_sot_dung']:.4f} -> {KQ[nh]['bo_sot_dung']:.4f} (nhan dung); dam quyet "
              f"{KQ['lin']['chac']:.4f} -> {KQ[nh]['chac']:.4f}; gia {KQ[nh]['gia_hab']:.3f} -> "
              f"{KQ[nh]['gia_hab_dung']:.3f}; ti so be rong {tis[nh]:.3f}")
        so_sanh(ten, nh, "bo sot gop", KQ[nh]["bo_sot"], KQ[nh]["bo_sot_dung"])
        so_sanh(ten, "lin", "bo sot gop", KQ["lin"]["bo_sot"], KQ["lin"]["bo_sot_dung"])
        so_sanh(ten, nh, "dam quyet gop", KQ[nh]["chac"], KQ[nh]["chac"])
        so_sanh(ten, nh, "gia moi don vi (cong thuc HAB)", KQ[nh]["gia_hab"], KQ[nh]["gia_hab_dung"])
        so_sanh(ten, nh, "ti so be rong", tis[nh], tis[nh])
    for nh, k in KQ.items():
        for kk, vv in k.items():
            ghi(f"{nh}.{kk}", vv)
    print(f"   o co ti le bo sot: {KQ['lin']['o_bo_sot']} (quy uoc), {KQ['lin']['o_bo_sot_dung']} (nhan dung)")
    print("\n   theo thuoc, bo sot nhan dung (gop theo so ca khang dung):")
    D = F.assign(w=F.n_khang_dung)
    for ab, d in D.groupby("thuoc"):
        v = {nh: gop(d, f"bo_sot_dung_{nh}", "w") for nh in ["lin", "tc", "npo"]}
        u = {nh: gop(d, f"bo_sot_{nh}", "n_khang") for nh in ["lin", "tc", "npo"]}
        print(f"     {ab:28s} quy uoc " + " ".join(f"{k} {x:.4f}" for k, x in u.items())
              + "   nhan dung " + " ".join(f"{k} {x:.4f}" for k, x in v.items()))
        for nh in ["lin", "tc", "npo"]:
            ghi(f"thuoc.{ab}.{nh}.bo_sot", u[nh])
            ghi(f"thuoc.{ab}.{nh}.bo_sot_dung", v[nh])

    # ---------------- HY, hai nhan ----------------
    Hq, Hd = doc_phan("hy_quy_uoc_phan*.csv"), doc_phan("hy_kiem_duyet_phan*.csv")
    co_hy = len(Hq) > 0 and len(Hd) > 0
    g2 = False
    if co_hy:
        Hq.to_csv(OUT / "hy_quy_uoc.csv", index=False)
        Hd.to_csv(OUT / "hy_kiem_duyet.csv", index=False)
        H0 = pd.read_csv(HY)
        M = Hq.merge(H0, on=["thuoc", "cham"], how="outer", suffixes=("", "_goc"), indicator=True)
        cot = [c for c in H0.columns if c not in ("thuoc", "cham")]
        lech, nan = 0.0, 0
        for c in cot:
            x, z = M[c].to_numpy(float), M[f"{c}_goc"].to_numpy(float)
            nan += int((np.isnan(x) != np.isnan(z)).sum())
            if np.isfinite(x - z).any():
                lech = max(lech, float(np.nanmax(np.abs(x - z))))
        g2 = bool((M._merge == "both").all() and lech < 1e-9 and nan == 0)
        print(f"\nG2 HY chay lai voi nhan cu: {int((M._merge == 'both').sum())} o chung tren "
              f"{len(H0)} o goc, lech lon nhat {lech:.1e}, lech NaN {nan} -> {'KHOP' if g2 else 'LECH'}")
        kq_cu, Tq = bang_hy(Hq)
        kq_du, Td = bang_hy(Hd)
        Td.to_csv(OUT / "hy_kiem_duyet_theo_thuoc.csv")
        print("\n=== HY: hai nhan ===")
        for ten, k in (("quy uoc", kq_cu), ("nhan dung", kq_du)):
            print(f"   {ten}: bo {k['so_o_bo']} o, {k['so_thuoc_phu']} thuoc du do phu, "
                  f"{k['so_thuoc_bo_sot']} thuoc du bo sot {k['thuoc_bo_sot']}")
            for n in NHANH_HY:
                print(f"      {n}: phu {k[f'phu_{n}']:.4f}  bo sot {k[f'bo_sot_{n}']:.4f}  "
                      f"so muc {k[f'rong_{n}']:.4f}  dam quyet {k[f'chac_{n}']:.4f}")
            print(f"      gia: ham muc tieu {k['gia_lop']:.3f} (ti so be rong {k['ti_so_rong_lop']:.3f}), "
                  f"hieu chuan {k['gia_dong']:.3f} (ti so be rong {k['ti_so_rong_dong']:.3f})")
        for ten, k in (("cu", kq_cu), ("dung", kq_du)):
            for kk, vv in k.items():
                if kk != "thuoc_bo_sot":
                    ghi(f"hy_{ten}.{kk}", vv)
        for n, nh in (("lop", "trong so can bang lop"), ("dong", "gop cheo dong cong trong so")):
            so_sanh("HY", nh, "gia moi don vi", kq_cu[f"gia_{n}"], kq_du[f"gia_{n}"])
            so_sanh("HY", nh, "ti so be rong", kq_cu[f"ti_so_rong_{n}"], kq_du[f"ti_so_rong_{n}"])
        for n in NHANH_HY:
            so_sanh("HY", n, "bo sot trung binh theo thuoc", kq_cu[f"bo_sot_{n}"], kq_du[f"bo_sot_{n}"])
            so_sanh("HY", n, "dam quyet trung binh theo thuoc", kq_cu[f"chac_{n}"], kq_du[f"chac_{n}"])
    ghi("G2", bool(g2))

    # ---------------- Hinh 5A ----------------
    ten4 = ["tang cuong", "trong so can bang lop", "gop cheo dong cong trong so", "bo ti le odds"]
    cu_w, cu_c = [1.011, 1.067, 1.247, 1.922], [0.053, 0.027, 0.237, 0.677]
    hinh = None
    if co_hy:
        w4 = [KQ["tc"]["ti_so_rong"], kq_du["ti_so_rong_lop"], kq_du["ti_so_rong_dong"],
              KQ["npo"]["ti_so_rong"]]
        c4 = [KQ["tc"]["gia_hab_dung"] if KQ["tc"]["d_bo_sot_dung"] <= -0.01 else float("nan"),
              kq_du["gia_lop"], kq_du["gia_dong"],
              KQ["npo"]["gia_hab_dung"] if KQ["npo"]["d_bo_sot_dung"] <= -0.01 else float("nan")]
        # diem goc tinh lai tu so cu, de chac thu tu cot dung
        w0 = [KQ["tc"]["ti_so_rong"], kq_cu["ti_so_rong_lop"], kq_cu["ti_so_rong_dong"],
              KQ["npo"]["ti_so_rong"]]
        c0 = [KQ["tc"]["gia_hab"], kq_cu["gia_lop"], kq_cu["gia_dong"], KQ["npo"]["gia_hab"]]
        print("\n=== Hinh 5A: cu (tinh lai) va nhan dung ===")
        for i in range(4):
            print(f"   {ten4[i]:30s} ti so be rong {w0[i]:.3f} -> {w4[i]:.3f}   gia {c0[i]:.3f} -> "
                  f"{c4[i]:.3f}   (ban thao {cu_w[i]}, {cu_c[i]})")
            so_sanh("Hinh 5A", ten4[i], "ti so be rong", w0[i], w4[i])
            so_sanh("Hinh 5A", ten4[i], "gia moi don vi", c0[i], c4[i])
            ghi(f"hinh5.cu.ti_so.{i}", w0[i])
            ghi(f"hinh5.cu.gia.{i}", c0[i])
            ghi(f"hinh5.dung.ti_so.{i}", w4[i])
            ghi(f"hinh5.dung.gia.{i}", c4[i])
        du = all(np.isfinite(c4))
        if du:
            r, rho = pearsonr(w4, c4), spearmanr(w4, c4)
            b, a = np.polyfit(w4, c4, 1)
            hinh = dict(r=float(r.statistic), p=float(r.pvalue), rho=float(rho.statistic),
                        doc=float(b), chan=float(a),
                        thu_tu_rong=[ten4[i] for i in np.argsort(w4, kind="mergesort")],
                        thu_tu_gia=[ten4[i] for i in np.argsort(c4, kind="mergesort")])
            print(f"   Pearson r {hinh['r']:.3f} (p {hinh['p']:.3f}), Spearman rho {hinh['rho']:.3f}, "
                  f"duong gia = {b:.3f} x ti so {a:+.3f}")
            print(f"   thu tu theo be rong: {hinh['thu_tu_rong']}")
            print(f"   thu tu theo gia:     {hinh['thu_tu_gia']}")
            for kk, vv in hinh.items():
                if not isinstance(vv, list):
                    ghi(f"hinh5.{kk}", vv)
            r0, rho0 = pearsonr(w0, c0), spearmanr(w0, c0)
            ghi("hinh5.r_cu", float(r0.statistic))
            ghi("hinh5.rho_cu", float(rho0.statistic))
            ghi("hinh5.du_bao_ti_so_1", float(b + a))
            ghi("hinh5.ti_le_gia_tc_cb_dung", float(c4[0] / c4[1]))
            ghi("hinh5.ti_le_gia_tc_cb_cu", float(c0[0] / c0[1]))

    # ---------------- HAI: bon nhanh, hai nhan (mo ta, khong cham) ----------------
    Fi = pd.read_csv(HAI / "hai_theo_o.csv")
    Nd = pd.read_csv(HAI / "hai_nhan_dung_theo_o.csv")
    M = Fi.merge(Nd, on=["thuoc", "cham"])
    print("\n=== HAI theo nhan dung (mo ta, da biet tu dot HAI): bo sot, dam quyet, gia so voi lin ===")
    HAI_T = {}
    for nh in ["lin", "mlp", "gcn", "xao", "don"]:
        k = {}
        for p in ("", "w"):
            k[f"bo_sot{p}"] = gop(Fi, f"bo_sot{p}_{nh}", "n_khang")
            k[f"bo_sot{p}_dung"] = gop(M.assign(w=M.n_khang_dung), f"bo_sot{p}_dung_{nh}", "w")
            k[f"chac{p}"] = gop(Fi, f"chac{p}_{nh}", "n_te_all")
        HAI_T[nh] = k
    for nh in ["mlp", "gcn", "xao", "don"]:
        for p in ("", "w"):
            for nn in ("", "_dung"):
                dbs = HAI_T[nh][f"bo_sot{p}{nn}"] - HAI_T["lin"][f"bo_sot{p}{nn}"]
                dch = HAI_T[nh][f"chac{p}"] - HAI_T["lin"][f"chac{p}"]
                HAI_T[nh][f"gia{p}{nn}"] = gia(dch, dbs)[0]
    T = pd.DataFrame(HAI_T).T
    print(T.round(4).to_string())
    for nh, k in HAI_T.items():
        for kk, vv in k.items():
            ghi(f"hai.{nh}.{kk}", vv)
            if kk.startswith(("bo_sot", "gia")) and not kk.endswith("_dung"):
                so_sanh("HAI", nh, kk, vv, k.get(f"{kk}_dung"))
    giu = bool(HAI_T["mlp"]["bo_sot_dung"] < HAI_T["lin"]["bo_sot_dung"]
               and HAI_T["mlp"]["bo_sotw_dung"] < HAI_T["lin"]["bo_sotw_dung"])
    ghi("hai.mlp_giu_loi", giu)
    print(f"   loi bo sot cua mlp {'GIU' if giu else 'KHONG giu'} duoi ca P1 lan P2 khi sua nhan")

    # ---------------- CHAM DU DOAN ----------------
    print("\n=== CHAM DU DOAN ===")
    kq = {}

    def cham(ma, co, dat, mo_ta):
        kq[ma] = "khong_phai_phep_thu" if not co else ("dat" if dat else "truot")
        print(f"{ma} {mo_ta} -> {kq[ma].upper()}")
    L0 = KQ["lin"]["bo_sot_dung"]
    tc, npo = KQ["tc"], KQ["npo"]
    cham("HAN1", g1_hab, tc["bo_sot_dung"] < L0,
         f"tang cuong giam bo sot theo nhan dung: {tc['bo_sot_dung']:.4f} so voi nen {L0:.4f}")
    cham("HAN2", g1_hab and tc["d_bo_sot_dung"] <= -0.01, tc["gia_hab_dung"] > 0.053,
         f"gia tang cuong tang len tren 0,053: {tc['gia_hab_dung']:.3f}")
    cham("HAN3", g1_haa, npo["bo_sot_dung"] < L0,
         f"bo ti le odds giam bo sot theo nhan dung: {npo['bo_sot_dung']:.4f} so voi nen {L0:.4f}")
    cham("HAN4", g1_haa and npo["d_bo_sot_dung"] <= -0.01, npo["gia_hab_dung"] > 0.677,
         f"gia bo ti le odds tang len tren 0,677: {npo['gia_hab_dung']:.3f}")
    du4 = bool(co_hy and g2 and g1_hab and g1_haa and hinh is not None)
    if co_hy and g2:
        w_ok = [KQ["tc"]["ti_so_rong"], kq_du["ti_so_rong_lop"], kq_du["ti_so_rong_dong"],
                KQ["npo"]["ti_so_rong"]]
        cham("HAN5", g1_hab and g1_haa, list(np.argsort(w_ok, kind="mergesort")) == [0, 1, 2, 3],
             f"thu tu be rong giu nguyen: {[round(x, 3) for x in w_ok]}")
    else:
        cham("HAN5", False, False, "HY khong chay lai duoc hoac G2 truot")
    cham("HAN6", du4, du4 and hinh["thu_tu_gia"] == [ten4[1], ten4[0], ten4[2], ten4[3]],
         f"thu tu gia giu nguyen: {hinh['thu_tu_gia'] if hinh else 'khong tinh duoc'}")
    cham("HAN7", du4, du4 and hinh["r"] >= 0.90,
         f"Pearson tu 0,90: {hinh['r'] if hinh else float('nan'):.3f}")
    cham("HAN8", du4, du4 and hinh["thu_tu_gia"][0] == ten4[1],
         f"trong so can bang van re nhat: {hinh['thu_tu_gia'][0] if hinh else 'khong tinh duoc'}")
    co9 = bool(co_hy and g2 and np.isfinite(kq_du["gia_lop"]))
    # Quy tac dung san cua du an (dem 32, ghi trong bo nho phuong phap): khi du doan "tang len tren" lay
    # nguong la so cu DA LAM TRON, thi cham TRUOT neu so moi bang so cu o cung do chinh xac. Nguong 0,027
    # o day la so cu lam tron; so cu that la 0,02738, tuc da TREN nguong ngay ca khi khong doi gi. Nen
    # yeu cau that la tang o chu so thu ba. In ca hai cach doc.
    theo_chu = bool(co9 and kq_du["gia_lop"] > 0.027)
    tang9 = bool(co9 and round(kq_du["gia_lop"], 3) > round(kq_cu["gia_lop"], 3))
    ghi("HAN9_theo_chu", theo_chu)
    ghi("HAN9_theo_quy_tac_lam_tron", tang9)
    cham("HAN9", co9, tang9,
         f"gia trong so can bang tang: {kq_cu['gia_lop'] if co_hy else float('nan'):.5f} -> "
         f"{kq_du['gia_lop'] if co_hy else float('nan'):.5f} (theo chu nguong 0,027: "
         f"{'DAT' if theo_chu else 'TRUOT'}; theo quy tac so lam tron: {'DAT' if tang9 else 'TRUOT'})")
    co10 = bool(co_hy and g2 and np.isfinite(kq_du["gia_dong"]))
    cham("HAN10", co10, co10 and abs(kq_du["gia_dong"] - 0.237) <= 0.10,
         f"gia gop cheo dong trong 0,10 quanh 0,237: {kq_du['gia_dong'] if co_hy else float('nan'):.3f}")
    ghi("ket_qua", kq)
    pd.DataFrame(BANG).to_csv(OUT / "han_cu_va_dung.csv", index=False)
    (OUT / "han_so_bao_cao.json").write_text(json.dumps(SO, ensure_ascii=False, indent=1),
                                             encoding="utf-8")


if __name__ == "__main__":
    main()
