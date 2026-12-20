"""Cham dot HAI theo dung tien dang ky (PREREGISTRATION_HAI.md). Viet TRUOC khi co ket qua chinh.

  /c/Python313/python.exe code/gr1_mic/cham_hai.py > results/mic_gcn_thu_tu_20270221/cham_hai.txt
"""
from pathlib import Path
import json
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_gcn_thu_tu_20270221"
HAB = ROOT / "results/mic_tang_cuong_20270216/hab_theo_o.csv"
HOC = ["mlp", "gcn", "xao", "don"]
VO_DUNG = 0.50
# bon diem cua Hinh 5A trong ban thao, chep tu code/gr1_mic/hinh5_bai2.py
TIS5 = np.array([1.011, 1.067, 1.247, 1.922])
GIA5 = np.array([0.053, 0.027, 0.237, 0.677])
SO = {}                                                   # moi con so bao cao, de verify_hai.py so lai


def ghi(k, v):
    SO[k] = None if (isinstance(v, float) and not np.isfinite(v)) else v
    return v


def doc():
    THUOC = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    F = pd.concat([pd.read_csv(p) for p in sorted(OUT.glob("hai_theo_o_phan*.csv"))],
                  ignore_index=True)
    F["_t"] = F.thuoc.map({a: i for i, a in enumerate(THUOC)})
    F = F.sort_values(["_t", "cham"]).drop(columns="_t").reset_index(drop=True)
    F.to_csv(OUT / "hai_theo_o.csv", index=False)
    return F, THUOC


def loc(F, a, b, p2=False):
    """Bo o suy bien theo kieu HAB: bo neu bat ky cot vo dung nao cua hai nhanh vuot 0,50."""
    c = ["vd1w_", "vd2w_"] if p2 else ["vd1_", "vd2_"]
    cot = [f"{x}{n}" for x in c for n in (a, b)]
    return ~(F[cot] > VO_DUNG).any(axis=1)


def theo_thuoc(F, c, w, m=None):
    g = F if m is None else F[m]
    g = g[g[c].notna() & g[w].notna()]
    return (g[c] * g[w]).groupby(g.thuoc).sum() / g.groupby("thuoc")[w].sum()


def gop(F, c, w):
    g = F[F[c].notna() & F[w].notna()]
    return float((g[c] * g[w]).sum() / g[w].sum()) if len(g) else float("nan")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    warnings.filterwarnings("ignore", category=pd.errors.PerformanceWarning)
    pd.set_option("display.width", 250)
    F, THUOC = doc()
    F = F.copy()
    print(f"=== {len(F)} o, {F.thuoc.nunique()} thuoc, {F.cham.nunique()} serovar ===")
    ghi("so_o", len(F))

    # ------------------------------------------------ G0: nhanh lin lap lai nhanh A cua HAB
    A = pd.read_csv(HAB)
    M = F.merge(A, on=["thuoc", "cham"], how="outer", indicator=True)
    khop_o = int((M._merge == "both").sum())
    M = M[M._merge == "both"]
    lech = {}
    for c in ["ll", "ll_tr", "EA", "dung", "vd1", "chac", "bo_sot", "phu", "rong", "vd2"]:
        x, y = M[f"{c}_lin"].to_numpy(float), M[f"{c}_A"].to_numpy(float)
        nan_lech = int((np.isnan(x) != np.isnan(y)).sum())
        d = np.nanmax(np.abs(x - y)) if np.isfinite(x - y).any() else 0.0
        lech[c] = (float(d), nan_lech)
    g0 = khop_o == len(A) == len(F) and all(v[0] < 1e-6 and v[1] == 0 for v in lech.values())
    print(f"\nG0 nhanh lin so voi nhanh A cua HAB: {khop_o} o chung (HAB {len(A)}, HAI {len(F)})")
    for c, (d, nl) in lech.items():
        print(f"   {c:7s} lech lon nhat {d:.2e}, lech NaN {nl}")
    print(f"   -> {'KHOP, cai dat dung' if g0 else 'LECH, DUNG LAI TIM LOI'}")
    ghi("G0", bool(g0))
    ghi("G0_lech_ll", lech["ll"][0])

    # ------------------------------------------------ so tham chieu cua HAB, tinh lai tu tep o cua no
    def u(c, w):
        gg = A[A[c].notna()]
        return float((gg[c] * gg[w]).sum() / gg[w].sum())
    GA = A[~(A[[c for c in A.columns if c.startswith(("vd1_", "vd2_"))]] > VO_DUNG).any(axis=1)]

    def ga(c, w):
        gg = GA[GA[c].notna() & GA[w].notna()]
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()
    hab = dict(bo_sot_A=u("bo_sot_A", "n_khang"), bo_sot_B=u("bo_sot_B", "n_khang"),
               chac_A=u("chac_A", "n_te_all"), chac_B=u("chac_B", "n_te_all"),
               ti_so_rong=float(ga("rong_B", "n_te").mean() / ga("rong_A", "n_te").mean()),
               dem_ll=int((ga("ll_B", "n_te_all") > ga("ll_A", "n_te_all")).sum()),
               ll_tb_A=float(ga("ll_A", "n_te_all").mean()), ll_tb_B=float(ga("ll_B", "n_te_all").mean()))
    hab["gia"] = abs((hab["chac_B"] - hab["chac_A"]) / (hab["bo_sot_B"] - hab["bo_sot_A"]))
    for kk, vv in hab.items():
        ghi(f"hab.{kk}", vv)
    print(f"\nTHAM CHIEU HAB tinh lai: bo sot {hab['bo_sot_A']:.4f} -> {hab['bo_sot_B']:.4f}, dam quyet "
          f"{hab['chac_A']:.4f} -> {hab['chac_B']:.4f}, gia {hab['gia']:.3f}, ti so be rong "
          f"{hab['ti_so_rong']:.3f}, log hop ly tot len {hab['dem_ll']} / 10 thuoc")

    # ------------------------------------------------ bang theo thuoc, moi nhanh
    T = pd.DataFrame(index=pd.Index([a for a in THUOC if a in set(F.thuoc)], name="thuoc"))
    for n in ["lin"] + HOC:
        for c, w in [("ll", "n_te_all"), ("ll_tr", "n_te_all"), ("EA", "n_te"), ("phu", "n_te"),
                     ("rong", "n_te"), ("phuw", "n_te"), ("rongw", "n_te"), ("chac", "n_te_all"),
                     ("bo_sot", "n_khang"), ("chacw", "n_te_all"), ("bo_sotw", "n_khang")]:
            if f"{c}_{n}" in F.columns:
                T[f"{c}_{n}"] = theo_thuoc(F, f"{c}_{n}", w)
    T.to_csv(OUT / "hai_theo_thuoc.csv")
    print("\n=== log hop ly giu lai theo thuoc, KHONG loc ===")
    print(T[[f"ll_{n}" for n in ["lin"] + HOC]].round(4).to_string())
    print("\n=== do dong thuan thiet yeu theo thuoc, KHONG loc ===")
    print(T[[f"EA_{n}" for n in ["lin"] + HOC]].round(4).to_string())
    print("\n=== P2 (cheo dong cong trong so): do phu va so muc theo thuoc, KHONG loc ===")
    print(T[[f"phuw_{n}" for n in ["lin"] + HOC] + [f"rongw_{n}" for n in ["lin"] + HOC]]
          .round(3).to_string())

    # ------------------------------------------------ so voi tuyen tinh, tung nhanh hoc
    KQ = {}
    for n in HOC:
        m1, m2 = loc(F, "lin", n), loc(F, "lin", n, p2=True)
        llL, llM = theo_thuoc(F, "ll_lin", "n_te_all", m1), theo_thuoc(F, f"ll_{n}", "n_te_all", m1)
        i = llL.index.intersection(llM.index)
        dem = int((llM[i] > llL[i]).sum())
        rL, rM = theo_thuoc(F, "rong_lin", "n_te", m1), theo_thuoc(F, f"rong_{n}", "n_te", m1)
        rwL, rwM = theo_thuoc(F, "rongw_lin", "n_te", m2), theo_thuoc(F, f"rongw_{n}", "n_te", m2)
        k = dict(
            so_o_loc=int(m1.sum()), so_thuoc=len(i), dem_ll=dem,
            ll_tb_lin=float(llL[i].mean()), ll_tb=float(llM[i].mean()),
            dem_ll_khong_loc=int((T[f"ll_{n}"] > T["ll_lin"]).sum()),
            ll_gop_lin=gop(F, "ll_lin", "n_te_all"), ll_gop=gop(F, f"ll_{n}", "n_te_all"),
            ea_gop_lin=gop(F, "EA_lin", "n_te"), ea_gop=gop(F, f"EA_{n}", "n_te"),
            dem_ea=int((T[f"EA_{n}"] > T["EA_lin"]).sum()),
            ti_so_rong=float(rM.mean() / rL.mean()),
            ti_so_rongw=float(rwM.mean() / rwL.mean()),
            bo_sot_lin=gop(F, "bo_sot_lin", "n_khang"), bo_sot=gop(F, f"bo_sot_{n}", "n_khang"),
            chac_lin=gop(F, "chac_lin", "n_te_all"), chac=gop(F, f"chac_{n}", "n_te_all"),
            bo_sotw_lin=gop(F, "bo_sotw_lin", "n_khang"), bo_sotw=gop(F, f"bo_sotw_{n}", "n_khang"),
            chacw_lin=gop(F, "chacw_lin", "n_te_all"), chacw=gop(F, f"chacw_{n}", "n_te_all"),
            phu_gop_lin=gop(F, "phu_lin", "n_te"), phu_gop=gop(F, f"phu_{n}", "n_te"),
            phuw_gop_lin=gop(F, "phuw_lin", "n_te"), phuw_gop=gop(F, f"phuw_{n}", "n_te"),
            khoang_khop=float((F[f"ll_tr_{n}"] - F[f"ll_{n}"]).mean()),
            khoang_khop_lin=float((F["ll_tr_lin"] - F["ll_lin"]).mean()),
            o_loi=int((F[f"ll_{n}"] > F["ll_lin"]).sum()),
            loi_tb_o=float((F[f"ll_{n}"] - F["ll_lin"]).mean()))
        for p in ("", "w"):
            dbs = k[f"bo_sot{p}"] - k[f"bo_sot{p}_lin"]
            dch = k[f"chac{p}"] - k[f"chac{p}_lin"]
            k[f"d_bo_sot{p}"], k[f"d_chac{p}"] = dbs, dch
            # gia moi don vi bo sot tranh duoc: so loi goi chac mat di chia so bo sot giam di.
            # Chi xac dinh khi bo sot GIAM it nhat 0,01; dang tri tuyet doi nhu HAB in kem.
            k[f"gia{p}"] = float(-dch / -dbs) if dbs <= -0.01 else float("nan")
            k[f"gia{p}_hab"] = float(abs(dch / dbs)) if abs(dbs) > 1e-12 else float("nan")
        KQ[n] = k
        for kk, vv in k.items():
            ghi(f"{n}.{kk}", vv)
    print("\n=== so voi tuyen tinh (P1 giong HAB cho be rong va bo sot; P2 la cach khuyen nghi) ===")
    print(pd.DataFrame(KQ).T[["so_thuoc", "dem_ll", "dem_ll_khong_loc", "ll_tb_lin", "ll_tb",
                              "ll_gop_lin", "ll_gop", "ea_gop_lin", "ea_gop", "dem_ea", "o_loi",
                              "loi_tb_o"]].round(4).to_string())
    print(pd.DataFrame(KQ).T[["ti_so_rong", "bo_sot_lin", "bo_sot", "chac_lin", "chac", "gia",
                              "gia_hab", "ti_so_rongw", "bo_sotw_lin", "bo_sotw", "chacw_lin",
                              "chacw", "giaw"]].round(4).to_string())
    print(pd.DataFrame(KQ).T[["phu_gop_lin", "phu_gop", "phuw_gop_lin", "phuw_gop",
                              "khoang_khop_lin", "khoang_khop"]].round(4).to_string())

    # ------------------------------------------------ do thi co quan trong khong
    DT = {}
    for a, b in [("gcn", "xao"), ("gcn", "don"), ("gcn", "mlp")]:
        m = loc(F, a, b)
        la, lb = theo_thuoc(F, f"ll_{a}", "n_te_all", m), theo_thuoc(F, f"ll_{b}", "n_te_all", m)
        i = la.index.intersection(lb.index)
        DT[f"{a}_{b}"] = dict(so_thuoc=len(i), dem=int((la[i] > lb[i]).sum()),
                              chenh_tb=float((la[i] - lb[i]).mean()),
                              chenh_o_trung_vi=float((F[f"ll_{a}"] - F[f"ll_{b}"]).abs().median()))
        for kk, vv in DT[f"{a}_{b}"].items():
            ghi(f"{a}_{b}.{kk}", vv)
    print("\n=== do thi: gcn so voi hai doi chung va so voi mlp (log hop ly, loc cap) ===")
    print(pd.DataFrame(DT).T.round(4).to_string())
    if "ll_gcn_hat2" in F.columns:
        on = float((F.ll_gcn - F.ll_gcn_hat2).abs().median())
        ghi("nhieu_hat_giong_trung_vi", on)
        print(f"   nhieu hat giong: trung vi |ll gcn - ll gcn hat 2| moi o = {on:.4f}")
    if "trung_xao" in F.columns:
        tr = float((F.trung_xao / F.so_canh_xao.replace(0, np.nan)).mean())
        ghi("ti_le_canh_trung_xao", tr)
        print(f"   do thi xao giu lai trung binh {tr:.3f} so canh cua do thi that (lan khop chinh); "
              f"so canh do thi that trung binh {F.so_canh_gcn.mean():.1f}")

    # ------------------------------------------------ so voi tang cuong (HAB nhanh B)
    MB = F.merge(A[["thuoc", "cham", "ll_A", "ll_B", "n_te_all"]], on=["thuoc", "cham"],
                 suffixes=("", "_hab"))
    MB["loi_B"] = MB.ll_B - MB.ll_A
    TB = {}
    for n in HOC:
        MB[f"loi_{n}"] = MB[f"ll_{n}"] - MB.ll_lin
        rho = spearmanr(MB[f"loi_{n}"], MB.loi_B)
        llB = (MB.ll_B * MB.n_te_all).groupby(MB.thuoc).sum() / MB.groupby("thuoc").n_te_all.sum()
        llN = (MB[f"ll_{n}"] * MB.n_te_all).groupby(MB.thuoc).sum() / MB.groupby("thuoc").n_te_all.sum()
        TB[n] = dict(rho_loi=float(rho.statistic), p=float(rho.pvalue),
                     dem_hon_tang_cuong=int((llN > llB).sum()), so_thuoc=len(llB))
        for kk, vv in TB[n].items():
            ghi(f"{n}.so_B.{kk}", vv)
    print("\n=== so voi tang cuong gradient (HAB): tuong quan loi theo o, so thuoc hon B ===")
    print(pd.DataFrame(TB).T.round(4).to_string())

    # ------------------------------------------------ Hinh 5
    b5, a5 = np.polyfit(TIS5, GIA5, 1)
    ghi("hinh5_doc", float(b5))
    ghi("hinh5_chan", float(a5))
    print(f"\n=== Hinh 5: duong giua bon phep chua, gia = {b5:.3f} x ti so {a5:+.3f} ===")
    for n in HOC:
        k = KQ[n]
        du = b5 * k["ti_so_rong"] + a5
        ghi(f"{n}.hinh5_du_bao", float(du))
        print(f"   {n}: ti so be rong {k['ti_so_rong']:.3f}, bo sot {k['bo_sot_lin']:.4f} -> "
              f"{k['bo_sot']:.4f}, gia {k['gia']:.3f} (duong du bao {du:.3f})")

    # ------------------------------------------------ CHAM DU DOAN
    print("\n=== CHAM DU DOAN ===")
    kq = {}

    def cham(ma, co_the, dat, mo_ta):
        kq[ma] = "khong_phai_phep_thu" if not co_the else ("dat" if dat else "truot")
        print(f"{ma} {mo_ta} -> {kq[ma].upper()}")

    if not g0:
        print("G0 LECH: moi du doan KHONG PHAI PHEP THU cho toi khi tim ra loi")
        for ma in [f"HAI{i}" for i in range(1, 11)]:
            kq[ma] = "khong_phai_phep_thu"
    else:
        g, mm = KQ["gcn"], KQ["mlp"]
        cham("HAI1", g["so_thuoc"] >= 8, g["dem_ll"] < 6,
             f"gcn KHONG nang log hop ly giu lai tren tu 6 thuoc: {g['dem_ll']} / {g['so_thuoc']}")
        cham("HAI2", mm["so_thuoc"] >= 8, mm["dem_ll"] < 6,
             f"mlp KHONG nang log hop ly giu lai tren tu 6 thuoc: {mm['dem_ll']} / {mm['so_thuoc']}")
        x = DT["gcn_xao"]
        cham("HAI3", x["so_thuoc"] >= 8, x["dem"] <= 6,
             f"gcn KHONG hon do thi xao tren tu 7 thuoc: hon tren {x['dem']} / {x['so_thuoc']}, "
             f"chenh trung binh {x['chenh_tb']:+.4f}")
        d = DT["gcn_don"]
        cham("HAI4", d["so_thuoc"] >= 8, d["so_thuoc"] - d["dem"] >= 6,
             f"do thi rong hon gcn tren tu 6 thuoc: don hon tren {d['so_thuoc'] - d['dem']} / "
             f"{d['so_thuoc']}, chenh gcn tru don trung binh {d['chenh_tb']:+.4f}")
        cham("HAI5", True, abs(g["ea_gop"] - g["ea_gop_lin"]) <= 0.01,
             f"do dong thuan gop cua gcn cach tuyen tinh khong qua 0,01: {g['ea_gop']:.4f} so voi "
             f"{g['ea_gop_lin']:.4f}")
        cham("HAI6", np.isfinite(g["ti_so_rong"]), 0.95 <= g["ti_so_rong"] <= 1.10,
             f"ti so be rong P1 cua gcn trong [0,95; 1,10]: {g['ti_so_rong']:.3f}")
        PW = theo_thuoc(F, "phuw_gcn", "n_te", loc(F, "lin", "gcn", p2=True))
        PL = theo_thuoc(F, "phuw_lin", "n_te", loc(F, "lin", "gcn", p2=True))
        i = PW.index.intersection(PL.index)
        sat = int(((PW[i] - PL[i]).abs() <= 0.03).sum())
        ghi("HAI7_sat", sat)
        ghi("HAI7_so_thuoc", len(i))
        cham("HAI7", len(i) >= 8, sat >= 8,
             f"do phu P2 cua gcn cach tuyen tinh khong qua 0,03 tren tu 8 thuoc: {sat} / {len(i)}")
        co8 = np.isfinite(g["gia"])
        du8 = b5 * g["ti_so_rong"] + a5
        cham("HAI8", co8, co8 and abs(g["gia"] - du8) <= 0.15,
             f"gcn giam bo sot it nhat 0,01 thi gia nam trong 0,15 cua duong Hinh 5: gia "
             f"{g['gia']:.3f}, duong {du8:.3f}, bo sot giam {g['d_bo_sot']:+.4f}")
        cham("HAI9", np.isfinite(g["d_bo_sot"]), g["d_bo_sot"] < 0,
             f"gcn ha ti le bo sot gop P1 duoi tuyen tinh: {g['bo_sot_lin']:.4f} -> {g['bo_sot']:.4f}")
        cham("HAI10", True, TB["gcn"]["rho_loi"] > 0.20,
             f"loi theo o cua gcn tuong quan duong voi loi cua tang cuong, rho tren 0,20: "
             f"{TB['gcn']['rho_loi']:.3f} (p {TB['gcn']['p']:.3g})")

    # ------------------------------------------------ quy tac doc
    g = KQ["gcn"]
    giup = {n: bool(KQ[n]["dem_ll"] >= 6 and KQ[n]["ll_tb"] > KQ[n]["ll_tb_lin"]
                    and KQ[n]["ea_gop"] >= KQ[n]["ea_gop_lin"] - 0.01) for n in HOC}
    do_thi = bool(DT["gcn_xao"]["dem"] >= 7 and DT["gcn_don"]["dem"] >= 7)
    for n, v in giup.items():
        ghi(f"{n}.giup", v)
    ghi("do_thi_quan_trong", do_thi)
    print("\n=== QUY TAC DOC ===")
    for n, v in giup.items():
        print(f"   {n}: bieu dien hoc {'GIUP' if v else 'KHONG giup'} theo quy tac chot truoc")
    print(f"   cau truc do thi {'QUAN TRONG' if do_thi else 'KHONG cho thay quan trong'} "
          f"(can gcn hon CA HAI doi chung tren tu 7 thuoc)")
    ghi("ket_qua", kq)
    (OUT / "hai_so_bao_cao.json").write_text(json.dumps(SO, ensure_ascii=False, indent=1),
                                             encoding="utf-8")


if __name__ == "__main__":
    main()
