"""Cham dot HAG theo dung PREREGISTRATION_HAG.md (19:14 ngay 14/12/2026). Khong doi vach, khong doi dinh nghia.

  /c/Python313/python.exe code/gr1_mic/hag_cham.py > results/mic_kiem_dinh_ngoai_20270221/cham_hag.txt
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import hag_chay as C                                     # noqa: E402

OUT = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
PRE = "results/mic_kiem_dinh_ngoai_20270221/PREREGISTRATION_HAG.md"
SRC = "results/mic_kiem_dinh_ngoai_20270221/cham_hag.txt"
TIN = {"HAG1": 70, "HAG2": 80, "HAG3": 60, "HAG4": 55, "HAG5": 60, "HAG6": 80, "HAG7": 60,
       "HAG8": 65, "HAG9": 85, "HAG10": 65, "HAG11": 55, "HAG12": 60, "HAG13": 30}
IIIA = "IIIa 18:z4,z23:-"


def v(x):
    return f"{x:.4f}".replace(".", ",")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    T = pd.read_csv(OUT / "hag_theo_o.csv")
    B = pd.read_csv(OUT / "hag_theo_bo_gen.csv", dtype={"genome_id": str})
    hr = pd.read_csv(ROOT / "results/mic_bao_truoc_20270206/hr_theo_o.csv")
    giu = pd.read_csv(OUT / "hag_thuoc_giu.csv")
    THUOC = list(giu[giu.giu].thuoc)
    CLSI = [a for a in THUOC if a in H.CLSI]

    # luoi huan luyen, tinh lai tu tap huan luyen (khong dung nhan test), ghi ra de kiem doc lap
    lab, _ = C.huan_luyen(None)
    luoi = {}
    for ab in THUOC:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id")
        luoi[ab] = I.luoi(g.t.values, C.kieu(g.sign.values))
    pd.DataFrame([dict(thuoc=a, muc=";".join(f"{x:g}" for x in m)) for a, m in luoi.items()]).to_csv(
        OUT / "hag_luoi.csv", index=False)

    R = T[T.nhanh == "R"].set_index(["tap", "nhom", "thuoc"])
    S = T[T.nhanh == "S"].set_index(["tap", "nhom", "thuoc"])
    moi = R.loc["moi"]
    dc = R.loc["doi_chung"]
    e_moi = moi[moi.n_te >= 20]
    e_dc = dc[dc.n_te >= 20]
    S_moi = S.loc["moi"].loc[e_moi.index]
    print("=== DOT HAG: cham theo chot truoc ===")
    print(f"thuoc giu: {THUOC}")
    print(f"o moi du dieu kien do phu: {len(e_moi)}, nhom: {e_moi.index.get_level_values(0).nunique()}"
          f"; o doi chung du dieu kien: {len(e_dc)}")
    ngoai = e_moi.ngoai_luoi.sum() / e_moi.n_te.sum()
    print(f"quan sat chinh xac ngoai luoi huan luyen (o moi du dk): {int(e_moi.ngoai_luoi.sum())} tren "
          f"{int(e_moi.n_te.sum())} = {v(ngoai)}")
    rong_phu = len(e_moi) >= 40 and e_moi.index.get_level_values(0).nunique() >= 6 and ngoai <= 0.20

    kq = []

    def ghi(pid, ok, gia_tri, note, la_thu=True):
        out = "khong_phai_phep_thu" if not la_thu else ("dat" if ok else "truot")
        kq.append(dict(pred_id=pid, gia_tri=gia_tri, outcome=out, note=note))
        print(f"  {pid} (tin {TIN[pid]}): {out.upper()}  {note}")

    print("\n--- (a) do phu hai phia, trung binh theo o ---")
    mR, mS = e_moi.phu.mean(), S_moi.phu.mean()
    ghi("HAG1", mR >= 0.88, mR, f"R trung binh theo o {v(mR)} tren {len(e_moi)} o, vach 0,88", rong_phu)
    ghi("HAG2", mR > mS, mR - mS, f"R {v(mR)} so voi S {v(mS)}", rong_phu)
    ghi("HAG3", (mR - mS) >= 0.03, mR - mS, f"hieu R tru S {v(mR - mS)}, vach 0,03", rong_phu)
    f85 = float((e_moi.phu >= 0.85).mean())
    ghi("HAG4", f85 >= 0.80, f85, f"ti le o co do phu R tu 0,85: {v(f85)} ({int((e_moi.phu >= 0.85).sum())}"
        f" tren {len(e_moi)}), vach 0,80", rong_phu)

    print("\n--- (b) bo sot, gop theo quan sat, thuoc co nguong ---")
    cR = moi[moi.index.get_level_values(1).isin(CLSI)]
    cS = S.loc["moi"].loc[cR.index]
    nk = cR.n_khang.sum()
    bR, bS = cR.bo_sot_so.sum() / nk, cS.bo_sot_so.sum() / nk
    so_thuoc_khang = int((cR.groupby(level=1).n_khang.sum() > 0).sum())
    rong_bs = nk >= 30 and so_thuoc_khang >= 3
    ghi("HAG5", bR <= 0.05, bR, f"R bo sot {int(cR.bo_sot_so.sum())} tren {int(nk)} = {v(bR)}, vach 0,05",
        rong_bs)
    ghi("HAG6", bR < bS, bR - bS, f"R {v(bR)} so voi S {v(bS)} ({int(cS.bo_sot_so.sum())} ca)", rong_bs)
    gR = cR[cR.index.get_level_values(1) == "gentamicin"]
    gnk = gR.n_khang.sum()
    gb = gR.bo_sot_so.sum() / gnk
    ghi("HAG7", gb <= 0.10, gb, f"R gentamicin bo sot {int(gR.bo_sot_so.sum())} tren {int(gnk)} = {v(gb)}, "
        "vach 0,10", gnk >= 30 and int((gR.n_khang > 0).sum()) >= 5)

    print("\n--- (c) dam quyet, gop theo quan sat, thuoc co nguong ---")
    nq = cR.n_te_all.sum()
    qR, qS = cR.so_chac.sum() / nq, cS.so_chac.sum() / nq
    ghi("HAG8", qR >= 0.70, qR, f"R dam quyet {int(cR.so_chac.sum())} tren {int(nq)} = {v(qR)}, vach 0,70",
        nq >= 500)
    ghi("HAG9", qR < qS, qR - qS, f"R {v(qR)} so voi S {v(qS)}", nq >= 500)

    print("\n--- (d) so voi pham vi bo mot serovar (hr_theo_o.csv, phu_rong) ---")
    rg = hr.groupby("thuoc").phu_rong.agg(["min", "max", "size"])
    th = e_moi.index.get_level_values(1)
    mn = rg.loc[th, "min"].values
    mx = rg.loc[th, "max"].values
    duoi = float(np.mean(e_moi.phu.values < mn))
    trong = float(np.mean((e_moi.phu.values >= mn) & (e_moi.phu.values <= mx)))
    tren = float(np.mean(e_moi.phu.values > mx))
    kv = float(np.mean([(rg.loc[a, "size"] - 1) / (rg.loc[a, "size"] + 1) for a in th]))
    ghi("HAG10", duoi <= 0.10, duoi, f"duoi min {v(duoi)} ({int(np.sum(e_moi.phu.values < mn))} o), vach 0,10",
        rong_phu)
    ghi("HAG11", trong >= 0.70, trong, f"trong [min, max] {v(trong)}, tren max {v(tren)}; ky vong hoan doi "
        f"{v(kv)}; vach 0,70", rong_phu)

    print("\n--- doi chung va khong dong nhat ---")
    mdc = e_dc.phu.mean()
    ghi("HAG12", mdc >= mR, mdc - mR, f"doi chung {v(mdc)} tren {len(e_dc)} o, moi {v(mR)}",
        len(e_dc) >= 15 and rong_phu)
    theo_nhom = e_moi.groupby(level=0).phu.mean().sort_values()
    so_o_nhom = e_moi.groupby(level=0).size()
    thap = theo_nhom.index[0]
    ghi("HAG13", thap == IIIA, float(theo_nhom.loc[IIIA]),
        f"thap nhat: {thap} {v(theo_nhom.iloc[0])}; IIIa {v(theo_nhom.loc[IIIA])}, hang "
        f"{list(theo_nhom.index).index(IIIA) + 1} tren {len(theo_nhom)}",
        rong_phu and int(so_o_nhom.min()) >= 5)

    K = pd.DataFrame(kq)
    K["tin"] = K.pred_id.map(TIN)
    # boi canh cho so cai, tinh tu du lieu, khong doi ket cuc
    hy0 = pd.read_csv(ROOT / "results/mic_giai_thua_20270211/hy_theo_o.csv")
    hy0 = hy0[hy0.thuoc.isin(THUOC) & hy0.n_khang.notna()]
    kt0 = cR[cR.index.get_level_values(0) != "Typhimurium"]
    ty0 = cR[cR.index.get_level_values(0) == "Typhimurium"]
    sg0 = gR.loc[("Senftenberg", "gentamicin")] if ("Senftenberg", "gentamicin") in gR.index else None
    gk0 = gR[gR.index.get_level_values(0) != "Senftenberg"]
    cd_note = ""
    if (OUT / "hag_chan_doan.csv").exists():
        cd0 = pd.read_csv(OUT / "hag_chan_doan.csv")
        x0 = cd0[cd0.bien_the == "R_tat_trong_so"]
        cd_note = (f"; chan doan HAU NGHIEM (hag_chan_doan.txt): tat trong so ti so mat do thi dam quyet "
                   f"{v(x0.so_chac.sum() / x0.n.sum())}, bo sot {int(x0.bo_sot_so.sum())} ca; phan roi o "
                   "Typhimurium nam o ciprofloxacin, amoxicillin clavulanic va chloramphenicol, KHONG o "
                   "cefoxitin")
    them = {
        "HAG5": f"; DAT NHO Typhimurium: bo Typhimurium thi {int(kt0.bo_sot_so.sum())} tren "
                f"{int(kt0.n_khang.sum())} = {v(kt0.bo_sot_so.sum() / kt0.n_khang.sum())}",
        "HAG6": "; khoang cach nho hon han bo mot serovar trong cohort (HY gop {} so voi {})".format(
            *[v((hy0[f"bo_sot_{a}"] * hy0.n_khang).sum() / hy0.n_khang[hy0[f"bo_sot_{a}"].notna()].sum())
              for a in ["11", "00"]]),
        "HAG7": (f"; Senftenberg bo sot {int(sg0.bo_sot_so)} tren {int(sg0.n_khang)}, bo Senftenberg thi "
                 f"{int(gk0.bo_sot_so.sum())} tren {int(gk0.n_khang.sum())} = "
                 f"{v(gk0.bo_sot_so.sum() / gk0.n_khang.sum())}") if sg0 is not None else "",
        "HAG8": f"; Typhimurium {v(ty0.so_chac.sum() / ty0.n_te_all.sum())}, bo Typhimurium "
                f"{v(kt0.so_chac.sum() / kt0.n_te_all.sum())}" + cd_note,
        "HAG13": f"; cao nhat {theo_nhom.index[-1]} {v(theo_nhom.iloc[-1])}",
    }
    K["note"] = [n + them.get(p, "") for p, n in zip(K.pred_id, K.note)]
    print(f"\nTONG: dat {int((K.outcome == 'dat').sum())}, truot {int((K.outcome == 'truot').sum())}, "
          f"khong phai phep thu {int((K.outcome == 'khong_phai_phep_thu').sum())}; "
          f"du kien sai theo do tin: {len(TIN) - sum(TIN.values()) / 100:.2f}; "
          f"do tin trung binh {sum(TIN.values()) / len(TIN):.1f}, ti le dat "
          f"{(K.outcome == 'dat').sum() / (K.outcome != 'khong_phai_phep_thu').sum():.4f}")
    K[["pred_id", "tin", "gia_tri", "outcome", "note"]].to_csv(OUT / "hag_cham_so.csv", index=False)

    # ---------------- bang phu, khong cham ----------------
    print("\n=== PHU LUC (mo ta, khong cham) ===")
    print("\n-- theo nhom moi, trung binh theo o (o du dk) --")
    a = e_moi.groupby(level=0).agg(o=("phu", "size"), phu_R=("phu", "mean"), rong_R=("rong", "mean"))
    a["phu_S"] = S_moi.groupby(level=0).phu.mean()
    a["rong_S"] = S_moi.groupby(level=0).rong.mean()
    k1 = cR.groupby(level=0).agg(n=("n_te_all", "sum"), khang=("n_khang", "sum"),
                                 sot_R=("bo_sot_so", "sum"), chac_R=("so_chac", "sum"))
    k1["sot_S"] = cS.groupby(level=0).bo_sot_so.sum()
    k1["chac_S"] = cS.groupby(level=0).so_chac.sum()
    a = a.join(k1)
    a["dam_R"] = a.chac_R / a.n
    a["dam_S"] = a.chac_S / a.n
    print(a.round(4).to_string())
    print("\n-- theo thuoc, o moi --")
    b = e_moi.groupby(level=1).agg(o=("phu", "size"), phu_R=("phu", "mean"), rong_R=("rong", "mean"),
                                   tron_luoi_R=("tron_luoi", "mean"))
    b["phu_S"] = S_moi.groupby(level=1).phu.mean()
    b["rong_S"] = S_moi.groupby(level=1).rong.mean()
    b["hr_min"] = rg["min"]
    b["hr_max"] = rg["max"]
    k2 = cR.groupby(level=1).agg(khang=("n_khang", "sum"), sot_R=("bo_sot_so", "sum"),
                                 n=("n_te_all", "sum"), chac_R=("so_chac", "sum"))
    k2["sot_S"] = cS.groupby(level=1).bo_sot_so.sum()
    k2["chac_S"] = cS.groupby(level=1).so_chac.sum()
    print(b.join(k2).round(4).to_string())
    print("\n-- moi o moi du dieu kien --")
    o = e_moi[["n_te", "n_te_all", "ngoai_luoi", "phu", "rong", "tron_luoi", "vd"]].copy()
    o["phu_S"] = S_moi.phu
    o["rong_S"] = S_moi.rong
    o["hr_min"] = mn
    o["hr_max"] = mx
    print(o.round(4).to_string())

    print("\n-- do phu gop theo quan sat (moi, o du dk) --")
    print(f"R {v((e_moi.phu * e_moi.n_te).sum() / e_moi.n_te.sum())}; "
          f"S {v((S_moi.phu * S_moi.n_te).sum() / S_moi.n_te.sum())}")

    print("\n-- bo Typhimurium --")
    kt = e_moi[e_moi.index.get_level_values(0) != "Typhimurium"]
    st = S_moi[S_moi.index.get_level_values(0) != "Typhimurium"]
    print(f"do phu theo o: R {v(kt.phu.mean())} ({len(kt)} o), S {v(st.phu.mean())}")
    ct = cR[cR.index.get_level_values(0) != "Typhimurium"]
    cst = cS[cS.index.get_level_values(0) != "Typhimurium"]
    print(f"bo sot: R {int(ct.bo_sot_so.sum())}/{int(ct.n_khang.sum())} = "
          f"{v(ct.bo_sot_so.sum() / ct.n_khang.sum())}; S {int(cst.bo_sot_so.sum())}/{int(ct.n_khang.sum())} "
          f"= {v(cst.bo_sot_so.sum() / ct.n_khang.sum())}")
    print(f"dam quyet: R {v(ct.so_chac.sum() / ct.n_te_all.sum())}, S {v(cst.so_chac.sum() / ct.n_te_all.sum())}")
    print(f"duoi min hr: {v(float(np.mean(kt.phu.values < rg.loc[kt.index.get_level_values(1), 'min'].values)))}")

    print("\n-- doi chung, theo nhom --")
    Sd = S.loc["doi_chung"].loc[e_dc.index]
    d = e_dc.groupby(level=0).agg(o=("phu", "size"), phu_R=("phu", "mean"), rong_R=("rong", "mean"))
    d["phu_S"] = Sd.groupby(level=0).phu.mean()
    cd = dc[dc.index.get_level_values(1).isin(CLSI)]
    cds = S.loc["doi_chung"].loc[cd.index]
    d = d.join(cd.groupby(level=0).agg(khang=("n_khang", "sum"), sot_R=("bo_sot_so", "sum"),
                                       n=("n_te_all", "sum"), chac_R=("so_chac", "sum")))
    d["sot_S"] = cds.groupby(level=0).bo_sot_so.sum()
    print(d.round(4).to_string())
    print(f"doi chung tong: R do phu theo o {v(mdc)}, S {v(Sd.phu.mean())}; bo sot R "
          f"{int(cd.bo_sot_so.sum())}/{int(cd.n_khang.sum())}, S {int(cds.bo_sot_so.sum())}/{int(cd.n_khang.sum())}; "
          f"dam quyet R {v(cd.so_chac.sum() / cd.n_te_all.sum())}, S {v(cds.so_chac.sum() / cd.n_te_all.sum())}")

    print("\n-- ca bo sot cua R, theo nhom x thuoc --")
    bs = cR[cR.bo_sot_so > 0][["n_khang", "bo_sot_so"]]
    print(bs.to_string())

    print("\n-- be rong va tap tron luoi (moi, o du dk), mo ta --")
    print(f"be rong trung binh theo o: R {v(e_moi.rong.mean())}, S {v(S_moi.rong.mean())}")
    bm = B[(B.tap == "moi") & (B.kind == 0)].copy()
    bm = bm.merge(e_moi.reset_index()[["nhom", "thuoc"]], on=["nhom", "thuoc"])
    trR = bm.rong_R == bm.so_muc
    trS = bm.rong_S == bm.so_muc
    print(f"ti le quan sat chinh xac nhan tap TRON LUOI: R {v(trR.mean())} ({int(trR.sum())} tren {len(bm)}), "
          f"S {v(trS.mean())}")
    print("HAU NGHIEM, khong chot truoc: do phu tren quan sat ma tap R KHONG tron luoi: "
          f"R {v(bm.phu_R[~trR].mean())} ({int((~trR).sum())} quan sat), S tren cung quan sat "
          f"{v(bm.phu_S[~trR].mean())}")
    for nh in ["Typhimurium"]:
        x = bm[bm.nhom == nh]
        print(f"  {nh}: tron luoi R {v((x.rong_R == x.so_muc).mean())} tren {len(x)} quan sat chinh xac")

    print("\n-- HAU NGHIEM, mo ta: ca khang theo co mang ho quyet dinh (anh xa QUY_TAC_DAC_TRUNG_HAG.md) --")
    import hag_dac_trung as DT
    Fp = pd.read_csv(OUT / f"hag_dac_trung_{giu.cach.iloc[0]}.csv",
                     dtype={"genome_id": str}).set_index("genome_id")
    bk = B[(B.tap == "moi") & B.thuoc.isin(CLSI)].copy()
    bk["rmin"] = bk.thuoc.map(lambda a: H.CLSI[a][1])
    bk["smax"] = bk.thuoc.map(lambda a: H.CLSI[a][0])
    bk = bk[bk.t >= np.log2(bk.rmin)]
    bk["mang"] = [int(Fp.loc[gid, DT.HO_THUOC[ab]].max()) for gid, ab in zip(bk.genome_id, bk.thuoc)]
    bk["sot_R"] = bk.muc_tren_R <= np.log2(bk.smax)
    bk["sot_S"] = bk.muc_tren_S <= np.log2(bk.smax)
    bk["typh"] = bk.nhom == "Typhimurium"
    tb = bk.groupby(["typh", "mang"]).agg(khang=("sot_R", "size"), sot_R=("sot_R", "sum"),
                                         sot_S=("sot_S", "sum"))
    tb["ti_R"] = tb.sot_R / tb.khang
    tb["ti_S"] = tb.sot_S / tb.khang
    print(tb.round(4).to_string())
    tg = bk.groupby("mang").agg(khang=("sot_R", "size"), sot_R=("sot_R", "sum"), sot_S=("sot_S", "sum"))
    print(tg.to_string())

    # ---------------- quy tac doc: kiem cai dat va doi nguon ----------------
    print("\n=== QUY TAC DOC ===")
    hy = pd.read_csv(ROOT / "results/mic_giai_thua_20270211/hy_theo_o.csv")
    fx, fs = OUT / "hag_kiem_x.csv", OUT / "hag_loso_sp.csv"
    if fx.exists():
        kx = pd.read_csv(fx)
        m = kx.merge(hy[["thuoc", "cham", "phu_11", "chac_11"]], on=["thuoc", "cham"])
        dlt = (m.phu - m.phu_11).abs()
        print(f"kiem cai dat (R tren X, bo mot serovar) so voi HY phu_11: {len(m)} o chung, "
              f"lech tuyet doi trung binh {v(dlt.mean())}, lon nhat {v(dlt.max())} -> "
              f"{'KHOP (<= 0,02)' if dlt.mean() <= 0.02 else 'LECH, NGHI CAI DAT'}")
        print(f"  R tren X, bo mot serovar: {len(kx)} o, do phu theo o {v(kx.phu.mean())}")
    else:
        print("chua co hag_kiem_x.csv")
    if fx.exists() and fs.exists():
        ls = pd.read_csv(fs)
        m2 = ls.merge(kx, on=["thuoc", "cham"], suffixes=("_sp", "_x"))
        dd = m2.phu_sp - m2.phu_x
        print(f"doi nguon dac trung (sp tru X, bo mot serovar, nhanh R): {len(m2)} o, do phu theo o "
              f"sp {v(m2.phu_sp.mean())}, X {v(m2.phu_x.mean())}, hieu trung binh {v(dd.mean())} -> "
              f"{'tut qua 0,02' if dd.mean() < -0.02 else 'khong tut qua 0,02'}")
        rs = ls.groupby("thuoc").phu.agg(["min", "max", "size"])
        mn2 = rs.loc[th, "min"].values
        mx2 = rs.loc[th, "max"].values
        print(f"  (phu, mo ta) so voi pham vi bo mot serovar CUNG dac trung sp va CUNG nhanh R: duoi min "
              f"{v(float(np.mean(e_moi.phu.values < mn2)))}, trong {v(float(np.mean((e_moi.phu.values >= mn2) & (e_moi.phu.values <= mx2))))}, "
              f"tren max {v(float(np.mean(e_moi.phu.values > mx2)))}")
        ls_c = ls[ls.thuoc.isin(CLSI)]
        print(f"  R tren sp, bo mot serovar, thuoc co nguong: bo sot {int(ls_c.bo_sot_so.sum())}/"
              f"{int(ls_c.n_khang.sum())}, dam quyet {v(ls_c.so_chac.sum() / ls_c.n_te_all.sum())}")
    else:
        print("chua co hag_loso_sp.csv")

    # ---------------- so cai ----------------
    L = pd.DataFrame(dict(round="HAG", pred_id=K.pred_id, night=91, confidence=K.tin, outcome=K.outcome,
                          prereg_file=PRE, outcome_source=SRC, note=K.note))
    L.to_csv(OUT / "ledger_rows.csv", index=False)
    print(f"\nda ghi ledger_rows.csv ({len(L)} dong), hag_cham_so.csv, hag_luoi.csv")


if __name__ == "__main__":
    main()
