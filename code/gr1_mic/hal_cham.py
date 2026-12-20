"""Dot HAL, buoc 4: cham theo dung PREREGISTRATION_HAL.md.

Doc hal_theo_bo_gen.csv (moi bo gen, bon nhanh), hal_co_khop.csv, va hag_theo_bo_gen.csv cua HAG cho
cac phep kiem cai dat K1, K2. Ghi cham_hal.txt (qua stdout), hal_cham_so.csv, hal_bang_nhanh.csv,
hal_theo_thuoc.csv, hal_theo_serovar.csv, ledger_rows.csv.

  /c/Python313/python.exe code/gr1_mic/hal_cham.py > results/mic_ghep_ngoai_20270222/cham_hal.txt
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_ghep_ngoai_20270222"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
PRE = "results/mic_ghep_ngoai_20270222/PREREGISTRATION_HAL.md"
SRC = "results/mic_ghep_ngoai_20270222/cham_hal.txt"
NHANH = {"R": "chac_R", "quy_tac": "chac_quy_tac", "ghep": "chac_ghep", "S": "chac_S"}
KHONG_DOI = ["amoxicillin/clavulanic acid", "chloramphenicol", "ciprofloxacin", "gentamicin",
             "nalidixic acid"]
TIN = {"HAL1": 80, "HAL2": 75, "HAL3": 70, "HAL4": 65, "HAL5": 80, "HAL6": 70, "HAL7": 70,
       "HAL8": 65, "HAL9": 85, "HAL10": 60, "HAL11": 70}


def so_vn(x, k=4):
    return f"{x:.{k}f}".replace(".", ",")


def do(d):
    """Cac dai luong cua bon nhanh tren mot tang."""
    r = dict(n=len(d), khang=int(d.khang.sum()))
    for nh, c in NHANH.items():
        ch = d[c].values.astype(bool)
        y = d.khang.values.astype(bool)
        r[f"chac_so_{nh}"] = int(ch.sum())
        r[f"chac_{nh}"] = ch.mean() if len(d) else np.nan
        r[f"sot_so_{nh}"] = int((ch & y).sum())
        r[f"sot_{nh}"] = (ch & y).sum() / y.sum() if y.sum() else np.nan
    r["mat_chac_so"] = r["chac_so_R"] - r["chac_so_ghep"]
    r["mat_chac"] = r["mat_chac_so"] / len(d)
    r["bat_them"] = r["sot_so_R"] - r["sot_so_ghep"]
    r["gia"] = r["mat_chac_so"] / r["bat_them"] if r["bat_them"] else np.nan
    mat_nhay = (d.khang == 0) & (d.chac_R == 1) & (d.chac_ghep == 0)
    r["mat_nhay_so"] = int(mat_nhay.sum())
    r["gia_nhay"] = mat_nhay.sum() / len(d)
    r["troi"] = bool(r["sot_so_ghep"] <= r["sot_so_R"] and r["gia_nhay"] <= 0.02)
    return r


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    T = pd.read_csv(OUT / "hal_theo_bo_gen.csv", dtype={"genome_id": str})
    CO = pd.read_csv(OUT / "hal_co_khop.csv")
    G = pd.read_csv(HAG / "hag_theo_bo_gen.csv", dtype={"genome_id": str})
    so = {}

    print("=" * 30, "KIEM CAI DAT (truoc khi cham)")
    k = ["tap", "nhom", "thuoc", "genome_id"]
    J = T.merge(G[k + ["muc_tren_R", "muc_tren_S"]], on=k, how="left", suffixes=("", "_hag"))
    thieu = int(J.muc_tren_S_hag.isna().sum())
    k1 = int((J.muc_tren_S != J.muc_tren_S_hag).sum())
    jk = J[J.thuoc.isin(KHONG_DOI)]
    k2 = int((jk.muc_tren_R != jk.muc_tren_R_hag).sum())
    fis = CO[CO.thuoc == "sulfisoxazole"].iloc[0]
    print(f"K1 nhanh S trung HAG: {len(J) - k1} tren {len(J)} dong trung (khac {k1}, thieu dong HAG {thieu})")
    print(f"K2 nhanh R trung HAG o nam thuoc nhan khong doi: {len(jk) - k2} tren {len(jk)} (khac {k2})")
    for ab in sorted(set(J.thuoc) - set(KHONG_DOI)):
        jj = J[J.thuoc == ab]
        print(f"   (thuoc nhan doi) {ab}: R khac HAG o {int((jj.muc_tren_R != jj.muc_tren_R_hag).sum())} "
              f"tren {len(jj)} dong")
    print(f"K3 sulfisoxazole da_can_bang = {fis.da_can_bang}, khang huan luyen {fis.khang_huan_luyen}")
    print(CO.to_string(index=False))
    so.update(K1_khac=k1, K2_khac=k2, K3=bool(fis.da_can_bang))

    print("\n" + "=" * 30, "BANG CHINH: bon nhanh, nhan dung")
    bang = []
    for tap in ["moi", "doi_chung"]:
        r = do(T[T.tap == tap])
        bang.append(dict(tap=tap, **r))
        for kk, v in r.items():
            so[f"{tap}_{kk}"] = v
    B = pd.DataFrame(bang)
    B.to_csv(OUT / "hal_bang_nhanh.csv", index=False)
    for _, r in B.iterrows():
        print(f"\n[{r.tap}] quan sat {r.n}, khang {r.khang}")
        for nh in NHANH:
            print(f"   {nh:8s} bo sot {r[f'sot_so_{nh}']:4d}/{r.khang} = {so_vn(r[f'sot_{nh}'])}   "
                  f"dam quyet {r[f'chac_so_{nh}']:5d}/{r.n} = {so_vn(r[f'chac_{nh}'])}")
        print(f"   ghep so voi R: bat them {r.bat_them}, mat chac {r.mat_chac_so} = {so_vn(r.mat_chac)}, "
              f"gia {so_vn(r.gia, 2) if np.isfinite(r.gia) else 'khong xac dinh'}; mat tren ca nhay "
              f"{r.mat_nhay_so} = {so_vn(r.gia_nhay)}")

    print("\n" + "=" * 30, "THEO THUOC, serovar moi")
    Tm = T[T.tap == "moi"]
    TT = pd.DataFrame([dict(thuoc=ab, **do(d)) for ab, d in Tm.groupby("thuoc")])
    TT.to_csv(OUT / "hal_theo_thuoc.csv", index=False)
    cot = ["thuoc", "n", "khang", "sot_so_R", "sot_so_quy_tac", "sot_so_ghep", "sot_so_S", "chac_R",
           "chac_ghep", "chac_quy_tac", "chac_S", "bat_them", "mat_chac_so", "mat_nhay_so", "gia_nhay",
           "troi"]
    print(TT[cot].to_string(index=False))
    print("\n" + "=" * 30, "THEO SEROVAR MOI")
    TS = pd.DataFrame([dict(nhom=s, **do(d)) for s, d in Tm.groupby("nhom")])
    TS.to_csv(OUT / "hal_theo_serovar.csv", index=False)
    print(TS[["nhom"] + cot[1:]].to_string(index=False))
    print("\n" + "=" * 30, "THEO THUOC, doi chung")
    TD = pd.DataFrame([dict(thuoc=ab, **do(d)) for ab, d in T[T.tap == "doi_chung"].groupby("thuoc")])
    print(TD[cot].to_string(index=False))

    m = so
    kq = {}
    kq["HAL1"] = (m["moi_sot_R"] <= 0.05, f"R bo sot {m['moi_sot_so_R']}/{m['moi_khang']} = {so_vn(m['moi_sot_R'])}, vach 0,05")
    fr = TT[TT.thuoc == "sulfisoxazole"].iloc[0]
    kq["HAL2"] = (fr.sot_R <= 0.05, f"R bo sot sulfisoxazole {fr.sot_so_R}/{fr.khang} = {so_vn(fr.sot_R)}, vach 0,05")
    kq["HAL3"] = (m["moi_sot_so_R"] > 49, f"R bo sot {m['moi_sot_so_R']} ca so voi quy tac 49")
    kq["HAL4"] = (m["moi_sot_ghep"] <= 0.0150, f"ghep bo sot {m['moi_sot_so_ghep']}/{m['moi_khang']} = {so_vn(m['moi_sot_ghep'])}, vach 0,0150")
    kq["HAL5"] = (m["moi_mat_chac"] <= 0.02, f"mat chac {m['moi_mat_chac_so']}/{m['moi_n']} = {so_vn(m['moi_mat_chac'])}, vach 0,02")
    if m["moi_bat_them"] == 0:
        kq["HAL6"] = (None if m["moi_mat_chac_so"] == 0 else False, "khong bat them ca nao")
    else:
        kq["HAL6"] = (m["moi_gia"] <= 10, f"gia {m['moi_mat_chac_so']}/{m['moi_bat_them']} = {so_vn(m['moi_gia'], 2)} loi goi moi ca, vach 10")
    kq["HAL7"] = (bool(TT.troi.all()), f"troi o {int(TT.troi.sum())} tren {len(TT)} thuoc; gia tren ca nhay lon nhat {so_vn(TT.gia_nhay.max())}")
    kq["HAL8"] = (bool(TS.troi.all()), f"troi o {int(TS.troi.sum())} tren {len(TS)} nhom; gia tren ca nhay lon nhat {so_vn(TS.gia_nhay.max())} ({TS.loc[TS.gia_nhay.idxmax(), 'nhom']})")
    kq["HAL9"] = (m["moi_sot_so_ghep"] < m["moi_sot_so_S"], f"ghep {m['moi_sot_so_ghep']} so voi S {m['moi_sot_so_S']}")
    kq["HAL10"] = (m["doi_chung_sot_ghep"] <= 0.03, f"doi chung ghep bo sot {m['doi_chung_sot_so_ghep']}/{m['doi_chung_khang']} = {so_vn(m['doi_chung_sot_ghep'])}, vach 0,03")
    kq["HAL11"] = (m["moi_sot_S"] <= 0.05, f"S bo sot {m['moi_sot_so_S']}/{m['moi_khang']} = {so_vn(m['moi_sot_S'])}, vach 0,05")

    print("\n" + "=" * 30, "CHAM DU DOAN")
    L = []
    for pid, (ok, note) in kq.items():
        out = "khong_phai_phep_thu" if ok is None else ("dat" if ok else "truot")
        print(f"  {pid:5s} tin {TIN[pid]:3d}  {out:20s} {note}")
        L.append(dict(round="HAL", pred_id=pid, night=91, confidence=TIN[pid], outcome=out,
                      prereg_file=PRE, outcome_source=SRC, note=note))
    LD = pd.DataFrame(L)
    LD.to_csv(OUT / "ledger_rows.csv", index=False)
    thu = LD[LD.outcome != "khong_phai_phep_thu"]
    print(f"\n  {int((thu.outcome == 'dat').sum())} dat, {int((thu.outcome == 'truot').sum())} truot, "
          f"{int((LD.outcome == 'khong_phai_phep_thu').sum())} khong phai phep thu; du kien sai "
          f"{so_vn(sum(1 - TIN[p] / 100 for p in thu.pred_id), 2)}")

    print("\n" + "=" * 30, "QUY TAC DOC")
    ok = {p: kq[p][0] for p in kq}
    if ok["HAL4"] and ok["HAL5"] and ok["HAL6"] and ok["HAL7"]:
        v = "CHUYEN DUOC"
    elif ok["HAL5"] and ok["HAL6"]:
        v = "CHUYEN DUOC MOT PHAN"
    else:
        v = "KHONG CHUYEN DUOC"
    print(f"  phep ghep: {v}")
    so["ket_luan"] = v
    bt = TT.set_index("thuoc").bat_them
    print("  ca bat them theo thuoc:", bt.to_dict())
    if bt.sum() > 0 and bt.max() > bt.sum() / 2:
        print(f"  LOI ICH TAP TRUNG: {bt.idxmax()} chiem {bt.max()} tren {bt.sum()} ca bat them")
    print(f"  HAL3 {'dat: ngoai cohort, duong ong mot minh bo sot nhieu hon quy tac mot minh' if ok['HAL3'] else 'truot'}")

    print("\n" + "=" * 30, "PHU, KHONG CHOT TRUOC (gan nhan sau)")
    cx = Tm[Tm.kind == 0]
    C = cx.groupby(["nhom", "thuoc"]).agg(n=("phu_R", "size"), phu_R=("phu_R", "mean"), phu_S=("phu_S", "mean"),
                                         rong_R=("rong_R", "mean"))
    C = C[C.n >= 20]
    so.update(phu_o=len(C), phu_R_tb=C.phu_R.mean(), phu_S_tb=C.phu_S.mean())
    print(f"  do phu hai phia, o >= 20 do chinh xac, bay thuoc: {len(C)} o, R {so_vn(C.phu_R.mean())}, "
          f"S {so_vn(C.phu_S.mean())}")
    print(C.groupby("thuoc")[["phu_R", "phu_S"]].mean().round(4).to_string())
    # ca bo sot cua R ma phep ghep bat, va ca phep ghep van bo sot
    y = Tm.khang == 1
    bat = Tm[y & (Tm.chac_R == 1) & (Tm.chac_ghep == 0)]
    con = Tm[y & (Tm.chac_ghep == 1)]
    print(f"\n  ca R bo sot ma phep ghep bat ({len(bat)}), theo thuoc va nhom:")
    print(bat.groupby(["thuoc", "nhom"]).size().to_string())
    print(f"\n  ca phep ghep van bo sot ({len(con)}), theo thuoc va nhom:")
    print(con.groupby(["thuoc", "nhom"]).size().to_string())
    kn = Tm[y & (Tm.mang_allele == 0)]
    print(f"\n  ca khang khong mang allele: {len(kn)}; R bat duoc {int((kn.chac_R == 0).sum())}, "
          f"R bo sot {int((kn.chac_R == 1).sum())}")
    so.update(khong_mang=len(kn), khong_mang_R_bat=int((kn.chac_R == 0).sum()))
    pd.Series(so).to_csv(OUT / "hal_cham_so.csv", header=["gia_tri"])
    print(f"\n  da ghi hal_cham_so.csv, ledger_rows.csv ({len(LD)} dong)")


if __name__ == "__main__":
    main()
