"""Dot HAL, buoc 2: dem kha thi DUNG dai luong, TRUOC khi chot truoc. Khong khop mo hinh nao.

Nhan khang dung: hah_kha_thi.nhan_khang(t, kind, rmin, "kiem_duyet").
Mang allele: hal_allele_bo_gen_B.csv (bien the B, chon theo QUY_TAC_ALLELE_HAL.md).
Tap test giong het dot HAG: hag_mic_sach.csv, bo bo gen trong cohort goc va bo gen trung biosample,
10 nhom serovar moi va 3 nhom doi chung.

Con so cua quy tac allele MOT MINH (bo sot, dam quyet) duoc xac dinh hoan toan boi phep dem nay, nen
KHONG phai phep thu.

  /c/Python313/python.exe code/gr1_mic/hal_dem.py > results/mic_ghep_ngoai_20270222/hal_dem.txt
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                      # noqa: E402
import hag_chay as HC                                    # noqa: E402
import hah_kha_thi as HH                                 # noqa: E402
import hal_allele as AL                                  # noqa: E402

OUT = ROOT / "results/mic_ghep_ngoai_20270222"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
BAY = [a for a in H.CLSI if a in AL.MA]                  # bay thuoc nghien cuu co nguong CLSI


def du_lieu_test():
    M = pd.read_csv(HAG / "hag_mic_sach.csv", dtype={"genome_id": str, "sign": str})
    for c in ["trong_cohort_raw", "trung_biosample", "serovar_tam"]:
        M[c] = M[c].astype(str) == "True"
    M = M[~M.trong_cohort_raw & ~M.trung_biosample & M.antibiotic.isin(BAY)].copy()
    moi = (~M.serovar_tam) & M.nhom.isin(HC.MOI)
    dc = M.serovar_tam & M.nhom.isin(HC.DOI_CHUNG)
    M["tap"] = np.where(moi, "moi", np.where(dc, "doi_chung", ""))
    M = M[M.tap != ""].copy()
    M["sign"] = M.sign.fillna("=")
    M["kind"] = HC.kieu(M.sign.values)
    return M


def gan_nhan(M):
    M = M.copy()
    rmin = M.antibiotic.map(lambda a: H.CLSI[a][1]).values
    smax = M.antibiotic.map(lambda a: H.CLSI[a][0]).values
    M["khang"] = HH.nhan_khang(M.t.values, M.kind.values, rmin, "kiem_duyet")
    M["khang_cu"] = HH.nhan_khang(M.t.values, M.kind.values, rmin, "quy_uoc")
    M["log2_S"] = np.log2(smax)
    A = pd.read_csv(OUT / "hal_allele_bo_gen_B.csv", dtype={"genome_id": str}).set_index("genome_id")
    ma = M.antibiotic.map(AL.MA).values
    M["mang_allele"] = [int(A.at[g, c]) if g in A.index else -1 for g, c in zip(M.genome_id, ma)]
    return M


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    print("bay thuoc:", BAY)
    M = gan_nhan(du_lieu_test())
    print("bo gen test thieu sp_gene (mang_allele = -1):", int((M.mang_allele < 0).sum()))
    M = M[M.mang_allele >= 0]
    o = []
    for (tap, ab), d in M.groupby(["tap", "antibiotic"]):
        y, a = d.khang.values, d.mang_allele.values
        o.append(dict(tap=tap, thuoc=ab, n=len(d), n_cx=int((d.kind == 0).sum()),
                      khang_dung=int(y.sum()), khang_cu=int(d.khang_cu.sum()),
                      them_do_sua=int(y.sum() - d.khang_cu.sum()), mang=int(a.sum()),
                      khang_mang=int((y & a).sum()), khang_khong_mang=int((y & (1 - a)).sum()),
                      quy_tac_chac=int((a == 0).sum())))
    T = pd.DataFrame(o)
    T.to_csv(OUT / "hal_kha_thi.csv", index=False)
    print("\n=== theo tap va thuoc (nhan dung) ===")
    print(T.to_string(index=False))
    for tap in ["moi", "doi_chung"]:
        d = T[T.tap == tap]
        n, k, km, ch = d.n.sum(), d.khang_dung.sum(), d.khang_khong_mang.sum(), d.quy_tac_chac.sum()
        print(f"\n[{tap}] quan sat {n}, khang dung {k} (cu {d.khang_cu.sum()}), khang khong mang "
              f"allele {km}; QUY TAC MOT MINH: bo sot {km}/{k} = {km / k:.4f}, dam quyet {ch}/{n} = "
              f"{ch / n:.4f}  (da biet, KHONG phai phep thu)")
    print("\n=== serovar moi x thuoc: khang dung / khang khong mang allele ===")
    Mm = M[M.tap == "moi"]
    P = Mm.groupby(["nhom", "antibiotic"]).apply(
        lambda d: f"{int(d.khang.sum())}/{int((d.khang & (1 - d.mang_allele)).sum())}",
        include_groups=False).unstack()
    print(P.to_string())
    print("\n=== serovar moi: tong khang dung, khang khong mang ===")
    S = Mm.groupby("nhom").apply(lambda d: pd.Series(dict(
        n=len(d), khang=int(d.khang.sum()), khong_mang=int((d.khang & (1 - d.mang_allele)).sum()))),
        include_groups=False)
    print(S.to_string())
    print("\n=== o do phu kha thi (>= 20 quan sat do chinh xac), bay thuoc ===")
    C = Mm[Mm.kind == 0].groupby(["nhom", "antibiotic"]).size()
    print(f"o hop le {int((C >= 20).sum())}, quan sat do chinh xac trong o hop le {int(C[C >= 20].sum())}")
    # tap huan luyen cohort voi nhan dung
    lab, _ = HC.huan_luyen(None)
    print("\n=== tap huan luyen cohort (8 serovar), nhan dung va cu ===")
    for ab in BAY:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id")
        kind = HC.kieu(g.sign.values)
        y = HH.nhan_khang(g.t.values, kind, H.CLSI[ab][1], "kiem_duyet")
        y0 = HH.nhan_khang(g.t.values, kind, H.CLSI[ab][1], "quy_uoc")
        print(f"  {ab:28s} n {len(g):5d}  khang dung {int(y.sum()):4d}  cu {int(y0.sum()):4d}")
    M.to_csv(OUT / "hal_test_nhan.csv", index=False)
    print(f"\nda ghi hal_kha_thi.csv va hal_test_nhan.csv ({len(M)} dong)")


if __name__ == "__main__":
    main()
