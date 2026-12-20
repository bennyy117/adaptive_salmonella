"""Cham sau du doan cua dot HS theo dung tien dang ky."""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
NHANH = ["A", "B", "C", "D", "E"]
CHAC_TOI_THIEU = 0.50


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hs_theo_o.csv")

    def gop(c, w):
        if c not in F.columns:
            return pd.Series(dtype=float)
        gg = F[F[c].notna() & F[w].notna()]
        if not len(gg):
            return pd.Series(dtype=float)
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()

    # Chi so phai lay tu TOAN BO thuoc. Neu dung bo_sot lam cot dau thi chi so chi con nhung thuoc
    # co nguong CLSI va du ca khang, va moi phep so DO PHU sau do bi cat mat nam thuoc.
    T = pd.DataFrame(index=pd.Index(sorted(F.thuoc.unique()), name="thuoc"))
    for n in NHANH:
        T[f"bo_sot_{n}"] = gop(f"bo_sot_{n}", "n_khang")
    for n in NHANH:
        T[f"chac_{n}"] = gop(f"ti_chac_{n}", "n_te")
        T[f"phu_{n}"] = gop(f"phu_{n}", "n_te")
    T["n_khang"] = F.groupby("thuoc").n_khang.sum()
    T.to_csv(out / "hs_theo_thuoc.csv")
    print("=== Bo sot, nam nhanh, in ca nam ===")
    print(T[[f"bo_sot_{n}" for n in NHANH] + ["n_khang"]].round(4).to_string())
    print("\n=== Ti le dam quyet ===")
    print(T[[f"chac_{n}" for n in NHANH]].round(4).to_string())
    print("\n=== Do phu mot phia ===")
    print(T[[f"phu_{n}" for n in NHANH]].round(4).to_string())

    # --- QUY TAC DOC: nhat quan trong voi dot HQ ---
    Q = pd.read_csv(ROOT / "results/mic_ghep_20270205/hq_theo_thuoc.csv", index_col=0)
    for a, b, ten in [("bo_sot_A", "bo_sot_A", "nhanh A"), ("bo_sot_D", "bo_sot_C", "nhanh D")]:
        i = T.index.intersection(Q.index)
        d = (T.loc[i, a] - Q.loc[i, b]).abs()
        d = d[d.notna()]
        print(f"\nNHAT QUAN {ten} voi dot HQ tren {len(d)} thuoc: lech lon nhat {d.max():.4f}"
              f"  -> {'KHOP' if (len(d) and d.max() <= 0.01) else 'LECH, NGHI CAI DAT'}")

    # --- chan nghiem suy bien ---
    du = T[T.bo_sot_A.notna() & T.bo_sot_D.notna() & (T.n_khang >= 20)].copy()
    loai = {}
    for n in NHANH:
        bad = du.index[du[f"chac_{n}"] < CHAC_TOI_THIEU]
        loai[n] = list(bad)
        if len(bad):
            du.loc[bad, f"bo_sot_{n}"] = np.nan
    print(f"\n=== CHAN NGHIEM SUY BIEN (ti le dam quyet duoi {CHAC_TOI_THIEU}) ===")
    for n in NHANH:
        print(f"  nhanh {n}: loai {loai[n] if loai[n] else 'khong loai thuoc nao'}")
    # So trung binh PHAI so tren cung mot tap thuoc. Neu chan nghiem loai nhanh nay o thuoc nay va
    # nhanh kia o thuoc khac thi trung binh cua hai nhanh tinh tren hai tap khac nhau, va phep so
    # thanh vo nghia. Nen chi giu thuoc nao con DU CA NAM nhanh.
    chung = du[[f"bo_sot_{n}" for n in NHANH]].notna().all(axis=1)
    du = du[chung]
    n_du = len(du)
    print(f"  con {n_du} thuoc du CA NAM nhanh (da bo thuoc nao thieu bat ky nhanh nao)")

    print("\n=== CHAM DU DOAN ===")
    rong = n_du >= 4
    if not rong:
        for k in ["HS1", "HS2", "HS3", "HS4", "HS5"]:
            print(f"{k} KHONG PHAI PHEP THU (can tu 4 thuoc du dieu kien, co {n_du})")
    else:
        m = du.bo_sot_B.notna() & du.bo_sot_A.notna()
        a1 = int((du.bo_sot_B[m] < du.bo_sot_A[m]).sum())
        print(f"HS1 B giam bo sot so voi A tren tu 4 thuoc: {a1} / {int(m.sum())} -> "
              f"{'DAT' if a1 >= 4 else 'TRUOT'}")
        print(f"     trung binh: A {du.bo_sot_A.mean():.4f}  B {du.bo_sot_B.mean():.4f}  "
              f"C {du.bo_sot_C.mean():.4f}  D {du.bo_sot_D.mean():.4f}  E {du.bo_sot_E.mean():.4f}")
        tot = min(du.bo_sot_B.mean(), du.bo_sot_C.mean())
        print(f"HS2 cai tot hon trong B, C VAN cao hon D: {tot:.4f} vs D {du.bo_sot_D.mean():.4f} -> "
              f"{'DAT' if tot > du.bo_sot_D.mean() else 'TRUOT'}")
        print(f"HS3 dam quyet cua B thap hon cua D: {du.chac_B.mean():.4f} vs "
              f"{du.chac_D.mean():.4f} -> {'DAT' if du.chac_B.mean() < du.chac_D.mean() else 'TRUOT'}")
        print(f"HS4 C hon B ve bo sot: {du.bo_sot_C.mean():.4f} vs {du.bo_sot_B.mean():.4f} -> "
              f"{'DAT' if du.bo_sot_C.mean() < du.bo_sot_B.mean() else 'TRUOT'}")
        ch = du.bo_sot_D.mean() - du.bo_sot_E.mean()
        print(f"HS5 E hon D it nhat 0,02: muc hon {ch:+.4f} -> {'DAT' if ch >= 0.02 else 'TRUOT'}")

    mp = T.phu_A.notna() & T.phu_B.notna()
    if int(mp.sum()) < 8:
        print(f"HS6 KHONG PHAI PHEP THU (can tu 8 thuoc co do phu ca A lan B, co {int(mp.sum())})")
    else:
        a6 = int((T.phu_B[mp] < T.phu_A[mp]).sum())
        print(f"HS6 doi ham muc tieu lam hong do phu tren tu 6 thuoc: {a6} / {int(mp.sum())} -> "
              f"{'DAT' if a6 >= 6 else 'TRUOT'}")
        print(f"     trung binh do phu: A {T.phu_A[mp].mean():.4f}  B {T.phu_B[mp].mean():.4f}  "
              f"C {T.phu_C[mp].mean():.4f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_doi_muc_tieu_20270207")
    main(ap.parse_args())
