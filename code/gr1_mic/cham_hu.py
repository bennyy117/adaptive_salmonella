"""Cham sau du doan cua dot HU theo dung tien dang ky."""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
NHANH = ["A", "B", "C"]
CHAC_TOI_THIEU = 0.50
HQ_BO_SOT_CHOT = 0.0852                                 # chot chan cua dot HQ, de so
HQ_GIA_CHAC = 0.0292                                    # gia cua chot chan ay, diem phan tram


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hu_theo_o.csv")

    def gop(c, w):
        if c not in F.columns:
            return pd.Series(dtype=float)
        gg = F[F[c].notna() & F[w].notna()]
        if not len(gg):
            return pd.Series(dtype=float)
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()

    # Chi so phai lay tu TOAN BO thuoc, khong lay tu cot bo_sot, neu khong moi phep so DO PHU bi
    # cat ve chi nhung thuoc co nguong CLSI va du ca khang. Day la dung loi da sua o cham_hs.py.
    T = pd.DataFrame(index=pd.Index(sorted(F.thuoc.unique()), name="thuoc"))
    for n in NHANH:
        T[f"bo_sot_{n}"] = gop(f"bo_sot_{n}", "n_khang")
    for n in NHANH:
        T[f"chac_{n}"] = gop(f"ti_chac_{n}", "n_te")
        T[f"phu_{n}"] = gop(f"phu_{n}", "n_te")
        T[f"vo_dung_{n}"] = gop(f"vo_dung_{n}", "n_te")
    T["n_khang"] = F.groupby("thuoc").n_khang.sum()
    T["suy_bien_B"] = F.groupby("thuoc").suy_bien_B.max()
    T["suy_bien_C"] = F.groupby("thuoc").suy_bien_C.max()
    T.to_csv(out / "hu_theo_thuoc.csv")
    print("=== Ba nhanh, in ca ba ===")
    print(T[[f"bo_sot_{n}" for n in NHANH] + [f"phu_{n}" for n in NHANH]
            + ["n_khang"]].round(4).to_string())
    print("\n=== Ti le dam quyet va ti le vo dung ===")
    print(T[[f"chac_{n}" for n in NHANH] + [f"vo_dung_{n}" for n in NHANH]].round(4).to_string())
    print("\n=== Nhom suy bien (duoi 10 diem hieu chuan) ===")
    print(T[["suy_bien_B", "suy_bien_C"]].to_string())

    # --- QUY TAC DOC: nhat quan trong voi dot HQ ---
    Q = pd.read_csv(ROOT / "results/mic_ghep_20270205/hq_theo_thuoc.csv", index_col=0)
    i = T.index.intersection(Q.index)
    d = (T.loc[i, "bo_sot_A"] - Q.loc[i, "bo_sot_A"]).abs().dropna()
    print(f"\nNHAT QUAN nhanh A voi dot HQ tren {len(d)} thuoc: lech lon nhat "
          f"{d.max() if len(d) else float('nan'):.4f}"
          f"  -> {'KHOP' if (len(d) and d.max() <= 0.01) else 'LECH, NGHI CAI DAT'}")

    # --- chan nghiem suy bien ---
    du = T[T.bo_sot_A.notna() & (T.n_khang >= 20)].copy()
    for n in NHANH:
        bad = du.index[du[f"chac_{n}"] < CHAC_TOI_THIEU]
        if len(bad):
            print(f"  chan nghiem: nhanh {n} bi loai o {list(bad)}")
            du.loc[bad, f"bo_sot_{n}"] = np.nan
    du = du[du[[f"bo_sot_{n}" for n in NHANH]].notna().all(axis=1)]
    n_du = len(du)
    print(f"  con {n_du} thuoc du CA BA nhanh")

    print("\n=== CHAM DU DOAN ===")
    if n_du < 4:
        for k in ["HU1", "HU4", "HU5"]:
            print(f"{k} KHONG PHAI PHEP THU (can tu 4 thuoc du dieu kien, co {n_du})")
    else:
        a1 = int((du.bo_sot_C < du.bo_sot_A).sum())
        print(f"HU1 C giam bo sot so voi A tren tu 4 thuoc: {a1} / {n_du} -> "
              f"{'DAT' if a1 >= 4 else 'TRUOT'}")
        print(f"     trung binh: A {du.bo_sot_A.mean():.4f}  B {du.bo_sot_B.mean():.4f}  "
              f"C {du.bo_sot_C.mean():.4f}")
        print(f"HU4 C van cao hon chot chan cua HQ ({HQ_BO_SOT_CHOT:.4f}): "
              f"{du.bo_sot_C.mean():.4f} -> "
              f"{'DAT' if du.bo_sot_C.mean() > HQ_BO_SOT_CHOT else 'TRUOT'}")
        gia = du.chac_A.mean() - du.chac_C.mean()
        print(f"HU5 C lam tut dam quyet it hon {HQ_GIA_CHAC:.4f}: tut {gia:+.4f} -> "
              f"{'DAT' if gia < HQ_GIA_CHAC else 'TRUOT'}")

    nb = int(T.suy_bien_B.notna().sum())
    if nb < 8:
        print(f"HU2 KHONG PHAI PHEP THU (can tu 8 thuoc chay duoc nhanh B, co {nb})")
    else:
        a2 = int((T.suy_bien_B > 0).sum())
        print(f"HU2 nhanh B co nhom suy bien tren tu 6 thuoc: {a2} / {nb} -> "
              f"{'DAT' if a2 >= 6 else 'TRUOT'}")

    mp = T.phu_A.notna() & T.phu_C.notna()
    if int(mp.sum()) < 8:
        print(f"HU3 KHONG PHAI PHEP THU (can tu 8 thuoc, co {int(mp.sum())})")
        print(f"HU6 KHONG PHAI PHEP THU (can tu 8 thuoc, co {int(mp.sum())})")
    else:
        dd = float((T.phu_C[mp] - T.phu_A[mp]).abs().mean())
        print(f"HU3 do phu chung cua C trong vong 0,03 cua A: lech trung binh {dd:.4f} -> "
              f"{'DAT' if dd <= 0.03 else 'TRUOT'}")
        print(f"     trung binh do phu: A {T.phu_A[mp].mean():.4f}  B {T.phu_B[mp].mean():.4f}  "
              f"C {T.phu_C[mp].mean():.4f}")
        a6 = int((T.phu_C[mp] < 0.90).sum())
        print(f"HU6 do phu chung cua C van duoi 0,90 tren tu 5 thuoc: {a6} / {int(mp.sum())} -> "
              f"{'DAT' if a6 >= 5 else 'TRUOT'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_theo_nhan_20270208")
    main(ap.parse_args())
