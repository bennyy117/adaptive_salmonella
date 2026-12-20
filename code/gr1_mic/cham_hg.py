"""Cham sau du doan cua dot HG tu hg_theo_fold.csv.

  /c/Python313/python.exe code/gr1_mic/cham_hg.py --out results/mic_da_thuoc_20270126
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
KHOI = ["amoxicillin/clavulanic acid", "ampicillin", "cefoxitin", "ceftiofur", "ceftriaxone"]


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hg_theo_fold.csv")
    # gop theo thuoc, co trong so theo so bo gen cua fold
    def gop(df, col):
        return (df[col] * df.n).groupby(df.thuoc).sum() / df.groupby("thuoc").n.sum()
    T = pd.DataFrame({
        "EA_A": gop(F, "EA_A"), "EA_B": gop(F, "EA_B"),
        "ll_A": gop(F, "ll_A"), "ll_B": gop(F, "ll_B"),
        "n": F.groupby("thuoc").n.sum(),
    })
    T["d_EA"] = (T.EA_B - T.EA_A).round(4)
    T["d_ll"] = (T.ll_B - T.ll_A).round(4)
    T["trong_khoi"] = T.index.isin(KHOI)
    bien = (F.groupby(["thuoc"]).EA_A.max() - F.groupby(["thuoc"]).EA_A.min())
    T["bien_do_A"] = bien.round(4)
    T.to_csv(out / "hg_theo_thuoc.csv")
    print("=== Theo thuoc (B hoc chung tru A khop rieng) ===")
    print(T[["n", "EA_A", "EA_B", "d_EA", "ll_A", "ll_B", "d_ll", "bien_do_A", "trong_khoi"]]
          .round(4).to_string())

    print("\n=== CHAM DU DOAN ===")
    n = len(T)
    h1 = int((T.d_ll > 0).sum())
    print(f"HG1 B hon A tren log hop ly: {h1} / {n} -> {'DAT' if h1 >= 8 else 'TRUOT'} (can 8)")
    trong = T[T.trong_khoi].d_ll.mean(); ngoai = T[~T.trong_khoi].d_ll.mean()
    print(f"HG2 muc hon trong khoi beta lactam {trong:+.4f} so voi ngoai khoi {ngoai:+.4f} -> "
          f"{'DAT' if trong > ngoai else 'TRUOT'}")
    h3 = float(T.d_EA.mean())
    print(f"HG3 B tru A tren EA chat, trung binh {h3:+.4f} -> {'DAT' if h3 <= 0.01 else 'TRUOT'} "
          f"(can khong qua 0,01)")
    C = pd.read_csv(out / "hg_chon_d.csv")
    hay = int(C.d.mode()[0])
    print(f"HG4 hang d hay duoc chon nhat = {hay} -> {'DAT' if hay <= 3 else 'TRUOT'} (can tu 3 tro xuong)")
    print(f"     d theo fold: {C.set_index('serovar').d.to_dict()}")
    # HG5: chi tinh fold co tu 20 bo gen mang ho hiem
    Fh = F[F.n_hiem >= 20].dropna(subset=["ll_A_hiem", "ll_B_hiem"])
    if len(Fh):
        g = Fh.groupby("thuoc").apply(
            lambda d: ((d.ll_B_hiem * d.n_hiem).sum() - (d.ll_A_hiem * d.n_hiem).sum()) / d.n_hiem.sum(),
            include_groups=False)
        h5 = int((g > 0).sum())
        print(f"HG5 o bo gen mang ho hiem, B hon A o {h5} / {len(g)} thuoc du don vi -> "
              f"{'DAT' if h5 >= 8 else 'TRUOT'} (can 8)")
        print(f"     thuoc du don vi: {len(g)} / {n}; thuoc bi loai: "
              f"{sorted(set(T.index) - set(g.index))}")
        print(f"     muc hon theo thuoc: {g.round(4).to_dict()}")
    else:
        print("HG5 KHONG PHAI PHEP THU: khong fold nao co tu 20 bo gen mang ho hiem")
    h6 = int((T.d_EA.abs() < T.bien_do_A).sum())
    print(f"HG6 hieu EA nho hon bien do tam fold cua A: {h6} / {n} -> "
          f"{'DAT' if h6 >= 10 else 'TRUOT'} (can 10)")
    print("\nda ghi", out / "hg_theo_thuoc.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_da_thuoc_20270126")
    main(ap.parse_args())
