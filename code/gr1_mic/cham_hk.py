"""Cham sau du doan cua dot HK theo dung tien dang ky.

A = ngau nhien (conformal chuan), B = cheo theo dong (gop diem lech tu nhieu dong),
C = mot dong (lay tu dot HJ).
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DANH = 0.90


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hk_theo_o.csv")
    J = pd.read_csv(ROOT / "results/mic_hieu_chuan_dong_20270129/hj_theo_o.csv")
    J = J[J.nhanh == "dong"]
    pd.set_option("display.width", 230)

    def gop(d, c, w="n_te"):
        return (d[c] * d[w]).groupby(d.thuoc).sum() / d.groupby("thuoc")[w].sum()

    dem = F.groupby(["thuoc", "nhanh"]).size().unstack(fill_value=0)
    ok = [a for a in dem.index
          if dem.loc[a].get("cheo", 0) >= 5 and dem.loc[a].get("ngau_nhien", 0) >= 5
          and (J.thuoc == a).sum() >= 5]
    F = F[F.thuoc.isin(ok)]
    J = J[J.thuoc.isin(ok)]
    B = F[F.nhanh == "cheo"]
    A = F[F.nhanh == "ngau_nhien"]
    T = pd.DataFrame({
        "phu_A": gop(A, "phu"), "phu_B": gop(B, "phu"), "phu_C": gop(J, "phu"),
        "rong_A": gop(A, "rong"), "rong_B": gop(B, "rong"),
        "q_A": A.groupby("thuoc").q.mean(), "q_B": B.groupby("thuoc").q.mean(),
    })
    T["B_tru_C"] = T.phu_B - T.phu_C
    T["B_tru_A"] = T.phu_B - T.phu_A
    T = T.sort_values("B_tru_A", ascending=False)
    print("=== Do phu ba nhanh (A ngau nhien, B cheo theo dong, C mot dong) ===")
    print(T.round(4).to_string())
    T.to_csv(out / "hk_theo_thuoc.csv")
    n = len(T)
    print(f"\n=== CHAM DU DOAN ({n} thuoc dat) ===")
    a = int((T.B_tru_C > 0).sum())
    print(f"HK1 B hon C (mot dong) ve do phu: {a} / {n} -> {'DAT' if a >= 8 else 'TRUOT'} (can 8)")
    print(f"     trung binh {T.B_tru_C.mean():+.4f}")
    b = int((T.phu_B.sub(DANH).abs() <= 0.03).sum())
    bA = int((T.phu_A.sub(DANH).abs() <= 0.03).sum())
    bC = int((T.phu_C.sub(DANH).abs() <= 0.03).sum())
    print(f"HK2 B dat tu 7 thuoc trong 0,03 quanh 0,90: {b} / {n} -> "
          f"{'DAT' if b >= 7 else 'TRUOT'}   [A: {bA}, C: {bC}]")
    c = int((T.B_tru_A > 0).sum())
    print(f"HK3 B hon A (ngau nhien) ve do phu: {c} / {n} -> {'DAT' if c >= 6 else 'TRUOT'} (can 6)")
    print(f"     trung binh {T.B_tru_A.mean():+.4f}")
    d = int((T.q_B > T.q_A).sum())
    print(f"HK4 nguong cua B LON hon cua A: {d} / {n} -> {'DAT' if d >= 8 else 'TRUOT'} (can 8)")
    e = int((T.rong_B > T.rong_A).sum())
    print(f"HK5 be rong cua B LON hon cua A: {e} / {n} -> {'DAT' if e >= 8 else 'TRUOT'} (can 8)")
    print(f"     muc tang trung binh {(T.rong_B - T.rong_A).mean():+.4f}")
    K = B[(B.thuoc == "nalidixic acid") & (B.cham == "Kentucky")]
    if len(K) and K.n_te.iloc[0] >= 20:
        v = float(K.phu.iloc[0])
        print(f"HK6 fold Kentucky cua nalidixic acid VAN duoi 0,87: {v:.4f} -> "
              f"{'DAT' if v < 0.87 else 'TRUOT'} (HI 0,465 | HJ 0,668)")
    else:
        print("HK6 KHONG PHAI PHEP THU: o Kentucky khong du 20 quan sat")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_cheo_dong_20270130")
    main(ap.parse_args())
