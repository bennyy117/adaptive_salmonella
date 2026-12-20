"""Cham sau du doan cua dot HJ theo dung tien dang ky.

So sanh la nhanh "dong" (hieu chuan tren MOT serovar giu lai) tru nhanh "tron" (tap hieu chuan cung
kich thuoc nhung rut ngau nhien tu moi serovar khong duoc cham). Hai nhanh cung co tap huan luyen,
nen hieu giua chung chi do CACH HIEU CHUAN.
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
DANH = 0.90


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hj_theo_o.csv")
    pd.set_option("display.width", 220)
    # moi thuoc phai co tu 5 o dung duoc o CA HAI nhanh
    dem = F.groupby(["thuoc", "nhanh"]).size().unstack(fill_value=0)
    ok = dem[(dem.get("dong", 0) >= 5) & (dem.get("tron", 0) >= 5)].index
    F = F[F.thuoc.isin(ok)]

    def gop(nh, c):
        g = F[F.nhanh == nh]
        return (g[c] * g.n_te).groupby(g.thuoc).sum() / g.groupby("thuoc").n_te.sum()

    T = pd.DataFrame({"phu_dong": gop("dong", "phu"), "phu_tron": gop("tron", "phu"),
                      "rong_dong": gop("dong", "rong"), "rong_tron": gop("tron", "rong")})
    T["d_phu"] = T.phu_dong - T.phu_tron
    T["d_rong"] = T.rong_dong - T.rong_tron
    T = T.sort_values("d_phu", ascending=False)
    print("=== Hieu chuan theo DONG so voi hieu chuan TRON, cung co tap huan luyen ===")
    print(T.round(4).to_string())
    T.to_csv(out / "hj_theo_thuoc.csv")
    n = len(T)
    print(f"\n=== CHAM DU DOAN ({n} thuoc dat) ===")

    a = int((T.d_phu > 0).sum())
    print(f"HJ1 hieu chuan theo dong NANG do phu: {a} / {n} -> {'DAT' if a >= 8 else 'TRUOT'} (can 8)")
    print(f"     muc nang trung binh {T.d_phu.mean():+.4f}")
    if "nalidixic acid" in T.index:
        v = float(T.loc["nalidixic acid", "phu_dong"])
        print(f"HJ2 nalidixic acid len tu 0,87: {v:.4f} -> {'DAT' if v >= 0.87 else 'TRUOT'} "
              f"(dot HI chia theo dong: 0,7744)")
    else:
        print("HJ2 KHONG PHAI PHEP THU: nalidixic acid khong dat quy tac rong")
    c = int((T.phu_dong.sub(DANH).abs() <= 0.03).sum())
    c0 = int((T.phu_tron.sub(DANH).abs() <= 0.03).sum())
    print(f"HJ3 so thuoc trong 0,03 quanh 0,90: {c} / {n} -> {'DAT' if c >= 7 else 'TRUOT'} (can 7)"
          f"   [nhanh tron: {c0} / {n}]")
    d = int((T.d_rong > 0).sum())
    print(f"HJ4 be rong TANG: {d} / {n} -> {'DAT' if d >= 8 else 'TRUOT'} (can 8)")
    print(f"     muc tang trung binh {T.d_rong.mean():+.4f}")
    if n >= 3:
        r = spearmanr(T.d_phu, T.d_rong).statistic
        print(f"HJ5 tuong quan hang giua muc nang do phu va muc phinh be rong: {r:+.4f} -> "
              f"{'DAT' if r >= 0.5 else 'TRUOT'} (can tu 0,5)")
    K = F[(F.thuoc == "nalidixic acid") & (F.cham == "Kentucky") & (F.nhanh == "dong")]
    if len(K) and K.n_te.iloc[0] >= 20:
        v = float((K.phu * K.n_te).sum() / K.n_te.sum())
        print(f"HJ6 fold Kentucky cua nalidixic acid VAN duoi 0,87: {v:.4f} -> "
              f"{'DAT' if v < 0.87 else 'TRUOT'} (dot HI: 0,465)")
    else:
        print("HJ6 KHONG PHAI PHEP THU: o Kentucky cua nalidixic acid khong du 20 quan sat")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_hieu_chuan_dong_20270129")
    main(ap.parse_args())
