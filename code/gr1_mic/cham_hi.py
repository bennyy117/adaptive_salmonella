"""Cham sau du doan cua dot HI theo dung tien dang ky."""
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
    F = pd.read_csv(out / "hi_theo_fold.csv")
    pd.set_option("display.width", 220)

    def gop(nh, c):
        g = F[F.nhanh == nh]
        return (g[c] * g.n_te).groupby(g.thuoc).sum() / g.groupby("thuoc").n_te.sum()

    T = pd.DataFrame({
        "phu_ngau": gop("ngau_nhien", "phu"), "phu_sero": gop("serovar", "phu"),
        "rong_ngau": gop("ngau_nhien", "rong"), "rong_sero": gop("serovar", "rong"),
        "phu_nen_sero": gop("serovar", "phu_nen"), "rong_nen_sero": gop("serovar", "rong_nen"),
    })
    T["tut"] = T.phu_sero - T.phu_ngau
    T = T.sort_values("tut")
    print("=== Do phu va be rong, theo thuoc ===")
    print(T.round(4).to_string())
    T.to_csv(out / "hi_theo_thuoc.csv")
    n = len(T)
    print(f"\n=== CHAM DU DOAN ({n} thuoc dat) ===")

    a = int((T.phu_ngau.sub(DANH).abs() <= 0.03).sum())
    print(f"HI1 chia ngau nhien, do phu trong 0,03 quanh 0,90: {a} / {n} -> "
          f"{'DAT' if a >= 8 else 'TRUOT'} (can 8)")
    b = int((T.phu_sero < 0.87).sum())
    print(f"HI2 chia serovar, do phu duoi 0,87: {b} / {n} -> {'DAT' if b >= 5 else 'TRUOT'} (can 5)")
    c = int((T.phu_sero < T.phu_ngau).sum())
    print(f"HI3 do phu serovar THAP hon ngau nhien: {c} / {n} -> "
          f"{'DAT' if c >= 8 else 'TRUOT'} (can 8)")
    print(f"     muc tut trung binh {T.tut.mean():+.4f}, tut sau nhat {T.tut.min():+.4f} "
          f"({T.tut.idxmin()})")
    d = int((T.rong_sero < T.rong_nen_sero).sum())
    print(f"HI4 tap phu hop NHO hon tap 0,90 cua M2: {d} / {n} -> "
          f"{'DAT' if d >= 6 else 'TRUOT'} (can 6)")

    G = F[(F.nhanh == "serovar") & F.rong_chua_thay.notna() & F.rong_da_thay.notna()]
    if len(G):
        h = G.groupby("thuoc").apply(
            lambda g: np.average(g.rong_chua_thay - g.rong_da_thay, weights=g.n_te),
            include_groups=False)
        e = int((h > 0).sum())
        print(f"HI5 be rong LON hon o ho so chua thay: {e} / {len(h)} -> "
              f"{'DAT' if e >= 7 else 'TRUOT'} (can 7, {len(h)} thuoc du 10 bo gen)")
    else:
        print("HI5 KHONG PHAI PHEP THU: khong thuoc nao du 10 bo gen mang ho so chua thay")

    S = F[F.nhanh == "serovar"]
    if S.ti_chua_thay.std() > 0:
        r = float(np.corrcoef(S.ti_chua_thay, S.phu - DANH)[0, 1])
        print(f"HI6 tuong quan ti le ho so chua thay voi muc hut do phu, tren {len(S)} o: "
              f"{r:+.4f} -> {'DAT' if r <= -0.4 else 'TRUOT'} (can tu am 0,4)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_phu_hop_20270128")
    main(ap.parse_args())
