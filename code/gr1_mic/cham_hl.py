"""Cham sau du doan cua dot HL theo dung tien dang ky."""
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
    F = pd.read_csv(out / "hl_theo_o.csv")
    pd.set_option("display.width", 230)
    dem = F.groupby(["thuoc", "nhanh"]).size().unstack(fill_value=0)
    ok = dem[(dem >= 5).all(axis=1)].index
    F = F[F.thuoc.isin(ok)]

    def gop(nh, c, chi_co_tan=False):
        g = F[F.nhanh == nh]
        if chi_co_tan:
            g = g[g[c].notna()]
        if not len(g):
            return pd.Series(dtype=float)
        return (g[c] * g.n_te).groupby(g.thuoc).sum() / g.groupby("thuoc").n_te.sum()

    T = pd.DataFrame({
        "phu_A": gop("mot_nguong", "phu"), "phu_B": gop("mondrian", "phu"),
        "phu_C": gop("chuan_hoa", "phu"),
        "rong_A": gop("mot_nguong", "rong"), "rong_C": gop("chuan_hoa", "rong"),
        "tan_A": gop("mot_nguong", "tan", True), "tan_B": gop("mondrian", "tan", True),
        "te_A": gop("mot_nguong", "te_nhat", True), "te_B": gop("mondrian", "te_nhat", True),
        "tq_A": gop("mot_nguong", "tq_rong_kho", True),
        "tq_C": gop("chuan_hoa", "tq_rong_kho", True),
    })
    T = T.sort_values("tan_A", ascending=False)
    print("=== Ba nhanh: A mot nguong, B Mondrian, C chuan hoa ===")
    print(T.round(4).to_string())
    T.to_csv(out / "hl_theo_thuoc.csv")
    n = len(T)
    print(f"\n=== CHAM DU DOAN ({n} thuoc dat) ===")
    m = T.tan_A.notna() & T.tan_B.notna()
    a = int((T.tan_B[m] < T.tan_A[m]).sum())
    print(f"HL1 B thu hep do TAN cua do phu giua cac nhom: {a} / {int(m.sum())} -> "
          f"{'DAT' if a >= 7 else 'TRUOT'} (can 7)")
    print(f"     do tan trung binh: A {T.tan_A[m].mean():.4f} -> B {T.tan_B[m].mean():.4f}")
    b = int((T.te_B[m] > T.te_A[m]).sum())
    print(f"HL2 nhom TE NHAT duoi B cao hon duoi A: {b} / {int(m.sum())} -> "
          f"{'DAT' if b >= 7 else 'TRUOT'} (can 7)")
    print(f"     nhom te nhat trung binh: A {T.te_A[m].mean():.4f} -> B {T.te_B[m].mean():.4f}")
    c = int((T.rong_C < T.rong_A).sum())
    print(f"HL3 C giam be rong so voi A: {c} / {n} -> {'DAT' if c >= 6 else 'TRUOT'} (can 6)")
    print(f"     be rong trung binh: A {T.rong_A.mean():.4f} -> C {T.rong_C.mean():.4f}")
    d = int((T.phu_B.sub(DANH).abs() <= 0.03).sum())
    dA = int((T.phu_A.sub(DANH).abs() <= 0.03).sum())
    print(f"HL4 do phu CHUNG cua B trong 0,03 quanh 0,90: {d} / {n} -> "
          f"{'DAT' if d >= 7 else 'TRUOT'} (can 7)   [A: {dA}]")
    mm = T.tq_A.notna() & T.tq_C.notna()
    e = int((T.tq_C[mm] > T.tq_A[mm]).sum())
    print(f"HL5 C bam theo do kho hon A: {e} / {int(mm.sum())} -> "
          f"{'DAT' if e >= 8 else 'TRUOT'} (can 8)")
    print(f"     tuong quan be rong voi do kho: A {T.tq_A[mm].mean():+.4f} -> C {T.tq_C[mm].mean():+.4f}")
    K = F[(F.thuoc == "nalidixic acid") & (F.cham == "Kentucky") & (F.nhanh == "mondrian")]
    if len(K) and K.n_te.iloc[0] >= 20:
        v = float(K.phu.iloc[0])
        print(f"HL6 Kentucky o nalidixic acid duoi B van tu 0,87: {v:.4f} -> "
              f"{'DAT' if v >= 0.87 else 'TRUOT'} (HK: 0,918)")
    else:
        print("HL6 KHONG PHAI PHEP THU: o Kentucky khong du 20 quan sat")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_thich_ung_20270131")
    main(ap.parse_args())
