"""Cham sau du doan cua dot HAE theo dung tien dang ky."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_co_che_bo_sot_20270219"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 220)
    D = pd.read_csv(OUT / "hae_theo_ca.csv")
    W = D[D.nhanh == "co_trong_so"]
    N = D[D.nhanh == "nen"]
    K = W[W.khang == 1]
    print(f"=== {W.thuoc.nunique()} thuoc, {len(W)} ca cham, {len(K)} ca that su khang ===\n")

    print("=== BANG DAY DU: bon o moi thuoc, nhanh co trong so lop ===")
    t = (K.groupby(["thuoc", "mang_co_che"])
         .agg(n_khang=("bo_sot", "size"), n_bo_sot=("bo_sot", "sum")))
    t["ti_le_bo_sot"] = (t.n_bo_sot / t.n_khang).round(4)
    print(t.to_string())
    bs = K[K.bo_sot]
    print(f"\ntong ca bo sot: {len(bs)}, trong do mang co che {int(bs.mang_co_che.sum())}, "
          f"thieu co che {int((1 - bs.mang_co_che).sum())}")

    ty = float(K.mang_co_che.mean())
    print(f"\nNHAT QUAN: ti le ca khang MANG co che, gop bay thuoc: {ty:.4f}; phai trong 0,85 toi 0,97"
          f"  -> {'HOP LY' if 0.85 <= ty <= 0.97 else 'NGOAI KHOANG, NGHI BAN DO THUOC'}")

    print(f"\n=== CHAM DU DOAN ===")
    if len(bs) < 20:
        for k in [f"HAE{i}" for i in range(1, 7)]:
            print(f"{k} KHONG PHAI PHEP THU (can 20 ca bo sot, co {len(bs)})")
        return
    p1 = float(bs.mang_co_che.mean())
    print(f"HAE1 trong ca bo sot, loai CO co che ma bi bo qua chiem tren mot nua: {p1:.4f} -> "
          f"{'DAT' if p1 > 0.50 else 'TRUOT'}  (tin 75, em du doan CHINH MINH sai)")

    def theo(ab):
        b = bs[bs.thuoc == ab]
        return len(b), (float(b.mang_co_che.mean()) if len(b) else np.nan)
    nc, pc = theo("chloramphenicol")
    nn, pn = theo("nalidixic acid")
    if nc < 10:
        print(f"HAE2 KHONG PHAI PHEP THU (chloramphenicol chi co {nc} ca bo sot)")
    else:
        print(f"HAE2 chloramphenicol, tren 90 phan tram ca bo sot MANG co che: {pc:.4f} -> "
              f"{'DAT' if pc > 0.90 else 'TRUOT'}")
    if nc < 10 or nn < 10:
        print(f"HAE3 KHONG PHAI PHEP THU (chl {nc} ca, nal {nn} ca bo sot)")
    else:
        print(f"HAE3 nalidixic THIEU co che nhieu hon chloramphenicol: {1 - pn:.4f} vs {1 - pc:.4f}"
              f" -> {'DAT' if (1 - pn) > (1 - pc) else 'TRUOT'}")
    km = K[K.mang_co_che == 1]
    kt = K[K.mang_co_che == 0]
    rm = float(km.bo_sot.mean()) if len(km) else np.nan
    rt = float(kt.bo_sot.mean()) if len(kt) else np.nan
    print(f"HAE4 ti le bo sot trong nhom MANG co che tu 0,10: {rm:.4f} -> "
          f"{'DAT' if rm >= 0.10 else 'TRUOT'}  (n {len(km)})")
    if len(kt) < 15:
        print(f"HAE5 KHONG PHAI PHEP THU (nhom thieu co che chi {len(kt)} ca khang)")
        print(f"HAE6 KHONG PHAI PHEP THU (nhom thieu co che chi {len(kt)} ca khang)")
    else:
        print(f"HAE5 ti le bo sot nhom THIEU cao hon nhom MANG: {rt:.4f} vs {rm:.4f} -> "
              f"{'DAT' if rt > rm else 'TRUOT'}  (n thieu {len(kt)})")
        KN = N[N.khang == 1]
        nm = float(KN[KN.mang_co_che == 1].bo_sot.mean())
        nt = float(KN[KN.mang_co_che == 0].bo_sot.mean())
        dm, dt = nm - rm, nt - rt
        print(f"HAE6 trong so lop ha bo sot o nhom MANG nhieu hon o nhom THIEU: "
              f"{dm:+.4f} vs {dt:+.4f} -> {'DAT' if dm > dt else 'TRUOT'}")
        print(f"     (nen: mang {nm:.4f}, thieu {nt:.4f})")
    t.to_csv(OUT / "hae_gop.csv")
    print(f"\nda ghi {OUT / 'hae_gop.csv'}")


if __name__ == "__main__":
    main()
