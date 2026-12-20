"""Cham sau du doan cua dot HQ theo dung tien dang ky."""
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
    F = pd.read_csv(out / "hq_theo_o.csv")
    pd.set_option("display.width", 240)

    def gop(c, w="n_te"):
        if c not in F.columns:
            return pd.Series(dtype=float)
        g = F[F[c].notna()]
        if not len(g):
            return pd.Series(dtype=float)
        return (g[c] * g[w]).groupby(g.thuoc).sum() / g.groupby("thuoc")[w].sum()

    T = pd.DataFrame({
        "phu_A": gop("phu_A"), "phu_B": gop("phu_B"),
        "bo_sot_A": gop("bo_sot_A", "n_khang"), "bo_sot_C": gop("bo_sot_C", "n_khang"),
        "bo_sot_B": gop("bo_sot_B", "n_khang"),
        "chac_A": gop("ti_chac_A"), "chac_C": gop("ti_chac_C"),
        "phu_khang_A": gop("phu_khang_A", "n_khang"),
        "phu_khang_B": gop("phu_khang_B", "n_khang"),
        "n_khang": F.groupby("thuoc").n_khang.sum(),
    })
    T["giam_bo_sot"] = T.bo_sot_A - T.bo_sot_C
    T["gia_ne"] = T.chac_A - T.chac_C
    T = T.sort_values("giam_bo_sot", ascending=False)
    print("=== A nen, B them dac trung, C chot chan o tang quyet dinh ===")
    print(T.round(4).to_string())
    T.to_csv(out / "hq_theo_thuoc.csv")
    m = T[T.bo_sot_A.notna() & T.bo_sot_C.notna()]
    n = len(m)
    print(f"\n=== CHAM DU DOAN ({n} thuoc co tu 20 ca khang) ===")

    def kq(c, bar, mm=n):
        return "khong phai phep thu" if mm < 4 else ("DAT" if c >= bar else "TRUOT")
    if "chloramphenicol" in m.index:
        v = float(m.loc["chloramphenicol", "bo_sot_C"])
        print(f"HQ1 chloramphenicol, bo sot xuong khong qua 0,20: {v:.4f} -> "
              f"{'DAT' if v <= 0.20 else 'TRUOT'} (nen A: "
              f"{float(m.loc['chloramphenicol', 'bo_sot_A']):.4f})")
    else:
        print("HQ1 KHONG PHAI PHEP THU")
    a = int((m.bo_sot_C < m.bo_sot_A).sum())
    print(f"HQ2 C giam ti le bo sot: {a} / {n} -> {kq(a, 4)} (can 4)")
    print(f"     trung binh: A {m.bo_sot_A.mean():.4f} -> C {m.bo_sot_C.mean():.4f}")
    b = int((m.chac_C >= 0.60).sum())
    print(f"HQ3 ti le xep chac nhay cua C van tu 0,60: {b} / {n} -> {kq(b, 4)} (can 4)")
    print(f"     trung binh: A {m.chac_A.mean():.4f} -> C {m.chac_C.mean():.4f}")
    mb = m[m.phu_khang_B.notna() & m.phu_khang_A.notna()]
    c = int((mb.phu_khang_B > mb.phu_khang_A).sum())
    print(f"HQ4 B nang do phu tren ca khang: {c} / {len(mb)} -> {kq(c, 3, len(mb))} (can 3)")
    if "nalidixic acid" in m.index:
        v = float(m.loc["nalidixic acid", "bo_sot_C"])
        print(f"HQ5 nalidixic, bo sot xuong khong qua 0,50: {v:.4f} -> "
              f"{'DAT' if v <= 0.50 else 'TRUOT'} (nen A: "
              f"{float(m.loc['nalidixic acid', 'bo_sot_A']):.4f})")
    else:
        print("HQ5 KHONG PHAI PHEP THU")
    pb = T[T.phu_B.notna()]
    d = int((pb.phu_B.sub(DANH).abs() <= 0.03).sum())
    print(f"HQ6 do phu chung cua B dung danh nghia: {d} / {len(pb)} -> "
          f"{'DAT' if d >= 5 else 'TRUOT'} (can 5)   [A: "
          f"{int((T.phu_A.sub(DANH).abs() <= 0.03).sum())} / {len(T)}]")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_ghep_20270205")
    main(ap.parse_args())
