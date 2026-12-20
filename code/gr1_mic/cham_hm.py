"""Cham sau du doan cua dot HM theo dung tien dang ky."""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hm_theo_o.csv")
    pd.set_option("display.width", 240)

    def gop(c, w="n_te", d=None):
        g = F if d is None else d
        g = g[g[c].notna()]
        if not len(g):
            return pd.Series(dtype=float)
        return (g[c] * g[w]).groupby(g.thuoc).sum() / g.groupby("thuoc")[w].sum()

    ok = [a for a, g in F.groupby("thuoc")
          if g.n_te.sum() >= 200 and g.n_khang.sum() >= 10 and g.n_nhay.sum() >= 10
          and len(g) >= 4]
    F = F[F.thuoc.isin(ok)]
    T = pd.DataFrame({
        "sai_nen": gop("sai_nen"), "sai_chac": gop("sai_chac_cheo"),
        "ti_chac": gop("ti_chac_cheo"), "sai_chac_chuan": gop("sai_chac_chuan"),
        "vme_nen": gop("vme_nen"), "vme_chac": gop("vme_chac_cheo"),
        "sat_chac": gop("sat_chac_cheo"), "sat_kchac": gop("sat_khong_chac_cheo"),
        "n_khang": F.groupby("thuoc").n_khang.sum(),
        "n_tg": F.groupby("thuoc").n_trung_gian.sum(),
    })
    T["giam_sai"] = T.sai_nen - T.sai_chac
    T = T.sort_values("giam_sai", ascending=False)
    print("=== Quyet dinh nhay hay khang: nen diem so voi nhom CHAC cua tap ===")
    print(T.round(4).to_string())
    T.to_csv(out / "hm_theo_thuoc.csv")
    n = len(T)
    print(f"\n=== CHAM DU DOAN ({n} thuoc dat) ===")
    if n < 4:
        print(f"QUY TAC RONG DA CHOT TRUOC: duoi 4 thuoc dat thi MOI du doan la")
        print(f"KHONG PHAI PHEP THU. Chi {n} thuoc dat, nen HM1 toi HM6 khong duoc cham.")
        print(f"Phan duoi day la MO TA, khong tinh diem.\n")
    MOTA = n < 4

    def kq(c):
        return "mo ta" if MOTA else ("DAT" if c else "TRUOT")
    a = int((T.sai_chac < T.sai_nen).sum())
    print(f"HM1 ti le sai trong nhom CHAC thap hon nen diem: {a} / {n} -> "
          f"{kq(a >= 6)} (can 6)")
    print(f"     trung binh: nen {T.sai_nen.mean():.4f} -> chac {T.sai_chac.mean():.4f}")
    b = int((T.ti_chac >= 0.70).sum())
    print(f"HM2 ti le duoc xep CHAC tu 0,70: {b} / {n} -> {kq(b >= 5)} (can 5)")
    print(f"     trung binh {T.ti_chac.mean():.4f}, thap nhat {T.ti_chac.min():.4f} "
          f"({T.ti_chac.idxmin()})")
    m3 = T[(T.n_khang >= 20) & T.vme_nen.notna() & T.vme_chac.notna()]
    c = int((m3.vme_chac <= 0.5 * m3.vme_nen).sum())
    print(f"HM3 sai nghiem trong khong qua mot nua nen: {c} / {len(m3)} -> "
          f"{kq(c >= 4)} (can 4, {len(m3)} thuoc du 20 ca khang)")
    if len(m3):
        print(f"     trung binh: nen {m3.vme_nen.mean():.4f} -> chac {m3.vme_chac.mean():.4f}")
    m4 = T[T.sat_chac.notna() & T.sat_kchac.notna()]
    d = int((m4.sat_kchac >= 2 * m4.sat_chac).sum())
    print(f"HM4 nhom KHONG CHAC giau ca sat nguong tu 2 lan: {d} / {len(m4)} -> "
          f"{kq(d >= 5)} (can 5)")
    if len(m4):
        print(f"     ti le sat nguong: nhom chac {m4.sat_chac.mean():.4f}, "
              f"nhom khong chac {m4.sat_kchac.mean():.4f}")
    m5 = T[T.sai_chac_chuan.notna()]
    e = int((m5.sai_chac < m5.sai_chac_chuan).sum())
    print(f"HM5 cheo theo dong sai it hon conformal chuan o tang quyet dinh: {e} / {len(m5)} -> "
          f"{kq(e >= 4)} (can 4)")
    if "nalidixic acid" in T.index:
        v = float(T.loc["nalidixic acid", "ti_chac"])
        print(f"HM6 nalidixic acid ti le CHAC tu 0,95: {v:.4f} -> "
              f"{kq(v >= 0.95)}")
    else:
        print("HM6 KHONG PHAI PHEP THU: nalidixic acid khong dat quy tac rong")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_quyet_dinh_20270201")
    main(ap.parse_args())
