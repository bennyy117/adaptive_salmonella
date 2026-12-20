"""Cham sau du doan cua dot HO theo dung tien dang ky."""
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
    F = pd.read_csv(out / "ho_theo_o.csv")
    pd.set_option("display.width", 240)
    dem = F.groupby("thuoc").size()
    F = F[F.thuoc.isin(dem[dem >= 5].index)]

    def gop(c, w="n_te"):
        g = F[F[c].notna()] if c in F.columns else F.iloc[0:0]
        if not len(g):
            return pd.Series(dtype=float)
        return (g[c] * g[w]).groupby(g.thuoc).sum() / g.groupby("thuoc")[w].sum()

    T = pd.DataFrame({
        "phu": gop("phu_cheo"), "vo_dung": gop("vo_dung_cheo"),
        "phu_chuan": gop("phu_chuan"), "U_tb": gop("U_tb_cheo"),
        "phu_khang": gop("phu_khang_cheo", "n_khang"),
        "ti_chac_nhay": gop("ti_chac_nhay_cheo"),
        "sai_chac_nhay": gop("sai_chac_nhay_cheo", "n_chac_nhay_cheo"),
        "vme": gop("vme_cheo", "n_khang"),
        "n_khang": F.groupby("thuoc").n_khang.sum(),
        "n_chac": (F.groupby("thuoc").n_chac_nhay_cheo.sum()
                   if "n_chac_nhay_cheo" in F.columns else np.nan),
    }).sort_values("vo_dung")
    print("=== Can tren mot phia: do phu, ti le vo dung, va quyet dinh 'chac nhay' ===")
    print(T.round(4).to_string())
    T.to_csv(out / "ho_theo_thuoc.csv")
    n = len(T)
    print(f"\n=== CHAM DU DOAN ({n} thuoc dat) ===")

    def kq(c, bar, m=n):
        return "khong phai phep thu" if m < 5 else ("DAT" if c >= bar else "TRUOT")
    a = int((T.phu.sub(DANH).abs() <= 0.03).sum())
    print(f"HO1 do phu can tren trong 0,03 quanh 0,90: {a} / {n} -> {kq(a, 6)} (can 6)")
    print(f"     trung binh {T.phu.mean():.4f}")
    b = int((T.vo_dung < 0.30).sum())
    print(f"HO2 ti le VO DUNG duoi 0,30: {b} / {n} -> {kq(b, 6)} (can 6)")
    print(f"     ti le vo dung trung binh {T.vo_dung.mean():.4f}, cao nhat {T.vo_dung.max():.4f} "
          f"({T.vo_dung.idxmax()})")
    if "nalidixic acid" in T.index and T.loc["nalidixic acid", "n_khang"] >= 20:
        v = float(T.loc["nalidixic acid", "phu_khang"])
        print(f"HO3 nalidixic acid, do phu tren ca KHANG tu 0,70: {v:.4f} -> "
              f"{'DAT' if v >= 0.70 else 'TRUOT'} (tap hai phia cua HN: 0,278)")
    else:
        print("HO3 KHONG PHAI PHEP THU: nalidixic acid khong du 20 ca khang")
    m4 = T[T.sai_chac_nhay.notna()]
    c = int((m4.sai_chac_nhay <= 0.05).sum())
    print(f"HO4 trong nhom chac nhay, goi sai khong qua 0,05: {c} / {len(m4)} -> "
          f"{kq(c, 5, len(m4))} (can 5)")
    if len(m4):
        print(f"     ti le goi sai: { {a: round(v, 4) for a, v in m4.sai_chac_nhay.items()} }")
    m5 = T[T.ti_chac_nhay.notna()]
    d = int((m5.ti_chac_nhay >= 0.60).sum())
    print(f"HO5 ti le duoc xep chac nhay tu 0,60: {d} / {len(m5)} -> "
          f"{kq(d, 4, len(m5))} (can 4)")
    if len(m5):
        print(f"     trung binh {m5.ti_chac_nhay.mean():.4f}")
    mv = T[T.vme.notna()]
    if len(mv):
        print(f"\nCON SO LAM SANG (mo ta): ti le ca THAT SU KHANG bi goi la chac nhay")
        print(f"     { {a: round(v, 4) for a, v in mv.vme.items()} }")
    e = int((T.phu > T.phu_chuan).sum())
    print(f"HO6 cheo theo dong hon conformal chuan: {e} / {n} -> {kq(e, 6)} (can 6)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_can_tren_20270203")
    main(ap.parse_args())
