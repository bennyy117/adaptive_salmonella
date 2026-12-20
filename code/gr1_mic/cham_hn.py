"""Cham sau du doan cua dot HN theo dung tien dang ky."""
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
    F = pd.read_csv(out / "hn_theo_o.csv")
    pd.set_option("display.width", 240)
    dem = F.groupby("thuoc").size()
    F = F[F.thuoc.isin(dem[dem >= 5].index)]

    def gop(c, w="n_te"):
        g = F[F[c].notna()]
        if not len(g):
            return pd.Series(dtype=float)
        return (g[c] * g[w]).groupby(g.thuoc).sum() / g.groupby("thuoc")[w].sum()

    T = pd.DataFrame({
        "khoang_cheo": gop("phu_khoang_cheo"), "chat_cheo": gop("phu_chat_cheo"),
        "khoang_chuan": gop("phu_khoang_chuan"),
        "khang_cheo": gop("phu_khang_cheo", "n_khang"),
        "nhay_cheo": gop("phu_nhay_cheo"),
        "tam_thuong": gop("tam_thuong_cheo", "n_tren"),
        "n_khang": F.groupby("thuoc").n_khang.sum(),
        "n_tren": F.groupby("thuoc").n_tren.sum(),
    })
    T["khoang_tru_chat"] = T.khoang_cheo - T.chat_cheo
    T = T.sort_values("khoang_tru_chat", ascending=False)
    print("=== Do phu THEO KHOANG (tinh ca kiem duyet) so voi do phu CHAT ===")
    print(T.round(4).to_string())
    T.to_csv(out / "hn_theo_thuoc.csv")
    n = len(T)
    print(f"\n=== CHAM DU DOAN ({n} thuoc dat) ===")

    def kq(c, bar, m=n):
        return ("khong phai phep thu" if m < 5 else ("DAT" if c >= bar else "TRUOT"))
    a = int((T.khoang_cheo.sub(DANH).abs() <= 0.03).sum())
    print(f"HN1 do phu theo khoang trong 0,03 quanh 0,90: {a} / {n} -> {kq(a, 7)} (can 7)")
    print(f"     trung binh {T.khoang_cheo.mean():.4f}")
    b = int((T.khoang_cheo > T.chat_cheo).sum())
    print(f"HN2 do phu theo khoang CAO hon do phu chat: {b} / {n} -> {kq(b, 8)} (can 8)")
    print(f"     trung binh: chat {T.chat_cheo.mean():.4f} -> khoang {T.khoang_cheo.mean():.4f}")
    m3 = T[(T.n_khang >= 20) & T.khang_cheo.notna() & T.nhay_cheo.notna()]
    c = int((m3.khang_cheo < m3.nhay_cheo).sum())
    print(f"HN3 do phu tren ca KHANG thap hon tren ca nhay: {c} / {len(m3)} -> "
          f"{kq(c, 6, len(m3))} (can 6, {len(m3)} thuoc du 20 ca khang)")
    if len(m3):
        print(f"     trung binh: khang {m3.khang_cheo.mean():.4f}, nhay {m3.nhay_cheo.mean():.4f}")
    d = int((T.khoang_cheo > T.khoang_chuan).sum())
    print(f"HN4 cheo theo dong van hon conformal chuan: {d} / {n} -> {kq(d, 6)} (can 6)")
    m5 = T[(T.n_tren >= 20) & T.tam_thuong.notna()]
    e = int((m5.tam_thuong >= 0.80).sum())
    print(f"HN5 o quan sat CHAN TREN, tap thoa mot cach tam thuong tu 0,80: {e} / {len(m5)} -> "
          f"{kq(e, 6, len(m5))} (can 6, {len(m5)} thuoc du 20 quan sat chan tren)")
    if len(m5):
        print(f"     ti le tam thuong trung binh {m5.tam_thuong.mean():.4f}")
    m6 = T[(T.n_khang >= 20) & T.khang_cheo.notna()]
    f = int((m6.khang_cheo < 0.87).sum())
    print(f"HN6 chi xet ca KHANG, do phu duoi 0,87: {f} / {len(m6)} -> "
          f"{kq(f, 4, len(m6))} (can 4)")
    if len(m6):
        print(f"     do phu tren ca khang, tung thuoc: "
              f"{ {a: round(v, 3) for a, v in m6.khang_cheo.items()} }")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_kiem_duyet_lai_20270202")
    main(ap.parse_args())
