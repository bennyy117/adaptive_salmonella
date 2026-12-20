"""Cham sau du doan cua dot HAB theo dung tien dang ky."""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
NHANH = ["A", "B"]
VO_DUNG_TOI_DA = 0.50
TI_LE_HAA, TI_LE_HZ = 1.92, 1.03                        # ti le so muc cua hai lan thu truoc


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hab_theo_o.csv")
    print(f"=== {len(F)} o, {F.thuoc.nunique()} thuoc, {F.cham.nunique()} serovar ===")
    print(f"    so vong tang cuong: trung binh {F.so_vong_B.mean():.1f}, lon nhat "
          f"{int(F.so_vong_B.max())}, so o dung 0 vong {int((F.so_vong_B == 0).sum())}\n")

    # --- NHAT QUAN trong, ban KHONG LOC ---
    D = pd.read_csv(ROOT / "results/mic_do_dong_thuan_20270212/dong_thuan_theo_thuoc.csv",
                    index_col=0)
    eaA = (F.EA_A * F.n_te).groupby(F.thuoc).sum() / F.groupby("thuoc").n_te.sum()
    i = eaA.index.intersection(D.index)
    d = (eaA.loc[i] - D.loc[i, "EA"]).abs().dropna()
    print(f"NHAT QUAN nhanh A voi phep kiem suc khoe, KHONG loc: lech lon nhat "
          f"{d.max() if len(d) else float('nan'):.4f}"
          f"  -> {'KHOP' if (len(d) and d.max() <= 0.01) else 'LECH, NGHI CAI DAT'}")

    def kl(c, w):
        """Gop tren ban KHONG LOC."""
        gg = F[F[c].notna() & F[w].notna()]
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()

    # --- HAB3 chot ro la tinh tren ban KHONG LOC ---
    bsA_kl, bsB_kl = kl("bo_sot_A", "n_khang"), kl("bo_sot_B", "n_khang")

    vd = [c for c in F.columns if c.startswith(("vd1_", "vd2_"))]
    bo = (F[vd] > VO_DUNG_TOI_DA).any(axis=1)
    print(f"\nCHAN NGHIEM SUY BIEN: bo {int(bo.sum())} / {len(F)} o, con {len(F) - int(bo.sum())}")
    G = F[~bo].copy()

    def gop(c, w):
        if c not in G.columns:
            return pd.Series(dtype=float)
        gg = G[G[c].notna() & G[w].notna()]
        if not len(gg):
            return pd.Series(dtype=float)
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()

    T = pd.DataFrame(index=pd.Index(sorted(G.thuoc.unique()), name="thuoc"))
    for n in NHANH:
        for c, w in [("ll", "n_te_all"), ("ll_tr", "n_te_all"), ("EA", "n_te"), ("dung", "n_te"),
                     ("phu", "n_te"), ("rong", "n_te"), ("chac", "n_te_all"),
                     ("bo_sot", "n_khang")]:
            T[f"{c}_{n}"] = gop(f"{c}_{n}", w)
    T["so_vong_B"] = G.groupby("thuoc").so_vong_B.mean()
    T["n_khang"] = G.groupby("thuoc").n_khang.sum()
    T.to_csv(out / "hab_theo_thuoc.csv")
    print("\n=== Log hop ly tren tap giu lai, va do dong thuan ===")
    print(T[["ll_A", "ll_B", "ll_tr_A", "ll_tr_B", "EA_A", "EA_B", "so_vong_B"]].round(4).to_string())
    print("\n=== Do phu, so muc, bo sot ===")
    print(T[["phu_A", "phu_B", "rong_A", "rong_B", "bo_sot_A", "bo_sot_B",
             "n_khang"]].round(4).to_string())

    kq = int(((T.ll_tr_B - T.ll_B) > 0.30).sum())
    print(f"\nCHAN KHOP QUA: so thuoc nhanh B co ll huan cao hon ll test qua 0,30: {kq} / {len(T)}"
          + ("  -> CANH BAO" if kq > len(T) / 2 else "  -> khong co dau hieu"))

    print(f"\n=== CHAM DU DOAN ===")
    m = T[["ll_A", "ll_B"]].notna().all(axis=1)
    if int(m.sum()) < 8:
        for k in ["HAB1", "HAB2", "HAB4", "HAB5"]:
            print(f"{k} KHONG PHAI PHEP THU (can 8 thuoc, co {int(m.sum())})")
    else:
        a1 = int((T.ll_B[m] > T.ll_A[m]).sum())
        print(f"HAB1 B nang log hop ly tren tu 6 thuoc: {a1} / {int(m.sum())} -> "
              f"{'DAT' if a1 >= 6 else 'TRUOT'}  "
              f"(trung binh A {T.ll_A[m].mean():+.4f} -> B {T.ll_B[m].mean():+.4f})")
        a2 = int((T.EA_B[m] > T.EA_A[m]).sum())
        print(f"HAB2 B nang do dong thuan tren tu 6 thuoc: {a2} / {int(m.sum())} -> "
              f"{'DAT' if a2 >= 6 else 'TRUOT'}  "
              f"(trung binh A {T.EA_A[m].mean():.4f} -> B {T.EA_B[m].mean():.4f})")
        a4 = int((T.phu_B[m] < 0.90).sum())
        print(f"HAB4 do phu hai phia cua B duoi 0,90 tren tu 6 thuoc: {a4} / {int(m.sum())} -> "
              f"{'DAT' if a4 >= 6 else 'TRUOT'}  (trung binh {T.phu_B[m].mean():.4f})")
        ti = float(T.rong_B[m].mean() / T.rong_A[m].mean())
        print(f"HAB5 ti le so muc B chia A duoi 1,3: {ti:.3f} -> "
              f"{'DAT' if ti < 1.3 else 'TRUOT'}  "
              f"(dot HAA {TI_LE_HAA}, dot HZ {TI_LE_HZ})")

    co = all(x in bsB_kl.index and pd.notna(bsB_kl.get(x))
             for x in ["nalidixic acid", "gentamicin"])
    if not co:
        print("HAB3 KHONG PHAI PHEP THU (thieu nalidixic acid hoac gentamicin, ban khong loc)")
    else:
        v = float(bsB_kl["nalidixic acid"] - bsB_kl["gentamicin"])
        print(f"HAB3 bac thang con, ban KHONG LOC: nalidixic {bsB_kl['nalidixic acid']:.4f} tru "
              f"gentamicin {bsB_kl['gentamicin']:.4f} = {v:+.4f} -> "
              f"{'DAT' if v >= 0.20 else 'TRUOT'}")
        print(f"     de doi chieu, nhanh nen: nalidixic {bsA_kl['nalidixic acid']:.4f} tru "
              f"gentamicin {bsA_kl['gentamicin']:.4f}")

    if len(F) < 40:
        print(f"HAB6 KHONG PHAI PHEP THU (can 40 o, co {len(F)})")
    else:
        print(f"HAB6 so vong tang cuong trung binh lon hon 0: {F.so_vong_B.mean():.2f} -> "
              f"{'DAT' if F.so_vong_B.mean() > 0 else 'TRUOT'}  "
              f"({int((F.so_vong_B > 0).sum())} / {len(F)} o dung it nhat mot cay)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_tang_cuong_20270216")
    main(ap.parse_args())
