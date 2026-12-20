"""Cham sau du doan cua dot HZ theo dung tien dang ky."""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
NHANH = ["A", "B"]
VO_DUNG_TOI_DA = 0.50
TOP = 8


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hz_theo_o.csv")
    print(f"=== {len(F)} o, {F.thuoc.nunique()} thuoc, {F.cham.nunique()} serovar ===\n")

    vd = [c for c in F.columns if c.startswith(("vd1_", "vd2_"))]
    bo = (F[vd] > VO_DUNG_TOI_DA).any(axis=1)
    print(f"CHAN NGHIEM SUY BIEN: bo {int(bo.sum())} / {len(F)} o, con {len(F) - int(bo.sum())}")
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
        for c, w in [("EA", "n_te"), ("EA_tr", "n_te"), ("dung", "n_te"), ("phu", "n_te"),
                     ("rong", "n_te"), ("chac", "n_te_all"), ("bo_sot", "n_khang")]:
            T[f"{c}_{n}"] = gop(f"{c}_{n}", w)
    T["n_khang"] = G.groupby("thuoc").n_khang.sum()
    T.to_csv(out / "hz_theo_thuoc.csv")
    print("\n=== Do dong thuan thiet yeu, hai nhanh, va tren tap huan luyen ===")
    print(T[["EA_A", "EA_B", "EA_tr_A", "EA_tr_B", "dung_A", "dung_B"]].round(4).to_string())
    print("\n=== Do phu hai phia, so muc, ti le bo sot ===")
    print(T[["phu_A", "phu_B", "rong_A", "rong_B", "bo_sot_A", "bo_sot_B",
             "n_khang"]].round(4).to_string())

    # --- QUY TAC DOC: nhat quan trong ---
    # Phep kiem suc khoe tinh tren TOAN BO o, nen doi chieu cung phai tinh tren toan bo o. Doi
    # chieu ban DA LOC voi ban KHONG LOC la tron hai bang: no bao lech 0,0605 o amox clav chi vi
    # chan nghiem bo o Saintpaul, von chiem 208 trong 378 quan sat cua thuoc ay.
    D = pd.read_csv(ROOT / "results/mic_do_dong_thuan_20270212/dong_thuan_theo_thuoc.csv",
                    index_col=0)
    _ea = (F.EA_A * F.n_te).groupby(F.thuoc).sum() / F.groupby("thuoc").n_te.sum()
    i = _ea.index.intersection(D.index)
    d = (_ea.loc[i] - D.loc[i, "EA"]).abs().dropna()
    print(f"\nNHAT QUAN nhanh A voi phep kiem suc khoe, KHONG loc, tren {len(d)} thuoc: "
          f"lech lon nhat {d.max() if len(d) else float('nan'):.4f}"
          f"  -> {'KHOP' if (len(d) and d.max() <= 0.01) else 'LECH, NGHI CAI DAT'}")
    _eaB = (F.EA_B * F.n_te).groupby(F.thuoc).sum() / F.groupby("thuoc").n_te.sum()
    print(f"  do dong thuan KHONG loc: A {float((_ea * D.n.reindex(_ea.index)).sum() / D.n.sum()):.4f}"
          f"  B {float((_eaB * D.n.reindex(_eaB.index)).sum() / D.n.sum()):.4f} (gop theo ca)")
    # --- chan khop qua ---
    kq = int(((T.EA_tr_B - T.EA_B) > 0.15).sum())
    print(f"CHAN KHOP QUA: so thuoc nhanh B co EA tren huan luyen cao hon tren test qua 0,15: "
          f"{kq} / {len(T)}" + ("  -> CANH BAO, doc nhanh B duoi anh sang khop qua" if kq > len(T) / 2
                                else "  -> khong co dau hieu"))

    print(f"\n=== CHAM DU DOAN ===")
    mE = T[["EA_A", "EA_B"]].notna().all(axis=1)
    if int(mE.sum()) < 8:
        for k in ["HZ1", "HZ3", "HZ5"]:
            print(f"{k} KHONG PHAI PHEP THU (can 8 thuoc, co {int(mE.sum())})")
    else:
        a1 = int((T.EA_B[mE] > T.EA_A[mE]).sum())
        print(f"HZ1 B nang do dong thuan tren tu 6 thuoc: {a1} / {int(mE.sum())} -> "
              f"{'DAT' if a1 >= 6 else 'TRUOT'}  "
              f"(trung binh A {T.EA_A[mE].mean():.4f} -> B {T.EA_B[mE].mean():.4f})")
        a3 = int((T.phu_B[mE] < 0.90).sum())
        print(f"HZ3 do phu hai phia cua B duoi 0,90 tren tu 6 thuoc: {a3} / {int(mE.sum())} -> "
              f"{'DAT' if a3 >= 6 else 'TRUOT'}  (trung binh {T.phu_B[mE].mean():.4f})")
        a5 = int((T.phu_B[mE] > T.phu_A[mE]).sum())
        print(f"HZ5 B co do phu tot hon A tren tu 6 thuoc: {a5} / {int(mE.sum())} -> "
              f"{'DAT' if a5 >= 6 else 'TRUOT'}  "
              f"(trung binh A {T.phu_A[mE].mean():.4f} -> B {T.phu_B[mE].mean():.4f})")

    co_hai = all(x in T.index and pd.notna(T.loc[x, "bo_sot_B"])
                 for x in ["nalidixic acid", "gentamicin"])
    if not co_hai:
        print("HZ2 KHONG PHAI PHEP THU (thieu nalidixic acid hoac gentamicin)")
    else:
        ch = float(T.loc["nalidixic acid", "bo_sot_B"] - T.loc["gentamicin", "bo_sot_B"])
        print(f"HZ2 bac thang con: nalidixic {T.loc['nalidixic acid', 'bo_sot_B']:.4f} tru "
              f"gentamicin {T.loc['gentamicin', 'bo_sot_B']:.4f} = {ch:+.4f} -> "
              f"{'DAT' if ch >= 0.20 else 'TRUOT'}")

    mB = T[["bo_sot_A", "bo_sot_B"]].notna().all(axis=1) & (T.n_khang >= 20)
    if int(mB.sum()) < 4:
        print(f"HZ4 KHONG PHAI PHEP THU (can 4 thuoc, co {int(mB.sum())})")
    else:
        ch = float(T.bo_sot_A[mB].mean() - T.bo_sot_B[mB].mean())
        print(f"HZ4 B KHONG giam bo sot qua 0,05: A {T.bo_sot_A[mB].mean():.4f} -> "
              f"B {T.bo_sot_B[mB].mean():.4f}, giam {ch:+.4f} -> "
              f"{'DAT' if ch <= 0.05 else 'TRUOT'}")

    HP = ROOT / "results/mic_tach_loi_20270204/hp_tuong_quan.csv"
    if not HP.exists():
        print("HZ6 KHONG PHAI PHEP THU (thieu bang tuong quan cua HP hoac thieu thuoc)")
    else:
        Q = pd.read_csv(HP)
        n_ok, n_xet = 0, 0
        for ab, gg in G.groupby("thuoc"):
            dem = {}
            for s_ in gg.cot_chon.dropna():
                for h in str(s_).split("|"):
                    dem[h] = dem.get(h, 0) + 1
            if not dem:
                continue
            top = [h for h, _ in sorted(dem.items(), key=lambda kv: -kv[1])[:TOP]]
            q = Q[Q.thuoc == ab]
            if not len(q):
                continue
            hp_top = list(q.reindex(q.r.abs().sort_values(ascending=False).index).ho[:TOP])
            n_xet += 1
            n_ok += int(len(set(top) & set(hp_top)) >= 3)
        if n_xet < 4:
            print(f"HZ6 KHONG PHAI PHEP THU (can 4 thuoc, co {n_xet})")
        else:
            print(f"HZ6 tam ho chon trung tu 3 ho voi tam ho cua HP, tren tu 3 thuoc: "
                  f"{n_ok} / {n_xet} -> {'DAT' if n_ok >= 3 else 'TRUOT'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_dac_trung_giau_20270213")
    main(ap.parse_args())
