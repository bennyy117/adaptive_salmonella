"""Cham sau du doan cua dot HAA theo dung tien dang ky."""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
NHANH = ["A", "B"]
VO_DUNG_TOI_DA = 0.50
HS_BO_SOT_B = 0.0390                                    # nhanh trong so can bang cua dot HS


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "haa_theo_o.csv")
    print(f"=== {len(F)} o, {F.thuoc.nunique()} thuoc, {F.cham.nunique()} serovar ===")
    print(f"    so nguong phai lui ve ti le nen, nhanh B: trung binh "
          f"{F.so_lui_B.mean():.2f}, lon nhat {int(F.so_lui_B.max())}\n")

    # --- QUY TAC DOC: nhat quan trong, tinh tren ban KHONG LOC ---
    D = pd.read_csv(ROOT / "results/mic_do_dong_thuan_20270212/dong_thuan_theo_thuoc.csv",
                    index_col=0)
    eaA = (F.EA_A * F.n_te).groupby(F.thuoc).sum() / F.groupby("thuoc").n_te.sum()
    eaB = (F.EA_B * F.n_te).groupby(F.thuoc).sum() / F.groupby("thuoc").n_te.sum()
    i = eaA.index.intersection(D.index)
    d = (eaA.loc[i] - D.loc[i, "EA"]).abs().dropna()
    print(f"NHAT QUAN nhanh A voi phep kiem suc khoe, KHONG loc, tren {len(d)} thuoc: "
          f"lech lon nhat {d.max() if len(d) else float('nan'):.4f}"
          f"  -> {'KHOP' if (len(d) and d.max() <= 0.01) else 'LECH, NGHI CAI DAT'}")
    n95 = D.n.reindex(eaA.index)
    print(f"  do dong thuan gop theo ca, KHONG loc: A "
          f"{float((eaA * n95).sum() / n95.sum()):.4f}  B {float((eaB * n95).sum() / n95.sum()):.4f}")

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
        for c, w in [("EA", "n_te"), ("EA_tr", "n_te"), ("dung", "n_te"), ("phu", "n_te"),
                     ("rong", "n_te"), ("chac", "n_te_all"), ("bo_sot", "n_khang")]:
            T[f"{c}_{n}"] = gop(f"{c}_{n}", w)
    T["n_khang"] = G.groupby("thuoc").n_khang.sum()
    T.to_csv(out / "haa_theo_thuoc.csv")
    print("\n=== Do dong thuan, do dung het, va do phu hai phia ===")
    print(T[["EA_A", "EA_B", "dung_A", "dung_B", "phu_A", "phu_B"]].round(4).to_string())
    print("\n=== So muc, ti le dam quyet, ti le bo sot ===")
    print(T[["rong_A", "rong_B", "chac_A", "chac_B", "bo_sot_A", "bo_sot_B",
             "n_khang"]].round(4).to_string())

    kq = int(((T.EA_tr_B - T.EA_B) > 0.15).sum())
    print(f"\nCHAN KHOP QUA: so thuoc nhanh B co EA huan luyen cao hon test qua 0,15: {kq} / {len(T)}"
          + ("  -> CANH BAO" if kq > len(T) / 2 else "  -> khong co dau hieu"))

    print(f"\n=== CHAM DU DOAN ===")
    mE = T[["EA_A", "EA_B"]].notna().all(axis=1)
    if int(mE.sum()) < 8:
        for k in ["HAA1", "HAA4", "HAA6"]:
            print(f"{k} KHONG PHAI PHEP THU (can 8 thuoc, co {int(mE.sum())})")
    else:
        a1 = int((T.EA_B[mE] > T.EA_A[mE]).sum())
        print(f"HAA1 B nang do dong thuan tren tu 6 thuoc: {a1} / {int(mE.sum())} -> "
              f"{'DAT' if a1 >= 6 else 'TRUOT'}  "
              f"(trung binh A {T.EA_A[mE].mean():.4f} -> B {T.EA_B[mE].mean():.4f})")
        a4 = int((T.phu_B[mE] < 0.90).sum())
        print(f"HAA4 do phu hai phia cua B duoi 0,90 tren tu 6 thuoc: {a4} / {int(mE.sum())} -> "
              f"{'DAT' if a4 >= 6 else 'TRUOT'}  (trung binh {T.phu_B[mE].mean():.4f})")
        a6 = int((T.rong_B[mE] > T.rong_A[mE]).sum())
        print(f"HAA6 B lam tap rong ra tren tu 6 thuoc: {a6} / {int(mE.sum())} -> "
              f"{'DAT' if a6 >= 6 else 'TRUOT'}  "
              f"(trung binh A {T.rong_A[mE].mean():.4f} -> B {T.rong_B[mE].mean():.4f})")

    mB = T[["bo_sot_A", "bo_sot_B"]].notna().all(axis=1) & (T.n_khang >= 20)
    if int(mB.sum()) < 4:
        print(f"HAA2 KHONG PHAI PHEP THU (can 4 thuoc, co {int(mB.sum())})")
        print(f"HAA5 KHONG PHAI PHEP THU (can 4 thuoc, co {int(mB.sum())})")
    else:
        ch = float(T.bo_sot_A[mB].mean() - T.bo_sot_B[mB].mean())
        print(f"HAA2 B ha bo sot it nhat 0,05: A {T.bo_sot_A[mB].mean():.4f} -> "
              f"B {T.bo_sot_B[mB].mean():.4f}, giam {ch:+.4f} -> {'DAT' if ch >= 0.05 else 'TRUOT'}")
        print(f"HAA5 B VAN cao hon nhanh trong so cua HS ({HS_BO_SOT_B:.4f}): "
              f"{T.bo_sot_B[mB].mean():.4f} -> "
              f"{'DAT' if T.bo_sot_B[mB].mean() > HS_BO_SOT_B else 'TRUOT'}")

    co = all(x in T.index and pd.notna(T.loc[x, "bo_sot_B"])
             for x in ["nalidixic acid", "gentamicin"])
    if not co:
        print("HAA3 KHONG PHAI PHEP THU (thieu nalidixic acid hoac gentamicin)")
    else:
        v = float(T.loc["nalidixic acid", "bo_sot_B"] - T.loc["gentamicin", "bo_sot_B"])
        print(f"HAA3 bac thang con: nalidixic {T.loc['nalidixic acid', 'bo_sot_B']:.4f} tru "
              f"gentamicin {T.loc['gentamicin', 'bo_sot_B']:.4f} = {v:+.4f} -> "
              f"{'DAT' if v >= 0.20 else 'TRUOT'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_bo_ti_le_odds_20270215")
    main(ap.parse_args())
