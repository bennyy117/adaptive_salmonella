"""Cham sau du doan cua dot HY theo dung tien dang ky."""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
NHANH = ["00", "01", "10", "11"]
VO_DUNG_TOI_DA = 0.50
CHAC_TOI_THIEU = 0.50


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hy_theo_o.csv")
    print(f"=== {len(F)} o, {F.thuoc.nunique()} thuoc, {F.cham.nunique()} serovar ===")
    print("    nhanh 00 nen, 01 doi ham muc tieu, 10 doi hieu chuan, 11 ca hai\n")

    vd = [f"vd_{n}" for n in NHANH if f"vd_{n}" in F.columns]
    ch = [f"chac_{n}" for n in NHANH if f"chac_{n}" in F.columns]
    bo = (F[vd] > VO_DUNG_TOI_DA).any(axis=1)
    if ch:
        bo = bo | (F[ch] < CHAC_TOI_THIEU).any(axis=1)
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
        T[f"phu_{n}"] = gop(f"phu_{n}", "n_te")
        T[f"rong_{n}"] = gop(f"rong_{n}", "n_te")
        T[f"bo_sot_{n}"] = gop(f"bo_sot_{n}", "n_khang")
        T[f"chac_{n}"] = gop(f"chac_{n}", "n_te_all" if "n_te_all" in G.columns else "n_te")
    T["n_khang"] = G.groupby("thuoc").n_khang.sum()
    T.to_csv(out / "hy_theo_thuoc.csv")
    print("\n=== Do phu hai phia, bon nhanh ===")
    print(T[[f"phu_{n}" for n in NHANH]].round(4).to_string())
    print("\n=== Ti le bo sot, bon nhanh ===")
    print(T[[f"bo_sot_{n}" for n in NHANH] + ["n_khang"]].round(4).to_string())
    print("\n=== So muc va ti le dam quyet ===")
    print(T[[f"rong_{n}" for n in NHANH] + [f"chac_{n}" for n in NHANH]].round(4).to_string())

    # --- QUY TAC DOC: nhat quan trong ---
    HR = pd.read_csv(ROOT / "results/mic_bao_truoc_20270206/hr_theo_o.csv")
    j = G.set_index(["thuoc", "cham"]).join(
        HR.set_index(["thuoc", "cham"])[["phu_hep"]], how="inner")
    print(f"\nNHAT QUAN nhanh 00 voi phu_hep cua HR tren {len(j)} o: lech lon nhat "
          f"{(j.phu_00 - j.phu_hep).abs().max():.4f}"
          f"  -> {'KHOP' if (j.phu_00 - j.phu_hep).abs().max() <= 0.01 else 'LECH, NGHI CAI DAT'}")
    HS = pd.read_csv(ROOT / "results/mic_doi_muc_tieu_20270207/hs_theo_thuoc.csv", index_col=0)
    i = T.index.intersection(HS.index)
    d = (T.loc[i, "bo_sot_01"] - HS.loc[i, "bo_sot_B"]).abs().dropna()
    print(f"NHAT QUAN bo sot nhanh 01 voi bo_sot_B cua HS tren {len(d)} thuoc: lech lon nhat "
          f"{d.max() if len(d) else float('nan'):.4f}"
          f"  -> {'KHOP' if (len(d) and d.max() <= 0.01) else 'LECH, NGHI CAI DAT'}")

    mp = T[[f"phu_{n}" for n in NHANH]].notna().all(axis=1)
    mb = T[[f"bo_sot_{n}" for n in NHANH]].notna().all(axis=1) & (T.n_khang >= 20)
    P, B = T[mp], T[mb]
    print(f"\n=== CHAM DU DOAN ({int(mp.sum())} thuoc du do phu, {int(mb.sum())} thuoc du bo sot) ===")

    if int(mp.sum()) < 6:
        print(f"HY1 KHONG PHAI PHEP THU (can 6 thuoc, co {int(mp.sum())})")
        print(f"HY4 KHONG PHAI PHEP THU (can 6 thuoc, co {int(mp.sum())})")
        cd_phu = float("nan")
    else:
        d_dong_phu = (P.phu_10 + P.phu_11) / 2 - (P.phu_00 + P.phu_01) / 2
        a1 = int((d_dong_phu > 0).sum())
        print(f"HY1 tac dong chinh DONG len do phu, tren tu 7 thuoc: {a1} / {int(mp.sum())} -> "
              f"{'DAT' if a1 >= 7 else 'TRUOT'}  (trung binh {d_dong_phu.mean():+.4f})")
        d_lop_phu = (P.phu_01 + P.phu_11) / 2 - (P.phu_00 + P.phu_10) / 2
        cd_phu = float(d_lop_phu.mean())
        md_phu = float(d_dong_phu.mean())
        print(f"HY4 tac dong cheo LOP len do phu nho hon mot phan ba tac dong chinh DONG: "
              f"|{cd_phu:+.4f}| vs |{md_phu:+.4f}|/3 = {abs(md_phu) / 3:.4f} -> "
              f"{'DAT' if abs(cd_phu) < abs(md_phu) / 3 else 'TRUOT'}")

    if int(mb.sum()) < 4:
        for k in ["HY2", "HY3", "HY5", "HY6"]:
            print(f"{k} KHONG PHAI PHEP THU (can 4 thuoc, co {int(mb.sum())})")
    else:
        d_lop_bo = (B.bo_sot_01 + B.bo_sot_11) / 2 - (B.bo_sot_00 + B.bo_sot_10) / 2
        a2 = int((d_lop_bo < 0).sum())
        print(f"HY2 tac dong chinh LOP len bo sot, tren tu 4 thuoc: {a2} / {int(mb.sum())} -> "
              f"{'DAT' if a2 >= 4 else 'TRUOT'}  (trung binh {d_lop_bo.mean():+.4f})")
        d_dong_bo = (B.bo_sot_10 + B.bo_sot_11) / 2 - (B.bo_sot_00 + B.bo_sot_01) / 2
        cb, mb_ = float(d_dong_bo.mean()), float(d_lop_bo.mean())
        print(f"HY3 tac dong cheo DONG len bo sot nho hon mot phan ba tac dong chinh LOP: "
              f"|{cb:+.4f}| vs |{mb_:+.4f}|/3 = {abs(mb_) / 3:.4f} -> "
              f"{'DAT' if abs(cb) < abs(mb_) / 3 else 'TRUOT'}")
        tt = float(((B.bo_sot_11 - B.bo_sot_10) - (B.bo_sot_01 - B.bo_sot_00)).mean())
        print(f"HY5 tuong tac tren bo sot nho hon mot nua tac dong chinh LOP: "
              f"|{tt:+.4f}| vs {abs(mb_) / 2:.4f} -> "
              f"{'DAT' if abs(tt) < abs(mb_) / 2 else 'TRUOT'}")
        if int(mp.sum()) >= 6:
            tot_phu = T[mp][[f"phu_{n}" for n in NHANH]].mean().idxmax()
            tot_bo = B[[f"bo_sot_{n}" for n in NHANH]].mean().idxmin()
            print(f"HY6 nhanh 11 tot nhat o CA HAI ket cuc: do phu cao nhat la {tot_phu}, "
                  f"bo sot thap nhat la {tot_bo} -> "
                  f"{'DAT' if (tot_phu == 'phu_11' and tot_bo == 'bo_sot_11') else 'TRUOT'}")
            print("     trung binh bon nhanh, do phu roi bo sot:")
            for n in NHANH:
                print(f"       {n}: phu {T[mp][f'phu_{n}'].mean():.4f}  "
                      f"bo sot {B[f'bo_sot_{n}'].mean():.4f}  "
                      f"so muc {T[mp][f'rong_{n}'].mean():.4f}  "
                      f"dam quyet {B[f'chac_{n}'].mean():.4f}")
        else:
            print("HY6 KHONG PHAI PHEP THU (thieu do phu)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_giai_thua_20270211")
    main(ap.parse_args())
