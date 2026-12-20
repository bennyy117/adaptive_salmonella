"""Cham sau du doan cua dot HT theo dung tien dang ky."""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
NHANH = ["A", "A_sach", "B", "C", "D"]
VO_DUNG_TOI_DA = 0.50


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "ht_theo_o.csv")
    print(f"=== {len(F)} o, {F.thuoc.nunique()} thuoc, {F.cham.nunique()} serovar ===\n")

    # --- QUY TAC DOC: nhat quan trong voi dot HR ---
    R = pd.read_csv(ROOT / "results/mic_bao_truoc_20270206/hr_theo_o.csv")
    J = F.set_index(["thuoc", "cham"]).join(
        R.set_index(["thuoc", "cham"])[["phu_hep", "phu_rong"]], how="inner")
    for a, b, ten in [("phu_A", "phu_hep", "nhanh A"), ("phu_C", "phu_rong", "nhanh C")]:
        d = (J[a] - J[b]).abs()
        print(f"NHAT QUAN {ten} voi dot HR tren {len(d)} o: lech lon nhat {d.max():.4f}"
              f"  -> {'KHOP' if d.max() <= 0.01 else 'LECH, NGHI CAI DAT'}")

    # --- chuyen bac thong ke thu tu, dong lai bang so ---
    print(f"\n=== Hai cong thuc nguong tren CUNG nhanh A ===")
    print(f"  cong thuc du an : do phu {F.phu_A.mean():.4f}, so muc {F.rong_A.mean():.4f}")
    print(f"  cong thuc chuan : do phu {F.phu_A_sach.mean():.4f}, so muc {F.rong_A_sach.mean():.4f}")
    print(f"  chenh do phu {F.phu_A.mean() - F.phu_A_sach.mean():+.4f}, "
          f"so o khac nhau {int((F.phu_A != F.phu_A_sach).sum())} / {len(F)}")

    # --- chan nghiem suy bien: bo CA O neu bat ky nhanh nao vo dung qua nua ---
    vd = [c for c in ["vd_A", "vd_B", "vd_C", "vd_D"] if c in F.columns]
    bo = (F[vd] > VO_DUNG_TOI_DA).any(axis=1)
    print(f"\n=== CHAN NGHIEM SUY BIEN (tap bang toan bo luoi tren hon "
          f"{VO_DUNG_TOI_DA:.0%} quan sat) ===")
    print(f"  bo {int(bo.sum())} / {len(F)} o; con {len(F) - int(bo.sum())} o")
    if int(bo.sum()):
        print("  " + ", ".join(f"{a}/{c}" for a, c in zip(F.thuoc[bo], F.cham[bo])))
    G = F[~bo].copy()

    def gop(c):
        gg = G[G[c].notna()]
        return (gg[c] * gg.n_te).groupby(gg.thuoc).sum() / gg.groupby("thuoc").n_te.sum()

    T = pd.DataFrame({f"phu_{n}": gop(f"phu_{n}") for n in NHANH})
    for n in NHANH:
        T[f"rong_{n}"] = gop(f"rong_{n}")
    T["ess_B"] = G.groupby("thuoc").ess_B.median()
    T["ess_D"] = G.groupby("thuoc").ess_D.median()
    T.to_csv(out / "ht_theo_thuoc.csv")
    print("\n=== Do phu, bon nhanh cong nhanh A theo cong thuc chuan ===")
    print(T[[f"phu_{n}" for n in NHANH]].round(4).to_string())
    print("\n=== So muc trung binh ===")
    print(T[[f"rong_{n}" for n in NHANH]].round(4).to_string())
    print("\n=== Co mau hieu dung (ti le so voi so diem hieu chuan) ===")
    print(T[["ess_B", "ess_D"]].round(4).to_string())

    n_t = int(T[["phu_A_sach", "phu_B", "phu_C", "phu_D"]].notna().all(axis=1).sum())
    print(f"\n=== CHAM DU DOAN ===")
    if n_t < 8:
        for k in ["HT1", "HT2", "HT3", "HT5"]:
            print(f"{k} KHONG PHAI PHEP THU (can tu 8 thuoc du ca bon nhanh, co {n_t})")
    else:
        m = T[["phu_A_sach", "phu_B", "phu_C", "phu_D"]].notna().all(axis=1)
        U = T[m]
        a1 = int((U.phu_B > U.phu_A_sach).sum())
        print(f"HT1 B nang do phu so voi A chuan tren tu 6 thuoc: {a1} / {n_t} -> "
              f"{'DAT' if a1 >= 6 else 'TRUOT'}")
        print(f"     trung binh: A chuan {U.phu_A_sach.mean():.4f}  B {U.phu_B.mean():.4f}  "
              f"C {U.phu_C.mean():.4f}  D {U.phu_D.mean():.4f}")
        print(f"HT2 B KHONG dat toi do phu cua C: {U.phu_B.mean():.4f} vs {U.phu_C.mean():.4f} -> "
              f"{'DAT' if U.phu_B.mean() < U.phu_C.mean() else 'TRUOT'}")
        gb = float((U.rong_B - U.rong_A_sach).mean())
        gc = float((U.rong_C - U.rong_A_sach).mean())
        print(f"HT3 gia do rong cua B nho hon cua C: {gb:+.4f} vs {gc:+.4f} -> "
              f"{'DAT' if gb < gc else 'TRUOT'}")
        print(f"HT5 D hon C ve do phu: {U.phu_D.mean():.4f} vs {U.phu_C.mean():.4f} -> "
              f"{'DAT' if U.phu_D.mean() > U.phu_C.mean() else 'TRUOT'}")

    ne = int(T.ess_B.notna().sum())
    if ne < 8:
        print(f"HT4 KHONG PHAI PHEP THU (can tu 8 thuoc, co {ne})")
    else:
        a4 = int((T.ess_B < 0.50).sum())
        print(f"HT4 co mau hieu dung duoi 50% tren tu 6 thuoc: {a4} / {ne} -> "
              f"{'DAT' if a4 >= 6 else 'TRUOT'}")
        print(f"     trung vi co mau hieu dung: B {T.ess_B.median():.4f}  D {T.ess_D.median():.4f}")

    if len(G) < 40:
        print(f"HT6 KHONG PHAI PHEP THU (can tu 40 o, co {len(G)})")
    else:
        rho, p = spearmanr(G.ess_B, G.phu_B - G.phu_A_sach)
        print(f"HT6 o co mau hieu dung nho thi B it nang duoc: rho {rho:+.3f} p {p:.4f} -> "
              f"{'DAT' if rho >= 0.25 else 'TRUOT'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_trong_so_20270209")
    main(ap.parse_args())
