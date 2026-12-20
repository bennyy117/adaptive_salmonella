"""Cham sau du doan cua dot HV theo dung tien dang ky."""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
NHANH = ["A", "C", "D"]
VO_DUNG_TOI_DA = 0.50
KS = [2, 3, 4, 5, 7]


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hv_theo_o.csv")
    print(f"=== {len(F)} o, {F.thuoc.nunique()} thuoc, {F.cham.nunique()} serovar, "
          f"k = {sorted(F.k.unique())} ===\n")

    # --- chan nghiem suy bien: bo CA O neu bat ky nhanh nao vo dung qua nua ---
    vd = [c for c in ["vd_A", "vd_C", "vd_D"] if c in F.columns]
    bo = (F[vd] > VO_DUNG_TOI_DA).any(axis=1)
    print(f"CHAN NGHIEM SUY BIEN: bo {int(bo.sum())} / {len(F)} o, con {len(F) - int(bo.sum())}")
    G = F[~bo].copy()

    def bang(c):
        gg = G[G[c].notna()]
        w = gg[c] * gg.n_te
        return (w.groupby([gg.thuoc, gg.k]).sum()
                / gg.groupby(["thuoc", "k"]).n_te.sum()).unstack()

    P = {n: bang(f"phu_{n}") for n in NHANH}
    R = {n: bang(f"rong_{n}") for n in NHANH}
    for n in NHANH:
        print(f"\n=== Do phu theo k, nhanh {n} ===")
        print(P[n].round(4).to_string())
    print(f"\n=== So muc trung binh theo k, nhanh D ===")
    print(R["D"].round(4).to_string())
    pd.concat({f"phu_{n}": P[n] for n in NHANH}, axis=1).to_csv(out / "hv_theo_thuoc.csv")

    # --- QUY TAC DOC: nhat quan trong voi dot HR o k = 7 ---
    HR = pd.read_csv(ROOT / "results/mic_bao_truoc_20270206/hr_theo_o.csv")
    h = HR.assign(w=HR.n_te)
    hp = (h.phu_hep * h.w).groupby(h.thuoc).sum() / h.groupby("thuoc").w.sum()
    hr = (h.phu_rong * h.w).groupby(h.thuoc).sum() / h.groupby("thuoc").w.sum()
    for n, ref, ten in [("A", hp, "phu_hep"), ("C", hr, "phu_rong")]:
        if 7 in P[n].columns:
            i = P[n].index.intersection(ref.index)
            d = float((P[n].loc[i, 7] - ref.loc[i]).abs().mean())
            print(f"\nNHAT QUAN o k=7: nhanh {n} so voi {ten} cua HR, lech trung binh {d:.4f}"
                  f"  -> {'KHOP' if d <= 0.05 else 'LECH, NGHI CAI DAT'}")

    du = P["D"].notna().all(axis=1) & P["A"].notna().all(axis=1)
    n_du = int(du.sum())
    print(f"\n=== CHAM DU DOAN ({n_du} thuoc co du lieu o ca nam muc k) ===")
    if n_du < 8:
        for k in ["HV1", "HV2", "HV4", "HV5", "HV6"]:
            print(f"{k} KHONG PHAI PHEP THU (can tu 8 thuoc, co {n_du})")
    else:
        U = P["D"][du]
        rho = U.apply(lambda r: spearmanr(U.columns.astype(float), r.values).statistic, axis=1)
        a1 = int((rho > 0).sum())
        print(f"HV1 do phu cua D tang theo k tren tu 7 thuoc: {a1} / {n_du} -> "
              f"{'DAT' if a1 >= 7 else 'TRUOT'}  (rho trung binh {rho.mean():+.3f})")
        a2 = int((U[2] < 0.90).sum())
        print(f"HV2 o k=2, D duoi 0,90 tren tu 7 thuoc: {a2} / {n_du} -> "
              f"{'DAT' if a2 >= 7 else 'TRUOT'}  (do phu trung binh o k=2: {U[2].mean():.4f})")
        A = P["A"][du]
        tD, tA = float((U[7] - U[2]).mean()), float((A[7] - A[2]).mean())
        print(f"HV4 A tang it hon D tu k=2 den k=7: A {tA:+.4f} vs D {tD:+.4f} -> "
              f"{'DAT' if tA < tD else 'TRUOT'}")
        RD = R["D"][du]
        a5 = int((RD[7] < RD[2]).sum())
        print(f"HV5 so muc cua D GIAM khi k tang, tren tu 6 thuoc: {a5} / {n_du} -> "
              f"{'DAT' if a5 >= 6 else 'TRUOT'}  (trung binh {RD[2].mean():.3f} -> {RD[7].mean():.3f})")
        thap = int(((U[2] > A[2]).sum() + (U[3] > A[3]).sum()))
        cao = int(((U[4] > A[4]).sum() + (U[5] > A[5]).sum() + (U[7] > A[7]).sum()))
        print(f"HV6 k thap D khong hon A, k cao thi co: D hon A o {thap} / {2 * n_du} cap k thap, "
              f"{cao} / {3 * n_du} cap k cao -> "
              f"{'DAT' if (thap <= n_du and cao > 1.5 * n_du) else 'TRUOT'}")

    du3 = P["D"][[2, 3, 5, 7]].notna().all(axis=1) if all(
        c in P["D"].columns for c in [2, 3, 5, 7]) else pd.Series(dtype=bool)
    if int(du3.sum()) < 8:
        print(f"HV3 KHONG PHAI PHEP THU (can tu 8 thuoc co k 2,3,5,7, co {int(du3.sum())})")
    else:
        V = P["D"][du3]
        som, muon = float((V[3] - V[2]).mean()), float((V[7] - V[5]).mean())
        print(f"HV3 muc loi bao hoa: tang k=2 den 3 la {som:+.4f}, tang k=5 den 7 la {muon:+.4f} -> "
              f"{'DAT' if muon < som else 'TRUOT'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_bao_nhieu_dong_20270210")
    main(ap.parse_args())
