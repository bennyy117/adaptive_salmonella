"""Cham sau du doan cua dot HAF theo dung tien dang ky (ke ca ban sua 15:43).

  /c/Users/naryl/anaconda3/python.exe code/gr1_mic/cham_haf.py   (can statsmodels cho Breslow Day)
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_phan_tang_co_che_20270220"
TOI_THIEU_THIEU = 30
SP = "Saintpaul"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 220)
    G = pd.read_csv(OUT / "haf_theo_bo_gene.csv")
    W = G[G.nhanh == "co_trong_so"]
    N = G[G.nhanh == "nen"]
    print(f"=== {W.thuoc.nunique()} thuoc, {len(W)} bo gene khang, "
          f"{W.serovar.nunique()} dong; moi bo gene cham o "
          f"{W.so_fold.min()} toi {W.so_fold.max()} fold ===\n")

    ty = float(W.mang_co_che.mean())
    print(f"NHAT QUAN: ti le bo gene khang MANG co che {ty:.4f}; phai trong 0,85 toi 0,97"
          f"  -> {'HOP LY' if 0.85 <= ty <= 0.97 else 'NGOAI KHOANG, NGHI CAI DAT'}")

    print("\n=== BANG DAY DU: theo dong va nhom, nhanh co trong so ===")
    t = (W.groupby(["serovar", "mang_co_che"])
         .agg(n_bo_gene=("ti_le_bo_sot", "size"), tb_ti_le=("ti_le_bo_sot", "mean")))
    t["tb_ti_le"] = t.tb_ti_le.round(4)
    print(t.to_string())

    def tb(d, mc):
        x = d[d.mang_co_che == mc].ti_le_bo_sot
        return (float(x.mean()), len(x)) if len(x) else (np.nan, 0)
    n_thieu = int((W.mang_co_che == 0).sum())
    print(f"\n=== CHAM DU DOAN (nhom thieu co che: {n_thieu} bo gene) ===")
    if n_thieu < TOI_THIEU_THIEU:
        for k in [f"HAF{i}" for i in range(1, 7)]:
            print(f"{k} KHONG PHAI PHEP THU (can {TOI_THIEU_THIEU} bo gene thieu, co {n_thieu})")
        return
    gm, _ = tb(W, 1)
    gt, _ = tb(W, 0)
    print(f"HAF1 gop moi dong, nhom THIEU cao hon nhom MANG: {gt:.4f} vs {gm:.4f} -> "
          f"{'DAT' if gt > gm else 'TRUOT'}")
    S = W[W.serovar == SP]
    sm, nsm = tb(S, 1)
    st, nst = tb(S, 0)
    if nsm < 15 or nst < 15:
        print(f"HAF2 KHONG PHAI PHEP THU (Saintpaul: mang {nsm}, thieu {nst}, can 15 moi ben)")
        ok2 = None
    else:
        ok2 = st > sm
        print(f"HAF2 trong Saintpaul, THIEU cao hon MANG: {st:.4f} vs {sm:.4f} -> "
              f"{'DAT' if ok2 else 'TRUOT'}  (n mang {nsm}, n thieu {nst})")
    R = W[W.serovar != SP]
    rm, nrm = tb(R, 1)
    rt, nrt = tb(R, 0)
    print(f"HAF3 bay dong kia gop lai, THIEU cao hon MANG: {rt:.4f} vs {rm:.4f} -> "
          f"{'DAT' if rt > rm else 'TRUOT'}  (n mang {nrm}, n thieu {nrt})")

    # --- HAF4 va HAF5: nhi phan hoa theo ban sua 15:43 ---
    from statsmodels.stats.contingency_tables import StratifiedTable   # noqa: E402
    for ten, nguong in [("qua nua so fold", 0.5), ("it nhat mot fold", 0.0)]:
        W2 = W.assign(bs=(W.ti_le_bo_sot > nguong) if nguong else (W.ti_le_bo_sot > 0))
        du = []
        for c, d in W2.groupby("serovar"):
            a, b = d[d.mang_co_che == 0], d[d.mang_co_che == 1]
            if len(a) >= 3 and len(b) >= 3:
                du.append((c, int(a.bs.sum()), int((~a.bs).sum()),
                           int(b.bs.sum()), int((~b.bs).sum())))
        print(f"\n--- nhi phan hoa: {ten} ---")
        print(f"  dong du ca hai nhom (moi nhom tu 3): {[x[0] for x in du]}")
        if len(du) < 4:
            print(f"  HAF4 va HAF5 KHONG PHAI PHEP THU (chi {len(du)} dong du)")
            continue
        arr = np.array([[[x[1], x[3]], [x[2], x[4]]] for x in du]).transpose(1, 2, 0)
        try:
            p = float(StratifiedTable(arr.astype(float)).test_equal_odds().pvalue)
            print(f"  HAF4 Breslow Day p {p:.5f} -> {'DAT' if p < 0.05 else 'TRUOT'}")
        except Exception as e:                           # noqa: BLE001
            print(f"  HAF4 KHONG TINH DUOC: {e}")
        chieu = sum(1 for x in du
                    if (x[1] / (x[1] + x[2])) > (x[3] / (x[3] + x[4])))
        print(f"  HAF5 chieu giu o tu 5 dong: {chieu} tren {len(du)} -> "
              f"{'DAT' if chieu >= 5 else 'TRUOT'}")
    if ok2 is None or not np.isfinite(sm) or sm <= 0 or rm <= 0:
        print("\nHAF6 KHONG PHAI PHEP THU (mot ti so khong tinh duoc)")
    else:
        print(f"\nHAF6 ti so trong Saintpaul NHO HON ti so bay dong kia: "
              f"{st / sm:.2f} vs {rt / rm:.2f} -> {'DAT' if (st / sm) < (rt / rm) else 'TRUOT'}")
    print("\n=== doi chieu nhanh nen ===")
    for ten, d in [("gop", N), ("Saintpaul", N[N.serovar == SP]),
                   ("bay dong kia", N[N.serovar != SP])]:
        a, _ = tb(d, 1)
        b, _ = tb(d, 0)
        print(f"  {ten:14s} mang {a:.4f}  thieu {b:.4f}"
              + (f"  ti so {b / a:.1f}" if a and a > 0 else "  ti so khong tinh duoc"))
    t.to_csv(OUT / "haf_gop.csv")
    print(f"\nda ghi {OUT / 'haf_gop.csv'}")


if __name__ == "__main__":
    main()
