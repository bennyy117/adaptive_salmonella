"""Cham sau du doan cua dot HAD theo dung tien dang ky."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_do_manh_trong_so_20270218"
VO_DUNG_TOI_DA = 0.50
TOI_THIEU_O = 40
NEN_TOI_THIEU = 0.02


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 220)
    D = pd.read_csv(OUT / "had_theo_o.csv")
    n_o = len(D.groupby(["thuoc", "cham"]))
    print(f"=== {D.thuoc.nunique()} thuoc, {n_o} o, {D.ts.nunique()} he so ===\n")
    xau = D[D.vd > VO_DUNG_TOI_DA].set_index(["thuoc", "cham"]).index.unique()
    G = D.set_index(["thuoc", "cham"]).drop(index=xau, errors="ignore").reset_index()
    n = len(G.groupby(["thuoc", "cham"]))
    print(f"CHAN NGHIEM SUY BIEN: bo {len(xau)} / {n_o} o, con {n}\n")

    def gop(d, c, w):
        return float((d[c] * d[w]).sum() / d[w].sum())
    T = pd.DataFrame([dict(ts=ts, rong=gop(d, "rong", "n_te"), phu=gop(d, "phu", "n_te"),
                           vd=gop(d, "vd", "n_te"), chac=gop(d, "chac", "n_te"),
                           bo_sot=gop(d, "bo_sot", "n_khang"))
                      for ts, d in G.groupby("ts")]).set_index("ts")
    T["ti_so_rong"] = T.rong / T.rong.loc[0.0]
    print("=== BANG DAY DU, nam he so, nam dai luong, in het ===")
    print(T.round(4).to_string())
    b0, c0 = T.bo_sot.loc[0.0], T.chac.loc[0.0]
    gia = {}
    for ts in T.index:
        if ts == 0.0:
            continue
        db = b0 - T.bo_sot.loc[ts]
        gia[ts] = abs((c0 - T.chac.loc[ts]) / db) if abs(db) > 1e-9 else np.nan
    print("\n=== gia moi don vi bo sot tranh duoc, so voi he so 0 ===")
    for ts, v in gia.items():
        print(f"  he so {ts:4.1f}: ti so be rong {T.ti_so_rong.loc[ts]:.4f}, "
              f"bo sot {T.bo_sot.loc[ts]:.4f}, gia "
              f"{'KHONG DINH NGHIA DUOC' if not np.isfinite(v) else f'{v:.4f}'}")

    # --- quy tac doc: nhat quan ---
    print(f"\nNHAT QUAN: bo sot o he so 0 la {b0:.4f}; phai trong khoang 0,05 toi 0,25"
          f"  -> {'HOP LY' if 0.05 <= b0 <= 0.25 else 'NGOAI KHOANG, NGHI CAI DAT'}")
    print(f"  (nen cua phep quet bo MOT serovar: 0,1131)")

    print(f"\n=== CHAM DU DOAN ({n} o sau chan nghiem) ===")
    if n < TOI_THIEU_O:
        for k in ["HAD1", "HAD2", "HAD3", "HAD4", "HAD5", "HAD6"]:
            print(f"{k} KHONG PHAI PHEP THU (can {TOI_THIEU_O} o, co {n})")
        return
    du_nen = b0 > NEN_TOI_THIEU
    d1 = float(T.bo_sot.loc[0.5] - T.bo_sot.loc[1.0])
    if not du_nen:
        print(f"HAD1 KHONG PHAI PHEP THU (bo sot nen {b0:.4f} khong hon {NEN_TOI_THIEU})")
    else:
        print(f"HAD1 bo sot o 0,5 khong cao hon 0,01 so voi o 1,0: chenh {d1:+.4f} -> "
              f"{'DAT' if d1 <= 0.01 else 'TRUOT'}")
    r05, r10 = float(T.ti_so_rong.loc[0.5]), float(T.ti_so_rong.loc[1.0])
    print(f"HAD2 ti so be rong o 0,5 THAP HON o 1,0: {r05:.4f} vs {r10:.4f} -> "
          f"{'DAT' if r05 < r10 else 'TRUOT'}")
    g05, g10 = gia.get(0.5), gia.get(1.0)
    if not du_nen or not (np.isfinite(g05) and np.isfinite(g10)):
        print("HAD3 KHONG PHAI PHEP THU (mau so cua gia gan bang khong)")
    else:
        print(f"HAD3 gia o 0,5 THAP HON o 1,0: {g05:.4f} vs {g10:.4f} -> "
              f"{'DAT' if g05 < g10 else 'TRUOT'}")
    gv = [gia[t] for t in [0.5, 1.0, 1.5, 2.0] if np.isfinite(gia.get(t, np.nan))]
    if not du_nen or len(gv) < 4:
        print(f"HAD4 KHONG PHAI PHEP THU ({4 - len(gv)} he so khong co gia huu han)")
    else:
        don = all(gv[i] < gv[i + 1] for i in range(3))
        print(f"HAD4 gia TANG DON DIEU theo he so: {[round(v, 4) for v in gv]} -> "
              f"{'DAT' if don else 'TRUOT'}")
    rv = [float(T.ti_so_rong.loc[t]) for t in [0.5, 1.0, 1.5, 2.0]
          if np.isfinite(gia.get(t, np.nan))]
    if len(gv) < 3:
        print(f"HAD5 KHONG PHAI PHEP THU (chi {len(gv)} diem co gia huu han)")
    else:
        rs = float(spearmanr(rv, gv).statistic)
        print(f"HAD5 tuong quan hang be rong voi gia, tu 0,80: {rs:.3f} -> "
              f"{'DAT' if rs >= 0.80 else 'TRUOT'}  (phep quet mo ta: 1,000)")
    g20 = gia.get(2.0)
    if not du_nen or not (np.isfinite(g05) and np.isfinite(g20)):
        print("HAD6 KHONG PHAI PHEP THU (mau so cua gia gan bang khong)")
    else:
        print(f"HAD6 gia o 2,0 gap it nhat NAM LAN gia o 0,5: {g20 / g05:.2f} lan -> "
              f"{'DAT' if g20 / g05 >= 5.0 else 'TRUOT'}")
    T.to_csv(OUT / "had_gop.csv")
    print(f"\nda ghi {OUT / 'had_gop.csv'}")


if __name__ == "__main__":
    main()
