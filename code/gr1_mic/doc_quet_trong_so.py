"""Doc ket qua quet he so trong so: can bang la mot muc san hay mot num van duoc?"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_quet_trong_so_20270217"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 220)
    D = pd.read_csv(OUT / "quet_theo_o.csv")
    print(f"=== {D.thuoc.nunique()} thuoc, {len(D.groupby(['thuoc', 'cham']))} o, "
          f"{D.ts.nunique()} he so ===\n")
    # chan nghiem suy bien: o nao co MOT he so cho tap vo dung tren mot nua thi bo CA o
    xau = D[D.vd > 0.50].set_index(["thuoc", "cham"]).index.unique()
    G = D.set_index(["thuoc", "cham"]).drop(index=xau, errors="ignore").reset_index()
    print(f"CHAN NGHIEM SUY BIEN: bo {len(xau)} o, con {len(G.groupby(['thuoc', 'cham']))}\n")

    def gop(d, c, w):
        return float((d[c] * d[w]).sum() / d[w].sum())
    rows = []
    for ts, d in G.groupby("ts"):
        rows.append(dict(ts=ts, rong=gop(d, "rong", "n_te"), phu=gop(d, "phu", "n_te"),
                         chac=gop(d, "chac", "n_te"), bo_sot=gop(d, "bo_sot", "n_khang")))
    T = pd.DataFrame(rows).set_index("ts")
    T["ti_so_rong"] = T.rong / T.rong.loc[0.0]
    print(T.round(4).to_string())
    print()
    b0, c0 = T.bo_sot.loc[0.0], T.chac.loc[0.0]
    print("gia moi don vi bo sot tranh duoc, tinh so voi he so 0:")
    for ts in T.index:
        if ts == 0.0:
            continue
        db, dc = b0 - T.bo_sot.loc[ts], c0 - T.chac.loc[ts]
        g = abs(dc / db) if abs(db) > 1e-9 else np.inf
        print(f"  he so {ts:4.1f}: bo sot giam {db:+.4f}, dam quyet giam {dc:+.4f}, "
              f"ti so be rong {T.ti_so_rong.loc[ts]:.4f}, gia {g:.4f}"
              if np.isfinite(g) else
              f"  he so {ts:4.1f}: bo sot giam {db:+.4f} (gan bang khong), dam quyet giam {dc:+.4f}, "
              f"ti so be rong {T.ti_so_rong.loc[ts]:.4f}, gia KHONG DINH NGHIA DUOC")
    print()
    i = T.bo_sot.idxmin()
    print(f"he so cho bo sot THAP NHAT: {i} (bo sot {T.bo_sot.loc[i]:.4f})")
    print(f"he so 1,0 (can bang) cho  : {T.bo_sot.loc[1.0]:.4f}")
    qua = T[T.index > 1.0]
    if len(qua):
        print(f"\nQUA MUC can bang, trung binh: bo sot {qua.bo_sot.mean():.4f} so voi "
              f"{T.bo_sot.loc[1.0]:.4f}, be rong {qua.ti_so_rong.mean():.4f} so voi "
              f"{T.ti_so_rong.loc[1.0]:.4f}, dam quyet {qua.chac.mean():.4f} so voi "
              f"{T.chac.loc[1.0]:.4f}")
    T.to_csv(OUT / "quet_gop.csv")
    print(f"\nda ghi {OUT / 'quet_gop.csv'}")


if __name__ == "__main__":
    main()
