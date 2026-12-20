"""Dot HAK: goi chac nhay chi khi CA quy tac gene (danh muc may) LAN duong ong cung noi nhay."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_sua_danh_muc_20270221"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    E = pd.read_csv(OUT / "hae_theo_ca_allele.csv", dtype={"genome": str})
    W = E[E.nhanh == "co_trong_so"].copy()
    W["ghep"] = W.goi_chac_nhay & (W.moi == 0)
    W["bs_ghep"] = W.ghep & (W.khang == 1)
    W["quy_tac"] = W.moi == 0
    n, nk = len(W), int((W.khang == 1).sum())
    o = []
    for ten, c, b in [("quy tac gene", "quy_tac", None), ("duong ong", "goi_chac_nhay", "bo_sot"),
                      ("ghep ca hai", "ghep", "bs_ghep")]:
        bs = int((W[c] & (W.khang == 1)).sum())
        o.append(dict(cach=ten, dam_quyet=float(W[c].mean()), n_chac=int(W[c].sum()),
                      bo_sot=bs / nk, n_bo_sot=bs))
    T = pd.DataFrame(o)
    print(T.round(4).to_string(index=False))
    T.to_csv(OUT / "hak_ba_cach.csv", index=False)
    dg, dp = T.set_index("cach").loc["ghep ca hai"], T.set_index("cach").loc["duong ong"]
    mat = int(dp.n_chac - dg.n_chac)
    them = int(dp.n_bo_sot - dg.n_bo_sot)
    print(f"\nghep so voi duong ong: mat {mat} loi goi chac, bat them {them} ca khang"
          + (f" = {mat / them:.0f} xet nghiem moi ca" if them else ""))
    print("\n=== theo thuoc ===")
    th = []
    for ab, d in W.groupby("thuoc"):
        k = d.khang == 1
        th.append(dict(thuoc=ab, chac_dong=float(d.goi_chac_nhay.mean()), chac_ghep=float(d.ghep.mean()),
                       bs_dong=int((d.goi_chac_nhay & k).sum()), bs_ghep=int((d.ghep & k).sum()),
                       n_khang=int(k.sum())))
    TH = pd.DataFrame(th)
    TH["troi"] = (TH.bs_ghep <= TH.bs_dong) & ((TH.chac_dong - TH.chac_ghep) <= 0.02)
    print(TH.round(4).to_string(index=False))
    TH.to_csv(OUT / "hak_theo_thuoc.csv", index=False)
    print("\n=== CHAM ===")
    print(f"HAK1 dam quyet cua phep ghep tu 0,70: {dg.dam_quyet:.4f} -> "
          f"{'DAT' if dg.dam_quyet >= 0.70 else 'TRUOT'}")
    g2 = mat / them if them else np.inf
    print(f"HAK2 gia duoi 178 xet nghiem moi ca: {g2:.0f} -> {'DAT' if g2 < 178 else 'TRUOT'}")
    print(f"HAK3 troi o tu 4 tren 6 thuoc: {int(TH.troi.sum())} tren {len(TH)} -> "
          f"{'DAT' if TH.troi.sum() >= 4 else 'TRUOT'}")


if __name__ == "__main__":
    main()
