"""Cham dot HAO theo chot truoc."""
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_bay_thuoc_20270222"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    D = pd.read_csv(OUT / "hao_theo_ca.csv", dtype={"genome": str})
    D["quy_tac"] = D.mang == 0
    D["ghep"] = D.chac_trong_so & D.quy_tac
    D["ghep_nen"] = D.chac_nen & D.quy_tac
    n, nk = len(D), int(D.khang.sum())
    K = D[D.khang == 1]
    o = []
    for ten, c in [("quy tac gene", "quy_tac"), ("duong ong, nen", "chac_nen"),
                   ("duong ong, co trong so", "chac_trong_so"), ("ghep, nen", "ghep_nen"),
                   ("ghep, co trong so", "ghep")]:
        o.append(dict(cach=ten, chac=float(D[c].mean()), n_chac=int(D[c].sum()),
                      bo_sot=float(K[c].mean()), n_bo_sot=int(K[c].sum())))
    T = pd.DataFrame(o)
    T.to_csv(OUT / "hao_bang.csv", index=False)
    print(f"=== bay thuoc, {n} cap, {nk} ca khang ===")
    print(T.round(4).to_string(index=False))
    nam = D[D.thuoc.isin(["amoxicillin/clavulanic acid", "chloramphenicol", "ciprofloxacin",
                          "nalidixic acid", "gentamicin"])]
    kn = nam[nam.khang == 1]
    print(f"\nNHAT QUAN (nam thuoc nhan khong doi): duong ong co trong so bo sot "
          f"{int(kn.chac_trong_so.sum())}, ghep bo sot {int(kn.ghep.sum())}")
    th = []
    for ab, d in D.groupby("thuoc"):
        k = d[d.khang == 1]
        th.append(dict(thuoc=ab, n_khang=len(k), bs_dong=int(k.chac_trong_so.sum()),
                       bs_ghep=int(k.ghep.sum()), chac_dong=round(float(d.chac_trong_so.mean()), 4),
                       chac_ghep=round(float(d.ghep.mean()), 4)))
    TH = pd.DataFrame(th)
    TH["troi"] = (TH.bs_ghep <= TH.bs_dong) & ((TH.chac_dong - TH.chac_ghep) <= 0.02)
    TH.to_csv(OUT / "hao_theo_thuoc.csv", index=False)
    print("\n" + TH.to_string(index=False))
    m, t = K[K.mang == 1], K[K.mang == 0]
    print(f"\nco che, nhanh co trong so: mang {len(m)} bo sot {m.chac_trong_so.mean():.4f}; "
          f"thieu {len(t)} bo sot {t.chac_trong_so.mean():.4f}")
    print(f"co che, nhanh nen        : mang {len(m)} bo sot {m.chac_nen.mean():.4f}; "
          f"thieu {len(t)} bo sot {t.chac_nen.mean():.4f}")
    g = T.set_index("cach")
    dc = int(g.loc["quy tac gene", "n_chac"] - g.loc["duong ong, co trong so", "n_chac"])
    db = int(g.loc["quy tac gene", "n_bo_sot"] - g.loc["duong ong, co trong so", "n_bo_sot"])
    print(f"\nduong ong so voi quy tac: bo {dc} loi goi chac de bat them {db} ca"
          + (f" = {dc / db:.0f} xet nghiem moi ca" if db > 0 else ""))
    dc2 = int(g.loc["duong ong, co trong so", "n_chac"] - g.loc["ghep, co trong so", "n_chac"])
    db2 = int(g.loc["duong ong, co trong so", "n_bo_sot"] - g.loc["ghep, co trong so", "n_bo_sot"])
    print(f"ghep so voi duong ong: bo {dc2} loi goi chac de bat them {db2} ca"
          + (f" = {dc2 / db2:.1f} xet nghiem moi ca" if db2 > 0 else ""))
    print("\n=== CHAM ===")
    gb = float(g.loc["ghep, co trong so", "bo_sot"])
    print(f"HAO1 ghep bo sot khong qua 0,015: {gb:.4f} -> {'DAT' if gb <= 0.015 else 'TRUOT'}")
    mat = float(g.loc["duong ong, co trong so", "chac"] - g.loc["ghep, co trong so", "chac"])
    print(f"HAO2 ghep mat khong qua 0,005 loi goi chac: {mat:.4f} -> {'DAT' if mat <= 0.005 else 'TRUOT'}")
    print(f"HAO3 troi o ca bay thuoc: {int(TH.troi.sum())} tren {len(TH)} -> "
          f"{'DAT' if TH.troi.all() else 'TRUOT'}")
    rr = t.chac_trong_so.mean() / m.chac_trong_so.mean() if m.chac_trong_so.mean() > 0 else float("inf")
    print(f"HAO4 ti so thieu tren mang tu 10: {rr:.1f} -> {'DAT' if rr >= 10 else 'TRUOT'}")
    qc = float(g.loc["quy tac gene", "chac"])
    print(f"HAO5 quy tac dam quyet tu 0,90: {qc:.4f} -> {'DAT' if qc >= 0.90 else 'TRUOT'}")


if __name__ == "__main__":
    main()
