"""Nhanh doi chung theo THUC HANH CHUAN cua nganh: goi chac nhay khi khong mang ho gene cua thuoc.

Ban do thuoc voi ho gene lay tu FAM_DRUG trong code/seqgraph_pipeline/canon.py.

  /c/Python313/python.exe code/gr1_mic/quy_tac_gene.py
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                      # noqa: E402

OUT = ROOT / "results/mic_co_che_bo_sot_20270219"
CO_CHE = {
    "amoxicillin/clavulanic acid": ["blaCMY"],
    "cefoxitin": ["blaCMY", "blaFOX"],
    "chloramphenicol": ["floR", "cat", "cmlA"],
    "ciprofloxacin": ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"],
    "nalidixic acid": ["qnr", "gyrA", "parC", "oqx"],
    "gentamicin": ["aac", "aph"],
}


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    lab, _, X, _ = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    o = []
    for ab, hogen in CO_CHE.items():
        co = [c for c in hogen if c in X.columns]
        _, rmin = H.CLSI[ab]
        d = lab[lab.antibiotic == ab].drop_duplicates("genome_id")
        mang = (X.loc[d.genome_id, co].sum(axis=1).values > 0)
        k = (d.t >= np.log2(rmin)).values
        o.append(dict(thuoc=ab, n=len(d), n_khang=int(k.sum()),
                      n_chac=int((~mang).sum()), n_bo_sot=int((~mang & k).sum())))
    D = pd.DataFrame(o)
    D.to_csv(OUT / "quy_tac_gene_theo_thuoc.csv", index=False)
    n, nk = int(D.n.sum()), int(D.n_khang.sum())
    nc, nb = int(D.n_chac.sum()), int(D.n_bo_sot.sum())
    print(D.to_string(index=False))
    print(f"\nQUY TAC GENE, gop {len(D)} thuoc: {n} ca cham, {nk} ca khang")
    print(f"  dam quyet {nc / n:.4f} ({nc})   bo sot {nb / nk:.4f} ({nb})")
    E = pd.read_csv(OUT / "hae_theo_ca.csv")
    for nh in ["nen", "co_trong_so"]:
        W = E[E.nhanh == nh]
        K = W[W.khang == 1]
        print(f"  duong ong {nh:12s} dam quyet {W.goi_chac_nhay.mean():.4f} "
              f"({int(W.goi_chac_nhay.sum())})   bo sot {K.bo_sot.mean():.4f} "
              f"({int(K.bo_sot.sum())})")
    W = E[E.nhanh == "co_trong_so"]
    K = W[W.khang == 1]
    dc = nc / n - float(W.goi_chac_nhay.mean())
    db = nb / nk - float(K.bo_sot.mean())
    print(f"\n  danh doi: bo {dc * n:.0f} loi goi chac de bat them {db * nk:.0f} ca khang")
    print(f"  tuc {dc * n / (db * nk):.0f} xet nghiem them cho moi ca khang bat duoc")


if __name__ == "__main__":
    main()
