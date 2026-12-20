"""Dot HAF: hieu ung "thieu co che thi hay bi bo sot" co song qua phan tang theo dong khong.

Chot truoc o results/mic_phan_tang_co_che_20270220/PREREGISTRATION_HAF.md. KHONG doi sau khi chay.

Fold bo HAI serovar. Don vi phan tich la BO GENE: moi bo gene khang cho mot tri duy nhat, ti le fold
ma no bi bo sot.

  /c/Python313/python.exe code/gr1_mic/chay_haf.py
"""
from pathlib import Path
import itertools
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import bo_du_doan_mic as BD                              # noqa: E402
import chay_hc as H                                      # noqa: E402

OUT = ROOT / "results/mic_phan_tang_co_che_20270220"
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
    OUT.mkdir(parents=True, exist_ok=True)
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    o = []
    for ab, hogen in CO_CHE.items():
        smax, rmin = H.CLSI[ab]
        co = [c for c in hogen if c in X.columns]
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        if len(g) < 200:
            continue
        Xg = X.loc[g.genome_id]
        khang = (g.t >= np.log2(rmin)).astype(int).values
        if khang.sum() == 0:
            continue
        mang = (Xg[co].sum(axis=1).values > 0).astype(int)
        sero = g.serovar.values
        t0 = time.time()
        for a, b in itertools.combinations(sorted(set(sero)), 2):
            te = np.isin(sero, [a, b])
            itr, ite = np.flatnonzero(~te), np.flatnonzero(te)
            if te.sum() < 20 or len(itr) < 120 or len(np.unique(khang[itr])) < 2:
                continue
            for nhan, cb in [("co_trong_so", True), ("nen", False)]:
                m = BD.BoDuDoanMIC(alpha=0.10, can_bang=cb, cheo_dong=True, trong_so=True)
                try:
                    m.fit(Xg.values[itr], g.t.values[itr], g.sign.values[itr],
                          sero[itr], khang=khang[itr] if cb else None)
                    chac = m.goi_chac_nhay(Xg.values[ite], smax)
                except Exception as e:                   # noqa: BLE001
                    print(f"    {ab[:16]}/{a}+{b}/{nhan} hong: {e}", flush=True)
                    continue
                for i, ii in enumerate(ite):
                    if khang[ii] != 1:
                        continue
                    o.append(dict(thuoc=ab, cap=f"{a}+{b}", nhanh=nhan,
                                  genome=g.genome_id.values[ii], serovar=sero[ii],
                                  mang_co_che=int(mang[ii]), bo_sot=bool(chac[i])))
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    D = pd.DataFrame(o)
    D.to_csv(OUT / "haf_theo_ca_fold.csv", index=False)
    # don vi phan tich la BO GENE: ti le fold bi bo sot
    G = (D.groupby(["nhanh", "thuoc", "genome", "serovar", "mang_co_che"])
         .agg(so_fold=("bo_sot", "size"), so_bo_sot=("bo_sot", "sum")).reset_index())
    G["ti_le_bo_sot"] = G.so_bo_sot / G.so_fold
    G.to_csv(OUT / "haf_theo_bo_gene.csv", index=False)
    print(f"\nda ghi {OUT / 'haf_theo_ca_fold.csv'} ({len(D)} dong) va "
          f"{OUT / 'haf_theo_bo_gene.csv'} ({len(G)} dong, "
          f"{G[G.nhanh == 'co_trong_so'].shape[0]} bo gene moi nhanh)")


if __name__ == "__main__":
    main()
