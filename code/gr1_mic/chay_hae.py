"""Dot HAE: ca bi bo sot la ca THIEU co che, hay ca CO co che ma bi bo qua?

Chot truoc o results/mic_co_che_bo_sot_20270219/PREREGISTRATION_HAE.md. KHONG doi sau khi chay.

Ban do thuoc voi ho gene lay tu FAM_DRUG trong code/seqgraph_pipeline/canon.py, dung cho bo so sanh
theo luat tu giai doan truoc. KHONG tu dat ra ban do nao.

  /c/Python313/python.exe code/gr1_mic/chay_hae.py
"""
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import bo_du_doan_mic as BD                              # noqa: E402
import chay_hc as H                                      # noqa: E402

OUT = ROOT / "results/mic_co_che_bo_sot_20270219"
# giao cua FAM_DRUG voi ma tran 30 ho, cho bay thuoc co diem gay CLSI
CO_CHE = {
    "amoxicillin/clavulanic acid": ["blaCMY"],
    "cefoxitin": ["blaCMY", "blaFOX"],
    "chloramphenicol": ["floR", "cat", "cmlA"],
    "ciprofloxacin": ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"],
    "nalidixic acid": ["qnr", "gyrA", "parC", "oqx"],
    "gentamicin": ["aac", "aph"],
    "sulfisoxazole": ["sul"],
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
            print(f"  {ab[:28]:28s} BO: khong co ca khang nao", flush=True)
            continue
        mang = (Xg[co].sum(axis=1).values > 0).astype(int)
        sero = g.serovar.values
        t0 = time.time()
        for cham in sorted(set(sero)):
            te = sero == cham
            itr, ite = np.flatnonzero(~te), np.flatnonzero(te)
            if te.sum() < 20 or len(itr) < 120:
                continue
            if len(np.unique(khang[itr])) < 2:
                continue
            for nhan, cb in [("co_trong_so", True), ("nen", False)]:
                m = BD.BoDuDoanMIC(alpha=0.10, can_bang=cb, cheo_dong=True, trong_so=True)
                try:
                    m.fit(Xg.values[itr], g.t.values[itr], g.sign.values[itr],
                          sero[itr], khang=khang[itr] if cb else None)
                    chac = m.goi_chac_nhay(Xg.values[ite], smax)
                except Exception as e:                   # noqa: BLE001
                    print(f"    {ab[:20]}/{cham}/{nhan} hong: {e}", flush=True)
                    continue
                for i, ii in enumerate(ite):
                    o.append(dict(thuoc=ab, cham=cham, nhanh=nhan,
                                  genome=g.genome_id.values[ii],
                                  khang=int(khang[ii]), mang_co_che=int(mang[ii]),
                                  goi_chac_nhay=bool(chac[i]),
                                  bo_sot=bool(chac[i] and khang[ii] == 1)))
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    D = pd.DataFrame(o)
    D.to_csv(OUT / "hae_theo_ca.csv", index=False)
    print(f"\nda ghi {OUT / 'hae_theo_ca.csv'}  ({len(D)} dong, "
          f"{D.thuoc.nunique()} thuoc, {int(D[D.nhanh == 'co_trong_so'].bo_sot.sum())} ca bo sot)")


if __name__ == "__main__":
    main()
