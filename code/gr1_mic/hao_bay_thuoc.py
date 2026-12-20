"""Dot HAO: quy tac gene, duong ong va phep ghep tren BAY thuoc voi nhan khang dung.

Chot truoc o results/mic_bay_thuoc_20270222/PREREGISTRATION_HAO.md.
  OMP_NUM_THREADS=3 /c/Python313/python.exe code/gr1_mic/hao_bay_thuoc.py
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import bo_du_doan_mic as BD                              # noqa: E402
import chay_hc as H                                      # noqa: E402
import haj_co_che_allele as A                            # noqa: E402
from hah_kha_thi import nhan_khang                       # noqa: E402

OUT = ROOT / "results/mic_bay_thuoc_20270222"
MA7 = {**A.MA, "sulfisoxazole": "FIS"}
NAM = ["amoxicillin/clavulanic acid", "chloramphenicol", "ciprofloxacin", "nalidixic acid",
       "gentamicin"]


def co_che7():
    rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
    rc = rc[rc.cohort == "external"]
    B = pd.read_csv(ROOT / "results/gr1_catalog_20261208/av_bang_allele.csv", dtype=str)
    th = {a: set(str(t).split()) if isinstance(t, str) else set() for a, t in zip(B.allele, B.thuoc)}
    return {str(k): {ten: int(any(ma in th.get(a, set()) for a in A.tach(s)))
                     for ten, ma in MA7.items()} for k, s in zip(rc.key, rc.AMR_genotypes)}


def kieu(sign):
    return np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    CO = co_che7()
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    E = pd.read_csv(ROOT / "results/mic_co_che_bo_sot_20270219/hae_theo_ca.csv", dtype={"genome": str})
    T = pd.read_csv(ROOT / "results/mic_kiem_soat_rui_ro_20270221/hah_thu_kiem_duyet.csv",
                    dtype={"genome": str})
    hang = []
    for ten in MA7:
        sm, rm = H.CLSI[ten]
        d = lab[lab.antibiotic == ten].drop_duplicates("genome_id").reset_index(drop=True)
        d["gid"] = d.genome_id.astype(str)
        k = kieu(d.sign.values)
        y = nhan_khang(d.t.values, k, rm, "kiem_duyet").astype(int)
        nhan = dict(zip(d.gid, y))
        mang = {g: CO[g][ten] for g in d.gid}
        # --- nhanh co trong so ---
        if ten in NAM:
            w = E[(E.thuoc == ten) & (E.nhanh == "co_trong_so")].set_index("genome").goi_chac_nhay
        else:
            w = T[T.thuoc == ten].set_index("genome").chac_kn
        # --- nhanh nen ---
        if ten != "sulfisoxazole":
            b = E[(E.thuoc == ten) & (E.nhanh == "nen")].set_index("genome").goi_chac_nhay
        else:
            bb = {}
            for cham in sorted(set(d.serovar)):
                te = (d.serovar == cham).values
                itr = np.flatnonzero(~te)
                m = BD.BoDuDoanMIC(alpha=0.10, can_bang=False, cheo_dong=True, trong_so=True)
                m.fit(X.loc[d.genome_id].values[itr], d.t.values[itr], d.sign.values[itr],
                      d.serovar.values[itr], khang=None)
                c = m.goi_chac_nhay(X.loc[d.genome_id].values[np.flatnonzero(te)], sm)
                bb.update(dict(zip(d.gid.values[te], c)))
            b = pd.Series(bb)
        for g in d.gid:
            if g not in w.index or g not in b.index:
                continue
            hang.append(dict(thuoc=ten, genome=g, cham=sv.get(g, sv.get(int(float(g)), "")) if False
                             else d.loc[d.gid == g, "serovar"].iloc[0],
                             khang=nhan[g], mang=mang[g], chac_trong_so=bool(w[g]), chac_nen=bool(b[g])))
        print(f"  {ten[:28]:28s} {sum(1 for h in hang if h['thuoc'] == ten)} bo gen", flush=True)
    D = pd.DataFrame(hang)
    D.to_csv(OUT / "hao_theo_ca.csv", index=False)
    print(f"\nda ghi {OUT / 'hao_theo_ca.csv'} ({len(D)} dong)")


if __name__ == "__main__":
    main()
