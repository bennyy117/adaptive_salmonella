"""Dot HAR: duong cong diem van hanh cua phep ghep tren muoi serovar moi.

Chot truoc o results/mic_diem_van_hanh_ngoai_20270222/PREREGISTRATION_HAR.md. KHONG doi tep ay sau khi chay.

  /c/Python313/python.exe code/gr1_mic/har_ngoai.py --chay
  /c/Python313/python.exe code/gr1_mic/har_ngoai.py --cham
"""
from pathlib import Path
import argparse
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np                                       # noqa: E402
import pandas as pd                                      # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                      # noqa: E402
import hap_mlp as HP                                     # noqa: E402
from haq_diem_van_hanh import ALPHAS, can_tren_nhieu_alpha  # noqa: E402

OUT = ROOT / "results/mic_diem_van_hanh_ngoai_20270222"
HAL = ROOT / "results/mic_ghep_ngoai_20270222"
CN = ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol", "ciprofloxacin", "gentamicin",
      "nalidixic acid", "sulfisoxazole"]


def chay():
    lab, _ = HP.huan_luyen()
    _, F, lo = HP.lo_ngoai()
    rows = []
    for ab in CN:
        t0 = time.time()
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xtr = F.loc[g.genome_id].values.astype(float)
        y = HP.nhan(g.t.values, g.sign.values, ab)
        m = HP.DuongOng("lin", ab).fit(Xtr, g.t.values, g.sign.values, g.serovar.values,
                                       khang=y, ten_lo="ngoai")
        smax = np.log2(H.CLSI[ab][0])
        for (tap, s), d in lo.items():
            d = d[d.antibiotic == ab]
            if len(d) == 0:
                continue
            U = can_tren_nhieu_alpha(m, F.loc[d.genome_id].values.astype(float))
            sg = d.sign.fillna("=").values
            r = dict(tap=tap, nhom=s, thuoc=ab, genome_id=d.genome_id.values,
                     khang=HP.nhan(d.t.values, sg, ab))
            for a in ALPHAS:
                r[f"chac_{a:.2f}"] = m.muc_[U[a]] <= smax
            rows.append(pd.DataFrame(r))
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.concat(rows, ignore_index=True)
    T.to_csv(OUT / "har_theo_ca.csv", index=False)
    print(f"da ghi har_theo_ca.csv ({len(T)} dong)", flush=True)


def cham():
    T = pd.read_csv(OUT / "har_theo_ca.csv", dtype={"genome_id": str})
    cot = [f"chac_{a:.2f}" for a in ALPHAS]
    for c in cot:
        T[c] = T[c].astype(str) == "True"
    L = pd.read_csv(HAL / "hal_theo_bo_gen.csv", dtype={"genome_id": str})
    J = T.merge(L[["tap", "nhom", "thuoc", "genome_id", "khang", "mang_allele", "chac_R", "chac_quy_tac"]],
                on=["tap", "nhom", "thuoc", "genome_id"], suffixes=("", "_hal"))
    print(f"ghep {len(T)} dong voi HAL: {len(J)}; nhan khop {float((J.khang == J.khang_hal).mean()):.4f}")
    trung = int((J["chac_0.10"] == (J.chac_R == 1)).sum())
    print(f"CONG alpha 0,10 trung chac_R cua HAL: {trung} tren {len(J)} -> "
          f"{'QUA' if trung == len(J) else 'TRUOT'}")
    out = []
    for tap in ["moi", "doi_chung"]:
        D = J[J.tap == tap]
        K = D[D.khang == 1]
        qt = D.mang_allele == 0
        out.append(dict(tap=tap, cach="quy tac gene", alpha=np.nan, chac=float(qt.mean()),
                        bo_sot=int((K.mang_allele == 0).sum()), khang=len(K)))
        for a, c in zip(ALPHAS, cot):
            out.append(dict(tap=tap, cach="duong ong", alpha=a, chac=float(D[c].mean()),
                            bo_sot=int(K[c].sum()), khang=len(K)))
            out.append(dict(tap=tap, cach="ghep", alpha=a, chac=float((D[c] & qt).mean()),
                            bo_sot=int((K[c] & (K.mang_allele == 0)).sum()), khang=len(K)))
    B = pd.DataFrame(out)
    B.to_csv(OUT / "har_bang.csv", index=False)
    print(B.round(4).to_string(index=False))
    g = B[B.tap == "moi"].set_index(["cach", "alpha"])
    c20, b20 = float(g.loc[("ghep", 0.20), "chac"]), int(g.loc[("ghep", 0.20), "bo_sot"])
    c40, b40 = float(g.loc[("ghep", 0.40), "chac"]), int(g.loc[("ghep", 0.40), "bo_sot"])
    print("\n=== CHAM (muoi serovar moi) ===")
    print(f"HAR1 ghep 0,20 goi chac tu 0,6826: {c20:.4f} -> {'DAT' if c20 >= 0.6826 else 'TRUOT'}")
    print(f"HAR2 ghep 0,20 bo sot khong qua 45: {b20} -> {'DAT' if b20 <= 45 else 'TRUOT'}")
    print(f"HAR3 ghep 0,40 goi chac tu 0,80: {c40:.4f} -> {'DAT' if c40 >= 0.80 else 'TRUOT'}")
    print(f"HAR4 ghep 0,40 bo sot it hon 49: {b40} -> {'DAT' if b40 < 49 else 'TRUOT'}")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("--chay", action="store_true")
    ap.add_argument("--cham", action="store_true")
    a = ap.parse_args()
    if a.chay:
        chay()
    if a.cham:
        cham()


if __name__ == "__main__":
    main()
