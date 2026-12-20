"""Dot HAJ: tinh lai HAE, HAF va nhanh quy tac gene bang danh muc allele dung.

Chot truoc o results/mic_sua_danh_muc_20270221/PREREGISTRATION_HAJ.md.
  /c/Python313/python.exe code/gr1_mic/haj_cham.py
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                      # noqa: E402
import haj_co_che_allele as A                            # noqa: E402

OUT = ROOT / "results/mic_sua_danh_muc_20270221"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    C = A.co_che()
    E = pd.read_csv(ROOT / "results/mic_co_che_bo_sot_20270219/hae_theo_ca.csv",
                    dtype={"genome": str})
    E["moi"] = [int(C.loc[g, t]) for g, t in zip(E.genome, E.thuoc)]
    r = {}
    for nh in ["nen", "co_trong_so"]:
        W = E[E.nhanh == nh]
        K = W[W.khang == 1]
        r[nh] = dict(chac=float(W.goi_chac_nhay.mean()), bo_sot=float(K.bo_sot.mean()),
                     n_bs=int(K.bo_sot.sum()),
                     n_mang=int((K.moi == 1).sum()), bs_mang=int(K[K.moi == 1].bo_sot.sum()),
                     n_thieu=int((K.moi == 0).sum()), bs_thieu=int(K[K.moi == 0].bo_sot.sum()))
        r[nh]["ti_mang"] = r[nh]["bs_mang"] / r[nh]["n_mang"]
        r[nh]["ti_thieu"] = r[nh]["bs_thieu"] / r[nh]["n_thieu"]
    print("=== nhat quan: loi goi cua duong ong phai trung voi da luu ===")
    print(f"  co trong so: bo sot {r['co_trong_so']['bo_sot']:.4f} (phai 0,0222), "
          f"dam quyet {r['co_trong_so']['chac']:.4f} (phai 0,7504)")
    print("\n=== HAE lam lai voi danh muc may ===")
    for nh in ["nen", "co_trong_so"]:
        x = r[nh]
        print(f"  {nh:12s} mang {x['n_mang']:3d} ca, bo sot {x['bs_mang']:2d} ({x['ti_mang']:.4f}) | "
              f"thieu {x['n_thieu']:2d} ca, bo sot {x['bs_thieu']:2d} ({x['ti_thieu']:.4f}) | "
              f"ti so {x['ti_thieu'] / x['ti_mang']:.1f}" if x["ti_mang"] > 0 else "")
    K = E[(E.nhanh == "co_trong_so") & (E.khang == 1) & E.bo_sot]
    print(f"  trong {len(K)} ca con bi bo sot, THIEU co che: {int((K.moi == 0).sum())}")
    print("  cac ca thieu co che bi bo sot, theo thuoc va dong:")
    print(K[K.moi == 0].groupby(["thuoc", "cham"]).size().to_string())

    # --- quy tac gene theo danh muc may ---
    lab, _, X, _ = H.load()
    lab = lab[lab.genome_id.isin(X.index)]
    q = []
    for ten, ma in A.MA.items():
        _, rmin = H.CLSI[ten]
        d = lab[lab.antibiotic == ten].drop_duplicates("genome_id")
        mang = np.array([C.loc[g, ten] == 1 for g in d.genome_id.astype(str)])
        k = (d.t >= np.log2(rmin)).values
        q.append(dict(thuoc=ten, n=len(d), n_khang=int(k.sum()), n_chac=int((~mang).sum()),
                      n_bo_sot=int((~mang & k).sum())))
    Q = pd.DataFrame(q)
    Q.to_csv(OUT / "quy_tac_gene_allele_theo_thuoc.csv", index=False)
    n, nk, nc, nb = int(Q.n.sum()), int(Q.n_khang.sum()), int(Q.n_chac.sum()), int(Q.n_bo_sot.sum())
    w = r["co_trong_so"]
    dc = nc / n - w["chac"]
    db = nb / nk - w["bo_sot"]
    print("\n=== QUY TAC GENE theo danh muc may ===")
    print(Q.to_string(index=False))
    print(f"  gop: dam quyet {nc / n:.4f} ({nc}), bo sot {nb / nk:.4f} ({nb})")
    print(f"  duong ong co trong so: dam quyet {w['chac']:.4f}, bo sot {w['bo_sot']:.4f} ({w['n_bs']})")
    print(f"  danh doi: bo {dc * n:.0f} loi goi chac de bat them {db * nk:.0f} ca khang"
          + (f" = {dc * n / (db * nk):.0f} xet nghiem moi ca" if db > 0 else
             " -> duong ong KHONG bat them ca nao"))

    # --- HAF lam lai ---
    G = pd.read_csv(ROOT / "results/mic_phan_tang_co_che_20270220/haf_theo_bo_gene.csv",
                    dtype={"genome": str})
    G["moi"] = [int(C.loc[g, t]) for g, t in zip(G.genome, G.thuoc)]
    G.to_csv(OUT / "haf_theo_bo_gene_allele.csv", index=False)
    print("\n=== HAF lam lai (bo hai dong, don vi bo gene) ===")
    for nh in ["nen", "co_trong_so"]:
        W2 = G[G.nhanh == nh]
        for ten, d in [("gop", W2), ("Saintpaul", W2[W2.serovar == "Saintpaul"]),
                       ("bay dong kia", W2[W2.serovar != "Saintpaul"])]:
            a, b = d[d.moi == 1].ti_le_bo_sot, d[d.moi == 0].ti_le_bo_sot
            print(f"  {nh:12s} {ten:13s} mang {len(a):3d}/{a.mean():.4f}  thieu {len(b):2d}/"
                  f"{b.mean():.4f}" + (f"  ti so {b.mean() / a.mean():.1f}" if a.mean() > 0 else ""))
    E.to_csv(OUT / "hae_theo_ca_allele.csv", index=False)

    # --- cham ---
    print("\n=== CHAM ===")
    x = r["co_trong_so"]
    if x["n_thieu"] < 20:
        print("HAJ1 va HAJ2 KHONG PHAI PHEP THU")
    else:
        print(f"HAJ1 thieu cao hon mang: {x['ti_thieu']:.4f} vs {x['ti_mang']:.4f} -> "
              f"{'DAT' if x['ti_thieu'] > x['ti_mang'] else 'TRUOT'}")
        rr = x["ti_thieu"] / x["ti_mang"] if x["ti_mang"] > 0 else np.inf
        print(f"HAJ2 ti so tu 10: {rr:.1f} -> {'DAT' if rr >= 10 else 'TRUOT'}")
    y = r["nen"]
    if y["bs_thieu"] < 3:
        print(f"HAJ3 KHONG PHAI PHEP THU (nhom thieu o nhanh nen chi {y['bs_thieu']} ca bo sot)")
    else:
        gm = 1 - x["ti_mang"] / y["ti_mang"]
        gt = 1 - x["ti_thieu"] / y["ti_thieu"]
        print(f"HAJ3 trong so cat nhom mang nhieu hon nhom thieu: {gm:.3f} vs {gt:.3f} -> "
              f"{'DAT' if gm > gt else 'TRUOT'}")
    if db > 0:
        tg = dc * n / (db * nk)
        print(f"HAJ4 doi chac te hon 48 (tuc tren 48): {tg:.0f} -> {'DAT' if tg > 48 else 'TRUOT'}")
    else:
        print("HAJ4 DAT theo cach manh nhat: duong ong khong bat them ca nao so voi quy tac")
    print(f"HAJ5 quy tac dam quyet tu 0,9035: {nc / n:.4f} -> {'DAT' if nc / n >= 0.9035 else 'TRUOT'}")
    W2 = G[(G.nhanh == "co_trong_so") & (G.serovar != "Saintpaul")]
    a, b = W2[W2.moi == 1].ti_le_bo_sot, W2[W2.moi == 0].ti_le_bo_sot
    if len(b) < 10:
        print(f"HAJ6 KHONG PHAI PHEP THU (thieu {len(b)})")
    else:
        print(f"HAJ6 bay dong kia, thieu cao hon mang: {b.mean():.4f} vs {a.mean():.4f} -> "
              f"{'DAT' if b.mean() > a.mean() else 'TRUOT'}  (n thieu {len(b)})")
    s = G[(G.nhanh == "co_trong_so") & (G.serovar == "Saintpaul")]
    print(f"tang Saintpaul: thieu {int((s.moi == 0).sum())}, mang {int((s.moi == 1).sum())}, "
          f"nguong 15 moi ben -> KHONG PHAI PHEP THU")


if __name__ == "__main__":
    main()
