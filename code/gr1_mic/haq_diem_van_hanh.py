"""Dot HAQ: duong cong diem van hanh cua phep ghep quy tac gene voi duong ong, theo alpha.

Chot truoc o results/mic_diem_van_hanh_20270222/PREREGISTRATION_HAQ.md. KHONG doi tep ay sau khi chay.

Khung y het nhanh tuyen tinh khung phu cua HAP (tuc HAO): cohort, bo mot serovar, ma tran X, bay thuoc co
nguong, nhan dung. MOT lan khop cho moi (thuoc, serovar giu lai); chi nguong doi theo alpha.

  /c/Python313/python.exe code/gr1_mic/haq_diem_van_hanh.py --thuoc "sulfisoxazole,ciprofloxacin" --ten 1
  /c/Python313/python.exe code/gr1_mic/haq_diem_van_hanh.py --cham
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
import chay_ho as O                                      # noqa: E402
import conformal_trong_so as W                           # noqa: E402
import hap_mlp as HP                                     # noqa: E402

OUT = ROOT / "results/mic_diem_van_hanh_20270222"
ALPHAS = [0.05, 0.10, 0.20, 0.30, 0.40]


def can_tren_nhieu_alpha(m, X):
    P = m._P(m.theta_, m.f_, X)
    wc, wt = W.ti_so_mat_do(m.X_hc_, np.asarray(X, dtype=float))
    out = {}
    for a in ALPHAS:
        q = np.array([W.nguong_co_trong_so(m.diem1_, wc, wt[i], a) for i in range(len(X))])
        out[a] = np.array([O.can_tren(P[i:i + 1], q[i])[0] for i in range(len(P))], dtype=int)
    return out


def chay(args):
    lab, X = HP.huan_luyen()
    rows = []
    for ab in args.thuoc.split(","):
        t0 = time.time()
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values.astype(float)
        sero = g.serovar.values
        smax = np.log2(H.CLSI[ab][0])
        for cham in sorted(set(sero)):
            te = sero == cham
            gtr = g[~te].reset_index(drop=True)
            y = HP.nhan(gtr.t.values, gtr.sign.values, ab)
            m = HP.DuongOng("lin", ab).fit(Xg[~te], gtr.t.values, gtr.sign.values,
                                           gtr.serovar.values, khang=y, ten_lo=f"loso|{cham}")
            U = can_tren_nhieu_alpha(m, Xg[te])
            d = g[te].reset_index(drop=True)
            r = dict(thuoc=ab, nhom=cham, genome_id=d.genome_id.values,
                     khang=HP.nhan(d.t.values, d.sign.values, ab))
            for a in ALPHAS:
                r[f"chac_{a:.2f}"] = m.muc_[U[a]] <= smax
            rows.append(pd.DataFrame(r))
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    T = pd.concat(rows, ignore_index=True)
    T.to_csv(OUT / f"haq_theo_ca_{args.ten}.csv", index=False)
    print(f"da ghi haq_theo_ca_{args.ten}.csv ({len(T)} dong)", flush=True)


def cham(args):
    T = pd.concat([pd.read_csv(p, dtype={"genome_id": str}) for p in sorted(OUT.glob("haq_theo_ca_*.csv"))],
                  ignore_index=True)
    cot = [f"chac_{a:.2f}" for a in ALPHAS]
    for c in cot:
        T[c] = T[c].astype(str) == "True"
    H7 = pd.read_csv(ROOT / "results/mic_bay_thuoc_20270222/hao_theo_ca.csv", dtype={"genome": str})
    J = T.merge(H7, left_on=["thuoc", "genome_id"], right_on=["thuoc", "genome"])
    print(f"ghep: {len(T)} dong, {len(J)} khop HAO; nhan khop {float((J.khang_x == J.khang_y).mean()):.4f}")
    trung = int((J["chac_0.10"] == J.chac_trong_so).sum())
    print(f"CONG alpha 0,10 trung HAO: {trung} tren {len(J)} -> {'QUA' if trung == len(J) else 'TRUOT'}")
    K = J[J.khang_x == 1]
    qt = J.mang == 0
    rows = [dict(cach="quy tac gene", alpha=np.nan, chac=float(qt.mean()), n_chac=int(qt.sum()),
                 bo_sot=int((K.mang == 0).sum()), ti_le=float((K.mang == 0).mean()))]
    for a, c in zip(ALPHAS, cot):
        for ten, v, vk in [("duong ong", J[c], K[c]), ("ghep", J[c] & qt, K[c] & (K.mang == 0))]:
            rows.append(dict(cach=ten, alpha=a, chac=float(v.mean()), n_chac=int(v.sum()),
                             bo_sot=int(vk.sum()), ti_le=float(vk.mean())))
    B = pd.DataFrame(rows)
    B.to_csv(OUT / "haq_bang.csv", index=False)
    print(B.round(4).to_string(index=False))
    th = []
    for a, c in zip(ALPHAS, cot):
        for ab, d in J.groupby("thuoc"):
            k = d[d.khang_x == 1]
            th.append(dict(alpha=a, thuoc=ab, khang=len(k), bs_dong=int(k[c].sum()),
                           bs_ghep=int((k[c] & (k.mang == 0)).sum()),
                           chac_dong=round(float(d[c].mean()), 4),
                           chac_ghep=round(float((d[c] & (d.mang == 0)).mean()), 4)))
    pd.DataFrame(th).to_csv(OUT / "haq_theo_thuoc.csv", index=False)
    g = B.set_index(["cach", "alpha"])
    print("\n=== CHAM ===")
    mat = [float(g.loc[("duong ong", a), "chac"] - g.loc[("ghep", a), "chac"]) for a in ALPHAS]
    print("HAQ1 phep ghep mat lon nhat so voi duong ong:", round(max(mat), 4),
          "->", "DAT" if max(mat) <= 0.02 else "TRUOT", [round(x, 4) for x in mat])
    ok2 = [a for a in ALPHAS if g.loc[("ghep", a), "bo_sot"] < 30 and g.loc[("ghep", a), "chac"] >= 0.85]
    print("HAQ2 alpha vua bo sot duoi 30 vua goi chac tu 0,85:", ok2, "->", "DAT" if ok2 else "TRUOT")
    b05 = int(g.loc[("ghep", 0.05), "bo_sot"])
    print(f"HAQ3 phep ghep o alpha 0,05 bo sot {b05} -> {'DAT' if b05 <= 10 else 'TRUOT'}")
    b20, c20 = int(g.loc[("ghep", 0.20), "bo_sot"]), float(g.loc[("ghep", 0.20), "chac"])
    b10, c10 = int(g.loc[("duong ong", 0.10), "bo_sot"]), float(g.loc[("duong ong", 0.10), "chac"])
    print(f"HAQ4 ghep 0,20 ({b20}, {c20:.4f}) so voi duong ong 0,10 ({b10}, {c10:.4f}) -> "
          f"{'DAT' if (b20 <= 19 and c20 >= 0.7593) else 'TRUOT'}")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("--thuoc", default=None)
    ap.add_argument("--ten", default="1")
    ap.add_argument("--cham", action="store_true")
    args = ap.parse_args()
    cham(args) if args.cham else chay(args)


if __name__ == "__main__":
    main()
