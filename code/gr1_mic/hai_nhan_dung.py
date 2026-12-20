"""Dot HAI, phan tich phu MO TA (khong cham): ti le bo sot voi nhan khang DUNG theo CLSI.

Phien HAH chi ra quy uoc `t >= log2(R)` goi sai ca kiem duyet phai "> v" khi 2v = R (sulfisoxazole
227 ca, cefoxitin 10 ca). Dot HAI giu quy uoc cu cho moi phep cham de so duoc voi HAB; tep nay tinh
lai ti le bo sot voi nhan dung: khang khi t >= log2(R), HOAC khi ghi "> v" va 2v >= R.
Dung du doan da luu, khong khop lai gi.

  /c/Python313/python.exe code/gr1_mic/hai_nhan_dung.py > results/mic_gcn_thu_tu_20270221/nhan_dung_hai.txt
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import chay_hi as I                                     # noqa: E402
import chay_ho as O                                     # noqa: E402
import conformal_trong_so as W                          # noqa: E402
import mo_hinh_tang_cuong as TC                         # noqa: E402

OUT = ROOT / "results/mic_gcn_thu_tu_20270221"
NHANH = ["lin", "mlp", "gcn", "xao", "don"]


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 220)
    F = pd.read_csv(OUT / "hai_theo_o.csv")
    Z = {}
    for p in sorted(OUT.glob("hai_du_doan_phan*.npz")):
        with np.load(p) as z:
            Z.update({k: z[k] for k in z.files})
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    o = []
    for ab, Fd in F.groupby("thuoc", sort=False):
        smax, rmin = H.CLSI.get(ab, (None, None))
        if smax is None:
            continue
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        K = len(lv)
        cx = kind == 0
        y_cu = t >= np.log2(rmin)
        y_dung = y_cu | ((kind == 2) & (t + 1.0 >= np.log2(rmin)))
        sero = g.serovar.values
        for cham in Fd.cham:
            k0 = f"{ab}|{cham}"
            ite_all = np.flatnonzero(sero == cham)
            cl = []
            for tt in sorted(set(sero) - {cham}):
                ihc = np.flatnonzero((sero == tt) & cx)
                ipt = np.flatnonzero((sero != cham) & (sero != tt))
                if len(ihc) < 10 or len(ipt) < 80 or len(np.unique(j[ipt])) < 2:
                    continue
                cl.append((tt, ihc))
            wc, wt = Z[f"{k0}|wc"], Z[f"{k0}|wt"]
            r = dict(thuoc=ab, cham=cham, n_te_all=len(ite_all), n_khang_cu=int(y_cu[ite_all].sum()),
                     n_khang_dung=int(y_dung[ite_all].sum()))
            for nh in NHANH:
                th = Z[f"{k0}|{nh}|chinh|theta"]
                P = TC.du_doan(th, lambda A, e=Z[f"{k0}|{nh}|chinh|eta_te"]: e, None, lv)[2]
                d1 = []
                for tt, ihc in cl:
                    Pc = TC.du_doan(Z[f"{k0}|{nh}|cheo|{tt}|theta"],
                                    lambda A, e=Z[f"{k0}|{nh}|cheo|{tt}|eta"]: e, None, lv)[2]
                    d1.append(O.khoi_duoi(Pc, j[ihc]))
                D1 = np.concatenate(d1)
                U = O.can_tren(P, O.nguong(D1))
                q1 = np.array([W.nguong_co_trong_so(D1, wc, wt[i], 0.10) for i in range(len(ite_all))])
                Uw = np.array([O.can_tren(P[i:i + 1], q1[i])[0] for i in range(len(ite_all))], int)
                yd = y_dung[ite_all]
                for p, UU in (("", U), ("w", Uw)):
                    cn = lv[UU] <= np.log2(smax)
                    r[f"bo_sot{p}_dung_{nh}"] = (float((cn & yd).sum() / yd.sum()) if yd.sum() >= 5
                                                 else np.nan)
            o.append(r)
    R = pd.DataFrame(o)
    R.to_csv(OUT / "hai_nhan_dung_theo_o.csv", index=False)
    print(f"{len(R)} o tren bay thuoc co nguong; so ca khang quy uoc cu {int(R.n_khang_cu.sum())}, "
          f"nhan dung {int(R.n_khang_dung.sum())}")
    print(R.groupby("thuoc")[["n_khang_cu", "n_khang_dung"]].sum().to_string())
    print("\n=== ti le bo sot gop, nhan dung, ban KHONG LOC (trong so so ca khang dung) ===")
    for p, ten in (("", "P1"), ("w", "P2")):
        v = {}
        for nh in NHANH:
            c = f"bo_sot{p}_dung_{nh}"
            gg = R[R[c].notna()]
            v[nh] = float((gg[c] * gg.n_khang_dung).sum() / gg.n_khang_dung.sum())
        print(f"   {ten}: " + "  ".join(f"{k} {x:.4f}" for k, x in v.items())
              + f"   (so o xac dinh {int(R[f'bo_sot{p}_dung_lin'].notna().sum())})")


if __name__ == "__main__":
    main()
