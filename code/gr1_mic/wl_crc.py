"""Pilot WL: CRC theo dong xau nhat, tren du lieu tho da luu cua dot HAH. Khong khop mo hinh moi."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hah_cham as HC                                        # noqa: E402

SRC = ROOT / "results/mic_kiem_soat_rui_ro_20270221"
OUT = ROOT / "results/mic_crc_dong_xau_nhat_20261214"
QU = ["amoxicillin/clavulanic acid", "chloramphenicol", "gentamicin", "nalidixic acid"]
KD = ["cefoxitin", "sulfisoxazole"]
KMIN = 5


def lam_wl(C, a):
    """max theo dong cua phan vi (1-a) thuc nghiem cua m tren ca khang."""
    lams = []
    for _, d in C[C.y == 1].groupby("dong"):
        if len(d) >= KMIN:
            lams.append(float(np.quantile(d.m.values, 1 - a, method="higher")))
    return max(lams) if lams else None


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for duoi, thuoc in [("", QU), ("_kiem_duyet", KD)]:
        meta, hc, te = HC.doc(duoi)
        for (ab, cham), T in te.groupby(["thuoc", "cham"]):
            if ab not in thuoc or (T.F_gop == "").any():
                continue
            s = int(meta.loc[ab, "s"])
            m_te = HC.ma_tran(T.F_gop)[:, s]
            y = T.y.values
            C = hc[(hc.thuoc == ab) & (hc.cham == cham) & (hc.so_do == "gop")]
            mR = C.m.values[C.y.values == 1]
            for a in (0.05, 0.10):
                lp, c = HC.lam_crc(mR, len(mR), a)
                kt_p = c >= 0
                lw = lam_wl(C, a)
                lwp = max(lw, lp) if (lw is not None and kt_p) else None
                for nh, lam in (("P", lp if kt_p else None), ("WL", lw), ("WLP", lwp)):
                    r = dict(thuoc=ab, cham=cham, alpha=a, nhanh=nh, n_te=len(T), n_R=int(y.sum()),
                             kha_thi=lam is not None)
                    if lam is not None:
                        goi = m_te > lam + 1e-12
                        r.update(lam=lam, n_goi=int(goi.sum()), n_bo_sot=int((goi & (y == 1)).sum()))
                    rows.append(r)
            # duong ong khuyen nghi
            goi = T.chac_kn.values
            rows.append(dict(thuoc=ab, cham=cham, alpha=0.10, nhanh="KN", n_te=len(T), n_R=int(y.sum()),
                             kha_thi=True, n_goi=int(goi.sum()), n_bo_sot=int((goi & (y == 1)).sum())))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "wl_theo_o.csv", index=False)
    # tap o kha thi cho P va WL cung luc, theo alpha
    pd.set_option("display.width", 200)
    for a in (0.05, 0.10):
        D = R[(R.alpha == a) & R.kha_thi]
        cells = None
        for nh in ("P", "WL", "WLP"):
            k = set(zip(D[D.nhanh == nh].thuoc, D[D.nhanh == nh].cham))
            cells = k if cells is None else cells & k
        kn = R[R.nhanh == "KN"]
        kn = kn[[(t, c) in cells for t, c in zip(kn.thuoc, kn.cham)]]
        print(f"\n=== alpha {a}: {len(cells)} o kha thi cho ca ba nhanh ===")
        out = []
        for nh in ("P", "WL", "WLP"):
            d = D[(D.nhanh == nh) & np.array([(t, c) in cells for t, c in zip(D.thuoc, D.cham)])]
            out.append((nh, d.n_bo_sot.sum(), d.n_R.sum(), d.n_bo_sot.sum() / d.n_R.sum(),
                        d.n_goi.sum() / d.n_te.sum()))
        out.append(("KN(0.10)", kn.n_bo_sot.sum(), kn.n_R.sum(), kn.n_bo_sot.sum() / kn.n_R.sum(),
                    kn.n_goi.sum() / kn.n_te.sum()))
        print(pd.DataFrame(out, columns=["nhanh", "bo_sot", "n_R", "VME", "chac"]).round(4).to_string(index=False))
        print("theo thuoc VME:")
        d = D[[(t, c) in cells for t, c in zip(D.thuoc, D.cham)]]
        g = d.groupby(["thuoc", "nhanh"])[["n_bo_sot", "n_R"]].sum()
        g["VME"] = g.n_bo_sot / g.n_R
        print(g.VME.unstack().round(4).to_string())
        # o vo nhat cua P
        w = d[d.nhanh == "P"].assign(v=lambda x: x.n_bo_sot / x.n_R).sort_values("v", ascending=False).head(3)
        for _, r in w.iterrows():
            q = d[(d.thuoc == r.thuoc) & (d.cham == r.cham)].set_index("nhanh")
            print(f"  o xau {r.thuoc} / {r.cham}: bo_sot P {q.loc['P','n_bo_sot']}  WL {q.loc['WL','n_bo_sot']} "
                  f"WLP {q.loc['WLP','n_bo_sot']} / {q.loc['P','n_R']}")
    # so o khong kha thi
    for a in (0.05, 0.10):
        D = R[(R.alpha == a) & (R.nhanh.isin(["P", "WL"]))]
        print(f"alpha {a}: o khong kha thi P {int((~D[D.nhanh=='P'].kha_thi).sum())}, "
              f"WL {int((~D[D.nhanh=='WL'].kha_thi).sum())} / {int((D.nhanh=='P').sum())}")


if __name__ == "__main__":
    main()

