"""Phep kiem suc khoe: do dong thuan thiet yeu cua mo hinh nen, chia theo serovar giu lai.

Khong phai mot dot co chot truoc. Muc dich: biet mo hinh nen co nam trong tam nganh bao hay khong.

  /c/Python313/python.exe code/gr1_mic/do_dong_thuan.py --out results/mic_do_dong_thuan_20270212
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import chay_hi as I                                     # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    THUOC = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    o = []
    for ab in THUOC:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1,
                        np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        cx = kind == 0
        sero = g.serovar.values
        n, dung, ea = 0, 0, 0
        for cham in sorted(set(sero)):
            te = (sero == cham) & cx
            if te.sum() < 20:
                continue
            itr = np.flatnonzero(sero != cham)
            if len(itr) < 120 or len(np.unique(j[itr])) < 2:
                continue
            th, be = TT.fit(Xg[itr], j[itr], kind[itr], len(lv), lam=1.0)
            _, mod, _ = TT.predict_grid(th, be, Xg[np.flatnonzero(te)], lv)
            tt = t[te]
            n += len(tt)
            dung += int((mod == tt).sum())
            ea += int((np.abs(mod - tt) <= 1).sum())
        if n:
            o.append(dict(thuoc=ab, n=n, dung_het=dung / n, EA=ea / n,
                          n_kiem_duyet=int((kind != 0).sum()), n_tat_ca=len(t)))
    D = pd.DataFrame(o)
    D.to_csv(out / "dong_thuan_theo_thuoc.csv", index=False)
    print(D.round(4).to_string(index=False))
    print(f"\nEA gop theo ca: {(D.EA * D.n).sum() / D.n.sum():.4f}")
    print(f"EA trung binh theo thuoc, bo ciprofloxacin: "
          f"{D[D.thuoc != 'ciprofloxacin'].EA.mean():.4f}")
    print(f"da ghi {out / 'dong_thuan_theo_thuoc.csv'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_do_dong_thuan_20270212")
    main(ap.parse_args())
