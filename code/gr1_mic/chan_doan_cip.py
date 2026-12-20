"""Ghi ra bang chan doan cho ciprofloxacin: do lech he thong, khong phai mo hinh sup.

  /c/Python313/python.exe code/gr1_mic/chan_doan_cip.py
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import mo_hinh_thu_tu as TT                              # noqa: E402

OUT = ROOT / "results/mic_do_dong_thuan_20270212"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    o = []
    for ab in ["ciprofloxacin", "nalidixic acid"]:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1,
                        np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        sero = g.serovar.values
        md, ob = [], []
        for cham in sorted(set(sero)):
            te = (sero == cham) & (kind == 0)
            itr = np.flatnonzero(sero != cham)
            if te.sum() < 20 or len(itr) < 120 or len(np.unique(j[itr])) < 2:
                continue
            th, be = TT.fit(Xg[itr], j[itr], kind[itr], len(lv), lam=1.0)
            _, mo, _ = TT.predict_grid(th, be, Xg[np.flatnonzero(te)], lv)
            md.append(mo)
            ob.append(t[te])
        if not md:
            continue
        md, ob = np.concatenate(md), np.concatenate(ob)
        d = np.abs(md - ob)
        o.append(dict(thuoc=ab, n=len(md),
                      trong_1=float((d <= 1).mean()), trong_2=float((d <= 2).mean()),
                      trong_3=float((d <= 3).mean()), lech_tb=float(d.mean()),
                      lech_trung_vi=float(np.median(d)),
                      du_doan_pho_bien=float(pd.Series(md).mode().iloc[0]),
                      n_du_doan_pho_bien=int((md == pd.Series(md).mode().iloc[0]).sum()),
                      quan_sat_pho_bien=float(pd.Series(ob).mode().iloc[0]),
                      n_quan_sat_pho_bien=int((ob == pd.Series(ob).mode().iloc[0]).sum()),
                      ti_le_kiem_duyet_trai=float((kind == 1).mean())))
    D = pd.DataFrame(o)
    D.to_csv(OUT / "chan_doan_lech_cip.csv", index=False)
    print(D.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
