"""Dot HP: loi nam o DAC TRUNG hay o PHUONG PHAP.

Dot HO cho thay can tren bo sot ca khang theo mot bac thang: nalidixic 100%, chloramphenicol 56,3%,
cefoxitin 2,3%, amox clav 1,4%, gentamicin 1,6%. Nhung chua biet vi sao.

  loi DAC TRUNG: ho gene khong mang co che khang cua thuoc ay, nen khong mo hinh nao lam duoc
  loi PHUONG PHAP: dac trung co tin hieu, nhung duong ong thu tu cong conformal phi mat no

Tep nay dung mot bo phan loai nhi phan THANG tren dung ma tran ho gene, cung loi chia theo serovar,
va do do nhay o do dac hieu 95%.

  /c/Python313/python.exe code/gr1_mic/chay_hp.py --out results/mic_tach_loi_20270204
"""
from pathlib import Path
import argparse
import sys
import time

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402


def nhay_tai_dac_hieu(y, s, dac_hieu=0.95):
    """Do nhay khi nguong dat sao cho do dac hieu bang muc cho truoc."""
    am = s[y == 0]
    if len(am) < 5 or (y == 1).sum() < 1:
        return np.nan
    nguong = np.quantile(am, dac_hieu)
    return float((s[y == 1] > nguong).mean())


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    o, tq = [], []
    for ab, (smax, rmin) in H.CLSI.items():
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        if len(g) < 200:
            continue
        y = (g.t.values >= np.log2(rmin)).astype(int)
        if y.sum() < 20:
            continue
        Xg = X.loc[g.genome_id].values
        sero = g.serovar.values
        t0 = time.time()
        # tuong quan tung ho gene voi nhan khang, tren TOAN BO du lieu (mo ta, HP5 va HP6)
        for k in range(Xg.shape[1]):
            if Xg[:, k].std() > 0:
                tq.append(dict(thuoc=ab, ho=X.columns[k],
                               r=float(np.corrcoef(Xg[:, k], y)[0, 1])))
        for cham in sorted(set(sero)):
            te = sero == cham
            tr = ~te
            if te.sum() < 20 or tr.sum() < 100 or len(np.unique(y[tr])) < 2:
                continue
            m = LogisticRegression(max_iter=2000, C=1.0, class_weight="balanced")
            m.fit(Xg[tr], y[tr])
            s = m.predict_proba(Xg[te])[:, 1]
            o.append(dict(thuoc=ab, cham=cham, n_te=int(te.sum()), n_khang=int(y[te].sum()),
                          nhay95=nhay_tai_dac_hieu(y[te], s),
                          auc=(float(np.mean([(a > b) + 0.5 * (a == b)
                                              for a in s[y[te] == 1] for b in s[y[te] == 0]]))
                               if y[te].sum() and (y[te] == 0).sum() else np.nan)))
        print(f"  {ab[:28]:28s} ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(o).to_csv(out / "hp_theo_o.csv", index=False)
    pd.DataFrame(tq).to_csv(out / "hp_tuong_quan.csv", index=False)
    print(f"\nda ghi {out / 'hp_theo_o.csv'}  ({len(o)} o)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_tach_loi_20270204")
    main(ap.parse_args())
