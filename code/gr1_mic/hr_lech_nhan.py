"""HR, phan them SAU chot truoc: do dich chuyen o NHAN, thu ma khong dai luong chua gan nhan nao thay.

Khong dung de cham bat ky du doan nao cua HR. Muc dich la giai thich, va de do xem thu bao truoc
duoc do phu vo co nam trong tam voi cua du lieu chua gan nhan hay khong.

  /c/Python313/python.exe code/gr1_mic/hr_lech_nhan.py --out results/mic_bao_truoc_20270206
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402

HIEM = 0.05


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    o = []
    for ab, g in lab.groupby("antibiotic"):
        g = g.drop_duplicates("genome_id")
        g = g[g.sign == "="]                             # chi so do chinh xac, y nhu phep cham
        for cham in sorted(set(g.serovar.dropna())):
            te = g[g.serovar == cham]
            tr = g[g.serovar != cham]
            if len(te) < 20 or len(tr) < 120:
                continue
            ft = tr.t.value_counts(normalize=True)
            hiem = float(te.t.map(lambda v: ft.get(v, 0.0) < HIEM).mean())
            o.append(dict(thuoc=ab, cham=cham, n_te=len(te), n_tr=len(tr),
                          lech_nhan=float(abs(te.t.median() - tr.t.median())),
                          lech_tb=float(abs(te.t.mean() - tr.t.mean())),
                          hiem_nhan=hiem))
    L = pd.DataFrame(o)
    L.to_csv(out / "hr_lech_nhan.csv", index=False)
    print(f"da ghi {out / 'hr_lech_nhan.csv'}  ({len(L)} o)")
    print(L.sort_values("hiem_nhan", ascending=False).head(8).round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_bao_truoc_20270206")
    main(ap.parse_args())
