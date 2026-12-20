"""Dot HE: do lai ba ket qua loi cua dem nay tren ba loai khac, khong can dac trung bo gen.

  1. ty le kiem duyet theo tung thuoc
  2. san hang so cua essential agreement
  3. chenh lech giua hang so chon theo HOP LY (B0) va hang so chon theo GIA TRI HAY GAP (B0m)

Muc 3 la phien ban gon nhat cua ket qua dem nay: cung mot mo hinh mot tham so, hai muc tieu uoc luong,
va essential agreement chenh nhau bao nhieu.

  /c/Python313/python.exe code/gr1_mic/he_phan_tich.py --out results/mic_kiem_duyet_20270124
"""
from pathlib import Path
import argparse
import json
import re
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H   # noqa: E402

LOAI = {"573": "Klebsiella pneumoniae", "562": "Escherichia coli", "287": "Pseudomonas aeruginosa"}
N_MIN = 300          # quy tac rong, giong dot HC
V_MIN = 4


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 300)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    rows = []
    for tx, ten in LOAI.items():
        f = out / f"he_mic_{tx}.json"
        if not f.exists():
            print(f"{ten}: chua co du lieu", flush=True)
            continue
        d = pd.DataFrame(json.loads(f.read_text()))
        d["genome_id"] = d.genome_id.astype(str)
        d["v"] = pd.to_numeric(d.measurement_value if "measurement_value" in d.columns
                               else d.measurement.map(
                                   lambda x: (re.match(r"^(<=|>=|<|>|=)?\s*([0-9.]+)$", x.strip()).group(2)
                                              if isinstance(x, str)
                                              and re.match(r"^(<=|>=|<|>|=)?\s*([0-9.]+)$", x.strip())
                                              else None)), errors="coerce")
        d["sign"] = d.measurement_sign.fillna("").replace("", "=")
        d = d[d.v.notna() & (d.measurement_unit == "mg/L")].drop_duplicates(["genome_id", "antibiotic"])
        d["t"] = d.v.map(H.snap)
        d = d[d.t.notna()]
        print(f"\n=== {ten}: {len(d)} cap bo gen voi thuoc, {d.genome_id.nunique()} bo gen", flush=True)
        for ab, g in d.groupby("antibiotic"):
            if len(g) < N_MIN or g.t.nunique() < V_MIN:
                continue
            t = g.t.to_numpy()
            lo, hi = H.intervals(t, g.sign.to_numpy())
            mode = float(pd.Series(t).mode()[0])
            mu, sg = H.fit_const(lo, hi)
            rows.append(dict(loai=ten, thuoc=ab, n=len(g), n_gia_tri=int(g.t.nunique()),
                             kiem_duyet=round(float(np.mean(g.sign.to_numpy() != "=")), 4),
                             trai=round(float(np.mean(np.isin(g.sign.to_numpy(), ["<=", "<"]))), 4),
                             phai=round(float(np.mean(np.isin(g.sign.to_numpy(), [">", ">="]))), 4),
                             EA_san_hang_so=round(float(np.mean(np.abs(t - mode) <= 1)), 4),
                             EA_hang_so_hop_ly=round(float(np.mean(np.abs(np.round(mu) - t) <= 1)), 4),
                             mu_hop_ly=round(mu, 2), sigma=round(sg, 2), gia_tri_hay_gap=round(mode, 2)))
    R = pd.DataFrame(rows)
    R["chenh_lech"] = (R.EA_san_hang_so - R.EA_hang_so_hop_ly).round(4)
    R.to_csv(out / "he_ket_qua.csv", index=False)
    print("\n=== KET QUA, ba loai khac ===")
    print(R[["loai", "thuoc", "n", "kiem_duyet", "EA_san_hang_so", "EA_hang_so_hop_ly",
             "chenh_lech", "mu_hop_ly"]].to_string(index=False))
    print(f"\nso cap loai voi thuoc dat quy tac rong: {len(R)}")
    print(f"ty le kiem duyet: trung vi {R.kiem_duyet.median():.3f}, "
          f"tu {R.kiem_duyet.min():.3f} toi {R.kiem_duyet.max():.3f}")
    print(f"chenh lech EA giua hai cach chon hang so: trung vi {R.chenh_lech.median():.3f}, "
          f"lon nhat {R.chenh_lech.max():.3f}")
    r = float(np.corrcoef(R.kiem_duyet, R.chenh_lech)[0, 1])
    print(f"tuong quan giua ty le kiem duyet va chenh lech: r = {r:.3f}")
    print(f"so cap ma hang so hop ly cho EA duoi 0,5 trong khi san hang so tu 0,8: "
          f"{int(((R.EA_hang_so_hop_ly < 0.5) & (R.EA_san_hang_so >= 0.8)).sum())}")
    print("\nda ghi", out / "he_ket_qua.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_kiem_duyet_20270124")
    main(ap.parse_args())
