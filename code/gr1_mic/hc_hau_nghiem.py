"""Dot HC, phan HAU NGHIEM: them hai san hang so nua, va do truc tiep cho essential agreement hong.

Vi sao can. Tien dang ky dinh nghia B0 la hang so uoc luong bang hop ly co kiem duyet. Khi chay ra
moi thay B0 cho EA rat thap (vi du 0,25 o amoxicillin clavulanate) trong khi bang dieu tra o muc 1
cua tien dang ky ghi san 0,723. Hai con so ay la hai hang so KHAC NHAU:

  B0   hang so toi uu cho HOP LY, tuc doan gia tri that an sau kiem duyet
  B0m  hang so toi uu cho EA, tuc doan dung gia tri hay duoc GHI ra

Chung khac nhau vi EA cham voi gia tri ghi, ma gia tri ghi thi bi kiem duyet. Day la hau nghiem,
nghi ra sau khi thay so, va phai ghi ro the.

  /c/Python313/python.exe code/gr1_mic/hc_hau_nghiem.py --out results/mic_kiem_duyet_20270124
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H   # noqa: E402


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    lab, mach, X, sv = H.load()
    R = pd.read_csv(out / "hc_ket_qua.csv")
    drugs = sorted(R.thuoc.unique())
    rows = []
    for ab in drugs:
        d = lab[lab.antibiotic == ab].set_index("genome_id")
        keys = [k for k in d.index if k in X.index and k in sv.index and pd.notna(sv[k])]
        d = d.loc[keys]
        t = d.t.to_numpy()
        lo, hi = H.intervals(t, d.sign.to_numpy())
        serov = sv.reindex(keys).to_numpy()
        pm = np.full(len(keys), np.nan)
        for s in np.unique(serov):
            te = serov == s
            tr = ~te
            if tr.sum() < 200 or te.sum() < 20:
                continue
            pm[te] = pd.Series(t[tr]).mode()[0]        # hang so toi uu cho EA
        m = np.isfinite(pm)
        ea = float(np.mean(np.abs(np.round(pm[m]) - t[m]) <= 1))
        hit = float(np.mean((pm[m] > lo[m]) & (pm[m] <= hi[m])))
        sg = H.sigma_for(pm[m], lo[m], hi[m])
        ll = float(H.cens_ll(pm[m], sg, lo[m], hi[m]).mean())
        rows.append(dict(thuoc=ab, nhanh="B0m", n=int(m.sum()), EA=round(ea, 4),
                         trung_khoang=round(hit, 4), log_hop_ly=round(ll, 4), sigma=round(sg, 3)))
        print(f"{ab}: B0m EA {ea:.4f}  trung_khoang {hit:.4f}  log_hop_ly {ll:.4f}", flush=True)
    P = pd.DataFrame(rows)
    P.to_csv(out / "hc_hau_nghiem.csv", index=False)
    A = pd.concat([R, P], ignore_index=True)
    A.to_csv(out / "hc_tat_ca.csv", index=False)

    print("\n=== ESSENTIAL AGREEMENT, moi nhanh ===")
    ea = A.pivot(index="thuoc", columns="nhanh", values="EA")
    print(ea.round(3).to_string())
    print("\n=== TRUNG KHOANG that ===")
    print(A.pivot(index="thuoc", columns="nhanh", values="trung_khoang").round(3).to_string())
    print("\n=== LOG HOP LY co kiem duyet ===")
    ll = A.pivot(index="thuoc", columns="nhanh", values="log_hop_ly")
    print(ll.round(3).to_string())

    print("\n=== CHAM DU DOAN ===")
    n = len(ea)
    hc1 = int((ll.M1 > ll.B2).sum())
    print(f"HC1 M1 hon B2 o log hop ly, tren {n} thuoc: {hc1} -> {'DAT' if hc1 >= 10 else 'TRUOT'} (can 10)")
    d2 = float((ea.M1 - ea.B2).mean())
    print(f"HC2 M1 tru B2 tren EA, trung binh: {d2:+.4f} -> {'DAT' if d2 <= 0.02 else 'TRUOT'} (can khong qua 0,02)")
    hc3 = int(((ea.B1 > ea.B2) & (ea.B1 > ea.M1)).sum())
    print(f"HC3 B1 hon ca B2 lan M1 tren EA: {hc3} -> {'DAT' if hc3 >= 10 else 'TRUOT'} (can 10)")
    hc4 = int((ea.B3 > ea.B0).sum())
    print(f"HC4 B3 hon san B0 tren EA: {hc4} -> {'DAT' if hc4 >= 12 else 'TRUOT'} (can 12)")
    hc5 = []
    for ab in ["tetracycline", "ampicillin"]:
        if ab in ea.index:
            hc5.append(bool(max(ea.B2[ab], ea.M1[ab]) > ea.B1[ab]))
    print(f"HC5 o tetracycline va ampicillin, co nhanh mo hinh hon B1: {hc5} -> "
          f"{'DAT' if any(hc5) else 'TRUOT'}")
    hc7 = int((ea.B3 < ea.B0m).sum())
    print(f"HC7 (dung san EA dung, tuc B0m) B3 thua san: {hc7} thuoc -> {'DAT' if hc7 >= 1 else 'TRUOT'}")
    print(f"     doi chieu, neu dung B0 nhu tien dang ky: {int((ea.B3 < ea.B0).sum())} thuoc")
    print("\n=== HAU NGHIEM: EA cham voi gia tri GHI, nen no thuong hang so che giau ===")
    cmp = pd.DataFrame({"EA_B0_hop_ly": ea.B0, "EA_B0m_hay_gap": ea.B0m,
                        "trung_khoang_B0": A.pivot(index="thuoc", columns="nhanh",
                                                   values="trung_khoang").B0,
                        "trung_khoang_B0m": A.pivot(index="thuoc", columns="nhanh",
                                                    values="trung_khoang").B0m})
    print(cmp.round(3).to_string())
    print("\nda ghi", out / "hc_tat_ca.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_kiem_duyet_20270124")
    main(ap.parse_args())
