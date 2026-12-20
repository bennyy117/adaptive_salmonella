"""Chay lai cac nhanh cua dot HC duoi phep chia NGAU NHIEN, de cham duoc HC6.

HC6 viet: "khi bo mot serovar thi moi nhanh co dac trung mat EA nhieu hon san B0 mat". Cau ay can mot
moc KHONG bo serovar de so, ma dot HC chi chay phep chia bo mot serovar nen khong cham duoc. Phep soat
doc lap da chi ra dung chuyen do.

O day chay lai dung cac nhanh ay tren tam fold NGAU NHIEN cung co, roi so EA voi phep chia theo serovar.
Hieu giua hai ben la "mat mat do bo serovar".

  /c/Python313/python.exe code/gr1_mic/hf_chia_ngau_nhien.py --out results/mic_tu_choi_20270125
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H     # noqa: E402
import chay_hd as D     # noqa: E402
CU = ROOT / "results/mic_kiem_duyet_20270124"


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    lab, mach, X, sv = H.load()
    fold = pd.read_csv(CU / "hc_fold.csv")
    from sklearn.linear_model import Ridge
    from sklearn.model_selection import KFold

    rows = []
    for ab in sorted(fold.thuoc.unique()):
        d = lab[lab.antibiotic == ab].set_index("genome_id")
        keys = [k for k in d.index if k in X.index and k in sv.index and pd.notna(sv[k])]
        d = d.loc[keys]
        Xm = X.loc[keys].to_numpy()
        t = d.t.to_numpy()
        lo, hi = H.intervals(t, d.sign.to_numpy())
        rng = np.random.default_rng(2026)
        fo = rng.permutation(np.arange(len(keys)) % 8)        # tam fold ngau nhien cung co
        P = {k: np.full(len(keys), np.nan) for k in ["B0", "B0m", "B1", "B2", "M1"]}
        for f in range(8):
            te = fo == f
            tr = ~te
            if tr.sum() < 200 or te.sum() < 20:
                continue
            Xtr, Xte = Xm[tr], Xm[te]
            ltr, htr = lo[tr], hi[tr]
            m0c, _ = H.fit_const(ltr, htr)
            P["B0"][te] = m0c
            P["B0m"][te] = pd.Series(t[tr]).mode()[0]
            ktr = ["".join(map(str, r.astype(int))) for r in Xtr]
            kte = ["".join(map(str, r.astype(int))) for r in Xte]
            tab = pd.Series(t[tr]).groupby(pd.Series(ktr)).median()
            P["B1"][te] = [tab.get(k, m0c) for k in kte]
            best, bl = np.inf, 1.0
            kf = KFold(5, shuffle=True, random_state=42)
            for lam in [0.1, 1, 10, 100, 1000]:
                e = []
                for i1, i2 in kf.split(Xtr):
                    m = Ridge(alpha=lam).fit(Xtr[i1], t[tr][i1])
                    e.append(((m.predict(Xtr[i2]) - t[tr][i2]) ** 2).mean())
                if np.mean(e) < best:
                    best, bl = np.mean(e), lam
            P["B2"][te] = Ridge(alpha=bl).fit(Xtr, t[tr]).predict(Xte)
            best2, bl2 = -np.inf, 1.0
            for lam in [0.1, 1, 10, 100, 1000]:
                e = []
                for i1, i2 in kf.split(Xtr):
                    b, sg = H.fit_cens_lin(Xtr[i1], ltr[i1], htr[i1], lam)
                    mu2 = np.hstack([np.ones((len(i2), 1)), Xtr[i2]]) @ b
                    e.append(H.cens_ll(mu2, sg, ltr[i2], htr[i2]).mean())
                if np.mean(e) > best2:
                    best2, bl2 = np.mean(e), lam
            b, _ = H.fit_cens_lin(Xtr, ltr, htr, bl2)
            P["M1"][te] = np.hstack([np.ones((te.sum(), 1)), Xte]) @ b
        for arm, p in P.items():
            m = np.isfinite(p)
            if m.sum():
                rows.append(dict(thuoc=ab, nhanh=arm, chia="ngau_nhien",
                                 EA_chat=float(D.ea_chat(p[m], t[m]).mean()), n=int(m.sum())))
        print(f"{ab}: xong", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(out / "hf_chia_ngau_nhien.csv", index=False)

    S = pd.read_csv(CU / "hd_ket_qua.csv")
    sero = S.pivot(index="thuoc", columns="nhanh", values="EA_chat")
    ngau = R.pivot(index="thuoc", columns="nhanh", values="EA_chat")
    arms = ["B0", "B0m", "B1", "B2", "M1"]
    mat = (ngau[arms] - sero[arms]).round(4)
    print("\n=== MAT MAT EA DO BO SEROVAR (chia ngau nhien tru chia theo serovar) ===")
    print(mat.to_string())
    print("\n=== CHAM HC6 ===")
    print("HC6: khi bo mot serovar, MOI nhanh co dac trung mat EA nhieu hon san B0 mat")
    ok = 0
    for ab in mat.index:
        dh = {a: float(mat[a][ab]) for a in ["B1", "B2", "M1"]}
        b0 = float(mat["B0"][ab])
        hon = all(v > b0 for v in dh.values())
        ok += hon
        print(f"  {ab:32s} B0 {b0:+.4f} | B1 {dh['B1']:+.4f} B2 {dh['B2']:+.4f} M1 {dh['M1']:+.4f} "
              f"-> {'dung' if hon else 'khong'}")
    print(f"\n  dung o {ok} / {len(mat)} thuoc -> HC6 {'DAT' if ok == len(mat) else 'TRUOT'} "
          f"(tien dang ky viet 'moi nhanh', nen can 14 / 14)")
    print("\nda ghi", out / "hf_chia_ngau_nhien.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_tu_choi_20270125")
    main(ap.parse_args())
