"""Dot HD: hai cach tinh essential agreement, va nhanh thu tu co kiem duyet M2.

Chot truoc o results/mic_kiem_duyet_20270124/PREREGISTRATION_HD.md.

Dung lai lambda ma dot HC da chon ben trong tap huan luyen (doc tu hc_fold.csv) cho B2 va M1, nen
khong chon sieu tham so lai tren tap danh gia. M2 chon lambda bang CV 3 manh ben trong tap huan luyen.
Luu du doan tung bo gen de moi thuoc do ve sau deu tinh lai duoc ma khong phai khop lai.

  /c/Python313/python.exe code/gr1_mic/chay_hd.py --out results/mic_kiem_duyet_20270124
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H              # noqa: E402
import mo_hinh_thu_tu as OR      # noqa: E402


def ea_chat(p, t):
    return np.abs(np.round(p) - t) <= 1


def ea_khoan(p, t, sign):
    """EA khoan dung: du doan nam trong vong mot bac cua MOT gia tri nao do ma so do cho phep."""
    r = np.round(p)
    out = np.abs(r - t) <= 1
    left = np.isin(sign, ["<=", "<"])
    right = np.isin(sign, [">", ">="])
    out = np.where(left, r <= t + 1, out)
    out = np.where(right, r >= t - 1, out)
    return out


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 260)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    lab, mach, X, sv = H.load()
    fold = pd.read_csv(out / "hc_fold.csv")
    drugs = sorted(fold.thuoc.unique())
    print(f"thuoc: {len(drugs)}", flush=True)
    from sklearn.linear_model import Ridge
    from sklearn.model_selection import KFold

    all_pred, rows = [], []
    for ab in drugs:
        d = lab[lab.antibiotic == ab].set_index("genome_id")
        keys = [k for k in d.index if k in X.index and k in sv.index and pd.notna(sv[k])]
        d = d.loc[keys]
        Xm = X.loc[keys].to_numpy()
        t = d.t.to_numpy()
        sign = d.sign.to_numpy()
        lo, hi = H.intervals(t, sign)
        serov = sv.reindex(keys).to_numpy()
        mp = mach[mach.antibiotic == ab].set_index("genome_id").t.reindex(keys).to_numpy()
        # Luoi bac cho mo hinh thu tu. Mot so do ghi "> v" nghia la gia tri that nam TREN bac v, nen
        # neu v la bac cao nhat thi phai them mot bac nua o tren, khong thi hop ly cua no bang 0.
        # Tuong tu, mot so do "<= v" o bac thap nhat van on vi P(bac <= thap nhat) khac 0.
        kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
        levels = np.sort(np.unique(t))
        if (kind == 2).any() and t[kind == 2].max() >= levels[-1]:
            levels = np.append(levels, levels[-1] + 1.0)
        K = len(levels)
        jj = np.searchsorted(levels, t)
        P = {k: np.full(len(keys), np.nan) for k in ["B0", "B0m", "B1", "B2", "B3", "M1", "M2"]}
        P["B3"] = mp.copy()
        fb = fold[fold.thuoc == ab].set_index("serovar")
        for s in np.unique(serov):
            te = serov == s
            tr = ~te
            if s not in fb.index:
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
            P["B2"][te] = Ridge(alpha=float(fb.lam_B2[s])).fit(Xtr, t[tr]).predict(Xte)
            b, _ = H.fit_cens_lin(Xtr, ltr, htr, float(fb.lam_M1[s]))
            P["M1"][te] = np.hstack([np.ones((te.sum(), 1)), Xte]) @ b
            # M2: thu tu co kiem duyet, lambda chon ben trong tap huan luyen
            best, bl = -np.inf, 1.0
            kf = KFold(3, shuffle=True, random_state=42)
            for lam in [1.0, 10.0, 100.0]:
                e = []
                for i1, i2 in kf.split(Xtr):
                    try:
                        th, be = OR.fit(Xtr[i1], jj[tr][i1], kind[tr][i1], K, lam)
                        e.append(OR.loglik(th, be, Xtr[i2], jj[tr][i2], kind[tr][i2]))
                    except Exception:      # noqa: BLE001
                        e.append(-99)
                if np.mean(e) > best:
                    best, bl = np.mean(e), lam
            try:
                th, be = OR.fit(Xtr, jj[tr], kind[tr], K, bl)
                P["M2"][te] = OR.predict_grid(th, be, Xte, levels)[0]
            except Exception as ex:        # noqa: BLE001
                print(f"   M2 khong hoi tu o {ab} / {s}: {type(ex).__name__}", flush=True)
        ok = np.isfinite(P["B0"])
        all_pred.append(pd.DataFrame({"thuoc": ab, "key": keys, "serovar": serov, "t": t,
                                      "sign": sign, **{k: v for k, v in P.items()}}))
        print(f"\n=== {ab} (kiem duyet {np.mean(sign != '='):.3f}) ===", flush=True)
        for arm in ["B0", "B0m", "B1", "B2", "B3", "M1", "M2"]:
            p = P[arm]
            m = ok & np.isfinite(p)
            if m.sum() == 0:
                continue
            sg = H.sigma_for(p[m], lo[m], hi[m])
            rows.append(dict(thuoc=ab, nhanh=arm, n=int(m.sum()),
                             kiem_duyet=round(float(np.mean(sign != "=")), 4),
                             EA_chat=round(float(ea_chat(p[m], t[m]).mean()), 4),
                             EA_khoan=round(float(ea_khoan(p[m], t[m], sign[m]).mean()), 4),
                             trung_khoang=round(float(np.mean((p[m] > lo[m]) & (p[m] <= hi[m]))), 4),
                             log_hop_ly=round(float(H.cens_ll(p[m], sg, lo[m], hi[m]).mean()), 4)))
            r = rows[-1]
            print(f"   {arm:4s} EA_chat {r['EA_chat']:.4f}  EA_khoan {r['EA_khoan']:.4f}  "
                  f"trung_khoang {r['trung_khoang']:.4f}  log_hop_ly {r['log_hop_ly']:.4f}", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(out / "hd_ket_qua.csv", index=False)
    pd.concat(all_pred, ignore_index=True).to_csv(out / "hd_du_doan.csv", index=False)
    print("\n=== EA CHAT ==="); print(R.pivot(index="thuoc", columns="nhanh", values="EA_chat").round(3).to_string())
    print("\n=== EA KHOAN DUNG ==="); print(R.pivot(index="thuoc", columns="nhanh", values="EA_khoan").round(3).to_string())
    print("\n=== LOG HOP LY ==="); print(R.pivot(index="thuoc", columns="nhanh", values="log_hop_ly").round(3).to_string())
    print("\nda ghi", out / "hd_ket_qua.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_kiem_duyet_20270124")
    main(ap.parse_args())
