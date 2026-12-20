"""Cham M2 bang chinh phan bo cua no, thay vi quy ve mot diem cong sigma.

Vi sao can. Phep cham chung cua dot HC va HD bien moi nhanh thanh "mot diem du doan cong mot sigma
khop sau", de so sanh duoc voi nhau. Cach ay cong bang giua cac nhanh diem, nhung no VUT MAT uu the
that cua M2: M2 cho han mot phan bo roi rac tren luoi, nen hop ly cua no tinh truc tiep duoc, khong
can gia thiet Gauss nao.

No cung cho thay mot dieu ve thuoc do "trung khoang": voi M2, diem du doan lay bang KY VONG tren luoi
thi khong bao gio nam duoi bac thap nhat, nen o quan sat bi kiem duyet trai (dieu kien la diem <= bac
ghi) no gan nhu luon truot. Lay bac CO XAC SUAT LON NHAT thi khac han. Tep nay bao ca hai.

  /c/Python313/python.exe code/gr1_mic/hd_m2_rieng.py --out results/mic_kiem_duyet_20270124
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H              # noqa: E402
import chay_hd as D              # noqa: E402
import mo_hinh_thu_tu as OR      # noqa: E402


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 240)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    lab, mach, X, sv = H.load()
    fold = pd.read_csv(out / "hc_fold.csv")
    from sklearn.model_selection import KFold
    rows = []
    for ab in sorted(fold.thuoc.unique()):
        d = lab[lab.antibiotic == ab].set_index("genome_id")
        keys = [k for k in d.index if k in X.index and k in sv.index and pd.notna(sv[k])]
        d = d.loc[keys]
        Xm = X.loc[keys].to_numpy()
        t = d.t.to_numpy()
        sign = d.sign.to_numpy()
        lo, hi = H.intervals(t, sign)
        serov = sv.reindex(keys).to_numpy()
        kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
        levels = np.sort(np.unique(t))
        if (kind == 2).any() and t[kind == 2].max() >= levels[-1]:
            levels = np.append(levels, levels[-1] + 1.0)
        K = len(levels)
        jj = np.searchsorted(levels, t)
        p_ky_vong = np.full(len(keys), np.nan)
        p_bac_lon = np.full(len(keys), np.nan)
        ll_rieng = np.full(len(keys), np.nan)
        fb = fold[fold.thuoc == ab].set_index("serovar")
        for s in np.unique(serov):
            te = serov == s
            tr = ~te
            if s not in fb.index:
                continue
            Xtr, Xte = Xm[tr], Xm[te]
            best, bl = -np.inf, 1.0
            kf = KFold(3, shuffle=True, random_state=42)
            for lam in [1.0, 10.0, 100.0]:
                e = []
                for i1, i2 in kf.split(Xtr):
                    try:
                        th, be = OR.fit(Xtr[i1], jj[tr][i1], kind[tr][i1], K, lam)
                        e.append(OR.loglik(th, be, Xtr[i2], jj[tr][i2], kind[tr][i2]))
                    except Exception:     # noqa: BLE001
                        e.append(-99)
                if np.mean(e) > best:
                    best, bl = np.mean(e), lam
            th, be = OR.fit(Xtr, jj[tr], kind[tr], K, bl)
            mu, md, _ = OR.predict_grid(th, be, Xte, levels)
            p_ky_vong[te], p_bac_lon[te] = mu, md
            # log hop ly RIENG: tinh thang tu phan bo cua M2, tung quan sat cua fold nay
            n2 = int(te.sum())
            eta = Xte @ be
            C = OR._cum(th, eta)
            Cf = np.hstack([C, np.ones((n2, 1))])
            Cp = np.hstack([np.zeros((n2, 1)), C])
            idx = np.arange(n2)
            jte, kte = jj[te], kind[te]
            pp = np.where(kte == 0, Cf[idx, jte] - Cp[idx, jte],
                          np.where(kte == 1, Cf[idx, jte], 1.0 - Cf[idx, jte]))
            ll_rieng[te] = np.log(np.clip(pp, 1e-12, None))
        m = np.isfinite(p_ky_vong)
        r = dict(thuoc=ab, n=int(m.sum()), kiem_duyet=round(float(np.mean(sign != "=")), 4),
                 EA_chat_ky_vong=round(float(D.ea_chat(p_ky_vong[m], t[m]).mean()), 4),
                 EA_chat_bac_lon=round(float(D.ea_chat(p_bac_lon[m], t[m]).mean()), 4),
                 trung_khoang_ky_vong=round(float(np.mean((p_ky_vong[m] > lo[m])
                                                          & (p_ky_vong[m] <= hi[m]))), 4),
                 trung_khoang_bac_lon=round(float(np.mean((p_bac_lon[m] > lo[m])
                                                          & (p_bac_lon[m] <= hi[m]))), 4),
                 log_hop_ly_RIENG=round(float(ll_rieng[m].mean()), 4))
        rows.append(r)
        print(f"{ab}: EA ky vong {r['EA_chat_ky_vong']:.4f} / bac lon {r['EA_chat_bac_lon']:.4f} | "
              f"trung khoang {r['trung_khoang_ky_vong']:.4f} / {r['trung_khoang_bac_lon']:.4f} | "
              f"log hop ly rieng {r['log_hop_ly_RIENG']:.4f}", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(out / "hd_m2_rieng.csv", index=False)
    print("\n" + R.to_string(index=False))
    print("\nda ghi", out / "hd_m2_rieng.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_kiem_duyet_20270124")
    main(ap.parse_args())
