"""Dot HF: mo hinh MIC biet luc nao no khong biet, va tra not mon no HC6.

Chot truoc o results/mic_tu_choi_20270125/PREREGISTRATION_HF.md.

Lam hai viec trong mot luot, vi ca hai deu can chay lai tung fold:
  1. Luu PHAN BO day du cua M2 tren luoi pha loang cho tung bo gen (dot truoc khong luu), de doc ra
     do tin va ve duong rui ro theo do phu.
  2. Luu chi so theo TUNG FOLD cho moi nhanh, de cham HC6 ("bo mot serovar thi moi nhanh co dac trung
     mat EA nhieu hon san B0") va de bao bien do qua tam lan bo serovar. Ca hai tien dang ky cua dot
     truoc deu bat phai bao, va dot truoc da khong luu nen khong cham duoc.

  /c/Python313/python.exe code/gr1_mic/chay_hf.py --out results/mic_tu_choi_20270125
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

CU = ROOT / "results/mic_kiem_duyet_20270124"


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    lab, mach, X, sv = H.load()
    fold = pd.read_csv(CU / "hc_fold.csv")
    cu = pd.read_csv(CU / "hd_du_doan.csv", dtype={"key": str})
    from sklearn.linear_model import Ridge
    from sklearn.model_selection import KFold

    prob_rows, fold_rows, meta_rows = [], [], []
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
        fb = fold[fold.thuoc == ab].set_index("serovar")
        pr = pd.read_csv(CU / "hd_du_doan.csv", dtype={"key": str})
        pr = pr[pr.thuoc == ab].set_index("key")
        print(f"\n=== {ab}: {len(keys)} bo gen, {K} bac luoi", flush=True)
        for s in np.unique(serov):
            te = serov == s
            tr = ~te
            if s not in fb.index or te.sum() < 20:
                continue
            Xtr, Xte = Xm[tr], Xm[te]
            ktr = ["".join(map(str, r.astype(int))) for r in Xtr]
            kte = ["".join(map(str, r.astype(int))) for r in Xte]
            chua_thay = np.array([k not in set(ktr) for k in kte])
            # --- M2 va phan bo cua no ---
            best, bl = -np.inf, 1.0
            kf = KFold(3, shuffle=True, random_state=42)
            for lam in [1.0, 10.0, 100.0]:
                e = []
                for i1, i2 in kf.split(Xtr):
                    try:
                        th, be = OR.fit(Xtr[i1], jj[tr][i1], kind[tr][i1], K, lam)
                        e.append(OR.loglik(th, be, Xtr[i2], jj[tr][i2], kind[tr][i2]))
                    except Exception:            # noqa: BLE001
                        e.append(-99)
                if np.mean(e) > best:
                    best, bl = np.mean(e), lam
            th, be = OR.fit(Xtr, jj[tr], kind[tr], K, bl)
            mu, md, P = OR.predict_grid(th, be, Xte, levels)
            kt = np.asarray(keys)[te]
            for i, k in enumerate(kt):
                prob_rows.append(dict(thuoc=ab, key=k, serovar=s, t=t[te][i], sign=sign[te][i],
                                      M2_ky_vong=mu[i], M2_bac_lon=md[i],
                                      p_max=float(P[i].max()),
                                      entropy=float(-(P[i] * np.log(np.clip(P[i], 1e-12, None))).sum()),
                                      be_rong_80=int(be_rong(P[i], 0.8)),
                                      ho_so_chua_thay=bool(chua_thay[i]),
                                      so_ho_gene=int(Xte[i].sum())))
            # --- chi so theo fold cho MOI nhanh, de cham HC6 ---
            g = pr.reindex(kt)
            for arm in ["B0", "B0m", "B1", "B2", "B3", "M1", "M2"]:
                p = g[arm].to_numpy()
                m = np.isfinite(p)
                if m.sum() == 0:
                    continue
                fold_rows.append(dict(thuoc=ab, serovar=s, nhanh=arm, n=int(m.sum()),
                                      EA_chat=float(D.ea_chat(p[m], t[te][m]).mean())))
        meta_rows.append(dict(thuoc=ab, n=len(keys), K=K, levels=" ".join(f"{x:g}" for x in levels)))
    pd.DataFrame(prob_rows).to_csv(out / "hf_do_tin.csv", index=False)
    pd.DataFrame(fold_rows).to_csv(out / "hf_theo_fold.csv", index=False)
    pd.DataFrame(meta_rows).to_csv(out / "hf_luoi.csv", index=False)
    print("\nda ghi", out / "hf_do_tin.csv", "va", out / "hf_theo_fold.csv")


def be_rong(p, muc=0.8):
    """Be rong tap bac LIEN NHAU nho nhat phu tu `muc` khoi luong."""
    K = len(p)
    best = K
    for a in range(K):
        s = 0.0
        for b in range(a, K):
            s += p[b]
            if s >= muc:
                best = min(best, b - a + 1)
                break
    return best


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_tu_choi_20270125")
    main(ap.parse_args())
