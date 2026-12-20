"""Dot HG: hoc chung 14 thuoc bang he so hang thap, so voi khop rieng tung thuoc.

Chot truoc o results/mic_da_thuoc_20270126/PREREGISTRATION_HG.md.

Nhanh A: thu tu co kiem duyet, khop RIENG tung thuoc (chinh la M2 cua dot HD).
Nhanh B: cung mo hinh ay nhung he so la U nhan V, hang d dung chung cho ca 14 thuoc; nguong van rieng.

Chia: bo mot serovar, giong moi dot truoc. d va he so phat chon BEN TRONG tap huan luyen cua tung fold.

  /c/Python313/python.exe code/gr1_mic/chay_hg.py --out results/mic_da_thuoc_20270126
"""
from pathlib import Path
import argparse
import json
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H          # noqa: E402
import chay_hd as D          # noqa: E402
import mo_hinh_thu_tu as OR  # noqa: E402
import mo_hinh_da_thuoc as MD  # noqa: E402

CU = ROOT / "results/mic_kiem_duyet_20270124"
RANKS = [1, 2, 3, 5]
LAMS = [1.0, 10.0]
KHOI = ["amoxicillin/clavulanic acid", "ampicillin", "cefoxitin", "ceftiofur", "ceftriaxone"]


def chuan_bi(lab, X, sv, drugs):
    """Tra dict thuoc -> (keys, Xm, t, kind, j, levels, K, serovar)."""
    out = {}
    for ab in drugs:
        d = lab[lab.antibiotic == ab].set_index("genome_id")
        keys = [k for k in d.index if k in X.index and k in sv.index and pd.notna(sv[k])]
        d = d.loc[keys]
        t = d.t.to_numpy()
        sign = d.sign.to_numpy()
        kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
        levels = np.sort(np.unique(t))
        if (kind == 2).any() and t[kind == 2].max() >= levels[-1]:
            levels = np.append(levels, levels[-1] + 1.0)
        j = np.searchsorted(levels, t)
        out[ab] = dict(keys=keys, X=X.loc[keys].to_numpy(), t=t, sign=sign, kind=kind,
                       j=j, levels=levels, K=len(levels), serovar=sv.reindex(keys).to_numpy())
    return out


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    lab, mach, X, sv = H.load()
    drugs = sorted(pd.read_csv(CU / "hc_fold.csv").thuoc.unique())
    Dt = chuan_bi(lab, X, sv, drugs)
    Ks = [Dt[ab]["K"] for ab in drugs]
    sero = sorted(set(np.concatenate([Dt[ab]["serovar"] for ab in drugs])))
    print(f"{len(drugs)} thuoc, {len(sero)} serovar, so bac luoi: {Ks}", flush=True)

    rows, chon = [], []
    for s in sero:
        t0 = time.time()
        tr = {ab: Dt[ab]["serovar"] != s for ab in drugs}
        te = {ab: Dt[ab]["serovar"] == s for ab in drugs}
        if min(te[ab].sum() for ab in drugs) < 20:
            print(f"  bo qua serovar {s}: fold qua nho", flush=True)
            continue
        Xtr = [Dt[ab]["X"][tr[ab]] for ab in drugs]
        jtr = [Dt[ab]["j"][tr[ab]] for ab in drugs]
        ktr = [Dt[ab]["kind"][tr[ab]] for ab in drugs]
        # --- chon d va lam ben trong tap huan luyen, bang mot lan chia doi ---
        rng = np.random.default_rng(7)
        i1 = [rng.random(len(x)) < 0.75 for x in Xtr]
        best, bp = -np.inf, (3, 1.0)
        for d in RANKS:
            for lam in LAMS:
                U, V, th = MD.fit([x[m] for x, m in zip(Xtr, i1)],
                                  [j[m] for j, m in zip(jtr, i1)],
                                  [k[m] for k, m in zip(ktr, i1)], Ks, d=d, lam=lam)
                ll = np.mean([MD.loglik_mot_thuoc(U, V, th, a, Xtr[a][~i1[a]], jtr[a][~i1[a]],
                                                  ktr[a][~i1[a]]) for a in range(len(drugs))])
                if ll > best:
                    best, bp = ll, (d, lam)
        U, V, th = MD.fit(Xtr, jtr, ktr, Ks, d=bp[0], lam=bp[1])
        chon.append(dict(serovar=s, d=bp[0], lam=bp[1], ll_trong=best))
        print(f"  {s}: chon d={bp[0]} lam={bp[1]} ({time.time()-t0:.0f}s)", flush=True)
        for a, ab in enumerate(drugs):
            m = te[ab]
            Xe, je, ke = Dt[ab]["X"][m], Dt[ab]["j"][m], Dt[ab]["kind"][m]
            tt = Dt[ab]["t"][m]
            muB, mdB = MD.du_doan(U, V, th, a, Xe, Dt[ab]["levels"])
            llB = MD.loglik_mot_thuoc(U, V, th, a, Xe, je, ke)
            # nhanh A: khop rieng thuoc nay tren cung tap huan luyen
            bestA, blA = -np.inf, 1.0
            for lam in [1.0, 10.0, 100.0]:
                i2 = rng.random(len(Xtr[a])) < 0.75
                tha, bea = OR.fit(Xtr[a][i2], jtr[a][i2], ktr[a][i2], Ks[a], lam)
                v = OR.loglik(tha, bea, Xtr[a][~i2], jtr[a][~i2], ktr[a][~i2])
                if v > bestA:
                    bestA, blA = v, lam
            tha, bea = OR.fit(Xtr[a], jtr[a], ktr[a], Ks[a], blA)
            muA, mdA, _ = OR.predict_grid(tha, bea, Xe, Dt[ab]["levels"])
            llA = OR.loglik(tha, bea, Xe, je, ke)
            # ho gene hiem: ho co mat duoi 10 lan trong tap huan luyen
            dem = Xtr[a].sum(axis=0)
            hiem = dem < 10
            co_hiem = (Xe[:, hiem].sum(axis=1) > 0) if hiem.any() else np.zeros(len(Xe), bool)
            rows.append(dict(thuoc=ab, serovar=s, n=int(m.sum()),
                             EA_A=float(D.ea_chat(muA, tt).mean()),
                             EA_B=float(D.ea_chat(muB, tt).mean()),
                             ll_A=llA, ll_B=llB, d=bp[0], lam_A=blA,
                             n_hiem=int(co_hiem.sum()),
                             ll_A_hiem=(OR.loglik(tha, bea, Xe[co_hiem], je[co_hiem], ke[co_hiem])
                                        if co_hiem.sum() else np.nan),
                             ll_B_hiem=(MD.loglik_mot_thuoc(U, V, th, a, Xe[co_hiem], je[co_hiem],
                                                            ke[co_hiem]) if co_hiem.sum() else np.nan)))
    R = pd.DataFrame(rows)
    R.to_csv(out / "hg_theo_fold.csv", index=False)
    pd.DataFrame(chon).to_csv(out / "hg_chon_d.csv", index=False)
    print("\nda ghi", out / "hg_theo_fold.csv", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_da_thuoc_20270126")
    main(ap.parse_args())
