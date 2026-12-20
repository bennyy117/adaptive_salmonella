"""Dot HC: du doan MIC khi phan lon so do bi kiem duyet, cham co tinh dong.

Chot truoc o results/mic_kiem_duyet_20270124/PREREGISTRATION_HC.md. KHONG doi tep nay sau khi chay.

Nam nhanh: B0 hang so (hop ly co kiem duyet), B1 bang tra theo ho gene (thuc hanh chuan),
B2 hoi quy diem ngay tho (cach y van hien nay), B3 mo hinh XGBoost da trien khai cua BV BRC,
M1 hoi quy Gauss co kiem duyet khoang. Chia: bo mot serovar. Sieu tham so chon ben trong tap huan luyen.

Khoang that cua mot so do MIC tren day pha loang nhan doi, o thang log2 (t = log2 gia tri ghi):
  ghi chinh xac v        -> (t-1, t]     (moc o v/2, khong moc o v)
  ghi nho hon hoac bang v -> (-vo cuc, t]
  ghi lon hon v           -> (t, +vo cuc)

  /c/Python313/python.exe code/gr1_mic/chay_hc.py --out results/mic_kiem_duyet_20270124
"""
from pathlib import Path
import argparse
import json
import sys

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
EPS = 1e-9
# nguong CLSI dung trong du an: (S toi da, R toi thieu), mg/L
CLSI = {"ampicillin": (8, 32), "amoxicillin/clavulanic acid": (8, 32), "ceftriaxone": (1, 4),
        "chloramphenicol": (8, 32), "sulfisoxazole": (256, 512), "cefoxitin": (8, 32),
        "tetracycline": (4, 16), "ciprofloxacin": (0.06, 1), "nalidixic acid": (16, 32),
        "gentamicin": (4, 16)}
GRID = np.array([2.0 ** k for k in range(-10, 12)])


def snap(v):
    """Quy gia tri ve day nhan doi chuan: 0,015 va 0,015625 la cung mot nong do ghi hai kieu."""
    return np.log2(GRID[np.argmin(np.abs(np.log2(GRID) - np.log2(v)))]) if v > 0 else np.nan


def intervals(t, sign):
    """Tra (lo, hi) o thang log2 theo dau kiem duyet."""
    lo = np.where(np.isin(sign, ["<=", "<"]), -np.inf, t - 1.0)
    hi = np.where(np.isin(sign, [">", ">="]), np.inf, t)
    return lo, hi


def cens_ll(mu, sigma, lo, hi):
    """Log hop ly Gauss co kiem duyet khoang, tung quan sat."""
    s = max(sigma, 1e-3)
    p = norm.cdf((hi - mu) / s) - norm.cdf((lo - mu) / s)
    return np.log(np.clip(p, 1e-12, None))


def fit_const(lo, hi):
    """Hang so uoc luong bang hop ly co kiem duyet."""
    def nll(th):
        return -cens_ll(th[0], np.exp(th[1]), lo, hi).sum()
    t0 = np.array([np.nanmedian(np.where(np.isfinite(hi), hi, lo)), np.log(1.0)])
    r = minimize(nll, t0, method="Nelder-Mead",
                 options=dict(maxiter=2000, xatol=1e-4, fatol=1e-4))
    return float(r.x[0]), float(np.exp(r.x[1]))


def fit_cens_lin(X, lo, hi, lam):
    """Hoi quy tuyen tinh voi hop ly co kiem duyet, phat L2 tren he so (khong phat chan)."""
    n, p = X.shape
    Xd = np.hstack([np.ones((n, 1)), X])

    def nll(th):
        b, ls = th[:p + 1], th[p + 1]
        mu = Xd @ b
        return -cens_ll(mu, np.exp(ls), lo, hi).sum() + lam * np.sum(b[1:] ** 2)
    m0, s0 = fit_const(lo, hi)
    t0 = np.concatenate([[m0], np.zeros(p), [np.log(max(s0, 0.2))]])
    r = minimize(nll, t0, method="L-BFGS-B", options=dict(maxiter=600))
    return r.x[:p + 1], float(np.exp(r.x[p + 1]))


def sigma_for(mu, lo, hi):
    """Uoc luong sigma bang hop ly co kiem duyet khi mu da co san (de cham cong bang moi nhanh)."""
    def nll(ls):
        return -cens_ll(mu, np.exp(ls[0]), lo, hi).sum()
    r = minimize(nll, np.array([np.log(1.0)]), method="Nelder-Mead",
                 options=dict(maxiter=600, xatol=1e-4, fatol=1e-4))
    return float(np.exp(r.x[0]))


def load():
    raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
    raw["genome_id"] = raw.genome_id.astype(str)
    raw["v"] = pd.to_numeric(raw.measurement_value, errors="coerce")
    lab = raw[(raw.evidence == "Laboratory Method") & raw.v.notna()
              & (raw.measurement_unit == "mg/L")].copy()
    lab["sign"] = lab.measurement_sign.fillna("=")
    lab = lab.drop_duplicates(["genome_id", "antibiotic"])
    lab["t"] = lab.v.map(snap)
    mach = raw[(raw.evidence == "Computational Method") & raw.v.notna()].copy()
    mach = mach.drop_duplicates(["genome_id", "antibiotic"])
    mach["t"] = mach.v.map(snap)
    uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    X = (uni[uni.cohort == "external"].drop(columns="cohort").set_index("key")
         .apply(pd.to_numeric).astype(float))
    X = (X > 0).astype(float)
    m0 = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
    sv = m0.set_index(m0.columns[0]).serovar
    return lab, mach, X, sv


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    lab, mach, X, sv = load()
    drugs = [a for a, g in lab.groupby("antibiotic")
             if g.genome_id.nunique() >= 300 and g.v.nunique() >= 4]
    print(f"thuoc dat quy tac rong: {len(drugs)}", flush=True)

    rows, per_fold = [], []
    for ab in sorted(drugs):
        d = lab[lab.antibiotic == ab].set_index("genome_id")
        keys = [k for k in d.index if k in X.index and k in sv.index and pd.notna(sv[k])]
        d = d.loc[keys]
        Xm = X.loc[keys].to_numpy()
        t = d.t.to_numpy()
        lo, hi = intervals(t, d.sign.to_numpy())
        serov = sv.reindex(keys).to_numpy()
        mp = mach[mach.antibiotic == ab].set_index("genome_id").t.reindex(keys).to_numpy()
        print(f"\n=== {ab}: {len(keys)} bo gen, {int(pd.Series(t).nunique())} gia tri, "
              f"kiem duyet {np.mean(d.sign.to_numpy() != '='):.3f}, co du doan may {np.isfinite(mp).sum()}",
              flush=True)
        pred = {k: np.full(len(keys), np.nan) for k in ["B0", "B1", "B2", "B3", "M1"]}
        pred["B3"] = mp.copy()
        for s in np.unique(serov):
            te = serov == s
            tr = ~te
            if tr.sum() < 200 or te.sum() < 20:
                continue
            Xtr, Xte = Xm[tr], Xm[te]
            ltr, htr = lo[tr], hi[tr]
            m0c, _ = fit_const(ltr, htr)
            pred["B0"][te] = m0c
            # B1: bang tra theo ho so ho gene, trung vi MIC cua bo gen cung ho so trong tap huan luyen
            key_tr = ["".join(map(str, r.astype(int))) for r in Xtr]
            key_te = ["".join(map(str, r.astype(int))) for r in Xte]
            tab = pd.Series(t[tr]).groupby(pd.Series(key_tr)).median()
            pred["B1"][te] = [tab.get(k, m0c) for k in key_te]
            # B2: hoi quy diem ngay tho, ridge, lambda chon ben trong tap huan luyen
            from sklearn.linear_model import Ridge
            from sklearn.model_selection import KFold
            best, bl = np.inf, 1.0
            kf = KFold(5, shuffle=True, random_state=42)
            for lam in [0.1, 1, 10, 100, 1000]:
                e = []
                for i1, i2 in kf.split(Xtr):
                    m = Ridge(alpha=lam).fit(Xtr[i1], t[tr][i1])
                    e.append(((m.predict(Xtr[i2]) - t[tr][i2]) ** 2).mean())
                if np.mean(e) < best:
                    best, bl = np.mean(e), lam
            pred["B2"][te] = Ridge(alpha=bl).fit(Xtr, t[tr]).predict(Xte)
            # M1: hoi quy co kiem duyet, lambda chon ben trong tap huan luyen bang log hop ly
            best, bl2 = -np.inf, 1.0
            for lam in [0.1, 1, 10, 100, 1000]:
                e = []
                for i1, i2 in kf.split(Xtr):
                    b, sg = fit_cens_lin(Xtr[i1], ltr[i1], htr[i1], lam)
                    mu2 = np.hstack([np.ones((len(i2), 1)), Xtr[i2]]) @ b
                    e.append(cens_ll(mu2, sg, ltr[i2], htr[i2]).mean())
                if np.mean(e) > best:
                    best, bl2 = np.mean(e), lam
            b, _ = fit_cens_lin(Xtr, ltr, htr, bl2)
            pred["M1"][te] = np.hstack([np.ones((te.sum(), 1)), Xte]) @ b
            per_fold.append(dict(thuoc=ab, serovar=s, n_te=int(te.sum()), n_tr=int(tr.sum()),
                                 lam_B2=bl, lam_M1=bl2))
        # cham
        ok = np.isfinite(pred["B0"])
        for arm in ["B0", "B1", "B2", "B3", "M1"]:
            p = pred[arm]
            m = ok & np.isfinite(p)
            if m.sum() == 0:
                continue
            ea = float(np.mean(np.abs(np.round(p[m]) - t[m]) <= 1))
            hit = float(np.mean((p[m] > lo[m]) & (p[m] <= hi[m])))
            sg = sigma_for(p[m], lo[m], hi[m])
            ll = float(cens_ll(p[m], sg, lo[m], hi[m]).mean())
            r = dict(thuoc=ab, nhanh=arm, n=int(m.sum()), EA=round(ea, 4),
                     trung_khoang=round(hit, 4), log_hop_ly=round(ll, 4), sigma=round(sg, 3))
            if ab in CLSI:
                smax, rmin = CLSI[ab]
                yr = t[m] >= np.log2(rmin)
                pr = np.round(p[m]) >= np.log2(rmin)
                r["VME"] = round(float(np.mean(~pr[yr])) if yr.any() else np.nan, 4)
                r["ME"] = round(float(np.mean(pr[~yr])) if (~yr).any() else np.nan, 4)
            rows.append(r)
            print(f"   {arm}: EA {ea:.4f}  trung_khoang {hit:.4f}  log_hop_ly {ll:.4f}", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(out / "hc_ket_qua.csv", index=False)
    pd.DataFrame(per_fold).to_csv(out / "hc_fold.csv", index=False)
    print("\n=== BANG CHINH: essential agreement ===")
    print(R.pivot(index="thuoc", columns="nhanh", values="EA").to_string())
    print("\n=== log hop ly co kiem duyet ===")
    print(R.pivot(index="thuoc", columns="nhanh", values="log_hop_ly").to_string())
    print("\nda ghi", out / "hc_ket_qua.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_kiem_duyet_20270124")
    main(ap.parse_args())
