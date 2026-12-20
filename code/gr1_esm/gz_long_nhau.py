"""Phep so sanh cuoi cung cua dot GZ: CV LONG NHAU.

Vi sao can. Lan chay dau dung ridge alpha = 1 cho moi thu, va ESM-2 thua ca ba moc. Khi quet alpha
thi ESM-2 len 1,626 va thang. Nhung quet alpha roi chon ban tot nhat tren chinh tap danh gia la
**winner's curse**, dung cai bay da lam mat mot ket luan o thi nghiem graphfilter dem 15 cua du an
(chon bang CV long nhau thi muc tang 0,0196 thanh -0,0020). Nen o day moi dac trung, ke ca cac moc,
deu duoc chon sieu tham so BEN TRONG tung fold huan luyen, khong bao gio nhin fold bi giu lai.

  /c/Python313/python.exe code/gr1_esm/gz_long_nhau.py --out results/esm_qrdr_20270123
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_esm"))
import chay_gz as G   # noqa: E402

ALPHAS_RIDGE = [1, 10, 100, 1000, 10000]
PCAS = [0, 2, 3, 5, 10]


def build(ref, mu, keys, which):
    """Dung ma tran dac trung cho mot cach doc. which: 'V1_non','V1_mut','B1','B2','B3','B4'."""
    import torch
    from transformers import AutoTokenizer, AutoModel
    if not hasattr(build, "mdl"):
        build.tok = AutoTokenizer.from_pretrained(G.ESM_NAME)
        build.mdl = AutoModel.from_pretrained(G.ESM_NAME)
        build.mdl.eval()
        build.cache = {}

    def emb(seq):
        if seq not in build.cache:
            with torch.no_grad():
                build.cache[seq] = build.mdl(**build.tok(seq, return_tensors="pt")
                                             ).last_hidden_state[0, 1:-1].numpy()
        return build.cache[seq]

    sub_of = {k: mu.profile[k].split("+") for k in keys}
    all_subs = sorted({s for v in sub_of.values() for s in v})
    B = G.blosum62()
    if which in ("V1_non", "V1_mut"):
        X = []
        for k in keys:
            a, b = [], []
            for gene in ["gyrA", "parC"]:
                snps = [x for x in (mu[gene][k] or "").split() if int(x[1:-1]) in G.TUI[gene]]
                if not snps:
                    continue
                sq = list(ref[gene])
                ps = []
                for x in snps:
                    p = int(x[1:-1])
                    sq[p - 1] = x[-1]
                    ps.append(p - 1)
                h = emb("".join(sq))
                non = np.setdiff1d(np.arange(len(h)), ps)
                a.append(h[non].mean(0))
                b.append(h[ps].mean(0))
            X.append(np.mean(a, 0) if which == "V1_non" else np.mean(b, 0))
        return np.array(X)
    if which == "B1":
        return np.array([[min(mu.n_qrdr[k], 2) + mu.pmqr[k]] for k in keys], dtype=float)
    if which == "B2":
        return np.array([[1.0 if s in sub_of[k] else 0.0 for s in all_subs] for k in keys])
    if which == "B3":
        def bl(k):
            v = [B.get((s.split(":")[1][0], s.split(":")[1][-1]), 0.0) for s in sub_of[k]]
            return [float(np.mean(v)), float(np.sum(v)), float(len(v))]
        return np.array([bl(k) for k in keys])
    if which == "B4":
        def ph(k):
            r = []
            for s in sub_of[k]:
                a, b2 = s.split(":")[1][0], s.split(":")[1][-1]
                r.append([G.KD[b2] - G.KD[a], G.VOL[b2] - G.VOL[a], G.CHG[b2] - G.CHG[a]])
            return list(np.mean(r, axis=0)) + [float(len(r))]
        return np.array([ph(k) for k in keys])
    raise ValueError(which)


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 220)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    ref, D = G.load_data(out)
    D["profile"] = D.apply(G.qrdr_profile, axis=1)
    D["n_qrdr"] = D.profile.map(lambda p: 0 if p == "WT" else len(p.split("+")))
    D = D[D.mic.notna() & D.serovar.notna()]
    D["y"] = np.log2(D.mic)
    mu = D[D.n_qrdr > 0]
    keys = list(mu.index)
    Y = mu.y.to_numpy()
    SV = mu.serovar.to_numpy()
    sub_of = {k: mu.profile[k].split("+") for k in keys}
    all_subs = sorted({s for v in sub_of.values() for s in v})
    rare = {s: sum(1 for k in keys if s in sub_of[k]) for s in all_subs}
    g_sub = np.array([min(sub_of[k], key=lambda s: rare[s]) for k in keys])
    print(f"n = {len(keys)} bo gen mang dot bien QRDR; {len(all_subs)} thay the rieng biet", flush=True)
    print("nhom bo-mot-thay-the:", pd.Series(g_sub).value_counts().to_dict(), flush=True)

    from sklearn.linear_model import Ridge
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.decomposition import PCA
    from sklearn.model_selection import KFold

    def fit_predict(Xtr, ytr, Xte, alpha, npca):
        steps = [StandardScaler()]
        if npca:
            nc = min(npca, Xtr.shape[0] - 1, Xtr.shape[1])
            if nc >= 1:
                steps.append(PCA(n_components=nc))
        steps.append(Ridge(alpha=alpha))
        return make_pipeline(*steps).fit(Xtr, ytr).predict(Xte)

    def nested(X, groups, label):
        """Vong ngoai: bo mot nhom. Vong trong: chon (alpha, pca) bang KFold tren rieng tap huan luyen."""
        pred = np.full(len(Y), np.nan)
        chosen = []
        for g in np.unique(groups):
            te = groups == g
            tr = ~te
            if tr.sum() < 8 or len(np.unique(Y[tr])) < 2:
                continue
            Xtr, ytr = X[tr], Y[tr]
            best, bp = np.inf, (1, 0)
            kf = KFold(n_splits=min(5, tr.sum()), shuffle=True, random_state=42)
            for alpha in ALPHAS_RIDGE:
                for npca in PCAS:
                    errs = []
                    for itr, ite in kf.split(Xtr):
                        if len(np.unique(ytr[itr])) < 2:
                            continue
                        p = fit_predict(Xtr[itr], ytr[itr], Xtr[ite], alpha, npca)
                        errs.append(((p - ytr[ite]) ** 2).mean())
                    if errs and np.mean(errs) < best:
                        best, bp = np.mean(errs), (alpha, npca)
            pred[te] = fit_predict(Xtr, ytr, X[te], *bp)
            chosen.append((str(g), bp[0], bp[1]))
        ok = np.isfinite(pred)
        rmse = float(np.sqrt(((pred[ok] - Y[ok]) ** 2).mean())) if ok.sum() else np.nan
        return rmse, int(ok.sum()), chosen

    rows = []
    for which in ["B1", "B2", "B3", "B4", "V1_non", "V1_mut"]:
        X = build(ref, mu, keys, which)
        r1, n1, c1 = nested(X, g_sub, which)
        r2, n2, c2 = nested(X, SV, which)
        rows.append(dict(dac_trung=which, chieu=X.shape[1],
                         rmse_bo_thay_the=r1, n1=n1,
                         rmse_bo_serovar=r2, n2=n2,
                         sieu_tham_so_bo_thay_the=str(c1)[:120]))
        print(f"  {which:8s} chieu {X.shape[1]:4d}  bo_thay_the {r1:.3f} (n={n1})  "
              f"bo_serovar {r2:.3f} (n={n2})", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(out / "gz_long_nhau.csv", index=False)
    print("\n=== CV LONG NHAU, RMSE log2 MIC ciprofloxacin ===")
    print(R[["dac_trung", "chieu", "rmse_bo_thay_the", "rmse_bo_serovar"]]
          .sort_values("rmse_bo_thay_the").to_string(index=False))
    b = R.set_index("dac_trung")
    esm = min(b.rmse_bo_thay_the["V1_non"], b.rmse_bo_thay_the["V1_mut"])
    moc = min(b.rmse_bo_thay_the[m] for m in ["B1", "B2", "B3", "B4"])
    print(f"\nESM-2 tot nhat {esm:.3f} so voi moc tot nhat {moc:.3f}  -> "
          f"ESM-2 {'THANG' if esm < moc else 'THUA'} {abs(esm-moc):.3f} bac log2")
    print("\nSieu tham so da chon trong tung fold (de thay no co on dinh khong):")
    for _, r in R.iterrows():
        print(f"  {r.dac_trung}: {r.sieu_tham_so_bo_thay_the}")
    print("\nda ghi", out / "gz_long_nhau.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/esm_qrdr_20270123")
    main(ap.parse_args())
