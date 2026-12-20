"""Dot HA: chay lai dot GZ voi MIC ciprofloxacin **do that**, bo cac dong du doan cua mo hinh.

Vi sao. Bang genome_amr cua BV-BRC tron hai loai dong: `evidence = Laboratory Method` (do that, co
`laboratory_typing_method` nhu Broth dilution, co dau kiem duyet nhu `<=0.015`) va
`evidence = Computational Method` voi `computational_method = MIC XGBoost Model` (**du doan cua mot
mo hinh**, viet bang phan so nhi phan chinh xac nhu `0.015625`). Tep cache `raw_ast.json` KHONG co cot
`evidence`, nen dot GZ da lay trung vi cua CA HAI loai lam dich. Kiem tren API song (40 bo gen, 131
dong): 80 dong khong co `laboratory_typing_method` deu la Computational Method, 51 dong co deu la
Laboratory Method, tach hoan hao; va du doan cua mo hinh chi khop do that o **26 tren 40** bo gen.

Nen "874 tren 2.675 bo gen co hai ban ghi MIC lech nhau dung mot bac" cua dot GZ **khong phai** hai lan
do that; do la **mo hinh cua BV-BRC lech voi phong thi nghiem**. Dot nay chay lai moi con so cua GZ
tren rieng MIC do that.

  /c/Python313/python.exe code/gr1_esm/ha_chay_lai.py --out results/esm_qrdr_20270123
"""
from pathlib import Path
import argparse
import json
import re
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_esm"))
import chay_gz as G            # noqa: E402
from gz_long_nhau import build, ALPHAS_RIDGE, PCAS   # noqa: E402

GRID = np.array([2.0 ** k for k in range(-8, 8)])


def canon(v):
    if not np.isfinite(v) or v <= 0:
        return np.nan
    return float(GRID[np.argmin(np.abs(np.log2(GRID) - np.log2(v)))])


def mic_phong():
    """Chi lay MIC do that: dong CO laboratory_typing_method. Tra (gia tri da chuan hoa, dau kiem duyet)."""
    raw = pd.DataFrame(json.load(open(ROOT / "data/string_pilot/bvbrc_current/raw_ast.json")))
    raw["genome_id"] = raw.genome_id.astype(str)
    d = raw[(raw.antibiotic == "ciprofloxacin") & raw.laboratory_typing_method.notna()].copy()

    def pv(x):
        m = re.match(r"^(<=|>=|<|>|=)?\s*([0-9.]+)$", x.strip()) if isinstance(x, str) else None
        return (float(m.group(2)), m.group(1) or "") if m else (np.nan, "")
    p = d.measurement.map(pv)
    d["v"] = [a for a, _ in p]
    d["sign"] = [b for _, b in p]
    d = d[d.v.notna()].copy()
    d["c"] = d.v.map(canon)
    # mot bo gen co the co nhieu dong do that trung nhau; lay trung vi roi quy ve luoi
    g = d.groupby("genome_id")
    return g.c.median().map(canon), g.sign.apply(lambda s: "<=" if (s == "<=").all() else ""), d


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 230)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out

    mic, sign, draw = mic_phong()
    print(f"=== MIC ciprofloxacin DO THAT: {len(mic)} bo gen, {len(draw)} dong ===")
    print("  gia tri:", dict(sorted(mic.value_counts().items())))
    print(f"  bi kiem duyet duoi (<=): {(sign == '<=').sum()} bo gen "
          f"({(sign == '<=').mean():.3f})", flush=True)

    ref, D = G.load_data(out)
    D["profile"] = D.apply(G.qrdr_profile, axis=1)
    D["n_qrdr"] = D.profile.map(lambda p: 0 if p == "WT" else len(p.split("+")))
    D["mic_may"] = D.mic                      # dich cu cua dot GZ (tron may va phong)
    D["mic"] = mic.reindex(D.index)           # dich moi: chi do that
    D["sign"] = sign.reindex(D.index)
    D = D[D.mic.notna() & D.serovar.notna()]
    D["y"] = np.log2(D.mic)
    mu = D[D.n_qrdr > 0]
    keys = list(mu.index)
    print(f"\nbo gen mang dot bien QRDR va CO MIC do that: {len(keys)}  "
          f"(dot GZ dung {252} bo gen voi dich tron)", flush=True)
    print("ho so:", mu.profile.value_counts().to_dict(), flush=True)

    # so sanh hai dich tren chinh cac bo gen nay
    both = D[D.mic_may.notna()]
    lech = np.log2(both.mic_may / both.mic)
    print(f"\n=== dich cu (tron) so voi dich moi (do that), tren {len(both)} bo gen ===")
    print("  lech theo bac log2:", dict(sorted(pd.Series(lech).value_counts().items())))
    print(f"  khop: {(lech == 0).mean():.3f}")

    Y = mu.y.to_numpy()
    SV = mu.serovar.to_numpy()
    sub_of = {k: mu.profile[k].split("+") for k in keys}
    all_subs = sorted({s for v in sub_of.values() for s in v})
    rare = {s: sum(1 for k in keys if s in sub_of[k]) for s in all_subs}
    g_sub = np.array([min(sub_of[k], key=lambda s: rare[s]) for k in keys])
    print(f"\nlog2 MIC do that: trung binh {Y.mean():.2f}, do lech chuan {Y.std():.3f}, "
          f"min {Y.min():.1f}, max {Y.max():.1f}")
    print("nhom bo-mot-thay-the:", pd.Series(g_sub).value_counts().to_dict(), flush=True)

    from sklearn.linear_model import Ridge
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.decomposition import PCA
    from sklearn.model_selection import KFold

    def fp(Xtr, ytr, Xte, alpha, npca):
        steps = [StandardScaler()]
        if npca:
            nc = min(npca, Xtr.shape[0] - 1, Xtr.shape[1])
            if nc >= 1:
                steps.append(PCA(n_components=nc))
        steps.append(Ridge(alpha=alpha))
        return make_pipeline(*steps).fit(Xtr, ytr).predict(Xte)

    def nested(X, groups):
        pred = np.full(len(Y), np.nan)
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
                    e = []
                    for itr, ite in kf.split(Xtr):
                        if len(np.unique(ytr[itr])) < 2:
                            continue
                        e.append(((fp(Xtr[itr], ytr[itr], Xtr[ite], alpha, npca) - ytr[ite]) ** 2).mean())
                    if e and np.mean(e) < best:
                        best, bp = np.mean(e), (alpha, npca)
            pred[te] = fp(Xtr, ytr, X[te], *bp)
        ok = np.isfinite(pred)
        return (float(np.sqrt(((pred[ok] - Y[ok]) ** 2).mean())) if ok.sum() else np.nan), int(ok.sum())

    rows = []
    for which in ["B1", "B2", "B3", "B4", "V1_non", "V1_mut"]:
        X = build(ref, mu, keys, which)
        r1, n1 = nested(X, g_sub)
        r2, n2 = nested(X, SV)
        rows.append(dict(dac_trung=which, chieu=X.shape[1], rmse_bo_thay_the=r1,
                         rmse_bo_serovar=r2, n=n1))
        print(f"  {which:8s} chieu {X.shape[1]:4d}  bo_thay_the {r1:.3f}  bo_serovar {r2:.3f}", flush=True)
    # san hang so
    for nm, gr in [("bo_thay_the", g_sub), ("bo_serovar", SV)]:
        pred = np.full(len(Y), np.nan)
        for g in np.unique(gr):
            te = gr == g
            tr = ~te
            if tr.sum() >= 8:
                pred[te] = Y[tr].mean()
        ok = np.isfinite(pred)
        print(f"  B0 san hang so, {nm}: {np.sqrt(((pred[ok]-Y[ok])**2).mean()):.3f}", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(out / "ha_long_nhau_mic_phong.csv", index=False)
    print("\n=== CV LONG NHAU tren MIC DO THAT ===")
    print(R.sort_values("rmse_bo_thay_the").to_string(index=False))
    old = pd.read_csv(out / "gz_long_nhau.csv").set_index("dac_trung")
    R2 = R.set_index("dac_trung")
    print("\n=== so voi dot GZ (dich tron may va phong) ===")
    cmp = pd.DataFrame({"GZ_tron": old.rmse_bo_thay_the, "HA_do_that": R2.rmse_bo_thay_the})
    cmp["doi"] = (cmp.HA_do_that - cmp.GZ_tron).round(3)
    print(cmp.round(3).to_string())
    esm = min(R2.rmse_bo_thay_the["V1_non"], R2.rmse_bo_thay_the["V1_mut"])
    moc = min(R2.rmse_bo_thay_the[m] for m in ["B1", "B2", "B3", "B4"])
    print(f"\nESM-2 tot nhat {esm:.3f} so voi moc tot nhat {moc:.3f} "
          f"({R2.rmse_bo_thay_the.idxmin()}) -> ESM-2 "
          f"{'THANG' if esm < moc else 'THUA'} {abs(esm-moc):.3f} bac log2")
    print("\nda ghi", out / "ha_long_nhau_mic_phong.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/esm_qrdr_20270123")
    main(ap.parse_args())
