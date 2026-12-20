"""Bo sung A8: lap lai hai phep tan cong che cot da thua, tren chu giai thong nhat.

  .venv-string/bin/python code/gr1_reannot/run_a8.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import run_attack as A
import run_unified as U
import build_unified as B
CO, C, OUT = E.CO, E.C, E.OUT


def symbol_matrix():
    raw = pd.read_csv(OUT / "unified_raw_calls.csv", dtype=str, keep_default_na=False)
    recs = {(r.cohort, r.key): {s for s in B.parse(r.AMR_genotypes) if B.family(s)}
            for r in raw.itertuples()}
    count = pd.Series([s for v in recs.values() for s in v]).value_counts()
    cols = sorted(count.index[count >= 5])
    M = pd.DataFrame(0.0, index=pd.MultiIndex.from_tuples(recs), columns=cols)
    for k, v in recs.items():
        M.loc[k, [s for s in v if s in cols]] = 1.0
    return M.loc["external"], M.loc["internal"], cols


def both_directions(ext, inn, cols, fam_of, labels, lab_int, broth, kind, **kw):
    out = {}
    for drug in CO.PRIMARY:
        cm = np.array([fam_of[c] in C.FAM_DRUG[drug] for c in cols])
        y = labels[drug].dropna()
        y = y[y.index.isin(ext.index)]
        yi = lab_int[drug].dropna()
        yb = broth[drug].dropna()
        yb = yb[yb.index.isin(ext.index)]
        m, sel = A.fit(kind, ext.loc[y.index].to_numpy(), y.to_numpy().astype(int), cm, **kw)
        out[("vao", drug)] = A.rates(yi.to_numpy().astype(int),
                                     A.proba(m, sel, inn.loc[yi.index].to_numpy()))
        m, sel = A.fit(kind, inn.loc[yi.index].to_numpy(), yi.to_numpy().astype(int), cm, **kw)
        out[("ra", drug)] = A.rates(yb.to_numpy().astype(int),
                                    A.proba(m, sel, ext.loc[yb.index].to_numpy()))
        if drug == "AXO" and "blaCTX-M" in cols:
            j = cols.index("blaCTX-M")
            out[("ra", "AXO")]["w_ctxm"] = float(m.coef_[0][j])
            out[("ra", "AXO")]["ctxm_alone"] = float(m.coef_[0][j] + m.intercept_[0])
    f = pd.DataFrame(out).T
    f.index.names = ["direction", "drug"]
    return f


def main():
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    ext, inn = U.load_unified("amr")
    cols = sorted(set(ext.columns) | set(inn.columns))
    ext, inn = ext.reindex(columns=cols, fill_value=0), inn.reindex(columns=cols, fill_value=0)
    fam = {c: c for c in cols}
    args = (labels, lab_int, broth)
    verdict = []

    def judge(code, value, ok, rule):
        verdict.append(dict(code=code, value=value, passed=bool(ok), rule=rule))

    full = both_directions(ext, inn, cols, fam, *args, "full")
    base = full.groupby("direction").vme.mean()
    print("du 30 ho:", base.round(4).to_dict())
    rows = []
    for p in (0.25, 0.5, 0.75):
        for seed in range(5):
            f = both_directions(ext, inn, cols, fam, *args, "masked", seed=seed, p=p)
            g = f.groupby("direction")[["vme", "me", "ap"]].mean()
            rows.append(dict(p=p, seed=seed, vme_vao=g.loc["vao", "vme"],
                             vme_ra=g.loc["ra", "vme"], me_vao=g.loc["vao", "me"],
                             me_ra=g.loc["ra", "me"], ap_vao=g.loc["vao", "ap"],
                             ap_ra=g.loc["ra", "ap"]))
    sw = pd.DataFrame(rows)
    sw.to_csv(OUT / "a8_seed_sweep.csv", index=False)
    print("\n===== A8.1 =====")
    print(sw.groupby("p")[["vme_vao", "vme_ra", "me_vao", "me_ra"]].agg(["min", "max"])
          .round(4).to_string())
    hi = sw[sw.p >= 0.5]
    ok = (hi.vme_vao.max() <= 0.08) and (hi.vme_ra.max() <= 0.06)
    judge("A8.1_p>=0.5_vao_max", float(hi.vme_vao.max()), hi.vme_vao.max() <= 0.08, "<= 0.08")
    judge("A8.1_p>=0.5_ra_max", float(hi.vme_ra.max()), hi.vme_ra.max() <= 0.06, "<= 0.06")
    lo = sw[sw.p == 0.25]
    frag = (lo.vme_vao.max() > 0.08) or (lo.vme_ra.max() > 0.06)
    judge("A8.1_du_doan_p0.25_gion", float(max(lo.vme_vao.max(), lo.vme_ra.max())), frag,
          "co cau hinh vuot nguong")

    rows = []
    for copies in (5, 20, 50):
        f = both_directions(ext, inn, cols, fam, *args, "masked", copies=copies)
        g = f.groupby("direction").vme.mean()
        rows.append(dict(copies=copies, vme_vao=g["vao"], vme_ra=g["ra"]))
    cp = pd.DataFrame(rows)
    cp.to_csv(OUT / "a8_copies.csv", index=False)
    print("\n===== A8.2 =====")
    print(cp.round(4).to_string(index=False))
    rng_v = float(max(cp.vme_vao.max() - cp.vme_vao.min(), cp.vme_ra.max() - cp.vme_ra.min()))
    judge("A8.2", rng_v, rng_v <= 0.02, "<= 0.02")

    es, is_, scols = symbol_matrix()
    es, is_ = es.reindex(ext.index).fillna(0), is_.reindex(inn.index).fillna(0)
    sfam = {c: B.family(c) for c in scols}
    sf = both_directions(es, is_, scols, sfam, *args, "full")
    sm = both_directions(es, is_, scols, sfam, *args, "masked")
    sym = pd.concat({"full": sf, "masked": sm}, names=["kind"])
    sym.to_csv(OUT / "a8_symbol_space.csv")
    g = sym.groupby(["kind", "direction"])[["vme", "me", "ap"]].mean()
    print(f"\n===== A8.3 khong gian ky hieu gene, {len(scols)} cot =====")
    print(g.round(4).to_string())
    print(sym.vme.unstack("drug").round(4).to_string())
    for d in ("vao", "ra"):
        gain = float(g.loc[("full", d), "vme"] - g.loc[("masked", d), "vme"])
        judge(f"A8.3_{d}", gain, gain >= 0.03, ">= 0.03")

    mk = both_directions(ext, inn, cols, fam, *args, "masked")
    wf, wm = full.loc[("ra", "AXO")], mk.loc[("ra", "AXO")]
    print(f"\n===== A8.4 AXO: w blaCTX-M du ho {wf.w_ctxm:.3f} (mot minh {wf.ctxm_alone:.3f}), "
          f"che cot {wm.w_ctxm:.3f} (mot minh {wm.ctxm_alone:.3f})")
    pd.DataFrame({"full": wf, "masked": wm}).to_csv(OUT / "a8_axo.csv")
    judge("A8.4_ti_le", float(wm.w_ctxm / wf.w_ctxm), wm.w_ctxm >= 1.5 * wf.w_ctxm, ">= 1.5x")
    judge("A8.4_logit", float(wm.ctxm_alone), wm.ctxm_alone > 0, "> 0")
    v = pd.DataFrame(verdict)
    v.to_csv(OUT / "verdicts_A8.csv", index=False)
    print("\n===== phan xu A8 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
