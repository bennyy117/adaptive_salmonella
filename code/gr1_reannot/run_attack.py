"""Bo sung A4: sau phep tan cong phep che cot.

  .venv-string/bin/python code/gr1_reannot/run_attack.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import run_vocab as V
CO, C, OUT = E.CO, E.C, E.OUT


def fit(kind, Xtr, ytr, causal_mask, seed=20261120, p=0.5, copies=20):
    """kind: full, balanced, causal, masked (prior), masked_noprior."""
    if kind == "full":
        return LogisticRegression(C=1.0, max_iter=3000).fit(Xtr, ytr), None
    if kind == "balanced":
        return LogisticRegression(C=1.0, max_iter=3000,
                                  class_weight="balanced").fit(Xtr, ytr), None
    if kind == "causal":
        return LogisticRegression(C=1.0, max_iter=3000).fit(Xtr[:, causal_mask], ytr), \
            causal_mask
    rng = np.random.default_rng(seed)
    free = ~causal_mask if kind == "masked" else np.ones(len(causal_mask), bool)
    blocks, ys = [Xtr], [ytr]
    for _ in range(copies):
        keep = np.ones(Xtr.shape[1], dtype=Xtr.dtype)
        keep[free & (rng.random(Xtr.shape[1]) < p)] = 0
        blocks.append(Xtr * keep)
        ys.append(ytr)
    return LogisticRegression(C=1.0, max_iter=3000).fit(np.vstack(blocks),
                                                         np.concatenate(ys)), None


def proba(model, sel, Xte):
    return model.predict_proba(Xte if sel is None else Xte[:, sel])[:, 1]


def rates(truth, prob):
    pred = prob >= 0.5
    return dict(vme=float((~pred & (truth == 1)).sum() / max((truth == 1).sum(), 1)),
                me=float((pred & (truth == 0)).sum() / max((truth == 0).sum(), 1)),
                ap=float(E.average_precision_score(truth, prob)))


def causal_mask_for(cols, drug):
    fams = set(C.FAM_DRUG[drug])
    return np.array([(c in fams) or (C.canon(c) in fams and c not in fams and False)
                     for c in cols])


def main():
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    cols = list(Xsul.columns)
    ko_idx = [cols.index(f) for f in V.PIPELINE_SPECIFIC]
    kinds = ["full", "balanced", "causal", "masked", "masked_noprior"]
    cells = CO.eligible_cells(labels, serovar, CO.PRIMARY)
    verdict = []

    def judge(code, value, ok, rule):
        verdict.append(dict(code=code, value=value, passed=bool(ok), rule=rule))

    # ---------- chuyen vao Typhimurium, moi nhanh ----------
    rows = []
    for drug in CO.PRIMARY:
        y, yi = labels[drug].dropna(), lab_int[drug].dropna()
        cm = causal_mask_for(cols, drug)
        Xtr, ytr = Xsul.loc[y.index].to_numpy(), y.to_numpy().astype(int)
        Xte, truth = XI.loc[yi.index].to_numpy(), yi.to_numpy().astype(int)
        for kind in kinds:
            model, sel = fit(kind, Xtr, ytr, cm)
            rows.append(dict(drug=drug, kind=kind, **rates(truth, proba(model, sel, Xte))))
    tr = pd.DataFrame(rows)
    tr.to_csv(OUT / "attack_transfer.csv", index=False)
    tm = tr.groupby("kind")[["ap", "vme", "me"]].mean()
    print("===== chuyen vao Typhimurium, trung binh 7 thuoc =====")
    print(tm.round(4).to_string())
    print(tr.pivot(index="drug", columns="kind", values="vme").round(4).to_string())
    print(tr.pivot(index="drug", columns="kind", values="me").round(4).to_string())
    bal_v, bal_m = tm.loc["balanced", "vme"], tm.loc["balanced", "me"]
    mk_v, mk_m = tm.loc["masked", "vme"], tm.loc["masked", "me"]
    judge("A4.1_du_doan_vme", bal_v, 0.05 <= bal_v <= 0.12, "0.05 <= x <= 0.12")
    judge("A4.1_du_doan_me", bal_m / max(mk_m, 1e-9), bal_m >= 2 * mk_m, "ME >= 2x che cot")
    judge("A4.1_che_cot_song", bal_v, not (bal_v <= 0.06 and bal_m <= 1.25 * mk_m),
          "che cot thua khi can bang dat VME<=0.06 va ME<=1.25x")

    # ---------- ben trong cohort ngoai: sach va loai bo ba cot ----------
    rows, pooled = [], []
    for _, cell in cells.iterrows():
        drug = cell.drug
        y = labels[drug]
        te = y.index[y.notna() & (serovar == cell.serovar)]
        trn = y.index[y.notna() & (serovar != cell.serovar)]
        truth = y.loc[te].to_numpy().astype(int)
        cm = causal_mask_for(cols, drug)
        Xtr, ytr = Xsul.loc[trn].to_numpy(), y.loc[trn].to_numpy().astype(int)
        Xte = Xsul.loc[te].to_numpy()
        Xko = Xte.copy()
        Xko[:, ko_idx] = 0
        for kind in kinds:
            model, sel = fit(kind, Xtr, ytr, cm)
            for cond, M in (("clean", Xte), ("knockout3", Xko)):
                prob = proba(model, sel, M)
                rows.append(dict(drug=drug, serovar=cell.serovar, kind=kind, condition=cond,
                                 **rates(truth, prob)))
                pooled.append(pd.DataFrame(dict(genome_id=te, drug=drug, kind=kind,
                                                condition=cond, prob=prob)))
    inner = pd.DataFrame(rows)
    inner.to_csv(OUT / "attack_loso.csv", index=False)
    im = inner.groupby(["kind", "condition"])[["ap", "vme", "me"]].mean()
    print("\n===== ben trong cohort ngoai, 39 o =====")
    print(im.round(4).to_string())
    np_ko = float(im.loc[("masked_noprior", "knockout3"), "vme"])
    np_tr = float(tm.loc["masked_noprior", "vme"])
    judge("A4.2_du_doan_ko", np_ko, 0.13 <= np_ko <= 0.22, "0.13 <= x <= 0.22")
    judge("A4.2_du_doan_chuyen", np_tr, np_tr <= 0.10, "<= 0.10")
    same = (abs(np_ko - float(im.loc[("masked", "knockout3"), "vme"])) < 0.01
            and abs(np_tr - mk_v) < 0.01)
    judge("A4.2_prior_can_thiet", float(same), not same, "prior thua khi hai phep lech < 0.01")

    # ---------- A4.6 nhan broth, gom du doan ngoai serovar ----------
    pooled = pd.concat(pooled)
    rows = []
    for (drug, kind, cond), sub in pooled.groupby(["drug", "kind", "condition"]):
        yb = broth[drug].dropna()
        sub = sub[sub.genome_id.isin(yb.index)]
        truth = yb.loc[sub.genome_id].to_numpy().astype(int)
        rows.append(dict(drug=drug, kind=kind, condition=cond, n=len(truth),
                         n_pos=int(truth.sum()), **rates(truth, sub.prob.to_numpy())))
    br = pd.DataFrame(rows)
    br.to_csv(OUT / "attack_broth.csv", index=False)
    bm = br.groupby(["kind", "condition"])[["ap", "vme", "me"]].mean()
    print("\n===== A4.6 nhan broth MIC, du doan ngoai serovar gom lai =====")
    print(bm.round(4).to_string())
    print(br[br.condition == "knockout3"].pivot(index="drug", columns="kind",
                                                values="vme").round(4).to_string())
    print(br[br.kind == "full"][["drug", "condition", "n", "n_pos"]].drop_duplicates("drug"))
    a = float(bm.loc[("masked", "knockout3"), "vme"])
    b = float(bm.loc[("full", "knockout3"), "vme"])
    judge("A4.6_muc", a, a <= 0.10, "<= 0.10")
    judge("A4.6_chenh", b - a, b - a >= 0.05, ">= 0.05")

    # ---------- A4.3 hat giong va xac suat che ----------
    rows = []
    for p in (0.25, 0.5, 0.75):
        for seed in range(5):
            vals = []
            for drug in CO.PRIMARY:
                y, yi = labels[drug].dropna(), lab_int[drug].dropna()
                cm = causal_mask_for(cols, drug)
                model, sel = fit("masked", Xsul.loc[y.index].to_numpy(),
                                 y.to_numpy().astype(int), cm, seed=seed, p=p)
                vals.append(rates(yi.to_numpy().astype(int),
                                  proba(model, sel, XI.loc[yi.index].to_numpy())))
            rows.append(dict(p=p, seed=seed, **pd.DataFrame(vals).mean().to_dict()))
    sw = pd.DataFrame(rows)
    sw.to_csv(OUT / "attack_seed_sweep.csv", index=False)
    print("\n===== A4.3 hat giong x xac suat che, chuyen vao Typhimurium =====")
    print(sw.groupby("p")[["vme", "me", "ap"]].agg(["min", "max"]).round(4).to_string())
    judge("A4.3_max", float(sw.vme.max()), sw.vme.max() <= 0.08, "<= 0.08")
    judge("A4.3_bien_do", float(sw.vme.max() - sw.vme.min()),
          sw.vme.max() - sw.vme.min() <= 0.03, "<= 0.03")

    # ---------- A4.4 khong gian 59 cot tho ----------
    Xraw, _, _ = CO.load("raw")
    Xraw = Xraw.astype(float)
    hidden = Xsul["sul"].to_numpy() - X["sul"].to_numpy()        # sul moi tim thay
    Xraw["sul_reannot"] = np.clip(hidden, 0, 1)                 # them cot, khong sua cot cu
    rcols = list(Xraw.columns)
    canon_of = {c: ("sul" if c == "sul_reannot" else C.canon(c)) for c in rcols}
    rko = [i for i, c in enumerate(rcols) if canon_of[c] in V.PIPELINE_SPECIFIC]
    rows = []
    for _, cell in cells.iterrows():
        drug = cell.drug
        y = labels[drug]
        te = y.index[y.notna() & (serovar == cell.serovar)]
        trn = y.index[y.notna() & (serovar != cell.serovar)]
        truth = y.loc[te].to_numpy().astype(int)
        cm = np.array([canon_of[c] in C.FAM_DRUG[drug] for c in rcols])
        Xtr, ytr = Xraw.loc[trn].to_numpy(), y.loc[trn].to_numpy().astype(int)
        Xte = Xraw.loc[te].to_numpy()
        Xko = Xte.copy()
        Xko[:, rko] = 0
        for kind in ("full", "masked"):
            model, sel = fit(kind, Xtr, ytr, cm)
            for cond, M in (("clean", Xte), ("knockout3", Xko)):
                rows.append(dict(drug=drug, serovar=cell.serovar, kind=kind, condition=cond,
                                 **rates(truth, proba(model, sel, M))))
    raw = pd.DataFrame(rows)
    raw.to_csv(OUT / "attack_raw_space.csv", index=False)
    rm = raw.groupby(["kind", "condition"])[["ap", "vme", "me"]].mean()
    print(f"\n===== A4.4 khong gian tho, {len(rcols)} cot, {len(rko)} cot bi loai bo =====")
    print(rm.round(4).to_string())
    d = float(rm.loc[("full", "knockout3"), "vme"] - rm.loc[("masked", "knockout3"), "vme"])
    judge("A4.4", d, d >= 0.08, ">= 0.08")

    # ---------- A4.5 sul cu, che cot, FIS ----------
    y, yi = labels["FIS"].dropna(), lab_int["FIS"].dropna()
    cm = causal_mask_for(cols, "FIS")
    out = {}
    for kind in ("full", "masked", "causal"):
        model, sel = fit(kind, X.loc[y.index].to_numpy(), y.to_numpy().astype(int), cm)
        out[kind] = rates(yi.to_numpy().astype(int),
                          proba(model, sel, XI.loc[yi.index].to_numpy()))
        w = model.coef_[0]
        print(f"A4.5 sul cu, {kind}: {out[kind]}, w_sul "
              f"{(w[0] if sel is not None else w[cols.index('sul')]):.3f}")
    pd.DataFrame(out).T.to_csv(OUT / "attack_old_sul.csv")
    judge("A4.5", out["masked"]["vme"], out["masked"]["vme"] <= 0.15, "<= 0.15")

    v = pd.DataFrame(verdict)
    v.to_csv(OUT / "verdicts_A4.csv", index=False)
    print("\n===== phan xu A4 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
